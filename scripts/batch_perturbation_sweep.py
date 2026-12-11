#!/usr/bin/env python3
"""Checkpoint-resumable batch forward perturbation & dose-response sweep script for OrbitCell.

Reads a `.csv` or `.tsv` manifest of perturbation conditions (named drugs, novel SMILES, multi-dose titrations,
CRISPRi/CRISPRa edits, cytokines, or dual combinations), pre-normalizes the input single-cell matrix ONCE,
streams each condition with automatic checkpoint resume (`sweep_checkpoint.jsonl`), and exports a consolidated
`sweep_summary.csv` (including predicted virtual targets, viability, and top DEGs) plus optional `.h5ad` files.

Manifest CSV columns (flexible):
  - `condition_id` (optional): unique row label
  - `action` (CLI shorthand, e.g. `drug:Pirfenidone:10.0` or `smiles:CC(=O)Oc1ccccc1C(=O)O:5.0` or `crispri:MYC`), OR
    explicit columns: `type`, `name` (or `target`), `smiles`, `dose_uM`
  - `action_2` (optional): second simultaneous perturbation for combination sweeps (e.g. `cytokine:TGF-beta1`)
  - `hours` (optional): overrides `--hours` per row

Example:
  python scripts/batch_perturbation_sweep.py --preset hepg2 --manifest conditions.csv -o out_sweep
  python scripts/batch_perturbation_sweep.py -i my_sc.h5ad --groupby cell_type --manifest dose_grid.csv --save-h5ad -o out_sweep
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import time
from typing import Any

from orbitcell import OrbitCellClient, save_h5ad
from orbitcell.cli import _parse_action_spec


def _parse_manifest(path: Path, default_hours: float, default_dose: float) -> list[dict[str, Any]]:
    if not path.is_file():
        raise FileNotFoundError(f"Manifest file not found: {path}")
    delim = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter=delim)
        rows = list(reader)
    if not rows:
        raise ValueError(f"Manifest {path} contains 0 rows.")

    tasks: list[dict[str, Any]] = []
    for idx, raw in enumerate(rows):
        row = {str(k).strip().lower(): str(v).strip() for k, v in raw.items() if k is not None and v is not None}
        cid = row.get("condition_id") or row.get("id") or f"cond_{idx + 1:04d}"
        hrs = float(row["hours"]) if row.get("hours") else float(default_hours)

        actions: list[dict[str, Any]] = []
        if row.get("action") or row.get("action_1"):
            a1_str = row.get("action") or row["action_1"]
            actions.append(_parse_action_spec(a1_str, default_dose=default_dose))
        else:
            atype = row.get("type", "drug").lower()
            dose = float(row["dose_um"]) if row.get("dose_um") else (float(row["dose"]) if row.get("dose") else default_dose)
            act1: dict[str, Any] = {"type": atype}
            if row.get("smiles"):
                act1["smiles"] = row["smiles"]
            if row.get("name"):
                act1["name"] = row["name"]
            if row.get("target"):
                act1["target" if atype in ("crispri", "crispra") else "name"] = row["target"]
            if atype in ("drug", "small_molecule", "compound", "chemical"):
                act1["dose_uM"] = dose
            actions.append(act1)

        if row.get("action_2"):
            actions.append(_parse_action_spec(row["action_2"], default_dose=default_dose))

        tasks.append({"condition_id": cid, "actions": actions, "hours": hrs})
    return tasks


def _format_action_label(act: dict[str, Any]) -> str:
    t = str(act.get("type", ""))
    nm = str(act.get("name") or act.get("target") or act.get("canonical_smiles") or act.get("smiles") or "neutral")
    if "dose_uM" in act:
        return f"{t}:{nm}@{act['dose_uM']}uM"
    return f"{t}:{nm}"


def main() -> int:
    ap = argparse.ArgumentParser(description="OrbitCell Batch Perturbation & Multi-Dose Sweep Runner")
    ap.add_argument("-i", "--input", default=None, help="Basal expression file (.h5ad, 10x .h5, .mtx, .csv/.tsv)")
    ap.add_argument("--preset", default=None, help="Built-in starting cell preset (jurkat, k562, hepg2, rpe1, pbmc)")
    ap.add_argument("--manifest", required=True, help="Path to CSV/TSV manifest of perturbation conditions")
    ap.add_argument("--groupby", default=None, help="Aggregate single cells into pseudobulk by obs column")
    ap.add_argument("--pseudobulk", action="store_true", help="Collapse all single cells into 1 mean pseudobulk")
    ap.add_argument("--hours", type=float, default=24.0, help="Default exposure duration in hours (default: 24.0)")
    ap.add_argument("--dose", type=float, default=1.0, help="Default compound dose in uM when omitted (default: 1.0)")
    ap.add_argument("--reference-mode", default="paired_control", choices=("paired_control", "initial_state"))
    ap.add_argument("--top-k", type=int, default=10, help="Top up/down genes recorded per condition (default: 10)")
    ap.add_argument("--save-h5ad", action="store_true", help="Also save full predicted .h5ad per condition")
    ap.add_argument("--normalize", default="auto", choices=("auto", "cp10k_log1p", "pseudobulk_jensen", "clr", "none"))
    ap.add_argument("-o", "--output-dir", required=True, help="Output directory for summary CSV and checkpoint logs")
    ap.add_argument("--api-url", default=None, help="API URL (default: https://api.orbitcell.cn)")
    ap.add_argument("--api-key", default=None, help="API key (or ~/.orbitcell/credentials.json / ORBITCELL_API_KEY)")
    ap.add_argument("--timeout", type=float, default=240.0, help="HTTP timeout in seconds (default: 240)")
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    h5_dir = out_dir / "h5ad"
    if args.save_h5ad:
        h5_dir.mkdir(parents=True, exist_ok=True)

    tasks = _parse_manifest(Path(args.manifest), default_hours=args.hours, default_dose=args.dose)
    ckpt_jsonl = out_dir / "sweep_checkpoint.jsonl"
    err_jsonl = out_dir / "sweep_errors.jsonl"

    done_map: dict[str, dict[str, Any]] = {}
    if ckpt_jsonl.exists():
        for ln in ckpt_jsonl.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                rec = json.loads(ln)
                done_map[str(rec["condition_id"])] = rec

    gb: str | bool | None = True if args.pseudobulk else args.groupby
    with OrbitCellClient(args.api_url, args.api_key, timeout_s=args.timeout) as client:
        basal_in: Any = args.input
        if args.input is not None:
            print(f"[OrbitCell] Preparing basal dataset '{args.input}' once...", flush=True)
            basal_in = client.prepare_input(args.input, modality="mrna", normalize=args.normalize, groupby=gb)["adata"]
            norm_eff = "none"
        else:
            norm_eff = args.normalize

        for idx, task in enumerate(tasks, start=1):
            cid = task["condition_id"]
            if cid in done_map:
                print(f"[{idx}/{len(tasks)}] {cid}: resumed from checkpoint.", flush=True)
                continue
            t_s = time.perf_counter()
            try:
                res = client.predict(
                    actions=task["actions"],
                    input_data=basal_in,
                    preset=args.preset,
                    hours=task["hours"],
                    reference_mode=args.reference_mode,
                    top_k=args.top_k,
                    return_full_panel=bool(args.save_h5ad),
                    normalize=norm_eff,
                    groupby=None,
                )
                if args.save_h5ad:
                    safe_cid = "".join(c if c.isalnum() or c in ("-", "_") else "_" for c in cid)
                    save_h5ad(res, h5_dir / f"{safe_cid}.h5ad")
                    summary_obj = json.loads(res.uns["orbitcell_summary_json"])
                else:
                    assert isinstance(res, dict)
                    summary_obj = res

                res_acts = summary_obj.get("actions", task["actions"])
                pred_tgts: list[str] = []
                for ra in res_acts:
                    for pt in ra.get("predicted_targets", [])[:3]:
                        pred_tgts.append(f"{pt['symbol']}({pt['score']:.2f})")

                s_metrics = summary_obj.get("summary", {})
                up5 = ";".join(f"{g['symbol']}({g['delta_mean']:+.3f})" for g in summary_obj.get("top_upregulated", [])[:5])
                dn5 = ";".join(f"{g['symbol']}({g['delta_mean']:+.3f})" for g in summary_obj.get("top_downregulated", [])[:5])

                rec_out = {
                    "condition_id": cid,
                    "action_1": _format_action_label(res_acts[0]) if len(res_acts) >= 1 else "",
                    "action_2": _format_action_label(res_acts[1]) if len(res_acts) >= 2 else "",
                    "hours": float(task["hours"]),
                    "delta_l2": s_metrics.get("delta_l2", 0.0),
                    "delta_mean_abs": s_metrics.get("delta_mean_abs", 0.0),
                    "viability_mean": s_metrics.get("viability_mean", 0.5),
                    "predicted_targets": ";".join(pred_tgts),
                    "top_upregulated": up5,
                    "top_downregulated": dn5,
                }
                done_map[cid] = rec_out
                with ckpt_jsonl.open("a", encoding="utf-8") as cf:
                    cf.write(json.dumps(rec_out, ensure_ascii=False) + "\n")
                print(
                    f"[{idx}/{len(tasks)}] {cid} ({rec_out['action_1']}) -> delta_l2={rec_out['delta_l2']:.3f}, "
                    f"viab={rec_out['viability_mean']:.3f} ({time.perf_counter() - t_s:.1f}s)",
                    flush=True,
                )
            except Exception as exc:
                err_rec = {"condition_id": cid, "actions": task["actions"], "error": str(exc)}
                with err_jsonl.open("a", encoding="utf-8") as ef:
                    ef.write(json.dumps(err_rec, ensure_ascii=False) + "\n")
                print(f"[{idx}/{len(tasks)}] {cid} FAILED: {exc}", flush=True)

    summary_csv = out_dir / "sweep_summary.csv"
    fields = [
        "condition_id",
        "action_1",
        "action_2",
        "hours",
        "delta_l2",
        "delta_mean_abs",
        "viability_mean",
        "predicted_targets",
        "top_upregulated",
        "top_downregulated",
    ]
    ordered_rows = [done_map[t["condition_id"]] for t in tasks if t["condition_id"] in done_map]
    with summary_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for r in ordered_rows:
            writer.writerow(r)
    print(f"[OrbitCell] Completed {len(ordered_rows)}/{len(tasks)} conditions -> {summary_csv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
