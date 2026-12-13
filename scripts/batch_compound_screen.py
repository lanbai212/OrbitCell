#!/usr/bin/env python3
"""High-throughput compound virtual screening script for OrbitCell.

Supports two screening modes:
  1. Cloud 23,000+ bioactive compound library (`--space chem_library`, 5 doses per molecule).
  2. Arbitrarily large local custom SMILES files (`.csv`, `.tsv`, `.smi`, `.json` via `--smiles-file`),
     automatically chunked with configuration-bound checkpoint resume (`screen_checkpoint.json`)
     and global cross-chunk ranking, plus optional `--export-top-h5ad K` forward transcriptome predictions
     for top lead compounds.

Examples:
  python scripts/batch_compound_screen.py --preset pbmc --target-deltas "TNF=-2.5,IL6=-2.0,IL1B=-2.0" --space chem_library -o out_screen
  python scripts/batch_compound_screen.py -i disease.h5ad --groupby cell_type --target-file healthy.h5ad --target-groupby cell_type --smiles-file my_library.smi -o out_custom_screen
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import time
from typing import Any

from orbitcell import OrbitCellClient, save_h5ad
from orbitcell.cli import _load_smiles_file, _parse_gene_deltas


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "rank",
        "name",
        "optimal_dose_uM",
        "predicted_target",
        "viability",
        "pearson",
        "score",
        "smiles",
    ]
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def _compute_screen_signature(
    *,
    mols: list[Any],
    chunk_sz: int,
    per_chunk_k: int,
    args: argparse.Namespace,
    deltas: dict[str, float] | None,
) -> str:
    in_p = str(Path(args.input).resolve()) if args.input else ""
    tg_p = str(Path(args.target_file).resolve()) if args.target_file else ""
    payload = {
        "mols": mols,
        "chunk_sz": chunk_sz,
        "per_chunk_k": per_chunk_k,
        "input": in_p,
        "preset": args.preset or "",
        "groupby": args.groupby or "",
        "pseudobulk": bool(args.pseudobulk),
        "target_file": tg_p,
        "target_groupby": args.target_groupby or "",
        "target_pseudobulk": bool(args.target_pseudobulk),
        "deltas": deltas or {},
        "search_depth": int(args.search_depth),
        "viability_floor": float(args.viability_floor),
        "normalize": str(args.normalize),
    }
    raw = json.dumps(payload, sort_keys=True, ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()[:24]


def main() -> int:
    ap = argparse.ArgumentParser(description="OrbitCell Batch Compound Virtual Screening (Cloud 23k+ or Local SMILES Library)")
    ap.add_argument("-i", "--input", default=None, help="Starting basal single-cell/pseudobulk file (.h5ad, 10x .h5, .mtx, .csv/.tsv)")
    ap.add_argument("--preset", default=None, help="Built-in starting cell preset (jurkat, k562, hepg2, rpe1, pbmc)")
    ap.add_argument("--groupby", default=None, help="Aggregate starting single cells by obs column (or pass --pseudobulk)")
    ap.add_argument("--pseudobulk", action="store_true", help="Collapse starting single cells into 1 mean pseudobulk profile")
    ap.add_argument("--target-file", default=None, help="Desired target state expression file")
    ap.add_argument("--target-groupby", default=None, help="Aggregate target single cells by obs column")
    ap.add_argument("--target-pseudobulk", action="store_true", help="Collapse target single cells into 1 mean pseudobulk profile")
    ap.add_argument("--target-deltas", default=None, help="Target gene deltas as 'GENE1=VAL1,GENE2=VAL2' or JSON path")
    ap.add_argument("--space", default="chem_library", choices=("chem_library", "drugs"), help="Cloud library when --smiles-file is omitted (default: chem_library)")
    ap.add_argument("--smiles-file", default=None, help="Local .csv/.tsv/.smi/.json file of custom SMILES molecules to screen")
    ap.add_argument("--chunk-molecules", type=int, default=5000, help="Molecules per request chunk for large --smiles-file libraries (default: 5000)")
    ap.add_argument("--search-depth", type=int, default=128, help="Stage-2 dynamical verification pool per query (range 16-512, default: 128)")
    ap.add_argument("--viability-floor", type=float, default=-1.2, help="Log-survival penalty threshold (0.0=neutral, default -1.2; -0.3 for low-toxicity hits, -3.0 for cytotoxic oncology)")
    ap.add_argument("--top-k", type=int, default=50, help="Number of final top-ranked compounds to report (default: 50)")
    ap.add_argument("--export-top-h5ad", type=int, default=0, help="Run full forward perturbation prediction (.h5ad) for top N winning hits (default: 0)")
    ap.add_argument("--hours", type=float, default=24.0, help="Exposure duration in hours when --export-top-h5ad > 0 (default: 24.0)")
    ap.add_argument("--normalize", default="auto", choices=("auto", "cp10k_log1p", "pseudobulk_jensen", "clr", "none"))
    ap.add_argument("-o", "--output-dir", required=True, help="Output directory for ranked CSV, JSON summary, and checkpoint state")
    ap.add_argument("--api-url", default=None, help="API URL (default: https://api.orbitcell.cn)")
    ap.add_argument("--api-key", default=None, help="API key (or ~/.orbitcell/credentials.json / ORBITCELL_API_KEY)")
    ap.add_argument("--timeout", type=float, default=300.0, help="HTTP timeout in seconds (default: 300)")
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    gb: str | bool | None = True if args.pseudobulk else args.groupby
    tg_gb: str | bool | None = True if args.target_pseudobulk else args.target_groupby
    deltas = _parse_gene_deltas(args.target_deltas) if args.target_deltas else None

    t0 = time.perf_counter()
    with OrbitCellClient(args.api_url, args.api_key, timeout_s=args.timeout) as client:
        basal_in: Any = args.input
        if args.input is not None:
            basal_in = client.prepare_input(args.input, modality="mrna", normalize=args.normalize, groupby=gb)["adata"]
            gb_eff: str | bool | None = None
            norm_eff = "none"
        else:
            gb_eff = None
            norm_eff = args.normalize

        target_in: Any = args.target_file
        if args.target_file is not None:
            target_in = client.prepare_input(args.target_file, modality="mrna", normalize=args.normalize, groupby=tg_gb)["adata"]
            tg_gb_eff: str | bool | None = None
        else:
            tg_gb_eff = None

        if not args.smiles_file:
            print(f"[OrbitCell] Screening cloud '{args.space}' library (search_depth={args.search_depth})...", flush=True)
            res = client.retrieve(
                input_data=basal_in,
                preset=args.preset,
                target_data=target_in,
                target_gene_deltas=deltas,
                candidate_space=args.space,
                search_depth=args.search_depth,
                viability_floor=args.viability_floor,
                top_k=args.top_k,
                normalize=norm_eff,
                groupby=gb_eff,
                target_groupby=tg_gb_eff,
            )
            final_hits = res["candidates"]
            total_eval = int(res.get("n_candidates_evaluated", len(final_hits)))
            total_doses = int(res.get("n_compound_doses_evaluated", total_eval * 5))
        else:
            mols = _load_smiles_file(args.smiles_file)
            chunk_sz = max(50, min(int(args.chunk_molecules), 20000))
            n_chunks = (len(mols) + chunk_sz - 1) // chunk_sz
            per_chunk_k = min(max(int(args.top_k), 50), 256)
            cfg_sig = _compute_screen_signature(
                mols=mols,
                chunk_sz=chunk_sz,
                per_chunk_k=per_chunk_k,
                args=args,
                deltas=deltas,
            )

            ckpt_path = out_dir / "screen_checkpoint.json"
            ckpt: dict[str, Any] = {"config_signature": cfg_sig, "completed_chunks": {}}
            if ckpt_path.is_file():
                try:
                    loaded = json.loads(ckpt_path.read_text(encoding="utf-8"))
                    if isinstance(loaded, dict) and loaded.get("config_signature") == cfg_sig and isinstance(loaded.get("completed_chunks"), dict):
                        ckpt = loaded
                except Exception:
                    pass

            print(
                f"[OrbitCell] Screening {len(mols):,} custom SMILES across {n_chunks} chunk(s) (chunk_size={chunk_sz})...",
                flush=True,
            )
            for ci in range(n_chunks):
                ck_key = str(ci)
                if ck_key in ckpt["completed_chunks"]:
                    print(f"  [Chunk {ci + 1}/{n_chunks}] Resumed from checkpoint.", flush=True)
                    continue
                sub_mols = mols[ci * chunk_sz : (ci + 1) * chunk_sz]
                t_c = time.perf_counter()
                res_c = client.retrieve(
                    input_data=basal_in,
                    preset=args.preset,
                    target_data=target_in,
                    target_gene_deltas=deltas,
                    candidate_smiles=sub_mols,
                    search_depth=min(max(int(args.search_depth), per_chunk_k), 512),
                    viability_floor=args.viability_floor,
                    top_k=per_chunk_k,
                    normalize=norm_eff,
                    groupby=gb_eff,
                    target_groupby=tg_gb_eff,
                )
                ckpt["completed_chunks"][ck_key] = {
                    "n_evaluated": int(res_c.get("n_candidates_evaluated", 0)),
                    "n_doses": int(res_c.get("n_compound_doses_evaluated", 0)),
                    "candidates": res_c.get("candidates", []),
                }
                tmp_ck = ckpt_path.with_suffix(".json.tmp")
                tmp_ck.write_text(json.dumps(ckpt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
                tmp_ck.replace(ckpt_path)
                print(
                    f"  [Chunk {ci + 1}/{n_chunks}] Screened {len(sub_mols):,} molecules in {time.perf_counter() - t_c:.1f}s.",
                    flush=True,
                )

            pooled: list[dict[str, Any]] = []
            total_eval = 0
            total_doses = 0
            for ci in range(n_chunks):
                ck_val = ckpt["completed_chunks"].get(str(ci), {})
                total_eval += int(ck_val.get("n_evaluated", 0))
                total_doses += int(ck_val.get("n_doses", 0))
                pooled.extend(ck_val.get("candidates", []))

            pooled.sort(
                key=lambda r: (float(r.get("pearson", -9.0)), float(r.get("score", -99.0))),
                reverse=True,
            )
            seen: set[str] = set()
            final_hits = []
            for item in pooled:
                dedup_k = (str(item.get("smiles") or item.get("name", ""))).strip().lower()
                if dedup_k in seen:
                    continue
                seen.add(dedup_k)
                row_copy = dict(item)
                row_copy["rank"] = len(final_hits) + 1
                final_hits.append(row_copy)
                if len(final_hits) >= int(args.top_k):
                    break

        csv_out = out_dir / "screen_hits.csv"
        json_out = out_dir / "screen_summary.json"
        _write_csv(csv_out, final_hits)
        summary_payload = {
            "mode": "custom_smiles" if args.smiles_file else args.space,
            "n_compounds_evaluated": total_eval,
            "n_compound_doses_evaluated": total_doses,
            "elapsed_seconds": round(time.perf_counter() - t0, 2),
            "top_hits": final_hits,
        }
        json_out.write_text(json.dumps(summary_payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        print(
            f"[OrbitCell] Wrote {len(final_hits)} ranked hits ({total_eval:,} compounds / {total_doses:,} compound-doses) -> {csv_out}",
            flush=True,
        )

        n_exp = min(max(0, int(args.export_top_h5ad)), len(final_hits))
        if n_exp > 0:
            leads_dir = out_dir / "top_leads_h5ad"
            leads_dir.mkdir(parents=True, exist_ok=True)
            for hit in final_hits[:n_exp]:
                act: dict[str, Any] = {
                    "type": "drug",
                    "name": hit["name"],
                    "dose_uM": float(hit.get("optimal_dose_uM", 1.0)),
                }
                if hit.get("smiles"):
                    act["smiles"] = str(hit["smiles"])
                ad_pred = client.predict(
                    actions=[act],
                    input_data=basal_in,
                    preset=args.preset,
                    hours=float(args.hours),
                    normalize=norm_eff,
                    groupby=gb_eff,
                )
                safe_nm = "".join(ch if ch.isalnum() or ch in ("-", "_") else "_" for ch in str(hit["name"]))[:40]
                h5_p = leads_dir / f"rank{int(hit['rank']):02d}_{safe_nm}.h5ad"
                save_h5ad(ad_pred, h5_p)
                print(f"  Exported lead profile -> {h5_p}", flush=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
