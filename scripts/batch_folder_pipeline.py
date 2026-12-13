#!/usr/bin/env python3
"""Directory-level batch multi-omics `embed` and `impute` pipeline for OrbitCell.

Scans an input folder for single-cell datasets (`.h5ad`, `10x .h5`, `10x .mtx` directories, `.h5mu`, `.csv`, `.tsv`),
runs batch-free 384-D human atlas embedding (`embed`) and/or cross-omics translation (`impute`),
isolates per-sample failures so overnight cohort jobs never abort, tracks checkpoint progress per source file
and per task configuration, and optionally merges all sample embeddings into `merged_embedded.h5ad`.

Examples:
  python scripts/batch_folder_pipeline.py -i ./patient_samples --task embed --merge-embeddings -o ./cohort_embedded
  python scripts/batch_folder_pipeline.py -i ./scrna_samples --task impute --source-modality mrna --target-modality protein -o ./cohort_protein
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import time
from typing import Any

import anndata as ad

from orbitcell import OrbitCellClient, save_h5ad

SUPPORTED_FILE_EXTS = (".h5ad", ".h5", ".h5mu", ".csv", ".tsv")


def _discover_samples(input_dir: Path, existing_done: dict[str, Any] | None = None) -> list[dict[str, Any]]:
    if not input_dir.is_dir():
        raise FileNotFoundError(f"Input directory not found: {input_dir}")

    raw_items: list[tuple[str, str, str, Path]] = []
    for entry in sorted(input_dir.iterdir(), key=lambda p: p.name):
        if entry.is_dir():
            if any((entry / fn).exists() for fn in ("matrix.mtx", "matrix.mtx.gz")):
                raw_items.append((entry.name, entry.name, "mtx", entry))
        elif entry.is_file():
            low = entry.name.lower()
            for ext in SUPPORTED_FILE_EXTS:
                if low.endswith(ext + ".gz"):
                    stem = entry.name[: -len(ext + ".gz")]
                    fmt = ext.lstrip(".") + "_gz"
                    raw_items.append((entry.name, stem, fmt, entry))
                    break
                if low.endswith(ext):
                    stem = entry.name[: -len(ext)]
                    fmt = ext.lstrip(".")
                    raw_items.append((entry.name, stem, fmt, entry))
                    break

    if not raw_items:
        raise ValueError(
            f"No supported single-cell datasets (.h5ad, .h5, .h5mu, 10x .mtx dir, .csv/.tsv) found in {input_dir}."
        )

    stem_counts = Counter(stem for _, stem, _, _ in raw_items)
    existing = existing_done if isinstance(existing_done, dict) else {}
    used_ids: set[str] = set()
    samples: list[dict[str, Any]] = []

    for source_key, stem, fmt, spath in raw_items:
        prev_rec = existing.get(source_key)
        prev_sid = prev_rec.get("sample_id") if isinstance(prev_rec, dict) else None
        if isinstance(prev_sid, str) and prev_sid and prev_sid not in used_ids and stem_counts[stem] == 1:
            candidate = prev_sid
        elif stem_counts[stem] == 1 and stem not in used_ids:
            candidate = stem
        else:
            candidate = f"{stem}_{fmt}"

        unique_sid = candidate
        suffix_idx = 2
        while unique_sid in used_ids:
            unique_sid = f"{candidate}_{suffix_idx}"
            suffix_idx += 1
        used_ids.add(unique_sid)
        samples.append(
            {
                "source_key": source_key,
                "sample_id": unique_sid,
                "path": spath,
            }
        )
    return samples


def _load_checkpoint(ckpt_path: Path) -> dict[str, dict[str, Any]]:
    if not ckpt_path.is_file():
        return {}
    try:
        raw = json.loads(ckpt_path.read_text(encoding="utf-8"))
    except Exception:
        return {}
    if not isinstance(raw, dict):
        return {}
    entries = raw.get("samples") if isinstance(raw.get("samples"), dict) else {}
    return {str(k): v for k, v in entries.items() if isinstance(v, dict)}


def _save_checkpoint(ckpt_path: Path, done_by_source: dict[str, dict[str, Any]]) -> None:
    payload = {
        "schema_version": 2,
        "samples": done_by_source,
    }
    tmp_p = ckpt_path.with_suffix(".json.tmp")
    tmp_p.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp_p.replace(ckpt_path)


def main() -> int:
    ap = argparse.ArgumentParser(description="OrbitCell Directory-Level Batch Embed & Impute Pipeline")
    ap.add_argument("-i", "--input-dir", required=True, help="Folder containing .h5ad / 10x .h5 / 10x .mtx samples")
    ap.add_argument("--task", required=True, choices=("embed", "impute", "both"), help="Workflow to run across all samples")
    ap.add_argument("--source-modality", default="mrna", choices=("mrna", "protein", "atac"))
    ap.add_argument("--target-modality", default="protein", choices=("protein", "mrna", "atac"))
    ap.add_argument("--normalize", default="auto", choices=("auto", "cp10k_log1p", "pseudobulk_jensen", "clr", "none"))
    ap.add_argument("--merge-embeddings", action="store_true", help="Concatenate all sample 384-D embeddings into merged_embedded.h5ad")
    ap.add_argument("-o", "--output-dir", required=True, help="Output folder for processed .h5ad files and logs")
    ap.add_argument("--api-url", default=None, help="API URL (default: https://api.orbitcell.cn)")
    ap.add_argument("--api-key", default=None, help="API key (or ~/.orbitcell/credentials.json / ORBITCELL_API_KEY)")
    ap.add_argument("--timeout", type=float, default=300.0, help="HTTP timeout in seconds (default: 300)")
    args = ap.parse_args()

    in_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    emb_dir = out_dir / "embedded"
    imp_dir = out_dir / "imputed"
    wants_embed = args.task in ("embed", "both")
    wants_impute = args.task in ("impute", "both")
    if wants_embed:
        emb_dir.mkdir(parents=True, exist_ok=True)
    if wants_impute:
        imp_dir.mkdir(parents=True, exist_ok=True)

    ckpt_p = out_dir / "pipeline_checkpoint.json"
    err_p = out_dir / "pipeline_errors.jsonl"
    done = _load_checkpoint(ckpt_p)
    samples = _discover_samples(in_dir, existing_done=done)
    imp_cfg_key = f"{args.source_modality}->{args.target_modality}@{args.normalize}"

    print(f"[OrbitCell] Discovered {len(samples)} sample(s) in {in_dir} (task={args.task}).", flush=True)
    n_succeeded = 0

    with OrbitCellClient(args.api_url, args.api_key, timeout_s=args.timeout) as client:
        for idx, item in enumerate(samples, start=1):
            source_key = item["source_key"]
            sample_id = item["sample_id"]
            spath: Path = item["path"]

            rec = dict(done.get(source_key, {}))
            rec["source_key"] = source_key
            rec["sample_id"] = sample_id
            rec["source_path"] = str(spath)

            emb_meta = rec.get("embed") if isinstance(rec.get("embed"), dict) else None
            has_valid_embed = (
                emb_meta is not None
                and emb_meta.get("normalize") == args.normalize
                and bool(emb_meta.get("h5ad"))
                and Path(str(emb_meta["h5ad"])).is_file()
            )
            need_embed = wants_embed and not has_valid_embed

            imp_map = dict(rec["impute"]) if isinstance(rec.get("impute"), dict) else {}
            imp_meta = imp_map.get(imp_cfg_key) if isinstance(imp_map.get(imp_cfg_key), dict) else None
            has_valid_impute = (
                imp_meta is not None
                and bool(imp_meta.get("h5ad"))
                and Path(str(imp_meta["h5ad"])).is_file()
            )
            need_impute = wants_impute and not has_valid_impute

            if not need_embed and not need_impute:
                n_succeeded += 1
                print(f"[{idx}/{len(samples)}] {sample_id} ({source_key}): resumed from checkpoint.", flush=True)
                continue

            t0 = time.perf_counter()
            try:
                n_cells_obs = int(rec.get("n_cells", 0))
                if need_embed:
                    ad_emb = client.embed(spath, normalize=args.normalize)
                    ad_emb.obs["sample_id"] = sample_id
                    ad_emb.obs["source_file"] = source_key
                    out_emb_p = emb_dir / f"{sample_id}_embedded.h5ad"
                    save_h5ad(ad_emb, out_emb_p)
                    n_cells_obs = int(ad_emb.n_obs)
                    rec["embed"] = {
                        "normalize": args.normalize,
                        "h5ad": str(out_emb_p),
                        "n_cells": n_cells_obs,
                    }

                if need_impute:
                    ad_imp = client.impute(
                        spath,
                        source_modality=args.source_modality,
                        target_modality=args.target_modality,
                        normalize=args.normalize,
                    )
                    ad_imp.obs["sample_id"] = sample_id
                    ad_imp.obs["source_file"] = source_key
                    out_imp_p = imp_dir / f"{sample_id}_imputed_{args.source_modality}_to_{args.target_modality}.h5ad"
                    save_h5ad(ad_imp, out_imp_p)
                    n_cells_obs = int(ad_imp.n_obs)
                    imp_map[imp_cfg_key] = {
                        "source_modality": args.source_modality,
                        "target_modality": args.target_modality,
                        "normalize": args.normalize,
                        "h5ad": str(out_imp_p),
                        "n_cells": n_cells_obs,
                    }
                    rec["impute"] = imp_map

                elapsed_s = round(time.perf_counter() - t0, 2)
                rec["n_cells"] = n_cells_obs
                rec["last_elapsed_s"] = elapsed_s
                done[source_key] = rec
                _save_checkpoint(ckpt_p, done)
                n_succeeded += 1
                print(f"[{idx}/{len(samples)}] {sample_id} ({source_key}): OK ({n_cells_obs} cells, {elapsed_s}s)", flush=True)
            except Exception as exc:
                with err_p.open("a", encoding="utf-8") as ef:
                    ef.write(
                        json.dumps(
                            {"sample_id": sample_id, "source_file": source_key, "path": str(spath), "task": args.task, "error": str(exc)},
                            ensure_ascii=False,
                        )
                        + "\n"
                    )
                print(f"[{idx}/{len(samples)}] {sample_id} ({source_key}): FAILED ({exc})", flush=True)

    if args.merge_embeddings and wants_embed:
        emb_files: list[Path] = []
        seen_resolved: set[Path] = set()
        for item in samples:
            rec_s = done.get(item["source_key"], {})
            emb_s = rec_s.get("embed") if isinstance(rec_s.get("embed"), dict) else None
            if emb_s is not None and emb_s.get("normalize") == args.normalize and emb_s.get("h5ad"):
                ep = Path(str(emb_s["h5ad"]))
                rp = ep.resolve()
                if ep.is_file() and rp not in seen_resolved:
                    seen_resolved.add(rp)
                    emb_files.append(ep)

        if emb_files:
            adatas = []
            for ep in emb_files:
                a_i = ad.read_h5ad(ep)
                adatas.append(ad.AnnData(X=None, obs=a_i.obs.copy(), obsm={"X_orbitcell": a_i.obsm["X_orbitcell"]}))
            merged = ad.concat(adatas, axis=0, join="outer", index_unique="-")
            merged_p = out_dir / "merged_embedded.h5ad"
            save_h5ad(merged, merged_p)
            print(f"[OrbitCell] Merged {len(emb_files)} sample embeddings ({merged.n_obs} total cells) -> {merged_p}", flush=True)

    print(f"[OrbitCell] Pipeline finished: {n_succeeded}/{len(samples)} samples succeeded.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
