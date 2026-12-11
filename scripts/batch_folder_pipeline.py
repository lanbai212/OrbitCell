#!/usr/bin/env python3
"""Directory-level batch multi-omics `embed` and `impute` pipeline for OrbitCell.

Scans an input folder for single-cell datasets (`.h5ad`, `10x .h5`, `10x .mtx` directories, `.csv`, `.tsv`),
runs batch-free 384-D human atlas embedding (`embed`) and/or cross-omics translation (`impute`),
isolates per-sample failures so overnight cohort jobs never abort, supports checkpoint resume,
and optionally merges all sample embeddings into a single cohort `merged_embedded.h5ad`.

Examples:
  python scripts/batch_folder_pipeline.py -i ./patient_samples --task embed --merge-embeddings -o ./cohort_embedded
  python scripts/batch_folder_pipeline.py -i ./scrna_samples --task impute --source-modality mrna --target-modality protein -o ./cohort_protein
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time
from typing import Any

import anndata as ad

from orbitcell import OrbitCellClient, save_h5ad

SUPPORTED_FILE_EXTS = (".h5ad", ".h5", ".h5mu", ".csv", ".tsv")


def _discover_samples(input_dir: Path) -> list[tuple[str, Path]]:
    if not input_dir.is_dir():
        raise FileNotFoundError(f"Input directory not found: {input_dir}")
    samples: list[tuple[str, Path]] = []
    for entry in sorted(input_dir.iterdir()):
        if entry.is_dir():
            if any((entry / fn).exists() for fn in ("matrix.mtx", "matrix.mtx.gz")):
                samples.append((entry.name, entry))
        elif entry.is_file():
            low = entry.name.lower()
            for ext in SUPPORTED_FILE_EXTS:
                if low.endswith(ext) or low.endswith(ext + ".gz"):
                    stem = entry.name[: -len(ext + ".gz")] if low.endswith(ext + ".gz") else entry.stem
                    samples.append((stem, entry))
                    break
    if not samples:
        raise ValueError(f"No supported single-cell datasets (.h5ad, .h5, 10x .mtx dir, .csv/.tsv) found in {input_dir}.")
    return samples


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
    if args.task in ("embed", "both"):
        emb_dir.mkdir(parents=True, exist_ok=True)
    if args.task in ("impute", "both"):
        imp_dir.mkdir(parents=True, exist_ok=True)

    samples = _discover_samples(in_dir)
    ckpt_p = out_dir / "pipeline_checkpoint.json"
    err_p = out_dir / "pipeline_errors.jsonl"
    done: dict[str, Any] = json.loads(ckpt_p.read_text(encoding="utf-8")) if ckpt_p.exists() else {}

    print(f"[OrbitCell] Discovered {len(samples)} sample(s) in {in_dir} (task={args.task}).", flush=True)
    with OrbitCellClient(args.api_url, args.api_key, timeout_s=args.timeout) as client:
        for idx, (sample_id, spath) in enumerate(samples, start=1):
            if sample_id in done:
                print(f"[{idx}/{len(samples)}] {sample_id}: resumed from checkpoint.", flush=True)
                continue
            t0 = time.perf_counter()
            try:
                rec: dict[str, Any] = {"sample_id": sample_id, "source_path": str(spath)}
                if args.task in ("embed", "both"):
                    ad_emb = client.embed(spath, normalize=args.normalize)
                    ad_emb.obs["sample_id"] = sample_id
                    out_emb_p = emb_dir / f"{sample_id}_embedded.h5ad"
                    save_h5ad(ad_emb, out_emb_p)
                    rec["embedded_h5ad"] = str(out_emb_p)
                    rec["n_cells"] = int(ad_emb.n_obs)

                if args.task in ("impute", "both"):
                    ad_imp = client.impute(
                        spath,
                        source_modality=args.source_modality,
                        target_modality=args.target_modality,
                        normalize=args.normalize,
                    )
                    ad_imp.obs["sample_id"] = sample_id
                    out_imp_p = imp_dir / f"{sample_id}_imputed_{args.target_modality}.h5ad"
                    save_h5ad(ad_imp, out_imp_p)
                    rec["imputed_h5ad"] = str(out_imp_p)
                    rec["n_cells"] = int(ad_imp.n_obs)

                rec["elapsed_s"] = round(time.perf_counter() - t0, 2)
                done[sample_id] = rec
                ckpt_p.write_text(json.dumps(done, ensure_ascii=False, indent=2), encoding="utf-8")
                print(f"[{idx}/{len(samples)}] {sample_id}: OK ({rec.get('n_cells', 0)} cells, {rec['elapsed_s']}s)", flush=True)
            except Exception as exc:
                with err_p.open("a", encoding="utf-8") as ef:
                    ef.write(json.dumps({"sample_id": sample_id, "path": str(spath), "error": str(exc)}, ensure_ascii=False) + "\n")
                print(f"[{idx}/{len(samples)}] {sample_id}: FAILED ({exc})", flush=True)

    if args.merge_embeddings and args.task in ("embed", "both"):
        emb_files = [Path(done[sid]["embedded_h5ad"]) for sid, _ in samples if sid in done and "embedded_h5ad" in done[sid]]
        if emb_files:
            adatas = []
            for ep in emb_files:
                a_i = ad.read_h5ad(ep)
                # Keep lightweight obs + 384-D X_orbitcell representation so merged cohort atlas stays compact
                adatas.append(ad.AnnData(X=None, obs=a_i.obs.copy(), obsm={"X_orbitcell": a_i.obsm["X_orbitcell"]}))
            merged = ad.concat(adatas, axis=0, join="outer", index_unique="-")
            merged_p = out_dir / "merged_embedded.h5ad"
            save_h5ad(merged, merged_p)
            print(f"[OrbitCell] Merged {len(emb_files)} sample embeddings ({merged.n_obs} total cells) -> {merged_p}", flush=True)

    print(f"[OrbitCell] Pipeline finished: {len(done)}/{len(samples)} samples succeeded.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
