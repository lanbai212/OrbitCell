# OrbitCell: A Unified Multi-Omics Cellular World Model

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24947912.svg)](https://doi.org/10.5281/zenodo.24947912)

[**Zenodo Preprint (10.5281/zenodo.24947912)**](https://doi.org/10.5281/zenodo.24947912) · [**Technical Report (PDF)**](./OrbitCell_Paper.pdf) · [**Self-Service API Key Portal**](https://api.orbitcell.cn/apply) · [**API Health**](https://api.orbitcell.cn/v1/health)

**OrbitCell** is a proprietary multi-omics cellular world model for human (*Homo sapiens*, GRCh38) single-cell and pseudobulk biology. Encoding genetic edits, signaling cytokines, and dose-conditioned small molecules into continuous trajectory operators and isolating causal treatment responses via paired unperturbed baseline rollout subtraction over physical duration $\Delta t$, OrbitCell unifies five virtual-cell task families within a single biological coordinate space:

1. **Forward Perturbation Response Prediction (`predict`)** — CRISPRi, CRISPRa, cytokines, named clinical compounds, arbitrary `SMILES` at custom molar doses (`dose_uM`), and dual-agent combinations.
2. **Inverse Target & Compound Discovery (`retrieve`)** — Phenotype-driven ranking across drugs, signaling cytokines, whole-exome coding genes, and dual-agent combinations.
3. **Continuous Physical-Time Trajectory Forecasting (`trajectory`)** — Longitudinal dynamics and cell viability across `0–240 h` (up to 10 days).
4. **Bidirectional Cross-Omics Imputation (`impute`)** — Any-to-any translation across chromatin accessibility (`atac`), whole-genome transcription (`mrna`), and surface proteins (`protein`).
5. **Batch-Free Human Atlas Embedding (`embed`)** — Label-free `384`-dimensional cellular representations (`obsm["X_orbitcell"]`) across sequencing platforms and human donors.

> **Model Edition & Proprietary Access Notice**
> OrbitCell is a proprietary closed-weight commercial system. This repository provides the Technical Report ([`OrbitCell_Paper.pdf`](./OrbitCell_Paper.pdf)) and the official front-end Python SDK / CLI client wheel ([`orbitcell-0.1.0-py3-none-any.whl`](./orbitcell-0.1.0-py3-none-any.whl)).
> - **Public Cloud Service (`https://api.orbitcell.cn`)**: Deploys the **OrbitCell Lightweight Edition**, optimized for low-latency interactive inference and academic/non-commercial research exploration.
> - **Flagship Model & Commercial Licensing**: For full-scale flagship model access, dedicated enterprise deployment, or commercial licensing, contact **Cheng Zhang** (`chengzhang212@163.com`).

> **Cloud Service Update — Optimized Lightweight Edition (+20%–30% over Preprint Baseline)**
> We have deployed a major optimization update to the **OrbitCell Lightweight Edition** on `https://api.orbitcell.cn`. While maintaining interactive latency, the live cloud engine delivers **20%–30% zero-shot performance gains** across core tasks relative to the initial preprint baseline in [`OrbitCell_Paper.pdf`](./OrbitCell_Paper.pdf):
> - **+30.1%** *PDCorr* on paralog-free *de novo* genetic targets and **+27.8%** exact synergistic gene-pair discovery (`ExactPair@5`) across `179.8M` candidate pairs;
> - **+22.0%** median per-protein correlation on `mRNA -> surface protein` cross-omics imputation and **-24.8%** single-cell distribution error (`MMD`) on acute immune trajectories;
> - **+19.4%** clustering `ARI` across held-out multi-donor human single-cell atlases;
> - **59× expanded multi-dose chemical virtual screening** (`23,000+` bioactive small molecules × `5` molar concentrations = `115,000+` compound-dose perturbations), custom user `SMILES` library screening, and zero-shot human protein target deconvolution (`predicted_targets`).

---

## Benchmark Summary (Single Frozen Checkpoint, Zero-Shot)

Full protocols, 16 public benchmarks, and statistical comparisons against 20+ foundation and interventional models are detailed in [`OrbitCell_Paper.pdf`](./OrbitCell_Paper.pdf):

| Task Family | Representative Benchmark | Key Zero-Shot Result |
| :--- | :--- | :--- |
| **T1 · Genetic Transfer** | Unseen human Jurkat knockdowns (`290` responsive / `1,084` full) | `PDCorr = 0.716` (`Top-20 r = 0.874`) / `0.425` full screen (sweeps all 7 metrics vs. STATE) |
| **T1 · Combinatorial & De Novo** | Norman CRISPRa (`Seen 2/2`) & VCC H1 paralog-free (`L1 -> L3`) | `PDCorr = 0.905` on `Seen 2/2`; monotonic `0.208 -> 0.226 -> 0.241` across `L1 -> L3` |
| **T1 · Pharmacology & OOD** | Tahoe-100M (`5` unseen cancer lines, `3,674` drug profiles) & jointly held-out `5`-cohort suite (`n = 476`) | `PDCorr = 0.757` (`PDS_spec = 0.942`); `2.42x` over `8.45B` CellGemma (`0.504` vs. `0.208` pooled) |
| **T2 · Inverse Discovery** | Unseen Hs 766T blind drug recall (`n = 266`) & Norman `179.8M` gene-pair search | `51.9%` Top-1 (`2.38x` STATE), `75.9%` Top-5; `6.0x` exact synergistic pair discovery (`78.3%` Partner@5) |
| **T3 · Physical-Time Dynamics** | LPS primary PBMC (`1.5–10 h`) & OP2022 `10`-day (`240 h`) human HSPC differentiation | `#1` LPS trajectory `RMSE = 0.211` & `MMD = 1.04e-3`; `240 h` HSPC `RNA PDCorr = 0.964`, `ADT = 0.929` |
| **T4 · Cross-Omics Imputation** | OpenProblems NeurIPS 2021 bidirectional trimodal suite | `#1` overall Fixed32 (`0.432`) & `1,000`-cell (`0.431`) mean `RMSE` (`RNA -> ADT` `-31.9%` vs. SS-OPM) |
| **T5 · Human Atlas Integration** | Four multi-donor human scIB atlases (`384`-D embeddings) | `#1` overall `scIB Total = 0.682`, `ARI = 0.632`, `NMI = 0.747` ahead of 12 foundation models |

---

## 1. Installation

Requires **Python >= 3.9** on Windows, macOS, or Linux (all model inference runs on cloud GPUs; no local GPU is required).

Install directly from GitHub in one command (add `--upgrade --force-reinstall` to update an existing installation to the latest client features):

```bash
pip install --upgrade --force-reinstall https://github.com/lanbai212/OrbitCell/raw/main/orbitcell-0.1.0-py3-none-any.whl
```

Or install / upgrade from a local copy of the wheel:

```bash
pip install --upgrade --force-reinstall orbitcell-0.1.0-py3-none-any.whl
# Optional: enable MuData (.h5mu) multimodal file input
pip install mudata
```

---

## 2. Authentication (Self-Service API Key)

The client connects to `https://api.orbitcell.cn` by default. Obtain a personal academic/non-commercial API key in 30 seconds via either method:

### Option A: One-Step CLI Login (Recommended)
```bash
orbitcell login
```
Enter your email address and the 6-digit verification code sent to your inbox. Your key is saved locally to `~/.orbitcell/credentials.json` and loaded automatically by both `OrbitCellClient()` and all `orbitcell` CLI commands.

### Option B: Web Portal + Environment Variable
Request a key at **[https://api.orbitcell.cn/apply](https://api.orbitcell.cn/apply)** and export `ORBITCELL_API_KEY`:

```bash
# Linux / macOS
export ORBITCELL_API_KEY="<YOUR_API_KEY>"
```

```powershell
# Windows PowerShell
$env:ORBITCELL_API_KEY = "<YOUR_API_KEY>"
```

---

## 3. Input Specifications & Vocabulary Scope

- **Species & Gene Identifiers**: Human (*Homo sapiens*, GRCh38) only. Supports HGNC gene symbols (`MYC`, `IFIT1`, `TP53`) and Ensembl Gene IDs (`ENSG00000136997`, version suffixes automatically stripped).
- **Modalities & Cloud Interface Dimensions**:
  - `mrna`: `62,700` human Ensembl genes (upload raw `30,000+` whole-transcriptome matrices directly; no manual HVG filtering needed).
  - `protein`: `148`-feature CITE-seq / ADT panel (`140` canonical human surface epitopes plus `4` IgG isotype control slots and HLA alias slots; common antibody suffixes such as `_TotalSeqA/B/C`, `_AbSeq`, `_ADT` and aliases like `PD-1 -> CD279`, `PD-L1 -> CD274`, `CD8a -> CD8` are mapped automatically).
  - `atac`: `116,490` human consensus GRCh38 peaks (`chr1:10000-10500` or `chr1-10000-10500`).
- **Cloud Action & Retrieval Catalogs**:
  - Forward `predict` / `trajectory`: `19,021` unique CRISPRi targets, `18,966` unique CRISPRa targets, `91` human cytokines/ligands, `3,484` named clinical and tool small molecules (`15,800` synonyms), arbitrary custom `SMILES` structures with `dose_uM` (automatically returning top-5 zero-shot predicted human protein targets in `actions[i]["predicted_targets"]`), and `neutral` baseline drift.
  - Inverse `retrieve` spaces (deduplicated cloud catalogs): `drugs` (`392` core compounds), `chem_library` (`23,000+` clinical and bioactive small molecules screened across `5` molar concentrations `0.05–10 µM` with predicted optimal dose and primary human target), custom `candidate_smiles` / `--smiles-file` user compound libraries, `cytokines` (`91` ligands), `crispri_genes` (`19,021` unique coding/regulatory genes), `crispra_genes` (`18,966` genes), or `all`.
- **Supported Local Data Formats**: AnnData `.h5ad`, Cell Ranger 10x `.h5` (native reader, `scanpy` not required), 10x `.mtx` directories (full Unicode/non-ASCII path support on Windows/macOS/Linux), MuData `.h5mu`, `.csv`/`.tsv[.gz]` (rows = cells, columns = features), in-memory `AnnData` / `pandas.DataFrame`, and `5` built-in human cell baselines (`jurkat`, `k562`, `hepg2`, `rpe1`, `pbmc`).
- **Minimum Mapped Features**: Inputs must match at least **`>= 50` canonical features** for `mrna` or `atac` (and **`>= 10` surface antigens** for `protein`; in `retrieve`, starting and target matrices must share `>= 50` canonical genes). Targeted panels below these thresholds return `HTTP 422`.
- **Non-Negative Matrix & Pseudobulk Rule**:
  - Pass **raw integer UMI counts** or **non-negative normalized profiles** (`log1p(CP10k)` for mRNA; non-negative Seurat CLR for surface ADT). Do **not** pass z-scored matrices containing negative values (`scanpy.pp.scale`).
  - OrbitCell operates on the single-cell expectation scale $\mathbb{E}[\log(1 + \mathrm{CP10k}_{\mathrm{sc}})]$. Due to Jensen's inequality, summing integer UMIs across cells before `log1p(CP10k)` inflates moderate-abundance genes; pass raw single-cell files with `groupby="cell_type"` (or call `orbitcell.make_pseudobulk(adata, groupby="cell_type")`) so single-cell full-transcriptome `log1p(CP10k)` precedes group averaging. Pre-summed bulk/pseudobulk UMI tables are automatically calibrated when `normalize="auto"`.
- **Adaptive Chunking & Cross-Platform Clustering**:
  - `predict`, `impute`, and `embed` automatically scale request batch sizes (`chunk_size`) by both input and target feature dimensions (`32` cells/batch for whole-transcriptome `embed` and `mrna -> protein`, `16` for whole-transcriptome `predict`, `6` for `protein -> mrna`, `4` for `-> atac`, and `128` for `<= 4,096`-feature panels) to prevent gateway timeouts.
  - When performing joint unsupervised clustering across distinct sequencing chemistries (e.g., `10x Chromium v2` vs. `10x v3`), applying lightweight Harmony integration on top of `obsm["X_orbitcell"]` is recommended.

---

## 4. Python SDK Quickstart

```python
import json
from orbitcell import OrbitCellClient, make_pseudobulk, save_h5ad

# Uses ~/.orbitcell/credentials.json (from `orbitcell login`) or ORBITCELL_API_KEY
client = OrbitCellClient()
print("Health:", client.health())
print("Presets:", client.list_presets())

# 1. Forward Perturbation Prediction (CRISPRi, CRISPRa, drug, SMILES, cytokine, or dual combo)
pred = client.predict(
    actions=[{"type": "crispri", "target": "MYC"}],
    preset="jurkat",                 # Or pass input_data="my_cells.h5ad", groupby="cell_type"
    hours=24.0,
)
# pred.X -> predicted log1p(CP10k) | pred.layers["delta"] -> causal shift | pred.obs["viability"] -> relative viability score (0.5 = neutral baseline)
summary = json.loads(pred.uns["orbitcell_summary_json"])
print("Top downregulated:", summary["top_downregulated"][:5])
save_h5ad(pred, "pred_myc.h5ad")

# 1B. Novel molecule prediction via SMILES + zero-shot human target deconvolution
pred_mol = client.predict(
    actions=[{"type": "drug", "smiles": "N#CC[C@H](C1CCCC1)n1cc(-c2ncnc3[nH]ccc23)cn1", "dose_uM": 1.0}],
    preset="pbmc",
    hours=24.0,
)
mol_summary = json.loads(pred_mol.uns["orbitcell_summary_json"])
print("Predicted human targets:", mol_summary["actions"][0]["predicted_targets"])

# 2. Inverse Target & Compound Discovery (cytokines / drugs / whole-exome CRISPR / 23k+ chem_library / custom SMILES)
ret = client.retrieve(
    preset="pbmc",                   # Or pass input_data="disease.h5ad", target_data="healthy.h5ad"
    target_gene_deltas={"IFIT1": 3.5, "ISG15": 3.2, "MX1": 2.8, "OAS1": 2.5, "CXCL10": 3.0},
    candidate_space="cytokines",     # "drugs" | "chem_library" | "cytokines" | "crispri_genes" | "crispra_genes" | "all"
    search_depth=91,
    top_k=5,
)
for row in ret["candidates"]:
    print(f"Rank {row['rank']:2d} | {row['name']:15s} | score={row['score']:.4f}")

# 2B. Multi-dose virtual screening across 23,000+ bioactive compounds (0.05–10 uM, 115,000+ perturbations)
# screen = client.retrieve(
#     input_data="disease.h5ad",
#     target_data="healthy.h5ad",
#     groupby="cell_type",
#     target_groupby="cell_type",
#     candidate_space="chem_library",
#     search_depth=128,
#     top_k=20,
# )
# Each hit includes: rank, name, smiles, optimal_dose_uM, predicted_target, viability, pearson, score

# 2C. Screen your own proprietary SMILES list on-the-fly across 5 doses
# custom_screen = client.retrieve(
#     preset="hepg2",
#     target_gene_deltas={"MYC": -2.0, "CCND1": -1.5},
#     candidate_smiles=[
#         {"name": "Lead_A", "smiles": "CC(=O)Oc1ccccc1C(=O)O"},
#         {"name": "Lead_B", "smiles": "Cn1cnc2c1c(=O)n(C)c(=O)n2C"},
#     ],
#     top_k=10,
# )

# 3. Continuous Physical-Time Trajectory Forecasting (0-240 h)
traj = client.trajectory(
    hours=[0.0, 3.0, 6.0, 12.0, 24.0, 48.0, 72.0],
    actions=[{"type": "cytokine", "name": "IFN-beta"}],
    preset="pbmc",
    time_steps=2,
    watch_genes=["IFIT1", "ISG15", "MX1", "CXCL10"],
)
save_h5ad(traj, "ifnb_trajectory.h5ad")

# 4. Bidirectional Cross-Omics Imputation (e.g., scRNA-seq -> 148-feature surface protein panel)
# imputed_adt = client.impute("my_pbmc.h5", source_modality="mrna", target_modality="protein")

# 5. Batch-Free 384-D Human Atlas Embedding (stored in embedded.obsm["X_orbitcell"])
# embedded = client.embed("my_pbmc.h5")
```

---

## 5. Command-Line Interface (CLI) Quickstart

```bash
# Authenticate once and check service status
orbitcell login
orbitcell health
orbitcell presets

# 1. Perturbation prediction (named gene/drug/cytokine or custom SMILES at molar dose_uM)
orbitcell predict --preset jurkat --action crispri:MYC --hours 24 -o out_pred
orbitcell predict --preset pbmc --action "smiles:CC(=O)Oc1ccccc1C(=O)O:5.0" --hours 24 -o out_mol
orbitcell predict -i ctrl_sc.h5ad --groupby cell_type --action cytokine:IFN-beta --hours 6 -o out_ifnb

# 2. Inverse Target / Drug / 23k+ Compound Library Virtual Screening
orbitcell retrieve --preset pbmc --target-deltas IFIT1=3.5,ISG15=3.2,MX1=2.8 --space cytokines -o hits.csv
orbitcell retrieve -i disease.h5ad --groupby cell_type --target-file healthy.h5ad --target-groupby cell_type --space chem_library --search-depth 128 --top-k 50 -o compound_hits.csv
orbitcell retrieve --preset hepg2 --target-deltas MYC=-2.0,CCND1=-1.5 --smiles-file my_compounds.smi -o custom_smiles_hits.csv

# 3. Multi-timepoint trajectory forecasting
orbitcell trajectory --preset pbmc --hours 0,6,12,24,48,72 --action cytokine:IFN-beta -o out_traj

# 4. Cross-omics imputation (mrna <-> protein <-> atac)
orbitcell impute -i my_pbmc.h5 --source-modality mrna --target-modality protein -o imputed_protein.h5ad

# 5. Batch-free 384-D atlas embedding
orbitcell embed -i my_pbmc.h5 -o embedded_pbmc.h5ad
```

- **`--smiles-file` Supported Formats**: `.csv` / `.tsv` (with a `smiles` column and optional `name` / `id` column), `.smi` / `.txt` (`SMILES [compound_name]` per line), or `.json` (`["SMILES", ...]` or `[{"name": "...", "smiles": "..."}, ...]`).
- **Chemical Screening Output Columns (`.csv`)**: `rank, name, type, score, optimal_dose_uM, viability, pearson, predicted_target, smiles`.

Run `orbitcell <subcommand> -h` for full parameter descriptions.

---

## 6. High-Throughput Batch-Processing Scripts (`scripts/`)

Ready-to-run, checkpoint-resumable batch utilities are included under [`scripts/`](./scripts):

1. **[`scripts/batch_compound_screen.py`](./scripts/batch_compound_screen.py)** — High-throughput virtual screening against either the cloud `23,000+` compound library (`--space chem_library`) or arbitrarily large local `.csv`/`.tsv`/`.smi`/`.json` `SMILES` libraries (`--smiles-file`):
   - Automatically splits large local libraries into chunks (`--chunk-molecules 5000`), saves progress to `screen_checkpoint.json` (re-running the same command resumes from unfinished chunks), performs global cross-chunk ranking, and supports `--export-top-h5ad K` to export full predicted `.h5ad` transcriptomes for the top `K` lead hits.
   ```bash
   python scripts/batch_compound_screen.py --preset pbmc --target-deltas "TNF=-2.5,IL6=-2.0" --space chem_library -o out_screen
   python scripts/batch_compound_screen.py -i disease.h5ad --groupby cell_type --target-file healthy.h5ad --target-groupby cell_type --smiles-file custom_library.csv --chunk-molecules 5000 --export-top-h5ad 5 -o out_custom
   ```
2. **[`scripts/batch_perturbation_sweep.py`](./scripts/batch_perturbation_sweep.py)** — Multi-compound / multi-dose / combinatorial forward perturbation sweep from a `.csv` or `.tsv` manifest:
   - Pre-normalizes the local single-cell dataset **once**, streams each condition with line-by-line resume logging (`sweep_checkpoint.jsonl`), exports `sweep_summary.csv` (`delta_l2`, `viability_mean`, `predicted_targets`, top up/down DEGs), and optionally saves per-condition `.h5ad` files (`--save-h5ad`).
   - Minimal `conditions.csv` manifest example:
     ```csv
     condition_id,action,action_2,hours
     c1_pirf,drug:Pirfenidone:5.0,,24
     c2_combo,smiles:CC(=O)Oc1ccccc1C(=O)O:5.0,cytokine:IFN-beta,12
     c3_myc,crispri:MYC,,72
     ```
   ```bash
   python scripts/batch_perturbation_sweep.py -i ctrl_sc.h5ad --groupby cell_type --manifest conditions.csv --save-h5ad -o out_sweep
   ```
3. **[`scripts/batch_folder_pipeline.py`](./scripts/batch_folder_pipeline.py)** — Cohort folder batch runner for `embed`, `impute`, or `both` across directories of `.h5ad`, `10x .h5`, and `10x .mtx` samples with per-sample failure isolation (`pipeline_errors.jsonl`), checkpoint resume (`pipeline_checkpoint.json`), and optional `--merge-embeddings` to concatenate all sample `384`-D embeddings into `merged_embedded.h5ad`:
   ```bash
   python scripts/batch_folder_pipeline.py -i ./patient_samples --task embed --merge-embeddings -o ./cohort_embedded
   python scripts/batch_folder_pipeline.py -i ./scrna_samples --task impute --source-modality mrna --target-modality protein -o ./cohort_protein
   ```

---

## 7. Citation

```bibtex
@techreport{zhang2026orbitcell,
  title       = {OrbitCell: A Unified Multi-Omics Cellular World Model},
  author      = {Zhang, Cheng and Wen, Shuai and Li, Shihong and Chen, Xiaowei and Chen, Runsheng},
  institution = {Zenodo},
  year        = {2026},
  doi         = {10.5281/zenodo.24947912},
  url         = {https://doi.org/10.5281/zenodo.24947912}
}
```

## License

See [`LICENSE`](./LICENSE) for official client usage authorization, proprietary IP reservation, and anti-distillation terms.
