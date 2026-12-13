# OrbitCell: A Unified Multi-Omics Cellular World Model

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24947912.svg)](https://doi.org/10.5281/zenodo.24947912)

[**Zenodo Preprint (10.5281/zenodo.24947912)**](https://doi.org/10.5281/zenodo.24947912) · [**Technical Report (PDF)**](./OrbitCell_Paper.pdf) · [**Self-Service API Key Portal**](https://api.orbitcell.cn/apply) · [**API Health**](https://api.orbitcell.cn/v1/health)

**OrbitCell** is a proprietary multi-omics cellular world model for human (*Homo sapiens*, GRCh38) single-cell and pseudobulk biology. By encoding genetic edits, signaling cytokines, and dose-conditioned small molecules into continuous trajectory operators and isolating causal treatment responses via paired unperturbed baseline rollout subtraction over physical duration $\Delta t$, OrbitCell provides five integrated workflows through a single Python SDK and command-line client.

> **Model Edition & Access Notice**
> OrbitCell is a proprietary closed-weight commercial system. This repository distributes the Technical Report ([`OrbitCell_Paper.pdf`](./OrbitCell_Paper.pdf)), the official Python SDK & CLI client wheel ([`orbitcell-0.1.0-py3-none-any.whl`](./orbitcell-0.1.0-py3-none-any.whl)), and high-throughput batch scripts ([`scripts/`](./scripts)).
> - **Public Cloud Service (`https://api.orbitcell.cn`)**: Hosts the **OrbitCell Lightweight Edition** for low-latency interactive inference and academic/non-commercial research.
> - **Flagship Edition & Commercial Licensing**: For full-scale flagship model access, dedicated enterprise deployment, or commercial licensing, contact **Cheng Zhang** (`chengzhang212@163.com`).

---

## 1. Core Capabilities & Recommended Use Cases

Choose the workflow that matches your biological question and experimental data:

| Workflow | SDK / CLI Entry | What It Excels At |
| :--- | :--- | :--- |
| **Cross-Omics Imputation** | `client.impute` / `orbitcell impute` | Translating standard human scRNA-seq (`mrna`) into a `148`-marker surface protein panel (`protein`, CITE-seq) or `116,490` chromatin accessibility peaks (`atac`), and inferring intracellular marker transcripts back from surface protein panels. |
| **Inverse Target & Compound Screening** | `client.retrieve` / `orbitcell retrieve` | Ranking candidate interventions that steer a starting or diseased cell state toward a desired target phenotype across `23,000+` bioactive small molecules (`chem_library`, evaluated across `5` molar doses `0.05–10 µM`), custom `SMILES` libraries, `392` core drugs, `91` signaling cytokines, or `19,021` human coding genes. |
| **Forward Perturbation Prediction** | `client.predict` / `orbitcell predict` | Forecasting pathway-level and responsive-gene transcriptional shifts under CRISPRi knockdowns, CRISPRa activations, cytokine stimulation, clinical compounds, novel `SMILES` at custom molar doses (`dose_uM`, with zero-shot top-5 human protein target deconvolution), and dual-agent combinations. |
| **Physical-Time Trajectory Forecasting** | `client.trajectory` / `orbitcell trajectory` | Simulating longitudinal multi-timepoint transcriptional dynamics and relative cell viability curves from `0` to `240` hours (up to `10` days). |
| **Batch-Free Human Atlas Embedding** | `client.embed` / `orbitcell embed` | Extracting `384`-dimensional cellular state representations (`obsm["X_orbitcell"]`) for cell-type alignment across perturbation conditions and human donors. |

### Practical Scope Notes for the Cloud Lightweight Edition
- **Pathway & Responsive-Gene Focus in Chemical Perturbations**: During chemical perturbation training, the Cloud Lightweight Edition is supervised primarily on approximately `2,000` highly variable responsive human genes rather than all `~19,700` protein-coding genes. Under matched experimental protocols and drug-specific historical reference baselines, the Lightweight Edition captures cell-context-specific treatment shifts across core responsive genes and regulated signaling pathways, whereas fine-grained amplitude prediction across the remaining unmonitored low-variance background coding genes lies within the scope of full-transcriptome-supervised models and the Flagship Edition.
- **High-Throughput Virtual Screening**: Inverse compound screening (`retrieve` with `chem_library` or `candidate_smiles`) is designed for mechanism-of-action enrichment and broad candidate pool prioritization before downstream experimental validation.
- **Cross-Chemistry Unsupervised Clustering**: When clustering cells jointly across distinct droplet chemistries (such as `10x Chromium v2` and `10x v3`), applying lightweight Harmony alignment on top of `obsm["X_orbitcell"]` is recommended.

---

## 2. Quick Setup (Installation & API Key)

Requires **Python >= 3.9** on Windows, macOS, or Linux. All inference runs on cloud GPUs; no local GPU is needed.

### Step 1: Install the Official Client
```bash
pip install --upgrade --force-reinstall https://github.com/lanbai212/OrbitCell/raw/main/orbitcell-0.1.0-py3-none-any.whl
```

Or install from a downloaded local copy of the wheel:
```bash
pip install --upgrade --force-reinstall orbitcell-0.1.0-py3-none-any.whl
# Optional: enable MuData (.h5mu) multimodal file input
pip install mudata
```

### Step 2: Configure Your Free Academic API Key (30 Seconds)

**Option A — Interactive CLI Login (Recommended)**
```bash
orbitcell login
```
Enter your email address and the 6-digit verification code sent to your inbox. Your key is saved to `~/.orbitcell/credentials.json` and loaded automatically by both Python and CLI commands.

**Option B — Web Portal & Environment Variable**
Apply at **[https://api.orbitcell.cn/apply](https://api.orbitcell.cn/apply)** and set `ORBITCELL_API_KEY`:
```bash
# Linux / macOS
export ORBITCELL_API_KEY="<YOUR_API_KEY>"
```
```powershell
# Windows PowerShell
$env:ORBITCELL_API_KEY = "<YOUR_API_KEY>"
```

Verify connectivity:
```bash
orbitcell health
```

---

## 3. Input Data Rules & Interpreting Viability Scores

### Supported Formats & Vocabularies
- **Local Data Formats**: AnnData `.h5ad`, Cell Ranger 10x `.h5` (built-in reader, `scanpy` not required), 10x `.mtx` directories (full Unicode/non-ASCII path support), MuData `.h5mu`, `.csv`/`.tsv[.gz]` (rows = cells, columns = features), in-memory `AnnData` / `pandas.DataFrame`, or `5` built-in human cell baselines (`jurkat`, `k562`, `hepg2`, `rpe1`, `pbmc`).
- **Human GRCh38 Vocabularies**:
  - `mrna`: `62,700` human Ensembl genes (accepts HGNC symbols like `MYC`, `IFIT1` or Ensembl IDs like `ENSG00000136997`; upload full raw matrices directly without manual HVG subsetting; minimum `>= 50` mapped genes).
  - `protein`: `148`-feature CITE-seq / ADT surface antigen panel (`140` canonical surface markers plus control/HLA slots; common antibody suffixes like `_TotalSeqA/B/C`, `_AbSeq`, `_ADT` and aliases like `PD-1 -> CD279`, `PD-L1 -> CD274`, `CD197 -> CCR7` map automatically; minimum `>= 10` mapped markers).
  - `atac`: `116,490` GRCh38 consensus peaks (`chr1:10000-10500` or `chr1-10000-10500`; minimum `>= 50` mapped peaks).
- **Non-Negative Expression & Pseudobulk Grouping**:
  - Pass **raw integer UMI counts** or **non-negative normalized matrices** (`log1p(CP10k)` for mRNA; non-negative Seurat CLR for surface protein). Do **not** pass z-scored matrices containing negative numbers (`scanpy.pp.scale`).
  - OrbitCell models single-cell log-expression expectations $\mathbb{E}[\log(1 + \mathrm{CP10k}_{\mathrm{sc}})]$. When analyzing multi-cell populations, pass your single-cell file with `groupby="cell_type"` (or call `orbitcell.make_pseudobulk(adata, groupby="cell_type")`) so per-cell normalization precedes group averaging. Pre-summed bulk UMI tables are calibrated automatically when `normalize="auto"`.

### Interpreting Viability Outputs vs. Retrieval Thresholds
OrbitCell uses two distinct scales for **returned viability scores** versus **retrieval filtering thresholds**:
- **Returned `viability` (`predict`, `trajectory`, and `retrieve` output tables — range `[0, 1]`)**:
  A **relative viability score** comparing the perturbed rollout against the paired untreated control rollout. **`0.5` represents a neutral, unchanged baseline** (not a 50% absolute wet-lab survival percentage). Scores well below `0.5` indicate growth arrest or cytotoxicity (e.g., proteasome or mitotic inhibition), whereas scores above `0.5` indicate survival maintenance or proliferative support relative to baseline culture drift.
- **Input `viability_floor` (`retrieve` toxicity filter — centered log-survival scale, `0.0` = neutral)**:
  Controls how strongly `retrieve` penalizes cytotoxic candidates on the pre-sigmoid log-survival scale (`0.0` corresponds to `viability = 0.5`; default `-1.2` corresponds to `viability ≈ 0.23`). Set `viability_floor = -0.3` when screening for non-toxic phenotype-reversing compounds, or relax to `-3.0` when searching for cytotoxic oncology agents.

---

## 4. Python SDK Usage Guide

```python
import json
from orbitcell import OrbitCellClient, save_h5ad

# Automatically loads ~/.orbitcell/credentials.json or ORBITCELL_API_KEY
client = OrbitCellClient()
print("Service status:", client.health())
print("Built-in cell presets:", client.list_presets())

# 1. Cross-Omics Imputation (e.g., scRNA-seq -> 148 surface proteins)
# imputed_adt = client.impute("my_pbmc.h5", source_modality="mrna", target_modality="protein")
# save_h5ad(imputed_adt, "pbmc_imputed_protein.h5ad")

# 2A. Inverse Discovery across Cytokines, Coding Genes, or Core Drugs
ret_cyto = client.retrieve(
    preset="pbmc",                   # Or pass input_data="disease.h5ad", target_data="healthy.h5ad"
    target_gene_deltas={"IFIT1": 3.5, "ISG15": 3.2, "MX1": 2.8, "OAS1": 2.5, "CXCL10": 3.0},
    candidate_space="cytokines",     # "drugs" | "chem_library" | "cytokines" | "crispri_genes" | "crispra_genes" | "all"
    search_depth=91,
    top_k=5,
)
for hit in ret_cyto["candidates"]:
    print(f"Rank {hit['rank']:2d} | {hit['name']:15s} | score={hit['score']:.4f}")

# 2B. Multi-Dose Virtual Screening across 23,000+ Bioactive Small Molecules (0.05–10 uM)
# screen_23k = client.retrieve(
#     input_data="disease.h5ad",
#     target_data="healthy.h5ad",
#     groupby="cell_type",
#     target_groupby="cell_type",
#     candidate_space="chem_library",
#     viability_floor=-0.3,          # Centered log-survival threshold (-0.3 = low toxicity)
#     search_depth=128,
#     top_k=20,
# )
# Each hit contains: rank, name, smiles, optimal_dose_uM, predicted_target, viability, pearson, score

# 2C. Screen Your Own Custom SMILES Compound List across 5 Molar Doses
# custom_hits = client.retrieve(
#     preset="hepg2",
#     target_gene_deltas={"MYC": -2.0, "CCND1": -1.5},
#     candidate_smiles=[
#         {"name": "Lead_01", "smiles": "CC(=O)Oc1ccccc1C(=O)O"},
#         {"name": "Lead_02", "smiles": "Cn1cnc2c1c(=O)n(C)c(=O)n2C"},
#     ],
#     top_k=10,
# )

# 3A. Forward Perturbation Prediction (CRISPRi, CRISPRa, Cytokine, Drug, or Dual Combination)
pred = client.predict(
    actions=[{"type": "crispri", "target": "MYC"}],
    preset="jurkat",                 # Or pass input_data="ctrl_cells.h5ad", groupby="cell_type"
    hours=24.0,
)
# pred.X -> predicted log1p(CP10k)
# pred.layers["delta"] -> causal shift
# pred.obs["viability"] -> relative viability score (0.5 = neutral baseline)
summary = json.loads(pred.uns["orbitcell_summary_json"])
print("Top downregulated genes:", summary["top_downregulated"][:5])
save_h5ad(pred, "pred_myc.h5ad")

# 3B. Forward Prediction for a Novel SMILES Molecule + Zero-Shot Target Deconvolution
pred_mol = client.predict(
    actions=[{"type": "drug", "smiles": "N#CC[C@H](C1CCCC1)n1cc(-c2ncnc3[nH]ccc23)cn1", "dose_uM": 1.0}],
    preset="pbmc",
    hours=24.0,
)
mol_info = json.loads(pred_mol.uns["orbitcell_summary_json"])
print("Predicted human targets:", mol_info["actions"][0]["predicted_targets"])

# 4. Continuous Physical-Time Trajectory Forecasting (0–240 h)
traj = client.trajectory(
    hours=[0.0, 3.0, 6.0, 12.0, 24.0, 48.0, 72.0],
    actions=[{"type": "cytokine", "name": "IFN-beta"}],
    preset="pbmc",
    time_steps=2,
    watch_genes=["IFIT1", "ISG15", "MX1", "CXCL10"],
)
save_h5ad(traj, "ifnb_trajectory.h5ad")

# 5. Batch-Free 384-D Human Atlas Embedding (stored in embedded.obsm["X_orbitcell"])
# embedded = client.embed("my_pbmc.h5")
```

---

## 5. Command-Line Interface (CLI) & Batch Processing Scripts

### Direct CLI Commands
```bash
# Authenticate and inspect service
orbitcell login
orbitcell health
orbitcell presets

# Cross-omics imputation (mrna <-> protein <-> atac)
orbitcell impute -i my_pbmc.h5 --source-modality mrna --target-modality protein -o imputed_protein.h5ad

# Inverse screening (cytokines, coding genes, 23k+ chem_library, or local SMILES file)
orbitcell retrieve --preset pbmc --target-deltas IFIT1=3.5,ISG15=3.2,MX1=2.8 --space cytokines -o cytokine_hits.csv
orbitcell retrieve -i disease.h5ad --groupby cell_type --target-file healthy.h5ad --target-groupby cell_type --space chem_library --viability-floor -0.3 --top-k 50 -o compound_hits.csv
orbitcell retrieve --preset hepg2 --target-deltas MYC=-2.0,CCND1=-1.5 --smiles-file my_compounds.smi -o custom_hits.csv

# Forward perturbation prediction
orbitcell predict --preset jurkat --action crispri:MYC --hours 24 -o out_pred
orbitcell predict --preset pbmc --action "smiles:CC(=O)Oc1ccccc1C(=O)O:5.0" --hours 24 -o out_mol
orbitcell predict -i ctrl_sc.h5ad --groupby cell_type --action cytokine:IFN-beta --hours 6 -o out_ifnb

# Longitudinal trajectory forecasting (0–240 h)
orbitcell trajectory --preset pbmc --hours 0,6,12,24,48,72 --action cytokine:IFN-beta -o out_traj

# 384-D single-cell atlas embedding
orbitcell embed -i my_pbmc.h5 -o embedded_pbmc.h5ad
```
- **`--smiles-file` Formats**: `.csv`/`.tsv` (with a `smiles` column and optional `name`/`id` column), `.smi`/`.txt` (`SMILES [name]` per line), or `.json` (`["SMILES", ...]` or `[{"name": "...", "smiles": "..."}, ...]`).
- Run `orbitcell <subcommand> -h` for complete option details.

### High-Throughput Resumable Batch Scripts ([`scripts/`](./scripts))

For large compound decks, multi-condition perturbation tables, or multi-sample patient folders, use the three checkpoint-resumable scripts in [`scripts/`](./scripts):

1. **[`scripts/batch_compound_screen.py`](./scripts/batch_compound_screen.py)** — Screens either the cloud `23,000+` compound library (`--space chem_library`) or large local `SMILES` files (`--smiles-file`) automatically split into resumable chunks (`--chunk-molecules 5000`), produces globally ranked `screen_hits.csv`, and optionally runs full forward `.h5ad` predictions for the top `K` hits (`--export-top-h5ad K`):
   ```bash
   python scripts/batch_compound_screen.py --preset pbmc --target-deltas "TNF=-2.5,IL6=-2.0" --space chem_library -o out_screen
   python scripts/batch_compound_screen.py -i disease.h5ad --groupby cell_type --target-file healthy.h5ad --target-groupby cell_type --smiles-file custom_library.csv --chunk-molecules 5000 --export-top-h5ad 5 -o out_custom
   ```

2. **[`scripts/batch_perturbation_sweep.py`](./scripts/batch_perturbation_sweep.py)** — Runs a `.csv`/`.tsv` manifest of multiple drugs, novel `SMILES`, dose titrations, genetic edits, or dual combinations against a single-cell dataset normalized once in memory, streaming resumable progress to `sweep_summary.csv` and optional per-condition `.h5ad` files (`--save-h5ad`):
   ```csv
   condition_id,action,action_2,hours
   c1_pirf,drug:Pirfenidone:5.0,,24
   c2_combo,smiles:CC(=O)Oc1ccccc1C(=O)O:5.0,cytokine:IFN-beta,12
   c3_myc,crispri:MYC,,72
   ```
   ```bash
   python scripts/batch_perturbation_sweep.py -i ctrl_sc.h5ad --groupby cell_type --manifest conditions.csv --save-h5ad -o out_sweep
   ```

3. **[`scripts/batch_folder_pipeline.py`](./scripts/batch_folder_pipeline.py)** — Processes an entire folder of `.h5ad`, `10x .h5`, `10x .mtx`, or `.csv/.tsv` samples through `embed`, `impute`, or `both` with per-file and per-task checkpoint resume (`pipeline_checkpoint.json`), failure isolation (`pipeline_errors.jsonl`), and optional cohort concatenation into `merged_embedded.h5ad` (`--merge-embeddings`):
   ```bash
   python scripts/batch_folder_pipeline.py -i ./patient_samples --task embed --merge-embeddings -o ./cohort_out
   python scripts/batch_folder_pipeline.py -i ./patient_samples --task impute --source-modality mrna --target-modality protein -o ./cohort_out
   ```

---

## 6. Citation & License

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

See [`LICENSE`](./LICENSE) for official client usage authorization, proprietary IP reservation, and anti-distillation terms.
