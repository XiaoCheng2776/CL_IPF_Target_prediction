# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project
scRNA-seq target-discovery pipeline for pulmonary fibrosis. Goal: rank cell-surface
receptors on alveolar epithelium (AT2 cells / injury-activated alveolar progenitors)
whose **agonism** promotes successful AT2 → AT1 regeneration and resolves fibrosis.

**FGF10 → FGFR2b is the POSITIVE CONTROL** (validated in vivo: Fgf10-deficient mice
develop fibrosis more readily). It is also the positive control for the **niche entry
point** (new steps 2a–2c): the niche analysis must recover FGF10→FGFR2b before any other
niche-derived axis is trusted. Full method is in
`docs/pulmonary_fibrosis_target_discovery_pipeline.txt` — read it first.

## Restructure: niche-first (current plan)
The pipeline now starts from the spatial fibrotic **niche**, then asks what it sends to
epithelium. New steps **2a / 2b / 2c** run *before* the existing 03–07:
`01 download → 02 QC → 2a → 2b → 2c → 03 phenotype → 04 NicheNet → 05 CellChat →
06 Geneformer → 07 cross-species`.
- **Phases 1–3 and the sender analysis (08_fgf10_sender / 08b_fgfr2_receiver) are
  COMPLETE. Do not redo them** — reuse existing outputs in `results/` and `data/mouse/epi_*`.
  Only new niche-first work (2a–2c) and its downstream re-integration is to be built.

### Circularity guard (niche classification)
- Classify niches by **composition only**: fibroblast subtype composition, ECM signature,
  fibroblastic-foci identity.
- **NEVER** define or label a niche by the health/fate of neighboring epithelium
  (AT2/AT1/ADI/basaloid abundance or scores). Epithelial fate is the *outcome* we test
  against niche class — using it to define the niche is circular.

## CRITICAL: the biology is INVERTED vs a cardiac/epicardial pipeline
- EMT and proliferation are **disease/confounder** features here, **not** therapeutic goals.
- Define the target phenotype by **trajectory completion** (AT2 → Krt8⁺ transitional → AT1),
  NEVER by activation/EMT/proliferation magnitude.
- "Completing regeneration" = GOOD (reaches AT1). "Arrested in Krt8⁺/basaloid state" = BAD.
- In silico perturbation sign is flipped: OVEREXPRESS to find pro-regenerative receptors;
  DELETE to confirm direction. FGFR2 deletion pushing cells toward disease IS the
  Fgf10-KO mouse, in silico.

## Species divergence in the trajectory
- **Mouse:** single route AT2 → Krt8⁺ ADI → AT1 (ADI is a transient intermediate).
- **Human:** AT2 bifurcates → **aberrant basaloid** (KRT17⁺/KRT5⁻ dead end) **or** AT1.
- Do not force the mouse single-route model onto human data, or treat human basaloid as
  equivalent to mouse ADI. Cross-species comparisons (07) must respect this.

## Environment
- R 4.3+ : Seurat v5, harmony, nichenetr, CellChat, slingshot/monocle3, tidyverse
- Python 3.10+ : scanpy, geneformer, transformers, datasets, torch (GPU build)
- Geneformer fine-tuning requires a GPU with ≥16 GB VRAM — run that step on the
  GPU box/cluster; write & debug the script anywhere, then submit the job.
- **This machine: 15 GB RAM, 4 GB swap, no GPU** (WSL2, 24 cores, ~200 GB free disk).
  Before fetching any Visium data, check download sizes and write a memory plan
  (per-sample loading, sparse matrices, low-res images only, backed/on-disk h5ad);
  never load all Visium samples into one object at once without estimating RAM first.

## Running the pipeline

```bash
# Step 1 — download raw data (idempotent; skips already-downloaded files)
bash scripts/01_download.sh

# Step 2-7 — one at a time; inspect output before proceeding
Rscript scripts/02_qc.R
Rscript scripts/03_phenotype.R
Rscript scripts/04_nichenet.R
Rscript scripts/05_cellchat.R
python scripts/06_geneformer.py          # GPU required for fine-tuning
Rscript scripts/07_crossspecies.R
```

> **Status:** 01–07, 08 (human NicheNet, FGF10 sender, FGFR2 receiver) and 09 (figures)
> are written and run; results are in `RESULTS_SUMMARY.md`. The new niche-first steps
> 2a/2b/2c are not yet written.

## Data (accessions)
- Human: GSE136831 (Adams), GSE135893 (Habermann); healthy ref = HLCA via CELLxGENE
- Mouse: GSE141259 (Strunz, bleomycin time course d3–d28 — **primary**), GSE141634
  (Kobayashi PATS), GSE145031 (Choi DATPs)
- Spatial / niche-first (new, NOT yet downloaded):
  - **S-BSST1410** — human IPF Visium (BioStudies)
  - **S-BSST1409** — mouse bleomycin Visium (BioStudies)
  - **GSE267904**
  - Franzén's spatial study used Strunz **GSE141259** as its scRNA reference — we already
    have it under `data/mouse/strunz_gse141259`; don't re-download.
- Raw data under `data/`, all outputs under `results/`. Both are git-ignored (`data/`,
  `results/`, `*.rds`, `.Rhistory`, `__pycache__/`).

## Output directories
`results/` already contains: `qc/`, `markers/`, `nichenet/`, `cellchat/`,
`geneformer/`, `figures/`. Geneformer sub-paths: `geneformer/oe/` (overexpression) and
`geneformer/del/` (deletion).

## Sender / Receiver framework (NicheNet & CellChat)
- **Senders** (niche signal source): alveolar (lipo)fibroblasts, airway smooth muscle
  cells, myofibroblasts, profibrotic macrophages
- **Receivers** (target population): AT2 cells and injury-activated alveolar progenitors

## Key marker gene sets

```r
# Mouse (lowercase); human = uppercase equivalents
at2_markers        <- c("Sftpc","Sftpb","Sftpa1","Lamp3","Etv5","Napsa","Slc34a2")
at1_markers        <- c("Ager","Pdpn","Hopx","Aqp5","Col4a3","Akap5")
transitional_mouse <- c("Krt8","Cldn4","Krt18","Sfn","Cdkn1a","Lgals3","Tpm1")   # Krt8+ ADI
basaloid_human     <- c("KRT17","TP63","LAMB3","LAMC2","ITGB6","MMP7","CDKN2A","SOX9","VIM","FN1")
                       # NOTE: KRT5 / KRT15 NEGATIVE in aberrant basaloid

# Signatures for module scoring
regen_success <- c(at2_markers, at1_markers)           # "completing" phenotype — GOOD
arrested      <- transitional_mouse                    # + senescence/pEMT confounders
```

## Conventions
- Mouse genes lowercase (`Fgf10`, `Fgfr2`); human uppercase (`FGF10`, `FGFR2`).
- Epithelium is fragile — keep QC permissive: nFeature_RNA 200–7000, percent.mt < 20%.
- Mito pattern: mouse `^mt-`, human `^MT-`.
- Figures: PNG, 300 dpi, into `results/figures/`.
- Scripts are numbered `01_…`→`07_…` under `scripts/`; keep them idempotent.

## Guardrails
- **Positive-control gate:** if FGF10/Fgf10 does NOT rank near the top in NicheNet,
  STOP and flag it — debug thresholds / geneset_oi, do not proceed silently. Same gate
  applies to the niche entry point (2a–2c): FGF10→FGFR2b must be recovered.
- **Circularity gate:** niche classes are defined by composition (fibroblast subtype / ECM /
  foci) only — never by neighboring epithelial health. See "Circularity guard" above.
- Never auto-delete anything under `data/`. Ask before any compute step >30 min.
- Pin package versions. Show me diffs before accepting edits.
- Flag the FGFR2 IIIb (epithelial) vs IIIc (mesenchymal) isoform issue wherever
  FGFR2 expression is quantified.
- Whole-lung dissociation undersamples epithelium; prefer sorted/epithelial-enriched
  data (Kobayashi/Choi) for the receiver trajectory; Strunz whole-lung is best for
  sender characterization.
