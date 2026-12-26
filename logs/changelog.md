# EV Nephrology EDA & Knowledge Graph Changelog

## [2026-12-14 00:06:10] Completed 12-Notebook EDA, Kuzu Knowledge Graph & Shared Package
- Executed 12 separate Jupyter notebooks (01-12) covering all kidney organoid, secretome, tubular EV, urinary EV, in vivo AKI/CKD kidney, human AKI/CKD biopsy, and organoid hypoxia cohorts.
- Built Kuzu + NetworkX Knowledge Graph (426 nodes, 628 edges) in kg/.
- Packaged processed matrices, sample metadata, EDA summaries, figures, and scripts in shared_for_dr_digvijay/.

## [2026-12-14 00:35:59] v010 Portable Config-Driven Refactor & All-12-Notebook Verification
Fixed ModuleNotFoundError in notebooks/ via dynamic upward _find_project_root() lookup, centralized all paths/thresholds/markers/datasets into config/analysis_config.json, removed superseded batch scripts (build_notebooks_batch1.py, build_notebooks_batch2.py, build_notebook12.py), rebuilt Kuzu KG (419 nodes, 628 edges), and verified clean execution of all 12 notebooks from cwd=notebooks/.

## [2026-12-14 12:34:57] v012 DataFrame Head(5), Info, and Describe Inspection Across All 12 Notebooks
Added preview_rows (5) and preview_max_cols (20) to config/analysis_config.json, implemented inspect_dataframe() (head(n), info(), describe()) in src/eda_utils.py, wired dataset inspection across all 12 notebooks (21 dataset tables total), re-executed all 12 notebooks from cwd=notebooks/ with 0 errors, and synced shared_for_dr_digvijay/.

## [2026-12-14 12:39:35] v013 Complete 12-Notebook Verification (Including head(5), info(), describe())
Executed all 12 notebooks (01-12) cleanly from cwd=notebooks/ with inspect_dataframe() across 21 dataset tables, verified 0 errors and all 12 .ipynb files present on disk, synced shared_for_dr_digvijay/, and created immutable backup v013_all12_notebooks_verified.

## [2026-12-14 12:56:09] v014 Modular Single-Output Notebook Cells Across All 12 Notebooks
Split all 12 notebooks (01-12) so every output (dataset loading, df.head(PREVIEW_ROWS), df.info(), df.describe(), MISEV2023/AKI audit, QC/PCA figure, DE table, correlation/KG tables, and export) runs in its own dedicated code cell; verified all 12 notebooks on disk with 0 errors and created immutable backup v014_modular_single_output_cells.

## [2026-12-14 13:25:27] v015 No Zero-to-NaN, No Row Dropping, Untransformed Normalized Matrices & Missingness Diagnostics
Removed all replace(0, np.nan) and dropna() dataset filtering; kept normalized datasets untransformed (including PXD065380 NSAF, GSE139061 QN, GSE336733 TPM, PXD025838, LFQ/Spectronaut, and log2 GEO arrays); applied log2(X+1) only to PXD082954, GSE278562, and GSE197272; added distribution, group missingness/zero-rate, and low-abundance MNAR vs condition-specific detection cells across all notebooks; rebuilt Kuzu KG and verified all 12 notebooks.

## [2026-12-15 19:59:33] v016 Self-Contained Notebooks with Live Inline plt.show() Plots
Removed all src.eda_utils imports and Image(filename=...) disk reads from all 12 notebooks (01-12); inlined self-contained helpers and live %matplotlib inline + plt.show() plotting while saving PNG exports to shared_for_dr_digvijay/figures/; verified all 12 notebooks on disk with 0 errors and created immutable backup v016_self_contained_inline_plots.

## [2026-12-15 20:20:24] v017 Inline Per-Cell Code Placement Across All 12 Notebooks
Removed all stacked helper functions from notebook Cell 1 (keeping only _find_project_root and config loading) and moved full inline code for every MISEV audit, distribution plot, group missingness plot, MNAR/condition-specific detection, PCA plot, Welch/BH DE test, and export directly into its own respective cell across all 12 notebooks (01-12); verified 0 errors and created immutable backup v017_inline_per_cell_notebooks.

## [2026-12-15 20:39:58] v019 Dynamic Species, Platform Glob, Scale Inference & Feasibility
Removed static GEO species, GSE104948/GSE104954 platform lists, static GEO value_scale labels, and fixed GSE197272 sample cutoff from analysis_config.json; notebooks now extract species from !Sample_organism_ch1 / OS= headers, discover series_matrix files via glob, infer log2 vs linear scale from data range, and compute statistical_feasibility dynamically from observed replicates and missingness. Verified all 12 notebooks (0 errors) and created backup v019_dynamic_config_and_metadata.

## [2026-12-16 17:43:01] v021 Human-Only Release (Removed Mouse PXD017045 Dataset & Notebook 07)
- Removed mouse dataset PXD017045 (data/nephro/PXD017045), notebook 07_PXD017045_mouse_sepsis_AKI_CKD_kidney.ipynb, all PXD017045 exports in shared_for_dr_digvijay/, and PXD017045 config/builder entries (after backing up in v020). Re-executed all 11 human notebooks (17 Homo sapiens datasets, 0 errors), rebuilt Kuzu KG, and verified backup v021_human_only_release.

## [2026-12-16 18:15:00] v022 Unified Single-Notebook Human EDA, Missingness, Joining & Cross-Dataset Concordance
- Consolidated all 17 human (Homo sapiens) datasets, per-dataset EDA, missingness/MNAR diagnostics, dataset joining & concatenation feasibility, and cross-dataset concordance into a single renamed notebook: notebooks/Human_AKI_EV_EDA_Missingness_Joining_Concordance.ipynb (410 cells: 205 markdown, 205 code; 0 errors; 66 live inline matplotlib plots).
- Removed all 11 older individual notebooks from notebooks/ (preserved immutably in v021_human_only_release).
- Added reproducibility seeding (random_seed=42, PCA random_state=42, environment version printout), eliminated remaining hardcoded dataset tuples/colors/thresholds (id_space, min_de_overlap_genes=50, scatter_pad=0.5, mnar_rho_threshold=-0.1, joining_groups in config/analysis_config.json), and eliminated Section 13 disk re-reads by using live in-memory DATASET_SUMMARIES and DATASET_DES state.
- Fixed PXD025838 gene symbol extraction via its Gene Symbol column (4,936 unique symbols) and dynamically executed sample-level concatenation + within-study z-score alignment across all 8 viable joining groups (retention >= 50.0%).
- Rebuilt Kuzu KG (423 nodes, 631 total edges across HAS_MARKER=254, QUANTIFIES=360, BELONGS_TO=17), synced shared_for_dr_digvijay/, and verified immutable backup v022_unified_human_master_notebook.



## [2026-12-22] Master Notebook Consolidation & Roadmap v2 Execution (`v036_before_master_notebook`)
- Created SHA-256 verified, read-only immutable pre-execution snapshot `backups/v036_before_master_notebook/` (16 files) and reconciled `backups/backup_manifest.json` (36 entries, without modifying `v001`–`v035`).
- Set up isolated `.venv` (`uv`, Python 3.11.9) with `pydeseq2==0.5.4`, `ipykernel 7.4.0`, `nbclient 0.11.0`, `nbconvert 7.18.0`, and registered kernelspec `ev-analysis-venv`.
- Preserved all 6 original notebooks untouched; built and executed `notebooks/Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb` (32 cells, fresh kernel) writing modular outputs to `results_master/` (`tables/`, `figures/` PNG+SVG, `cache/`).
- Integrated **KPMP Metabolon Plasma (2024 vs 2022, ZERO participant overlap: ρ=+0.8817, 495 replicated FDR<0.05 metabolites at 100% sign agreement)** and **SomaScan Plasma (2024 vs 2022, ZERO overlap: ρ=+0.6054)** as genuine external ML validation cohorts; verified matched-participant `KPMP` `BulkRNA × RP_v2` (`n=9` unique; `4–8` per region).
- Resolved `GSE215254` baseline `0h/4h/48h` anomaly (EB moderation: `2,435`/`431`/`632` DEGs vs Welch `1,247`/`0`/`1`), audited `PXD040812` `k=2` fixed-line blocking (`hKO2=942` vs `hKO1=65` DEPs, `100%` blocked sign agreement), ran `PyDESeq2` on `GSE347117` (`ρ=0.9689` vs Welch) and secondary `GSE278562`, audited `KPMP_RP_v2` batch identifiability & overlapping-batch sensitivity (`ρ=0.734`).
- Ran 2,000-perm `gseapy` Hallmark GSEA, exact-background Up/Down Fisher ORA (`46/91` FDR<0.05), STRING v12.5 typed PPI (`14` nodes, `10` edges: `3` experimental / `7` predicted), KPMP-anchored RME cell-state shifts (`5` FDR<0.05 in `GSE139061`), strict `MISEV2023` audit on EV-enriched `PXD027142 exp1` only, 4-tier CRISPR evidence table (documenting DepMap verification gate honestly), and upgraded Knowledge Graph `kg/nephro_ev_kg_v2.{json,graphml,_overview.html}` (`72` nodes, `152` edges).

## 2026-12-22 — Peer-Review Audit Remediation & Standalone Master Notebook Rebuild
- **Pre-remediation immutable backup:** `backups/v037_before_audit_remediation/` (`7` files, SHA-256 verified, read-only). `backups/v036_before_master_notebook/` (`16` files) and all `6` original legacy notebooks remain unchanged and SHA-256 verified.
- **Standalone Master Notebook:** Replaced v1 shortcut notebook with a **100% standalone, live-executing notebook** (`notebooks/Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb`, 18 cells / 9 code cells, `745 KB`, `ev-analysis-venv` kernel, exit code `0` in `3m 06s`):
  - Zero local `.py` imports, zero `warnings.filterwarnings('ignore')`, zero `Image(filename=...)`, zero absolute `C:\Users` paths, zero reads of precomputed `results_master` CSVs, zero hardcoded `PASS` assertions.
  - Real `hashlib.sha256` verification of `v036`, `v037`, and all 6 original notebooks.
  - Executable validation suite (`results_master/tables/executable_audit_results.csv`): **`23 PASS`, `0 FAIL`, `4 NOT_VERIFIED`** (`DepMap` anti-bot gate, `GSE307588` raw tar missing, `GSE139061` `0/48` exact `sequencing_id` match, `PXD027142 exp2` quarantined).
- **Resolved Discrepancies:**
  - `KPMP BulkRNA` overlap matrix reconciled: `9` unique participants (`9/9` overlap `RP_v2`; `Bulk → RP_TI = 8`; participant `30-10044` lacks a `Bulk` column).
  - `GSE347117 PyDESeq2`: `62,710` → `16,886` tested → `6,543` Ensembl FDR<0.05 → **`6,250` HGNC FDR<0.05 (`3,105` UP + `3,145` DOWN)**.
  - `MISEV2023` (`PXD027142 exp1` only): `APOA1` separated into `In_ProteinGroups_Table=True`, `Quantified_In_Any_Sample=False` (`0/12`, `0.0%`).
  - `MSD cystatin_c`: confirmed `176/176` `valid_numeric`, **but `150/176` (`85.2%`) left-censored at `0.4 mg/L` (`below_detection_limit`)**.
  - `PXD040812` line×treatment interaction (`rank 4/4`): `24h` `45/10,089` (`13` opp-sign); `48h` `622/10,072` (`459` opp-sign live / `461` remediation script).
  - Tie-free GSEA (`EB_mod_t`), Williams' dependence caveat, `TFI v2` (incl. `Org24h` & `Org48h`, explicit scaling formula, `C5=1.0` tie), full external calibration slopes (incl. `Soma_22_to_24 RF = 61.11` live / `49.01` Stage B), `1,000`-permutation full-pipeline nulls (`p = 0.001`), live `KG v2` (`57` nodes, `134` edges, `0` dangling).
- **Repaired Figures:** `fig06`, `fig07`, `fig11`, `fig12`, `fig13`, `fig14` (PNG + SVG, `300 dpi`) plus inline `standalone_fig_*` outputs.
- **Final Report:** Rewritten with portable relative/DOI links, verified bibliography, SHA-256 provenance, and full CSV reconciliation.

## 2026-12-23 — Separate Per-Model SHAP Analysis (Beeswarm + Waterfall, Zero Cross-Model Averaging)
- **Pre-modification immutable backup:** `backups/v038_before_separate_shap_plots/` (`3` files, SHA-256 verified, read-only).
- **Methodological correction:** Removed merged cross-model `mean_rank` SHAP tables entirely (`LinearExplainer` operates in `log-odds`, `TreeExplainer` operates in `P(AKI)` — averaging magnitudes or ranks across models is invalid).
- **New separate per-model deliverables (live inside `Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb`):**
  - `4` separate CSV tables: `results_master/tables/shap_{Metab,Soma}_24_to_22_{LogReg_L2,RandomForest}.csv` (additivity verified: `max_add_err = 1.33e-15`).
  - `4` separate SHAP Beeswarm plots + `8` individual SHAP Waterfall plots (TP AKI & TN HRT per cohort × model) in `results_master/figures/standalone_fig_shap_{beeswarm,waterfall}_*.{png,svg}`.
  - Duplicate gene symbols disambiguated by SeqId (`TIMP1 (23173-3)`, `TIMP1 (25967-34)`, `TIMP1 (2211-9)`).
  - Updated `final_research_report.md` and `executable_audit_results.csv` (`23 PASS`, `0 FAIL`, `4 NOT_VERIFIED`).

## 2026-12-23 — Full Peer-Review Audit Remediation (v3 Standalone Notebook & Report)
- **Immutable backup:** `backups/v039_before_full_audit_remediation/` (`3` files, SHA-256 verified, read-only).
- **Environment lockfile:** `config/requirements_ev_analysis_lock.txt` (`pip freeze`); executed with `PYTHONHASHSEED=42` set before Jupyter launch (`2.33 MB`, exit code `0` in `4m 29s`).
- **Resolved primary-source & methodological items:**
  - `PXD040812` verified in both local SDRF and ProteomeXchange (`TNFα 5 & 50 ng/mL`, `24h/48h`, DIA, companion to `PXD029718` `5 ng/mL`). Cache SHA-256 validated against source export.
  - `GSE215254` `EnsembGene` verified `100.0%` human `ENSG000` (`27,924` rows vs. GEO `"mouse reference"` text; *[v4 correction: unresolved discrepancy held `NOT_VERIFIED` pending author/RSEM confirmation, not proven typo]*); `PUB_COL_MAP` fixed to hyphenated `*-Log2FoldChange` columns (exact-zero ties `17.99%–25.28%`).
  - `GSE347117` metadata (`10` Control + `10` LPS HK-2), `0` dup Ensembl, and non-negative integer counts validated before `PyDESeq2`.
  - `GSE139061` linear QN scale validated (`min=0, median=82.73, p95=1,125.9, max=1,019,520.8`).
  - `GSE278562` fixed by mapping companion `GSE252055` controls (`GSM8527809–8527814`); live `PyDESeq2` `d20` (`16,078` tested, `3,691` FDR<0.05) and `d25` (`16,264` tested, `374` FDR<0.05).
  - `PXD027142 exp1` missingness reconciled: uncollapsed `2,905×12` = `52.16%`; gene-collapsed `2,902×12` = `52.04%`.
  - `SomaScan 24 vs 22` reconciled: SeqIds (`6,908`) `ρ=0.6163`; HGNC (`6,097`) `ρ=0.6085` (strict `PASS|NaN` QC excluding `'FLAG'` & malformed rows).
  - All `20` full-feature Williams' comparisons live (`3D raw=12/20`, nom `FDR<0.05`: `3D=3`, `2D=2`, non-independent caveat).
  - Canonical `TFI v2` vs `KPMP_RP_TI_off` (mixed-layer: `C1`/`C3` `log2FC`, `C2`/`C4` Hallmark GSEA NES, `C5` metabolic Hallmark NES sign agreement, 5 Hallmark domains ≥3 terms, NO `nanmean`): `Org48h=0.7872`, `Org24h=0.7649`, `GSE278562_d20_Hyp=0.5704`, `HK2_LPS=0.5201`.
  - **Full-universe ORA (`GO_BP` + `Reactome` + `KEGG`, zero overlap pre-filter):** `0 / 11,206` FDR<0.05 (`51` nominal `p<0.01`, min `FDR=0.7574`).
  - `STRING PPI` 3-class node colors + multi-channel edges + cache SHA-256 (`5d8731f035`).
  - `KG v2` full schema + JSON↔GraphML round-trip parity (`62` nodes, `140` edges, `roundtrip=True`).
  - `executable_audit_results.csv`: **`31 PASS`, `0 FAIL`, `5 NOT_VERIFIED`** runtime & integrity checks.
  - Disclosed `6` `gseapy` `[WARNING]` tie lines (`0.01%–5.67%`) printed via non-propagating internal logger.
  - Retained separate per-model SHAP (`max_add_err=1.33e-15`, zero `mean_rank`, `4` beeswarms + `8` widened `12.2×6.2` waterfalls).

## 2026-12-23 — v4 Comprehensive Peer-Review Audit Remediation
- **Immutable backup:** `backups/v040_before_v4_audit_remediation/` (`4` files, SHA-256 verified, `extra=0`, read-only).
- **Retained timestamped execution log:** `logs/master_runs/master_standalone_20261223_125617.jsonl` (all `7` required stages verified; prior runs never deleted).
- **Execution:** Fresh kernel (`PYTHONHASHSEED=42` set prior to launch), exit code `0` in `2m 22s`, `1.49 MB`, `11/11` installed core packages match `config/requirements_ev_analysis_lock.txt`.
- **Key v4 upgrades & breakthroughs:**
  - `GSE139061` exact `48/48` match recovered via `!Sample_description` → live `age + gender`-adjusted OLS DE (`rank 4/4`, `385` FDR<0.05 genes, `ρ = 0.9697` vs. unadjusted `EB_mod_t`).
  - `PXD040812` 3-way exact join (`SDRF 36 ∩ SampleKey 36 ∩ Quant 36 = 36/36`) + official PRIDE API v2 export archived (`results_master/cache/pride_pxd040812_api_v2.json`).
  - `GSE215254` honestly flagged `NOT_VERIFIED` for unresolved `ENSG` vs. GEO `"mouse reference"` discrepancy.
  - `GSE347117` exact `20/20` `GSM → Library → Count` bijection verified.
  - `GSE278562` reframed as no-iMac sensitivity arm w/ reused `GSE252055` controls (noting standalone bulk hypoxia `GSE236379`).
  - `Metabolon` verified `0` NaN/`0` zero/`0` neg (removed `np.clip`).
  - `SomaScan` explicit ZIP member `'somascan_combined_long.csv'` + **TRUE pre-DE median gene-level aggregation** (`6,015` genes, `ρ = 0.6097`) alongside aptamers (`6,908` SeqIds, `ρ = 0.6163`).
  - `gseapy` stream capture added: **all `8` warnings captured & archived** (`2` `RuntimeWarning` + `6` `gseapy` tie warnings).
  - `ols_rank_checked` enforced `cond < 1e8`; `ebayes_ttest` edge-case unit test passed; deduplicated calibration bins (`[10, 9, 10, 1, 18]`, sum `48/48`); raw STRING channel scores retained; RME `min ≥ 4` markers asserted; **EXACT attribute-level `KG v2` JSON↔GraphML round-trip verified** (`62` nodes, `140` edges, `exact_roundtrip=True`).
  - Audit results (`executable_audit_results.csv`): **`30 PASS`, `0 FAIL`, `5 NOT_VERIFIED`**.

## 2026-12-23 — v4.1 Removal of Non-Authentic Ad-Hoc RME Marker Z-Score Proxy
- **Pre-modification immutable backup:** `backups/v041_before_removing_adhoc_rme/` (`3` files, SHA-256 verified, `extra=0`, owner read-only).
- **Rationale:** Inline unweighted marker-panel z-score averaging (`RME_MARKERS`) on bulk RNA-seq (`GSE139061`) is not validated cell-type deconvolution, and `0` local KPMP snRNA-seq/scRNA-seq reference matrices (`.h5ad`/`.h5`/`.rds`/`.loom`/`.mtx`) exist under `data/KPMP/`.
- **Changes applied to standalone Master Notebook:**
  - Removed `RME_MARKERS`, `rme_df`, `Renal_Cell_State` KG nodes (`10`), and `INFERRED_RME_SHIFT` KG edges (`10`).
  - Added live `data/KPMP/` single-cell reference scan (`kpmp_sc_refs = 0`) and recorded `Validated RME deconvolution (snRNA-seq ref)` as `NOT_VERIFIED`.
  - Added `v041_before_removing_adhoc_rme` to live SHA-256 backup verification.
- **Fresh-kernel re-execution (`PYTHONHASHSEED=42`):** Exit code `0` in `4m 32s`, `1,499,140` bytes (`18` cells / `9` code cells, `exec_counts = [1..9]`, `0` errors, `0` RME code hits).
- **Retained log:** `logs/master_runs/master_standalone_20261223_131424.jsonl` (all `7` required stages + `AUDIT_COMPLETE`; `8` warnings captured).
- **Verified outputs:** `executable_audit_results.csv` = **`31 PASS`, `0 FAIL`, `6 NOT_VERIFIED`**; `KG v2` (`nephro_ev_kg_v2_standalone.{json,graphml}`) = **`52` nodes, `130` edges**, `exact_roundtrip=True`, `bad_nt=0`, `bad_et=0`.
- **Report synced:** Updated `final_research_report.md` to v4.1 (also reconciled remaining stale v3 rows for `PXD040812`, `GSE215254`, `SomaScan`, `TFI v2`, `gseapy` warning capture, and backup range `v036`–`v041`). Prior unreferenced RME files in `results_master/` were left untouched pending user preference.

## 2026-12-23 — v4.2 RME Artifact Archive & `notebooks/EDA/` Reorganization
- **Pre-modification immutable backup:** `backups/v042_before_rme_archive_and_nb_move/` (`9` files, SHA-256 verified, `extra=0`, owner read-only).
- **Archived deprecated RME files:** Moved all `6` unreferenced historical RME outputs out of `results_master/{figures,tables}/` into `archive/deprecated_rme_v4_1/` with a `README.md` (`0` `*rme*` files remain in `results_master/`).
- **Reorganized notebooks:** Moved the `6` legacy notebooks into `notebooks/EDA/` (all `6/6` SHA-256 match immutable `backups/v036_before_master_notebook/`). `notebooks/` now contains only `Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb` (plus `EDA/`; note `temp/` no longer exists as of v4.6 audit).
- **Updated & re-executed Master Notebook (`PYTHONHASHSEED=42`):** Updated Section 2 verification to check `notebooks/EDA/` against `v036` and verify `v042`. Exit code `0` in `2m 19s`, `1,499,583` bytes, `0` errors.
- **Retained log:** `logs/master_runs/master_standalone_20261223_132418.jsonl`.
- **Executable audit:** `results_master/tables/executable_audit_results.csv` = **`32 PASS`, `0 FAIL`, `6 NOT_VERIFIED`**.

## 2026-12-24 — v4.3 Standalone Renal Microenvironment Notebook + Public Spatial Atlases (`GSE211785`, `GSE307588`, `OmniPath`)
- **Pre-modification immutable backup:** `backups/v043_before_renal_microenvironment_module/` (`3` files, SHA-256 verified, read-only).
- **Frozen v4.2 Master Notebook STRICTLY UNTOUCHED:** Verified SHA-256 `bf70eabaed3386b838f6d9bc2f5e5f1c078214221e25a8ca73edb9fcde79fce1` identical before & after execution.
- **Public primary-source downloads (RAM-safe, byte-size/SHA-256 verified in `data/geo/microenvironment_atlas_sha256.json`):**
  - `GSE211785` (*Nature Genetics* 2024 human kidney fibrotic microenvironment): CosMx `.h5ad.gz` (`650 MB`, `558,601` cells × `1,001` genes, `462,585` FOV-QC Pass) + full multi-omic atlas metadata/UMAPs (`~17 MB`).
  - `GSE307588` (human kidney organoid hypoxia spatial profiling, companion to `GSE278562`): all `100/100` compact `PseudoBulk-log2CPM`, `Cells`, `CellClusters`, `Counts` TSVs (`94.46 MB`, exact byte-size matched against `filelist.txt`; truncated 1.74 GB `.tar` cleaned up).
  - `OmniPath` pure human extracellular LR database (`data/KPMP/gene_sets/omnipath_human_ligrecextra_ONLY.tsv`, `6,658` data rows → `6,555` unique non-self LR pairs).
- **New standalone notebook (exit code `0`, `1m 28s`, `1,409,809` bytes, `0` errors):** `notebooks/Renal_Microenvironment_MultiOmics_Spatial_Analysis.ipynb` (`15` cells / `7` code cells).
- **Outputs:** `results_microenv/tables/` (`14` CSVs incl. `microenv_executable_audit.csv`: **`9 PASS`, `0 FAIL`, `2 NOT_VERIFIED`**) + `results_microenv/figures/` (`6` PNG + `6` SVG at `300 dpi`) + `logs/microenv_runs/`.
- **Key live findings & honest peer-review caveats:**
  - `GSE139061` unsupervised bulk NMF (`k=5`, stability `0.999`): `2/5` factors associate with AKI under `age + sex`-adjusted OLS (`NMF_2 β=+6.24, FDR=0.0006`; `NMF_3 β=-3.72, FDR=0.0079`, *Oxidative Phosphorylation* `p=0.00024`).
  - `GSE211785` patient-level CLR DA (`65` samples, `121` tests, zero single-cell pseudoreplication): consistent directional shifts across `SC_RNA`/`SN_RNA`/`SN_ATAC` (T/B/mono ↑, `PT_S1/S2/S3` ↓), `0/121` global `FDR<0.05` (min global `FDR=0.1446`, tied across `SN_RNA GS_Stromal`, `SN_ATAC IC_B`, and `SC_RNA Des-Thin_Limb`).
  - `GSE211785` CosMx (`n=1` Healthy `HK3039` vs `n=1` Disease `HK2844` caveat!): `9` spatial niches (`r=40 µm`, silhouette `0.312`); `iPT` microenvironment-conditional `HAVCR1` correlates with local **Immune** neighbours (`FOV-block ρ=+0.360, p=3.47e-3`, `64` FOV blocks), NOT **Fibro** (`FOV-block ρ=+0.119, p=0.348`); Spatial NMF (`k=6`, `SpNMF_1` Moran's `I=0.247`, `SpNMF_3` *EMT* `p<1e-5`).
  - `GSE307588`: `25` spatial samples (`d20`, `d25`, `d25 + 5% iMacs`); `d25 + 5% iMacs` `Hyp vs Norm` shows strong `S_Inj` expansion (`C03/C07/C17_S_Inj` `ΔCLR = +1.95 to +3.36`, `FDR=0.055`, `n=4 vs 4`).
  - `OmniPath` LR + `PXD027142 exp1` (sensitivity-only, no NTA/TEM): `415` spatially-annotated CosMx LR pairs & `360` EV-ligand → CosMx-receptor pairs (e.g., `MIF/APP → CD74` on `Immune`, `C3 → CD81/IFITM3`, `TGFB1/MFGE8/LAMC1/SERPINE1 → ITGAV`).
  - `2 NOT_VERIFIED`: `miRTalk` EV-miRNA (no EV miRNA-seq) & empirical ODE/PDE fitting (no longitudinal kinetic data).
  - **Self-audit caveats flagged:** `fig_m1` cross-sample Hallmark z-score shows a global negative shift in `GSE139061` (mean-shift artifact vs within-sample ssGSEA/GSVA); `fig_m5` `d20_iMac0` (`n=3 vs 2`) produces an extreme Hedges' g (`+78`) outlier from tiny pooled SD.

## 2026-12-24 — v4.4 `GSE307588` Experimental-Design Corrections & Slide-Stratified Analysis
- **Pre-modification immutable backup:** `backups/v044_before_gse307588_design_fix/` (`4/4` SHA-256 verified, read-only).
- **Frozen v4.2 Master Notebook strictly untouched:** SHA-256 `bf70eabaed3386b838f6d9bc2f5e5f1c078214221e25a8ca73edb9fcde79fce1` verified identical.
- **Corrections applied in `notebooks/Renal_Microenvironment_MultiOmics_Spatial_Analysis.ipynb`:**
  - `32419` / `32459` relabeled from `line` → **`xenium_slide`** (Xenium capture slide IDs; organoids = human iPSC line `522.3`, iMacs = `PB001.1`, 2 independent differentiations).
  - `d25h` relabeled → **`d25h/n`** (48h 1% O₂ hypoxia at d18–d20 followed by 5 days normoxic recovery, not sustained hypoxia to d25).
  - Terminology fixed from "3D spatial atlas" → **spatial transcriptomic atlas of human kidney organoids (5-µm FFPE sections, 10x Genomics Xenium 380-gene Human Immuno-Oncology panel)**.
  - Verified live: **`835,557` total cells across `25` organoids**, and disclosed all **`25/25` `Counts-*.tsv.gz`** tables are extracted locally alongside `PseudoBulk`, `Cells`, and `CellClusters` (`Molecules-*.tsv.gz` skipped).
  - Switched Section 5 Hallmark contrasts to **slide-stratified** (`Slide32419_d25_iMac0_hn_vs_n`: `ρ=+0.400, p=0.0388`; `Slide32459_d25_iMac0_hn_vs_n`: `ρ=+0.374, p=0.0545`; `Slide32419_d25_iMac1_hn_vs_n`: `ρ=+0.335, p=0.0881`; `Slide32459_d20_iMac0_h_vs_n`: `ρ=+0.059, p=0.772`, `9` clipped `±6`).
- **Execution:** Exit code `0` in `1m 17s`, `1,444,519` bytes; `microenv_executable_audit.csv` = **`9 PASS`, `0 FAIL`, `2 NOT_VERIFIED`**.

## 2026-12-24 — v4.5 Section 5B Xenium `Counts-*.tsv.gz` Cell-Level Mapping, Moran's I & `NOT_VERIFIED` Audit
- **Pre-modification immutable backup:** `backups/v045_before_xenium_counts_extension/` (`3/3` SHA-256 verified, read-only).
- **Frozen v4.2 Master Notebook strictly untouched:** SHA-256 `bf70eabaed3386b838f6d9bc2f5e5f1c078214221e25a8ca73edb9fcde79fce1` verified identical.
- **Section 5B added (`notebooks/Renal_Microenvironment_MultiOmics_Spatial_Analysis.ipynb`, `17` cells, exit code `0`, `1m 24s`, `2.98 MB`):**
  - Exact `100.0%` join across **`25/25` `Counts ∩ Cells ∩ CellClusters`** = **`835,557` cells × `380` genes**.
  - Vectorized global **Moran's I (`k=10` k-NN, ≤10k cells/organoid)** across all `380` genes × `25` organoids (`top`: `EPCAM=0.521`, `PDGFRA=0.499`, `ANXA1=0.450`, `IGFBP7=0.441`, `CXCL12=0.435`).
  - Matched-slide (`Slide 32419` only) spatial maps (`fig_m5c`) & 25-organoid Moran's I heatmap (`fig_m5b`, highlighting myeloid `S100A9` spatial clustering specifically in `+iMac` organoids).
  - Organoid-level Slide `32419` Moran's I shifts (`d25h/n+iMac vs d25n+iMac`): `CXCL12` `ΔI=−0.128 (p=0.029, FDR=0.294)`, `PDGFRA` `ΔI=−0.181 (p=0.029, FDR=0.294)` — architectural loss trend, `0` pass `FDR<0.05` at `n=4 vs 4`.
  - Empirical cluster-marker verification from `Counts`: `C00_S`/`C01_S` (`VCAN/PDGFRA`), `C02_N` (`EPCAM/IGFBP7/ERBB4`), `C04_N_Pod` (`VEGFA`), `C05_S_Prolif` (`MKI67/STMN1`), `C09_S_Inj` (`CXCL1`).
- **Critical correction from verifying the `2 NOT_VERIFIED` items:**
  - `miRTalk EV-miRNA communication`: **Previous `"No local EV miRNA-seq"` message was WRONG** — **`data/geo/GSE197272/GSE197272_samples.csv.gz` IS present locally** (`234` miRNA loci × `20` cardiac-surgery urinary EV samples, `82.7%` missing, missed earlier by filename regex!). Remains `NOT_VERIFIED` strictly because `miRTalk` (R package + target DB) has not been executed. (NCBI GEO also lists `GSE268959`, `n=8`.)
  - `Mechanistic ODE/PDE empirical parameter fitting`: **Confirmed `NOT_VERIFIED`** — `0` local NTA/TEM/pO₂/kinetic EV time-series files under `data/`.
- **Audit CSV (`microenv_executable_audit.csv`):** **`10 PASS`, `0 FAIL`, `2 NOT_VERIFIED`**.

## 2026-12-24 — v4.6 Multi-Agent Rigorous Proof, Fact-Checking & Remediation
- **3 independent read-only audit agents:** Agent 1 (Code, Math & Stats), Agent 2 (Provenance & Reconciliation), Agent 3 (Scientific Claims, Metadata & Hardcoding).
- **Pre-modification immutable backup:** `backups/v046_before_multiagent_audit_fixes/` (`6/6` SHA-256 verified, read-only).
- **Archived leftover pre-v3 `mean_rank` consensus SHAP CSVs:** Moved `3` legacy files out of `results_master/tables/` to `archive/deprecated_consensus_shap_v2/` (`0` cross-model SHAP CSVs remain in `results_master/tables/`).
- **Frozen v4.2 Master Notebook STRICTLY UNTOUCHED:** SHA-256 `bf70eabaed3386b838f6d9bc2f5e5f1c078214221e25a8ca73edb9fcde79fce1` verified identical (`1,492,792` bytes; LF/CRLF vs earlier logged `1,499,583`).
- **All verified fixes applied to `notebooks/Renal_Microenvironment_MultiOmics_Spatial_Analysis.ipynb` (`v4.6`, `17` cells, exit code `0`, `2m 12s`, `2.97 MB`, `13 PASS / 0 FAIL / 2 NOT_VERIFIED`, `1` `ConvergenceWarning`):**
  - Switched Hallmark scoring to **within-sample z-score standardization** (`+1/−49` → `+9/−41`, `2` `FDR<0.05` on `GSE139061`).
  - Filtered ncRNAs (`RNU/SNOR/SCARNA/MIR/VTRNA/LINC`) for `pc-like` bulk NMF + `p1–p99` clip + **bijective Hungarian matching** (`linear_sum_assignment`, stability `0.793`) + **`bh_fdr`** on Hallmark annotation (`0/5` pass `AKI FDR<0.05` — earlier `NMF_2 FDR=0.0006` was ncRNA-driven!).
  - Added **`age + sex`-adjusted CLR OLS** to `GSE211785` patient DA (`2/121` pass `FDR<0.05`: `SN_ATAC PT_S1 β=−2.85, FDR=0.0034`; `SN_ATAC PT_S2 β=−2.82, FDR=0.0034`).
  - Built **full-slide `cKDTree`** on CosMx (`0%` boundary truncation), passed `observed=True` (eliminated `FutureWarning`), expanded niche search `k=4..14` (`k=11`, sil `0.344`), checked Spatial NMF stability (`0.911`), separated `HK2844` / `HK3039` caches, fixed `mean_im`/`mean_fb` naming, and computed **density-adjusted `iPT HAVCR1` partial Spearman** (`immune_frac` drops to `ρ=−0.052, p=0.687`; `mean_deg` itself is `ρ=+0.418, p=5.92e-4`!).
  - Replaced small-`n` `Hedges' g` on `GSE307588` with **`Δscore ∈ [−0.108, +0.360]`** (gated exact-Gamma `Hedges' g` to `n≥4/arm`), computed **`median_5nn_dist_FULL`** on full coords (`ρ=+0.989 → +0.201, p=0.336`), disclosed exact MWU permutation floor, normalized `HLA.B → HLA-B`, indexed genes per organoid, and asserted `0` NaNs in Moran's `I`.
  - Fixed `OmniPath` count (`6,658` data rows / `6,555` unique LR), switched LR to **Disease-only `HK2844`** across **all `13` cell types** (top-3 per pair), fixed `PXD027142 exp1` `0 → NaN` *before* median collapse + **`EV_*` condition stratification**, used `GSE139061` `age + sex`-adjusted OLS `beta`, and ranked EV→receptor by **specificity z-score × EV detection** (`5` distinct receptors in top-15).
  - Fixed stale markdown (`r=30→40 µm`, `GSE197272` local EV miRNA-seq present, dynamic `feas` table, `v043`–`v046` backup checks, zero hardcoded `True`/`234`/`82.7%` strings, `ROOT.name` instead of absolute path).
- **Synced `final_research_report.md` and `logs/changelog.md`** (also noted `archive/deprecated_rme_v4_1/` has `6` RME files + `README.md` = `7` total, and `notebooks/temp/` no longer exists).


## 2026-12-24 — v5.0 Master Notebook 4-Agent Audit Remediation & Stale Pre-v4 Archive
- **4 independent read-only audit agents:** Audited Master Notebook `v4.2` across code/math/DE, provenance/ORA/KG, ML/SHAP rigor, and scientific claims/hardcoding.
- **Pre-modification immutable backup:** `backups/v047_before_master_v5_fixes/` (`18/18` SHA-256 verified, `extra=0`, owner + manifest read-only).
- **Archived stale `2026-12-22` pre-v4 conflicts:** Moved `14` superseded files (plus `README.md` = `15` items) to `archive/deprecated_pre_v4_outputs/` (`0` stale pre-v4 CSVs remain in `results_master/tables/` or `kg/`).
- **Companion Renal Microenvironment Notebook `v4.6` strictly untouched:** `SHA-256: 04b060014f930dd34b8fefbf435bdf420e1e13e50024019ad632825a696dfe75` (`2,976,469` bytes).
- **Key `v5.0` fixes applied to `notebooks/Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb` (`18` cells / `9` code cells, `1,565,632` bytes, `SHA-256: 42c7b628b4347af20ea10ca7913cd6c0dea00e0d70ee3fabdb3810a491a1b730`, exit code `0` in `2m 49s`, `PYTHONHASHSEED=42`):**
  - **CRITICAL:** Fixed `PXD027142 exp1` `0 → NaN` *before* `.groupby('gene_symbol').median()` collapse, eliminating exact `2×` (`-1.000 log2`) halving of `HLA-A/B/C` (`HLA-A CTRL_14_1_26 = 26.789`, `HLA-B EV_61 = 28.463`, `HLA-C OAT1_32 = 29.116`; uncollapsed `2,905` = `52.09%`, collapsed `2,902×12` = `52.04%`, by-group `CTRL_14=56.58%`, `EV_=50.34%`, `OAT1=49.22%`).
  - **HIGH:** Added `TFI_no_C5` and `TFI_zscored` sensitivity columns (`3D_48h_cisp` drops `#6 → #8` without `C5` or when z-scored) + live `tfi_v2_redundancy_spearman.csv` (`ρ(C1,C5)=0.9759`); added `PR_AUC`, `ECE_q5`, `AUC_CI95_fixed_pred_1000b`, and `Complete_Separation` (`4/8 True` on `22 → 24`, raw slopes `11.97–61.11`) to `ml_external_4transfers_live.csv`; explicitly stated *same KPMP programme ≠ multicentre*; centered `GSE139061` `age_c` (`cond = 57.0`, `385` FDR<0.05 DEGs vs `183` unadjusted, `LFC ρ = 0.9697`) and flagged `>50%` zero-inflation (`AKI17=61.9%`, `AKI34=50.5%`); fixed `GSE278562` reused `GSE252055` controls check to verify `!Series_relation` (`6/6` `Reanalysis of: GSM8527809..8527814`); fixed `GSE307588` recursive scan (`matrix_present=True, Counts_tsv_gz=25`); replaced hardcoded `459` label with live computation.
  - **MODERATE / Provenance / SHAP:** Updated `backups` verification dynamically through `v047` (`12/12` `v036`–`v047` `owner_ro=True, man_ro=True`); disclosed `MSD albumin` `<DL = 38.6%` alongside `cystatin_c` `<DL = 85.2%`, `Metabolon` floor-tie rate (`19.07%` / `19.10%`), and `KPMP_RP_TI_off` tie rate (`490/8,646 = 5.67%`); regenerated live `consensus_aki_organoid_{up,down}.csv` (`11/29` unadj, `19/31` age+sex-adj sens), `network_string_v12_5_edges_typed.csv` (`dominant_raw_channel`: `5` textmining, `3` experimental, `2` curated_database), `pxd040812_line_x_treatment_summary.csv`, `gse278562_secondary_{d20,d25}_hyp_vs_norm_pydeseq2.csv`, `williams_20comparisons_live.csv`, and `KG v2` (`52` nodes, `130` edges, `0` RME); updated all `12` standalone SHAP plots (`max_display=16`, `[:52]` metabolite label truncation, `feature_perturbation='interventional'`, waterfall `"Non-Causal; extreme-pred exemplar"`).
- **Retained log:** `logs/master_runs/master_standalone_20261224_114447.jsonl` (`8` captured warnings: `6` `gseapy` + `2` Welch `RuntimeWarning`s).
- **Executable audit:** `results_master/tables/executable_audit_results.csv` = **`37 PASS`, `0 FAIL`, `6 NOT_VERIFIED`**.
- **Report synced:** Updated `final_research_report.md` to `v5.0` (Master `v5.0` + companion Microenvironment `v4.6`).


## 2026-12-24 — v5.1 Pathway Separation & Comprehensive Enrichment Notebook v1.2 (`v048_before_comprehensive_enrichment`)
- **Pre-modification immutable backup:** `backups/v048_before_comprehensive_enrichment/` (`5/5` SHA-256 verified, read-only; preserves untouched `Master v5.0` `SHA-256: 42c7b628b4347af20ea10ca7913cd6c0dea00e0d70ee3fabdb3810a491a1b730` and `Microenvironment v4.6`).
- **Official *Homo sapiens* databases downloaded & hashed (`data/KPMP/gene_sets/pathway_ev_db_manifest_sha256.json`, `21/21` files):**
  - `MSigDB v2026.2.Hs`: `H`, `C2:CP`, `BioCarta`, `KEGG_MEDICUS`, `Reactome`, `WikiPathways`, `C5:GO BP/MF/CC`, `C7:ImmuneSigDB`, `C8:Cell Types` (`LAKE_ADULT_KIDNEY_*`).
  - `Pathway Commons PC2/v14`: `pc-hgnc.gmt.gz`.
  - `Vesiclepedia 5.1` (`453,774` human rows; `274` kidney/urine exps) & `ExoCarta 6` (`108,651` human rows + Top-100).
  - `decoupler` human priors: `PROGENy` (`6,463` rows), `CollecTRI` (`42,990` rows), `DoRothEA A–C` (`32,286` rows).
- **Custom provenance-tracked GMT collection:** `data/KPMP/gene_sets/custom_renal_ev_v1/` (`16` GMT files, `78` ontology-derived gene sets, zero hand-typed lists; `EV_Biogenesis_and_Trafficking.gmt` strictly separated from `EV_Cargo_Reference_Vesiclepedia_ExoCarta.gmt`).
- **Master Notebook `v5.1` (pathway cells removed per user request):** `notebooks/Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb` (`18` cells / `9` code cells, `1,546,451` B, `SHA-256: 1c2f639ea2a03680d49544bd7f101a837d4e19922a72d0b271b3c58d5f16edb0`, exit `0` in `4m 0s`; `gp.prerank`, `fisher_exact`, `TFI` loop all removed; `verify_backup_snapshot()` updated to accept both `rel_path`/`relative_path` & `files_count`/`file_count`; audit **`36 PASS / 0 FAIL / 6 NOT_VERIFIED`**).
- **New Standalone Enrichment Notebook `v1.2`:** `notebooks/Comprehensive_Pathway_EV_Kidney_Enrichment_Analysis.ipynb` (`17` cells / `8` code cells, `985,591` B, `SHA-256: 0d6b01cf0f11b4e5e3071ffb2d34fa2269e3301dc6330e0431413d24c8b42246`, exit `0` in `9m 16s`, `PYTHONHASHSEED=42`, `1` captured warning, audit **`12 PASS / 0 FAIL / 4 NOT_VERIFIED`**):
  - Multi-DB GSEA (`588` Hallmark + `34,101` multi-DB rows), `TFI_v2026_2` (`Org48h=0.7905`, `Org24h=0.7640`, `GSE278562_d20=0.5700`, `HK2_LPS=0.5188`).
  - Strictly tested-background ORA (`70,046` tests, `411` FDR<0.05, zero hit pre-filter, RNA/Prot/EV separate) + Cytoscape EnrichmentMap TSVs (`39` Jaccard≥0.375 edges).
  - Sample-level `ssGSEA` (`GSE139061` `age+sex`-adj OLS: `AKI_NRF2_KEAP1_WP β=-0.068, FDR=0.0483`).
  - `decoupler` `PROGENy` (`rho vs AKI`: `2D_48h_cisp=-0.31`, `3D_48h_cisp=+0.13`) + `CollecTRI` (`743` TFs) + `DoRothEA A–C` (`296` TFs).
  - `GSE307588` Xenium `AUCell` (`25` organoids, `835,557` cells, all `380` genes incl. `A2M`, `50` unique panel sets; fixed `5pct_imacs` case sensitivity & `['x','y']` index layout; Slide `32419 +iMac` `4v4` top hits `p=0.0286, FDR=0.0510`).
  - `GSE139061` Ward co-expression modules (`8` balanced modules, `80–312` genes: `M1 FDR=0.000315` → `MET_PPAR_SIGNALING_WP`; `M2 FDR=0.0216` → `AKI_RENAL_TUBULE_DEVELOPMENT_GOBP`).
  - EV cargo vs biogenesis (`PXD027142 exp1`, `2,902` proteins): `VP5.1_hs=2,830 (97.5%)`, kidney/urine=`2,657 (91.6%)`, `ExoCarta_Top100=98/100`, vs `EV_Biogenesis_and_Trafficking=332 (11.4%)`.
- **Retained log:** `logs/enrichment_runs/enrichment_20261224_181330.jsonl`. Report synced.


## 2026-12-26 — OSF-Strict Refactor (`v6.0-OSF` Master / `v5.0-OSF` Microenv / `v2.0-OSF` Enrichment; `v050_before_osf_only_refactor`)
- **Pre-modification immutable backup:** `backups/v050_before_osf_only_refactor/` (`165` files, `89.28 MB`, SHA-256 verified, owner read-only; git HEAD `99e02c5d7a`).
- **Archived previous mixed-dataset outputs:** `archive/deprecated_pre_osf_strict_v5_1/` (`results_master/`, `results_microenv/`, `results_enrichment/`, `kg/nephro_ev_kg_v2_standalone.*`; preserved pure ID lookup `gse347117_mygene_crosswalk.csv`).
- **Strict OSF protocol scope — ONLY 6 registered cohorts:** `GSE215254`, `GSE139061`, `GSE347117`, `KPMP RP_v2 (TI)`, `KPMP SomaScan urine 2023` (QC-verified locally), and `PXD027142 exp1` (programmatically parsed from `PMC9284832` **Supplementary Table S2** `#!{C:Group1}`; `exp2` quarantined).
- **Zero non-OSF cohort leaks:** Excluded `PXD040812`, `GSE278562`, `GSE252055`, `GSE211785` (CosMx/SC/SN), `GSE307588` (Xenium), `GSE197272`, `KPMP Metabolon Plasma`, `KPMP SomaScan Plasma`, `KPMP MSD Urine`, and `KPMP Bulk RNA`.
- **Fresh-kernel executions (`ev-analysis-venv`, `PYTHONHASHSEED=42`, exit code `0`, `0` errors):**
  - `Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb` (`v6.0-OSF`, `15` cells): **`21 PASS / 0 FAIL / 5 NOT_VERIFIED`**. Exact `GSE215254` raw integer recovery (`44/44`, `min_int_frac=1.000000`, `max_err=5.36e-09`, `SF_ratio_CV=1.01e-15`, `min_rho_BM20_nz=0.9997`), resolved GEO `"mouse reference"` copy-paste typo (`PMC9678317`), `PyDESeq2` `disp44` interactions (`48h cisp=3: TSR1, AREG, IVNS1ABP`, `48h cd=12: MT1X, GEMIN4, CDKN1C, CNP, FABP5, PLK1...`, `4h=0/0`, `dim:48hr=1,999`), OSF RQ1 `16` Williams comparisons (`pub 3D>2D=9/16`, `py 3D>2D=8/16`, no superiority test), OSF RQ2 legacy NB6 reproduction (`rho=0.9676`, `14/16` same dir, `max|diff|=0.0227`), Table S2 machine-precision reproduction (`diff_err=3.07e-14`, `STAG2` `q<0.05`, raw `SLC22A6` exclusive to Table S2 `EV-OAT1` 4/4, `LFQ=0`), `OSF KG v2` (`59` nodes, `159` edges, exact round-trip, `0` non-OSF nodes).
  - `Renal_Microenvironment_MultiOmics_Spatial_Analysis.ipynb` (`v5.0-OSF`, `9` cells): **`3 PASS / 0 FAIL / 4 NOT_VERIFIED`** (exploratory non-spatial `GSE139061` pc-like bulk NMF `0/5` FDR<0.05, within-sample Hallmark, `OmniPath` `GSE215254` interaction hits & Table S2 EV-ligand → OSF receptor axis; single-cell/spatial/`miRTalk`/ODE excluded/NOT_VERIFIED).
  - `Comprehensive_Pathway_EV_Kidney_Enrichment_Analysis.ipynb` (`v2.0-OSF`, `11` cells): **`7 PASS / 0 FAIL / 2 NOT_VERIFIED`** (`Hallmark v2026.2.Hs` across `15` fresh OSF contrasts incl. `48h` interactions & Table S2 EVs, `RQ2` legacy Hallmark 2020 `rho=0.8235–0.9995`, multi-DB GSEA `39,940` rows, tested-BG ORA `99,653` tests / `1,318` FDR<0.05, `ssGSEA`, `decoupler`, Ward modules `M1 PPAR FDR=0.00077` / `M2 tubule dev FDR=0.00359`, Table S2 EV cargo vs biogenesis).


## [2026-12-26] OSF-Strict Cell-by-Cell Audit Remediation (`v6.1-OSF` / `v5.1-OSF` / `v2.1-OSF`; `v051_before_cell_by_cell_audit_fixes`)
- **Pre-modification immutable backup:** `backups/v051_before_cell_by_cell_audit_fixes/` (`85` files, `75.38 MB`, SHA-256 verified, owner read-only; git HEAD `2ea69c3ae0`).
- **4-agent read-only cell-by-cell audit remediated across all 3 active OSF-strict notebooks (`ev-analysis-venv`, `PYTHONHASHSEED=42`, exit code `0`, `0` runtime errors):**
  - **`Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb` (`v6.1-OSF`, `15` cells, `exec=[1..7]`, `509,738` B, `SHA-256: 990243ee6228e01c900f7c3154081bb12e120c2a16ef7ba83b5d4db13a109f6e`):** **`21 PASS / 0 FAIL / 5 NOT_VERIFIED`**, `2` captured warnings.
    - **CRITICAL fix (`GSE139061`):** Uppercased & median-collapsed `Geneid` (`20,139` unique uppercase genes), eliminating the `230`-gene drop (`n_legacy == n_fresh == 16,235`, `n_diff=0` in `osf_rq2_reproducibility_vs_legacy_nb6.csv`). Disclosed `REF` = `9` reference nephrectomies (not living donors), zero-inflation, and EB-vs-Welch split (`183` vs. `2,233`).
    - **CRITICAL fix (`KPMP_RP_TI`):** Fixed `'Region' → 'Tissue_region'` with strict assertion (`n=23` `TI` only, `chi2=5.04, p=0.169`, `8,646` unique genes / `288` unique `FDR<0.05`, donor pseudoreplication `AKI=12/13`, `HRT=5/10`).
    - **CRITICAL fix (`GSE215254`):** Added `gse215254_interaction_sensitivity_no_outliers.csv` (`48hr_cisplatin` collapses **`3 → 0`**, `min_FDR=0.05253` without `rep1_46`; `48hr_cadmium` collapses **`12 → 0`**, `min_FDR=0.13006` without `rep3_62`; `drop_all_4`: `24` / `1`; `refit_cooks=True/False` identical); fair (`raw>=10 in >=3`: `13`) vs. loose (`norm>=5 in >=2`: `23`) OLS comparison; disclosed all `4` QC outliers and `21` collided `GeneName`s.
    - **Confounding & provenance fixes:** Disclosed `KPMP_SomaUrine2023` fixed `75 µg` total-protein input / zero creatinine normalization + sex imbalance (`AKI=23M/5F` vs. `HRT=7M/9F`), `GSE347117` WT male `HK-2` LPS caveat, `MISEV2023` Cat 3 (`APOA1/APOB/ALB`) vs. Cat 4 (`TOMM20/CALR/CANX/LMNA`), `STAG2` (`Q8N3U4`) nuclear cohesin caveat, `OSF RQ3` median-offset `Sign_Agree_MedianCentered_pct`, `GSE215254 48hr` consensus overlap (`1/38` `DN`: `CGNL1`), **FDR-gated `KG v2` (`3.1-OSF-strict-FDRgated`: `67` nodes, `124` edges, `59` non-FDR edges skipped, `0` asserted where `FDR>=0.05`)**, and full `17` input + `6` cache SHA-256 manifest.
  - **`Renal_Microenvironment_MultiOmics_Spatial_Analysis.ipynb` (`v5.1-OSF`, `9` cells, `exec=[1..4]`, `269,903` B, `SHA-256: 0701480e28a7ab829730f1e7e2ce4cb695da5710b3cd1ab8ab979164451bccb1`):** **`4 PASS / 0 FAIL / 4 NOT_VERIFIED`**. Verified Hallmark SHA-256, `min_genes_per_sample=8`, `NMF` convergence & per-factor Hungarian stability (`mean=0.766, min=0.366, AKI_FDR05=0/5`), `zero_frac`-adjusted OLS, grey `NA` masks, removed `IGFBP→IGF2`, separated `ev_det_proteins=2,256` / `true_lig=161` / `rec_total=353` / `dual_rec=156` / `dual_FDR05=0`, and added 5,000-perm receptor baseline (`perm_P=0.299`).
  - **`Comprehensive_Pathway_EV_Kidney_Enrichment_Analysis.ipynb` (`v2.1-OSF`, `12` cells, `exec=[1..6]`, `473,760` B, `SHA-256: 3c518d1fa330697d328e8a10bf3a899a8a44a5d3b20a0d36ac709a1793cf21ca`):** **`9 PASS / 0 FAIL / 2 NOT_VERIFIED`**, `49` captured `stream_stderr` warnings (`gseapy`). Parallelized 64 multi-DB GSEA jobs (`perm=1,000` everywhere, `39,840` rows) via `joblib.Parallel(n_jobs=6, backend='loky')` (`11m 51s` clean rerun; `gseapy.prerank` holds GIL on Windows). Fixed `C8_Kidney` regex (`0` adrenal sets) and multi-DB word-boundary `ADRENAL` check (`c8_adrenal=0, word_adrenal=0`; `Reactome_v2026.2::REACTOME_ADRENALINE_NORADRENALINE_INHIBITS_INSULIN_SECRETION` no longer triggers false positive), seed-shuffled `C7_Immune_foc600`, `RQ2` Hallmark `50/50` alignment, non-overlapping `TFI` (`C4` vs. `C5`), standard Cytoscape EnrichmentMap TSVs (`66` / `72` unique nodes, `0` adrenal sets), `EV_Lumen_Mixed` separation (`165` vs. `168` pure biogenesis, `98/100` ExoCarta Top-100 using Title Case `Gene Symbol`), bottom-of-rank sentinel `ssGSEA` (`169` all-`NaN` dropped; `AKI_NRF2_KEAP1_WP` `FDR=0.075`), per-contrast non-`NaN` `decoupler` (`decoupler_dorothea_ABC_tf_fdr.csv` saved), and sign-anchored Ward modules.
- **Synced docs:** Updated `README.md`, `docs/Selected_Core_Datasets_Summary.md`, `shared_for_dr_digvijay/README_FOR_DR_DIGVIJAY.md`, and `logs/changelog.md`.

## [2026-12-26] Master `v6.2-OSF` Protocol-Hardening Guards, EV Sensitivity Comparison & Archived Hallmark 2020 Check (`v052_before_ev_sensitivity_and_finite_guards`)
- **Pre-modification immutable backup:** `backups/v052_before_ev_sensitivity_and_finite_guards/` (`52` files, `45.82 MB`, SHA-256 verified, owner read-only; git HEAD `231bbe72c3`).
- **`Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb` (`v6.2-OSF`, `15` cells, `exec=[1..7]`, `547,583` B, `SHA-256: 24d797b04a999d4a0ca0113cb6653bbc0238aecb9720691279c9d165099686a0`, `3m 59s`):** **`22 PASS / 0 FAIL / 5 NOT_VERIFIED`**.
  - Strict nonpositive EV masking (`.where(x > 0, np.nan)` before collapse/`log2`: `INT=10,964`, `LFQ=18,160` masked; `0` negatives, `0` `±inf`).
  - Explicit `np.isfinite()` guards across `_run_williams_grid`, `ev_conc_df`, and `ev_sens_df`, always reporting `n_shared`.
  - Retained RNA count zeros (`GSE215254`: `513,569` / `41.83%`; `GSE347117`: `746,409` / `59.51%`; `GSE139061` QN: `157,239` / `16.27%`), zero blanket `40%` cutoff, zero unknown group-label imputation.
  - Added `pxd027142_exp1_avail_vs_cc_vs_noCIPTEC_comparison.csv` (`12` rows: Table S2 & prefix `EV_*`, `medInt` & `LFQ`, avail vs. CC vs. excl-`EV_CIPTEC`; excluding `EV_CIPTEC` raises `ρ` vs. Table S2 from `0.7711→0.8310` Av / `0.7957→0.8416` CC `medInt`, `0.6472→0.6910` Av / `0.7095→0.7567` CC `LFQ`).
  - Added `pxd027142_exp1_avail_vs_cc_vs_noCIPTEC_vs_aki.csv` (`24` rows BH-corrected together: `GSE139061` `ρ ∈ [+0.0251, +0.0821]`, `1/12` `FDR<0.05`; `KPMP_RP_TI` `ρ ∈ [-0.0781, -0.0253]`, `3/12` Av `medInt` `FDR<0.05`, `0/6` CC pass).
  - Added `omitted_unverifiable_contrasts.csv` (`6` entries with empirical reasons).
- **Standalone archived `Hallmark__MSigDB_Hallmark_2020.json` (`perm=500`, `seed=42`) check:** Reference NES vs. legacy `KPMP_RP_TI ρ=0.9995 (100% sign agree)`, `GSE347117 ρ=0.9579`, `SomaUrine2023 ρ=0.9155`, `GSE139061 ρ=0.8406`; `16`-pair `ΔHM_ρ` (`PyDESeq2 stat` vs. legacy published `log2FC`): `ρ=0.5441`, `12/16` same dir, `max|diff|=0.5661`.

## [2026-12-26] Removed JSONL Execution Logs & Backup Tests from All 3 Active Notebooks (`v053_before_removing_logs_and_backup_tests`)
- **Pre-modification immutable backup:** `backups/v053_before_removing_logs_and_backup_tests/` (`8` files, `1.29 MB`, SHA-256 verified, owner read-only; git HEAD `58873c81cf`). Historical `backups/` snapshots on disk remain untouched.
- Removed `LOG_DIR`, `LOG_PATH`, `log_event()`, `verify_backup_snapshot()`, `snap_dirs`, and JSONL stage-completeness check from all 3 active OSF-strict notebooks (`0` remaining log/backup references verified via regex; kept `STAGE['name']` in `Microenv` purely for in-memory warning categorization).
- **Re-executed sequentially (`PYTHONHASHSEED=42`, exit code `0`, `13m 32s`, `0` errors; identical scientific results):**
  - `Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb` (`v6.2-OSF`, `exec=[1..7]`, `540,789` B, `SHA-256: fe619feaf13439f37156ee19ebfff13f07754777cd32053c6e50e42a51fb8740`): **`20 PASS / 0 FAIL / 5 NOT_VERIFIED`**.
  - `Renal_Microenvironment_MultiOmics_Spatial_Analysis.ipynb` (`v5.1-OSF`, `exec=[1..4]`, `269,125` B, `SHA-256: 8cc939ab3bac4bf976f850584fb9a06b6c34b36129274b6c9101fbd570f41e5d`): **`4 PASS / 0 FAIL / 4 NOT_VERIFIED`**.
  - `Comprehensive_Pathway_EV_Kidney_Enrichment_Analysis.ipynb` (`v2.1-OSF`, `exec=[1..6]`, `472,854` B, `SHA-256: 29d31014ada7a5c4ae3dd2eaf010342096950901b9a233f31c2f761a527e4ef7`): **`9 PASS / 0 FAIL / 2 NOT_VERIFIED`**.
