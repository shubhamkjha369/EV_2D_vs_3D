# Human AKI & Kidney EV Analysis (2D vs. 3D Models) — OSF-Strict Pipeline

Strict OSF-registered analysis repository evaluating controlled 2D vs. 3D human proximal-tubule injury (`GSE215254`), human *in vivo* AKI references (`GSE139061`, `KPMP` regional proteomics v2 TI, `KPMP` SomaScan urine 2023), a WT male `HK-2` LPS comparator (`GSE347117`), and exploratory EV proteomics (`PXD027142 exp1` via `PMC9284832` **Supplementary Table S2**).

## Active OSF-Strict Datasets (`6` Registered *Homo sapiens* Cohorts Only)

| # | Dataset | Role (OSF Framing) | Modality, Size & Key Caveats | Access Link | Local Path |
| :---: | :--- | :--- | :--- | :--- | :--- |
| 1 | **`GSE215254`** | **Primary (RQ1)** — 2D vs. 3D `RPTEC-TERT1` (cisplatin/cadmium at `0h`, `4h`, `48h`) | Bulk RNA-seq (`QuantSeq 3'`), `44` samples; exact integer raw counts recovered (`44/44`); `GRCh38`/`Ensembl v101` human IDs (`PMC9678317`). `4` QC outliers (`48hr_cisplatin_2D_replicate1_46` drives `48hr_cisplatin` `PyDESeq2` interaction `3 → 0` when dropped; `48hr_cadmium_3D_replicate3_62` drives `48hr_cadmium` `12 → 0`). | [GEO GSE215254](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215254) | [`data/geo/GSE215254`](data/geo/GSE215254) |
| 2 | **`GSE139061`** | **Human AKI reference** — native biopsies | Bulk RNA-seq (`GPL20301`), `48` samples: `39` AKI vs. **`9` reference nephrectomies** *(not living donors)*; uppercase deduped `20,139` genes; severe AKI zero-inflation (`AKI17=61.9%`, `AKI34=50.5%`) drives `12×` EB-vs-Welch split (`183` vs. `2,233`). | [GEO GSE139061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139061) | [`data/geo/GSE139061`](data/geo/GSE139061) |
| 3 | **`GSE347117`** | **Comparator** — WT **male** `HK-2` (`Ryan et al. 1994`) LPS vs. control | Bulk RNA-seq (`GPL24676`), `20` samples (`10` LPS vs. `10` Ctrl); `6,250` HGNC `FDR<0.05`. Exact LPS dose/duration omitted on GEO; endotoxin ≠ polymicrobial sepsis-AKI. | [GEO GSE347117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE347117) | [`data/geo/GSE347117`](data/geo/GSE347117) |
| 4 | **`KPMP` regional proteomics v2 (`TI`)** | **Human AKI reference** — tubulointerstitial (`AKI.vs.HRT.in.TI`) | `8,943` accessions → `8,646` unique genes (**`288` unique `FDR<0.05`**; `5.67%` rank ties). Strict `TI` (`n=23`, `chi2=5.04, p=0.169`): donor pseudoreplication (`HRT`: `10` cols from **`5`** donors `NK1–NK5`; `AKI`: `13` cols from **`12`** donors). | [KPMP Atlas](https://atlas.kpmp.org/repository/) | [`data/KPMP/regional_proteomics`](data/KPMP/regional_proteomics) |
| 5 | **`KPMP` SomaScan urine 2023** | **Urine reference (RQ2)** — source & QC verified locally | `ANMLNormalized`, fixed `75 µg` total-protein input (**zero urinary creatinine normalization!**). `28` AKI (`23M/5F`, `82%` male) vs. `16` HRT (`7M/9F`, `44%` male); `6,011` gene-aggregated features (`1,652` `FDR<0.05`). Plasma layers strictly excluded. | [KPMP Atlas](https://atlas.kpmp.org/repository/) | [`data/KPMP/biomarkers_somascan`](data/KPMP/biomarkers_somascan) |
| 6 | **`PXD027142 exp1`** | **Exploratory EV only (RQ3)** — `EV-OAT1` vs. `CTRL` (`EV-14.4`) | Coarse `100 kDa` UF DDA proteomics (`12` samples; `4` excluded by Table S2). Reproduced to machine precision (`diff_err=3.07e-14`; sole `q<0.05` hit **`STAG2`/`Q8N3U4`** nuclear cohesin — *not* canonical EV cargo; raw `SLC22A6` exclusive to `EV-OAT1` `4/4`, `LFQ=0`). `APOA1` quantified `1/8` raw INT vs. `0/8` LFQ. Replicate/pooling **unresolved**; **`exp2` quarantined** (`9/11` column mismatch). | [PRIDE PXD027142](https://www.ebi.ac.uk/pride/archive/projects/PXD027142) | [`data/nephro/PXD027142`](data/nephro/PXD027142) |

*(Non-OSF cohorts — `PXD040812`, `GSE278562`, `GSE252055`, `GSE211785`, `GSE307588`, `GSE197272`, `KPMP Metabolon Plasma`, `KPMP SomaScan Plasma`, `KPMP MSD Urine`, and `KPMP Bulk RNA` — are **strictly excluded** from the active pipeline; prior mixed-dataset runs are archived in [`archive/deprecated_pre_osf_strict_v5_1/`](archive/deprecated_pre_osf_strict_v5_1/).)*

## Active OSF-Strict Notebooks (Run in Order)

| Order | Notebook | Version | Purpose & Audit Status |
| :---: | :--- | :---: | :--- |
| 1 | [`Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb`](notebooks/Master_Human_AKI_2D_vs_3D_EV_MultiOmics_Analysis.ipynb) | `v6.2-OSF` | OSF #1–#6 ingestion, `GSE215254` raw recovery & outlier-drop sensitivities, RQ1 (`16` Williams comparisons, no overall superiority test), RQ2 (legacy `NB6` reproduction), RQ3 (Table S2 EV audit, `MISEV2023` Cat 3 vs. Cat 4, strict `>0` EV masking, finite correlation guards, 12-row avail vs. CC vs. excl-`EV_CIPTEC` comparison, `omitted_unverifiable_contrasts.csv`), FDR-gated `KG v2` (`67` nodes, `124` edges). **`20 PASS / 0 FAIL / 5 NOT_VERIFIED`**. |
| 2 | [`Renal_Microenvironment_MultiOmics_Spatial_Analysis.ipynb`](notebooks/Renal_Microenvironment_MultiOmics_Spatial_Analysis.ipynb) | `v5.1-OSF` | Exploratory non-spatial OSF-only subset: `GSE139061` pc-like bulk NMF (Hungarian stability audit; `0/5` `FDR<0.05`), within-sample Hallmark, `OmniPath` Table S2 EV-ligand → OSF-receptor axis (`det_prot=2,256`, `true_lig=161`, `rec_total=353`, `perm_P=0.299`). Single-cell/spatial/`miRTalk`/ODE excluded (`NOT_VERIFIED`). **`4 PASS / 0 FAIL / 4 NOT_VERIFIED`**. |
| 3 | [`Comprehensive_Pathway_EV_Kidney_Enrichment_Analysis.ipynb`](notebooks/Comprehensive_Pathway_EV_Kidney_Enrichment_Analysis.ipynb) | `v2.1-OSF` | Primary `Hallmark v2026.2.Hs` (`perm=10,000, threads=1, seed=42, EV t_mod`); secondary multi-DB GSEA (`perm=1,000`, `39,840` rows, `0` `C8_Kidney` or word-boundary `ADRENAL` sets), `RQ2` Hallmark (`50/50` matched), non-overlapping descriptive `TFI`, tested-BG ORA (`99,653` tests, `1,318` `FDR<0.05`), standard Cytoscape EnrichmentMap TSVs (`66` / `72` unique nodes), bottom-sentinel `ssGSEA` (`AKI_NRF2_KEAP1_WP` `FDR=0.075`), per-contrast non-`NaN` `decoupler`, sign-anchored Ward modules, EV cargo vs. pure biogenesis vs. mixed lumen. **`9 PASS / 0 FAIL / 2 NOT_VERIFIED`**. |

*Legacy pre-OSF EDA notebooks are preserved untouched under [`notebooks/EDA/`](notebooks/EDA/).*

## Re-running Locally

```powershell
$env:PYTHONHASHSEED = "42"
.venv\Scripts\python.exe -m jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.kernel_name=ev-analysis-venv "notebooks\<notebook>.ipynb"
```

*Run strictly in the order `1 → 2 → 3` (notebooks `2` and `3` consume fresh outputs written by `Master v6.2-OSF`). Immutable recovery snapshots live under `backups/` (`v001`–`v061`, read-only).*
