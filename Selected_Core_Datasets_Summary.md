# Finalized Core Dataset Stack — Access Links & Verified Summary

*Verified live (HTTP 200 on all links) against NCBI GEO E-utilities, EBI PRIDE API v2, KPMP Atlas Repository manifests, and executed local notebooks. Low-quality, unpowered, redundant, and off-scope datasets have been removed from the active stack.*

---

## Core Manuscript Stack (6 Complementary Datasets — One Role Each)

### 1. GSE215254 — Main Backbone: Controlled 2D vs. 3D Human Proximal Tubule Injury (`RPTEC-TERT1`)
- **Website Access Link:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215254 (`HTTP 200`)
- **Official GEO Title:** *A comparison between novel 3D human renal proximal tubule organoids and 2D monolayer cells utilizing RPTEC-TERT1 cells* (`PMID: 36409750`, released `2022/11/21`)
- **Organism, Modality & Platform:** *Homo sapiens* — Bulk RNA-seq (`GPL15433`; supplementary `GSE215254_423_DESEQ.xlsx`, DESeq2 normalized counts + 8 published DESeq2 contrasts)
- **Size & Quality:** `44` samples (`0hr` vehicle: `n=4` 2D vs `n=4` 3D; `4hr` & `48hr` × vehicle / `cisplatin 10 µM` / `cadmium 4.5 µM`: `n=3` 2D vs `n=3` 3D per arm); `27,924` genes; `0.0%` NaN (`41.85%` exact zeros)
- **Key Verified Findings:**
  - Baseline `3D vs. 2D` (`0hr` vehicle, Welch's t-test): `1,373` FDR < 0.05 genes (`577` up / `391` down at `|LFC|≥1`); 3D suppresses proliferation (`E2F −3.4*`, `G2-M −3.4*`, `Mitotic Spindle −2.2*`) and boosts `OXPHOS (+2.6*)`, `Fatty Acid (+2.3*)`, `Xenobiotic (+1.7*)`, and `Hypoxia (+2.8*)`.
  - Controlled injury divergence: `48hr cisplatin` yields `314` DEGs in 2D vs. `49` in 3D (`93.3%` sign agreement on shared DEGs); `48hr cadmium` Hallmark NES `ρ = +0.507` (`FDR = 0.00069`, `100.0%` sign agreement on shared DEGs).
- **Role & Status:** Primary unconfounded 2D vs. 3D comparison backbone (**downloaded & analyzed** in `GSE215254_2D_vs_3D_RPTEC_TERT1_EDA_DE_Pathways.ipynb`).

### 2. PXD040812 — 3D Multicellular Inflammatory Injury (Proteomics)
- **Website Access Link:** https://www.ebi.ac.uk/pride/archive/projects/PXD040812 (`HTTP 200`)
- **Official PRIDE Title:** *Kidney Organoids treated with TNFa at 5 ng/mL and 50ng/mL for 24h and 48h* (published `2023-05-12`)
- **Organism, Modality & Platform:** *Homo sapiens* — 3D multicellular kidney organoids (`2` lines), DIA quantitative proteomics (`Orbitrap Exploris 480`)
- **Size & Quality:** `36` samples, `10,163` proteins, `0.864%` missing values
- **Marker Coverage:** `20/24` AKI maladaptive markers; MISEV EV markers: Cat1 `5/5`, Cat2 `9/9`, Cat3 `6/7`
- **Key Verified Findings:** #1 translational concordance vs. `KPMP_RP_TI` — full proteome (`n=7,092`): `ρ = +0.162` (`FDR = 4.59e-41`); all `50` MSigDB Hallmarks: **`ρ = +0.767`** (`FDR = 3.36e-9`, `74.0%` sign agreement); 5-domain mean `ρ = +0.509`. Against `GSE139061`: Hallmark `ρ = +0.441` (`FDR = 9.47e-3`).
- **Role & Status:** Primary 3D inflammatory injury & proteomic layer (**downloaded & analyzed**).

### 3. KPMP Kidney Tissue Atlas — Human *In Vivo* AKI Tissue & Biofluid Ground Truth (Tier-1 Open Access Only)
- **Portal Access Link:** https://atlas.kpmp.org/repository/ (`HTTP 200`)
- **Direct Open-Access Package Links (SHA-256 verified locally):**
  - Clinical Metadata (`20260930_OpenAccessClinicalData.csv`): https://atlas.kpmp.org/api/v1/file/download/9abf3e14-b10b-49ae-8f47-3b8bb80a8fce/247f75dc-2d5d-4716-bf0a-611428175d82_20260930_OpenAccessClinicalData.csv
  - Regional Proteomics v2 (`DOIs: 10.48698/6vrn-ze53, 10.48698/te4e-e195`): https://atlas.kpmp.org/api/v1/file/download/2c89fd23-98a9-439f-9d8b-9bf62b7be268/fa31f3e8-1e84-40cc-b0ec-828ad6a19d1b_regional_proteomics_aggregated_data_v2.zip
  - SomaScan 7k Plasma & Urine (Oct 2026): https://atlas.kpmp.org/api/v1/file/download/d7ae3fbe-10c2-46d4-9a07-f23eaa8dd8ce/a205a0a0-8e41-42a7-8c60-0cf67654a57c_SomaScan%20-%20October%202026.zip
  - MSD Urine Biomarkers (Oct 2026): https://atlas.kpmp.org/api/v1/file/download/1c4f3a34-0ec6-46ae-9c9c-f941f8cd0a2b/af34e134-6c46-461f-bd52-7c4878e3308b_MSD%20Biomarker%20-%20October%202026.zip
- **Retained Tier-1 Sub-Datasets (Strict QC-PASS):**
  - `KPMP_RP_TI` (Tubulointerstitium LC-MS/MS): `AKI` (`n=13`) vs `HRT` (`n=10`), `8,646` unique genes, `297` FDR < 0.05 analytes (`284` unique genes)
  - `KPMP_SomaUrine2023` (Urine SomaScan 7k, QC-PASS): `AKI` (`n=28`) vs `HRT` (`n=16`), `5,971` unique genes, `1,907` FDR < 0.05 analytes (`1,772` unique genes)
  - `KPMP_SomaPlasma2024` (Plasma SomaScan 7k, QC-PASS): `AKI` (`n=29`) vs `HRT` (`n=14`), `6,073` unique genes, `865` FDR < 0.05 analytes (`776` unique genes); aligns with `KPMP_RP_TI` at Hallmark NES `ρ = +0.535` (`FDR = 5.62e-4`)
  - `KPMP_MSD_Urine` (`valid_numeric` only): `21` analytes (`AKI` `n=30` vs `HRT` `n=12`); `11/21` raw FDR < 0.05 and **`13/21` creatinine-normalized FDR < 0.05** (`cystatin_c` excluded from quantitative correlation due to `85.2%` BDL censoring)
- **Role & Status:** Human *in vivo* tissue-to-blood-to-urine ground-truth benchmark (**downloaded & analyzed**; `973` clinical participants total, `118` AKI / `129` HRT).

### 4. GSE139061 — Human *In Vivo* Native AKI Biopsy Bulk RNA-seq
- **Website Access Link:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139061 (`HTTP 200`)
- **Official GEO Title:** *Transcriptomic Signatures of Kidney Injury in Human Renal Biopsy Specimens* (`PMID: 38954486`, released `2019/10/28`)
- **Organism, Modality & Platform:** *Homo sapiens* — native human renal biopsies, Bulk RNA-seq (`GPL20301`)
- **Size & Quality:** `48` samples (`39` AKI vs `9` reference nephrectomies), `20,139` genes, `0.0%` missing values
- **Key Verified Strength:** Same-modality RNA-seq anchor for `GSE215254` and strongest human reference for the **Inflammation** domain (`mean ρ = +0.267` vs `-0.090` for `KPMP_RP_TI`).
- **Role & Status:** Human *in vivo* bulk transcriptomic anchor (**downloaded & analyzed**).

### 5. GSE347117 — Sepsis-Associated AKI Check (`HK-2` Tubular Cells; Pending Download Verification)
- **Website Access Link:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE347117 (`HTTP 200`)
- **Official GEO Title:** *FDX1-mediated disulfidptosis drives progression of sepsis-associated AKI* (released `2026/09/30`; no linked PubMed ID yet)
- **Organism, Modality & Platform:** *Homo sapiens* — Bulk RNA-seq (`GPL24676`; supplementary `CSV`), `n=20` samples
- **Verified Summary Note:** Human assays use **`HK-2` renal tubular epithelial cells**, including **`HK-2` cell injury induced by serum from children with sepsis** and `FDX1` deletion (not native human kidney biopsies).
- **Role & Status:** Candidate **sepsis-stimulus specificity check** — **must be downloaded and inspected** to confirm exact sample labels/replicates before including in primary figures.

### 6. PXD027142 — Supporting EV-Functional Context (Renal EVs in 3D Tubuloids)
- **Website Access Link:** https://www.ebi.ac.uk/pride/archive/projects/PXD027142 (`HTTP 200`)
- **Official PRIDE Title:** *Renal cell-derived extracellular vesicles as a modulator of tubuloid functional maturation* (published `2022-08-12`)
- **Organism, Modality & Platform:** *Homo sapiens* — 3D tubuloids treated with renal cell-derived EVs, DDA proteomics (`Q Exactive HF`)
- **Size & Quality:** `12` samples (`CTRL: 4`, `EV: 4`, `OAT1: 4`), `2,912` proteins, `0.0%` missing values; `15/24` AKI markers; MISEV EV markers: Cat1 `5/5`, Cat2 `9/9`, Cat3 `5/7`
- **Key Verified Findings:** Hallmark NES is **negatively concordant** with acute human AKI (`ρ = −0.401`, `FDR = 0.045` vs. `GSE139061`; `ρ = −0.350`, `FDR = 0.096` vs. `KPMP_RP_TI`), consistent with EV-mediated maturation / counter-injury biology rather than acute injury.
- **Role & Status:** Supporting EV-functional modulation context (**downloaded & analyzed**; keep separate from acute-injury mimics).

---

## Excluded Low-Quality, Redundant, or Off-Scope Datasets (Removed from Active Stack)
- **Underpowered / high missingness:** `PXD082954` (`n=1 vs 1` isolated EV), `GSE312980` (`n=1 vs 1` 2D vs 3D scRNA-seq), `GSE197272` (`82.7%` missing; cardiac-surgery uEV miRNA-seq), `PXD065380` (`47.8%` missing; CKD/transplant uEV, not AKI/sepsis).
- **Superseded / redundant / low depth:** `PXD029718` (smaller TNFα organoid proteome superseded by `PXD040812`), `PXD032107` (cross-study 2D podocyte line superseded by controlled same-line 2D vs. 3D `GSE215254`), `PXD029696` (only `202` DE secretome proteins), `KPMP_SomaPlasma2022` (QC batch check only, superseded by `2024`), `KPMP_RT_TAL` (`n=1` AKI), `KPMP_RP_Glom` / `G_vsCKD` (`2–6` DEPs).
- **Different disease / missing injury contrast:** `GSE104948` & `GSE104954` (CKD-only), `GSE30718` (transplant AKI, Affy probe-only), `PXD025838` / `PXD057360` / `GSE336733` (developmental/culture baselines), `GSE278562` & `GSE252055` (optional secondary 3D hypoxia/tubuloid context, kept out of the lean 6-dataset core).

---

## Honest Remaining Open-Access Gaps (For Transparent Manuscript Disclosure)
- **No replicated open-access 2D vs. 3D *isolated kidney EV* omics dataset** currently exists in GEO, PRIDE, or KPMP (confirmed `0` live hits); state this explicitly as a field gap and motivation for future EV profiling.
- **No explicit sepsis-AKI labels in open-access human biopsy atlases:** KPMP (`0` sepsis/septic entries across all `973` clinical participants) and `GSE139061` represent pooled heterogeneous human AKI; only controlled-access DUA adjudication could verify sepsis etiology in KPMP.
- **`GSE347117` pending download audit:** Exact `HK-2` sepsis-serum sample labels and replicate counts must be verified locally before citing it as the sepsis-stimulus validation arm.
