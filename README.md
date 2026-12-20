# Human AKI & Kidney EV Analysis (2D vs. 3D Models)

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/shubhamkjha369/EV_2D_vs_3D/blob/main/notebooks/GSE215254_2D_vs_3D_vs_Human_AKI_Benchmark.ipynb)

Analysis repository for evaluating controlled 2D vs. 3D human kidney models, EV-modulated tubuloids, and human *in vivo* AKI references.

## Main Selected Datasets (`6` Core *Homo sapiens* Cohorts)

| Dataset | Model / Role | Modality & Size | Access Link | Local Path |
| :--- | :--- | :--- | :--- | :--- |
| **GSE215254** | Controlled 2D vs. 3D proximal tubule (`RPTEC-TERT1`, cisplatin/cadmium) | Bulk RNA-seq (`GPL15433`), `44` samples | [GEO GSE215254](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215254) | [`data/geo/GSE215254`](data/geo/GSE215254) |
| **PXD040812** | 3D kidney organoids (TNFα inflammatory injury) | DIA proteomics, `36` samples (`10,163` proteins) | [PRIDE PXD040812](https://www.ebi.ac.uk/pride/archive/projects/PXD040812) | [`data/nephro/PXD040812`](data/nephro/PXD040812) |
| **KPMP** | Human *in vivo* AKI & reference tissue/biofluid atlas | Open-access clinical (`973` participants: `118` AKI / `129` HRT), regional proteomics v2 (`KPMP_RP_TI`: `13` AKI vs `10` HRT), SomaScan 7k, MSD urine | [KPMP Atlas](https://atlas.kpmp.org/repository/) | [`data/KPMP`](data/KPMP) *(large files cataloged in [`kpmp_download_manifest.json`](data/KPMP/kpmp_download_manifest.json))* |
| **GSE139061** | Human *in vivo* native kidney biopsies (AKI anchor) | Bulk RNA-seq (`GPL20301`), `48` samples (`39` AKI vs `9` reference) | [GEO GSE139061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139061) | [`data/geo/GSE139061`](data/geo/GSE139061) |
| **GSE347117** | Sepsis-related tubular stimulus (WT `HK-2`, LPS vs. vehicle) | Bulk RNA-seq (`GPL24676`), `20` samples (`10` LPS vs `10` control) | [GEO GSE347117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE347117) | [`data/geo/GSE347117`](data/geo/GSE347117) |
| **PXD027142** | 3D tubuloids + renal cell-derived EVs (supporting EV context) | DDA proteomics, `12` samples (`CTRL: 4`, `EV: 4`, `OAT1: 4`; `2,912` proteins) | [PRIDE PXD027142](https://www.ebi.ac.uk/pride/archive/projects/PXD027142) | [`data/nephro/PXD027142`](data/nephro/PXD027142) |

*Note: Open-access KPMP and `GSE139061` do not provide explicit sepsis-AKI labels, and no replicated open-access 2D vs. 3D isolated kidney EV omics dataset is currently available.*

## Core Notebooks

- [`notebooks/GSE215254_2D_vs_3D_RPTEC_TERT1_EDA_DE_Pathways.ipynb`](notebooks/GSE215254_2D_vs_3D_RPTEC_TERT1_EDA_DE_Pathways.ipynb) — `GSE215254` 2D vs. 3D EDA, differential expression, and pathway analysis
- [`notebooks/GSE215254_2D_vs_3D_vs_Human_AKI_Benchmark.ipynb`](notebooks/GSE215254_2D_vs_3D_vs_Human_AKI_Benchmark.ipynb) — `GSE215254` benchmarked against `GSE139061`, `KPMP_RP_TI`, `KPMP_SomaUrine2023`, and `GSE347117`
- [`notebooks/KPMP_Atlas_Basic_EDA.ipynb`](notebooks/KPMP_Atlas_Basic_EDA.ipynb) — KPMP open-access atlas EDA
- [`notebooks/KPMP_Only_MultiOmics_Concordance.ipynb`](notebooks/KPMP_Only_MultiOmics_Concordance.ipynb) — KPMP-only cross-omics concordance

## Re-running in Google Colab

```bash
!git lfs install
!git clone https://github.com/shubhamkjha369/EV_2D_vs_3D.git
%cd EV_2D_vs_3D
```
