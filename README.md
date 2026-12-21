# Human AKI & Kidney EV Analysis (2D vs. 3D Models)

Analysis repository for evaluating controlled 2D vs. 3D human kidney models, EV-modulated tubuloids, and human *in vivo* AKI references.

## Main Selected Datasets (`6` Core *Homo sapiens* Cohorts)

| Dataset | Model / Role | Modality & Size | Access Link | Local Path |
| :--- | :--- | :--- | :--- | :--- |
| **GSE215254** *(Main 2D vs. 3D backbone)* | Controlled 2D vs. 3D proximal tubule (`RPTEC-TERT1`, cisplatin/cadmium) | Bulk RNA-seq (`GPL15433`), `44` samples | [GEO GSE215254](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215254) | [`data/geo/GSE215254`](data/geo/GSE215254) |
| **PXD040812** | 3D kidney organoids (TNFα inflammatory injury) | DIA proteomics, `36` samples (`10,163` proteins) | [PRIDE PXD040812](https://www.ebi.ac.uk/pride/archive/projects/PXD040812) | [`data/nephro/PXD040812`](data/nephro/PXD040812) |
| **KPMP** | Human *in vivo* AKI & reference tissue/biofluid atlas | Open-access clinical (`973` participants: `118` AKI / `129` HRT), regional proteomics v2 (`KPMP_RP_TI`: `13` AKI vs `10` HRT), SomaScan 7k, MSD urine | [KPMP Atlas](https://atlas.kpmp.org/repository/) | [`data/KPMP`](data/KPMP) *(large files cataloged in [`kpmp_download_manifest.json`](data/KPMP/kpmp_download_manifest.json))* |
| **GSE139061** | Human *in vivo* native kidney biopsies (AKI anchor) | Bulk RNA-seq (`GPL20301`), `48` samples (`39` AKI vs `9` reference) | [GEO GSE139061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139061) | [`data/geo/GSE139061`](data/geo/GSE139061) |
| **GSE347117** | Sepsis-related tubular stimulus (WT `HK-2`, LPS vs. vehicle) | Bulk RNA-seq (`GPL24676`), `20` samples (`10` LPS vs `10` control) | [GEO GSE347117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE347117) | [`data/geo/GSE347117`](data/geo/GSE347117) |
| **PXD027142** | 3D tubuloids + renal cell-derived EVs (supporting EV context) | DDA proteomics (`exp1`: `12` samples, `2,912` proteins, `log2 0→NaN`; `exp2`: `11` samples, `4,277` proteins) | [PRIDE PXD027142](https://www.ebi.ac.uk/pride/archive/projects/PXD027142) | [`data/nephro/PXD027142`](data/nephro/PXD027142) |

*Note: Open-access KPMP and `GSE139061` do not provide explicit sepsis-AKI labels, and no replicated open-access 2D vs. 3D isolated kidney EV omics dataset is currently available. For `PXD027142`, literal MaxQuant zeros (`52.16%`) were converted `0→NaN` (`log2`) with `EV_CIPTEC` and complete-case sensitivity tables; `PMC9284832` Tables S2–S5 note that `exp1` is `EV-OAT1` vs. `EV-14.4` cargo while `exp2` is the tubuloid treatment experiment.*

## Notebooks (Google Colab Links)

| # | Notebook | Purpose | Open in Colab |
| :---: | :--- | :--- | :--- |
| 1 | [`KPMP_Atlas_Basic_EDA.ipynb`](notebooks/KPMP_Atlas_Basic_EDA.ipynb) | KPMP open-access atlas EDA | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/shubhamkjha369/EV_2D_vs_3D/blob/main/notebooks/KPMP_Atlas_Basic_EDA.ipynb) |
| 2 | [`KPMP_Only_MultiOmics_Concordance.ipynb`](notebooks/KPMP_Only_MultiOmics_Concordance.ipynb) | KPMP-only cross-omics concordance | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/shubhamkjha369/EV_2D_vs_3D/blob/main/notebooks/KPMP_Only_MultiOmics_Concordance.ipynb) |
| 3 | [`Human_AKI_EV_EDA_Missingness_Joining_Concordance.ipynb`](notebooks/Human_AKI_EV_EDA_Missingness_Joining_Concordance.ipynb) | 17-dataset master EDA, missingness/MNAR & `PXD027142` fixed DE | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/shubhamkjha369/EV_2D_vs_3D/blob/main/notebooks/Human_AKI_EV_EDA_Missingness_Joining_Concordance.ipynb) |
| 4 | [`KPMP_EV_Organoid_Signature_Pathway_Concordance.ipynb`](notebooks/KPMP_EV_Organoid_Signature_Pathway_Concordance.ipynb) | Multi-model EV/organoid vs. KPMP & `GSE139061` concordance *(includes `PXD027142` sensitivity cohorts)* | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/shubhamkjha369/EV_2D_vs_3D/blob/main/notebooks/KPMP_EV_Organoid_Signature_Pathway_Concordance.ipynb) |
| 5 | [`GSE215254_2D_vs_3D_RPTEC_TERT1_EDA_DE_Pathways.ipynb`](notebooks/GSE215254_2D_vs_3D_RPTEC_TERT1_EDA_DE_Pathways.ipynb) | `GSE215254` 2D vs. 3D EDA, differential expression & pathway analysis | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/shubhamkjha369/EV_2D_vs_3D/blob/main/notebooks/GSE215254_2D_vs_3D_RPTEC_TERT1_EDA_DE_Pathways.ipynb) |
| 6 | [`GSE215254_2D_vs_3D_vs_Human_AKI_Benchmark.ipynb`](notebooks/GSE215254_2D_vs_3D_vs_Human_AKI_Benchmark.ipynb) | `GSE215254` benchmarked against `GSE139061`, `KPMP_RP_TI`, `KPMP_SomaUrine2023` & `GSE347117` | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/shubhamkjha369/EV_2D_vs_3D/blob/main/notebooks/GSE215254_2D_vs_3D_vs_Human_AKI_Benchmark.ipynb) |

*All 6 notebooks are standalone (zero local `.py` helper imports). Run in the numbered order above if regenerating downstream exported tables.*

## Re-running in Google Colab

```bash
!git lfs install
!git clone https://github.com/shubhamkjha369/EV_2D_vs_3D.git
%cd EV_2D_vs_3D
```
