# Human AKI & Kidney EV Multi-Dataset EDA (2D vs. 3D Models)

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/shubhamkjha369/EV_2D_vs_3D/blob/main/notebooks/Human_AKI_EV_EDA_Missingness_Joining_Concordance.ipynb)

Unified, self-contained EDA, missingness/MNAR diagnostics, dataset joining feasibility, and cross-dataset concordance across **17 human (*Homo sapiens*) datasets** covering kidney organoids, secretome, tubular EVs, urinary EVs, and human AKI/CKD kidney biopsies.

- **Direct Google Colab Link:** https://colab.research.google.com/github/shubhamkjha369/EV_2D_vs_3D/blob/main/notebooks/Human_AKI_EV_EDA_Missingness_Joining_Concordance.ipynb
- **Notebook:** [`notebooks/Human_AKI_EV_EDA_Missingness_Joining_Concordance.ipynb`](notebooks/Human_AKI_EV_EDA_Missingness_Joining_Concordance.ipynb)
- **Configuration:** [`config/analysis_config.json`](config/analysis_config.json)

## Present Datasets (`17` *Homo sapiens* Cohorts)

| Dataset | Compartment / Role | Repository Link | Local Data Folder |
| :--- | :--- | :--- | :--- |
| **PXD040812** | Whole Kidney Organoid Proteomics | [PRIDE PXD040812](https://www.ebi.ac.uk/pride/archive/projects/PXD040812) | [`data/nephro/PXD040812`](data/nephro/PXD040812) |
| **PXD029718** | Whole Organoid Cell Proteomics | [PRIDE PXD029718](https://www.ebi.ac.uk/pride/archive/projects/PXD029718) | [`data/nephro/PXD029718`](data/nephro/PXD029718) |
| **PXD029696** | Secretome / Supernatant Proteomics | [PRIDE PXD029696](https://www.ebi.ac.uk/pride/archive/projects/PXD029696) | [`data/nephro/PXD029696`](data/nephro/PXD029696) |
| **PXD027142** | Tubuloid & EV Proteomics | [PRIDE PXD027142](https://www.ebi.ac.uk/pride/archive/projects/PXD027142) | [`data/nephro/PXD027142`](data/nephro/PXD027142) |
| **PXD025838** | Whole Kidney Organoid Proteomics (Baseline) | [PRIDE PXD025838](https://www.ebi.ac.uk/pride/archive/projects/PXD025838) | [`data/nephro/PXD025838`](data/nephro/PXD025838) |
| **PXD057360** | Whole Kidney Organoid Proteomics (Extended Culture) | [PRIDE PXD057360](https://www.ebi.ac.uk/pride/archive/projects/PXD057360) | [`data/nephro/PXD057360`](data/nephro/PXD057360) |
| **PXD032107** | Podocyte Proteomics | [PRIDE PXD032107](https://www.ebi.ac.uk/pride/archive/projects/PXD032107) | [`data/nephro/PXD032107`](data/nephro/PXD032107) |
| **PXD082954** | Isolated EV Proteomics | [PRIDE PXD082954](https://www.ebi.ac.uk/pride/archive/projects/PXD082954) | [`data/nephro/PXD082954`](data/nephro/PXD082954) |
| **PXD065380** | Isolated EV Proteomics (Urinary) | [PRIDE PXD065380](https://www.ebi.ac.uk/pride/archive/projects/PXD065380) | [`data/nephro/PXD065380`](data/nephro/PXD065380) |
| **GSE139061** | Human Kidney Biopsy Concordance (AKI) | [GEO GSE139061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139061) | [`data/geo/GSE139061`](data/geo/GSE139061) |
| **GSE30718** | Human Kidney Biopsy Concordance (AKI) | [GEO GSE30718](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30718) | [`data/geo/GSE30718`](data/geo/GSE30718) |
| **GSE104948** | Human Kidney Biopsy Secondary Comparison (ERCB Glomerular CKD) | [GEO GSE104948](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104948) | [`data/geo/GSE104948`](data/geo/GSE104948) |
| **GSE104954** | Human Kidney Biopsy Secondary Comparison (ERCB Tubulointerstitial CKD) | [GEO GSE104954](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104954) | [`data/geo/GSE104954`](data/geo/GSE104954) |
| **GSE278562** | Kidney Organoid Transcriptomics (Hypoxia / Maladaptive Repair) | [GEO GSE278562](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278562) | [`data/geo/GSE278562`](data/geo/GSE278562) |
| **GSE336733** | Kidney Tubuloid Transcriptomics | [GEO GSE336733](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE336733) | [`data/geo/GSE336733`](data/geo/GSE336733) |
| **GSE312980** | 2D vs 3D Kidney Organoid scRNA-seq | [GEO GSE312980](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312980) | [`data/geo/GSE312980`](data/geo/GSE312980) |
| **GSE197272** | Clinical Urinary EV Biomarker Validation (miRNA-seq) | [GEO GSE197272](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197272) | [`data/geo/GSE197272`](data/geo/GSE197272) |

## Re-running in Google Colab

Opening via the Colab badge loads the pre-executed notebook with all embedded tables and plots. To re-execute all cells in Colab against the repository datasets:

```bash
!git lfs install
!git clone https://github.com/shubhamkjha369/EV_2D_vs_3D.git
%cd EV_2D_vs_3D
```
