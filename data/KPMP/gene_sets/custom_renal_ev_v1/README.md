# custom_renal_ev_v1 (Homo sapiens ONLY)

Provenance-tracked custom renal microenvironment & EV gene-set collection derived **programmatically** from:
- MSigDB `v2026.2.Hs` (`H`, `C2:CP` Reactome/WikiPathways, `C5:GO BP/CC`, `C8` Lake Adult Kidney 2023)
- Vesiclepedia `5.1` (*Homo sapiens*, incl. kidney/urine/renal-filtered experiments)
- ExoCarta `6` (*Homo sapiens*, incl. Top-100)

**Key methodological separations:**
1. `EV/EV_Biogenesis_and_Trafficking.gmt` (GO/Reactome ESCRT, MVB, exocytosis, endocytosis) is **strictly separated** from `EV/EV_Cargo_Reference_Vesiclepedia_ExoCarta.gmt` (reported EV cargo observation frequency).
2. Zero hand-typed gene lists; every term is documented in `provenance_manifest.csv` and hashed in `version_and_sha256.json`.
3. **Non-circularity:** These are curated ontology/reference sets, NOT independent validation of datasets used to create them.
