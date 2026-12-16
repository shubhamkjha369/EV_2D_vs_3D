import os
from pathlib import Path
import nbformat as nbf
from nbconvert.preprocessors import ExecutePreprocessor

ROOT_DIR = Path(__file__).resolve().parent.parent
NB_DIR = ROOT_DIR / "notebooks"
os.makedirs(NB_DIR, exist_ok=True)

MASTER_NB_NAME = "Human_AKI_EV_EDA_Missingness_Joining_Concordance.ipynb"

BOOTSTRAP_CODE = """%matplotlib inline
import os
import sys
import glob
import gzip
import json
import datetime
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
import sklearn
import matplotlib
import matplotlib.pyplot as plt
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from IPython.display import display

def _find_project_root(marker: str = "config/analysis_config.json") -> Path:
    for cand in [Path.cwd().resolve(), *Path.cwd().resolve().parents]:
        if (cand / marker).exists():
            return cand
    raise FileNotFoundError(f"Could not locate {marker} from {Path.cwd()}")

PROJECT_ROOT = _find_project_root()
CONFIG_PATH = PROJECT_ROOT / "config" / "analysis_config.json"
with open(CONFIG_PATH, encoding="utf-8") as _f:
    CONFIG = json.load(_f)

DATA_DIR = PROJECT_ROOT / CONFIG["paths"]["data_dir"]
SHARED_DIR = PROJECT_ROOT / CONFIG["paths"]["shared_dir"]
LOGS_DIR = PROJECT_ROOT / CONFIG["paths"]["logs_dir"]
KG_DIR = PROJECT_ROOT / CONFIG["paths"]["kg_dir"]

for _d in [
    LOGS_DIR,
    SHARED_DIR,
    SHARED_DIR / "processed_matrices",
    SHARED_DIR / "sample_metadata",
    SHARED_DIR / "eda_summaries",
    SHARED_DIR / "figures",
    KG_DIR,
]:
    os.makedirs(_d, exist_ok=True)

ANALYSIS_CFG = CONFIG["analysis"]
MARKERS_CFG = CONFIG["markers"]
DATASETS_CFG = CONFIG["datasets"]

RANDOM_SEED = int(ANALYSIS_CFG["random_seed"])
np.random.seed(RANDOM_SEED)

MISEV_CAT1_SURFACE = MARKERS_CFG["misev_cat1_surface"]
MISEV_CAT2_CYTOSOL = MARKERS_CFG["misev_cat2_cytosol"]
MISEV_CAT3_COISOLATED = MARKERS_CFG["misev_cat3_coisolated"]
AKI_MALADAPTIVE_MARKERS = MARKERS_CFG["aki_maladaptive_markers"]

PREVIEW_ROWS = int(ANALYSIS_CFG["preview_rows"])
pd.set_option("display.max_columns", int(ANALYSIS_CFG["preview_max_cols"]))
DATASET_MATRICES = {}
DATASET_FEATURE_SETS = {}
DATASET_SPECIES = {}
DATASET_SUMMARIES = {}
DATASET_DES = {}
print(
    f"Reproducible Environment -> Python={sys.version.split()[0]}, numpy={np.__version__}, "
    f"pandas={pd.__version__}, scipy={scipy.__version__}, sklearn={sklearn.__version__}, "
    f"matplotlib={matplotlib.__version__}, random_seed={RANDOM_SEED}"
)"""


def preview_cells(var_name: str, label: str) -> list:
    return [
        ("md", f"### {label} — Top Rows (`df.head`)"),
        ("code", f"{var_name}.head(PREVIEW_ROWS)"),
        ("md", f"### {label} — Schema & Memory (`df.info()`)"),
        ("code", f"{var_name}.info()"),
        ("md", f"### {label} — Summary Statistics (`df.describe()`)"),
        ("code", f"{var_name}.describe()"),
    ]


def misev_cell(title: str, genes_expr: str, out_var: str) -> list:
    return [
        ("md", title),
        ("code", f"""_upper = {{str(g).strip().upper() for g in ({genes_expr}) if pd.notna(g) and str(g).strip()}}
_c1 = sorted(set(MISEV_CAT1_SURFACE) & _upper)
_c2 = sorted(set(MISEV_CAT2_CYTOSOL) & _upper)
_c3 = sorted(set(MISEV_CAT3_COISOLATED) & _upper)
_aki = sorted(set(AKI_MALADAPTIVE_MARKERS) & _upper)
{out_var} = {{
    "cat1_surface": _c1,
    "cat2_cytosol": _c2,
    "cat3_coisolated": _c3,
    "aki_maladaptive_markers": _aki,
    "n_cat1": len(_c1),
    "n_cat2": len(_c2),
    "n_cat3": len(_c3),
    "n_aki_markers": len(_aki),
}}
print("MISEV2023 & AKI markers:", json.dumps({out_var}, indent=2))"""),
    ]


def diagnostic_cells(
    ds_id: str,
    mat_var: str,
    sgroups_var: str,
    fig_prefix: str,
    title_extra: str,
    case_grp: str = None,
    ctrl_grp: str = None,
    include_pca: bool = True,
) -> list:
    case_arg = repr(case_grp) if case_grp is not None else "None"
    ctrl_arg = repr(ctrl_grp) if ctrl_grp is not None else "None"
    cells = [
        ("md", f"### {ds_id} — Value Distribution Plot"),
        ("code", f"""_m = {mat_var}.apply(pd.to_numeric, errors="coerce")
_all_raw = _m.values.ravel()
_fin = _all_raw[np.isfinite(_all_raw)]
_scale = DATASETS_CFG["{ds_id}"].get("value_scale") or ("log2" if (DATASETS_CFG["{ds_id}"].get("transform") == "log2_x_plus_1" or (_fin.size > 0 and 1.0 < np.max(_fin) < ANALYSIS_CFG["geo_log2_range_cutoff"] and np.min(_fin) >= 0)) else "linear")
_nan_pct = float(np.isnan(_all_raw).mean() * 100)
_zero_pct = float((_fin == 0).sum() / max(_all_raw.size, 1) * 100)
_use_log10 = (_scale == "linear" and _fin.size > 0 and np.min(_fin) >= 0 and np.max(_fin) > ANALYSIS_CFG["linear_log_axis_threshold"])
_vis_m = np.log10(_m + 1.0) if _use_log10 else _m
_vis_fin = _vis_m.values.ravel()
_vis_fin = _vis_fin[np.isfinite(_vis_fin)]
_scale_lbl = "log10(value + 1) [display only; data untransformed]" if _use_log10 else f"{{_scale}} scale (as-is)"

fig, axes = plt.subplots(1, 2, figsize=(13, 4.4))
_cols_show = list(_vis_m.columns)[:ANALYSIS_CFG["boxplot_max_samples"]]
_box_data = [_vis_m[c].values[np.isfinite(_vis_m[c].values)] for c in _cols_show]
axes[0].boxplot(_box_data, showfliers=False)
axes[0].set_title("{ds_id}: Per-Sample Distribution")
axes[0].set_ylabel(_scale_lbl)
axes[0].set_xlabel(f"Showing {{len(_cols_show)}}/{{_vis_m.shape[1]}} samples")
axes[1].hist(_vis_fin, bins=ANALYSIS_CFG["histogram_bins"], color="#4C72B0", edgecolor="white", alpha=0.88)
axes[1].set_title(f"{ds_id}: Global Value Distribution\\n(Zeros={{_zero_pct:.1f}}%, NaNs={{_nan_pct:.1f}}%)")
axes[1].set_xlabel(_scale_lbl)
axes[1].set_ylabel("Feature-Sample Datapoints")
plt.tight_layout()
fig.savefig(str(SHARED_DIR / "figures" / "{fig_prefix}_distribution.png"), dpi=ANALYSIS_CFG["figure_dpi"])
plt.show()
plt.close(fig)"""),
        ("md", f"### {ds_id} — Missingness & Zero-Rate Across Groups (Plot)"),
        ("code", f"""_m = {mat_var}.apply(pd.to_numeric, errors="coerce")
_rows = []
for _col in _m.columns:
    _vals = _m[_col].values
    _nan_pct = float(np.isnan(_vals).mean() * 100)
    _zero_pct = float(((_vals == 0) & np.isfinite(_vals)).sum() / max(len(_vals), 1) * 100)
    _rows.append({{"sample_id": _col, "group": str({sgroups_var}.get(_col, "Unknown")), "nan_pct": _nan_pct, "zero_pct": _zero_pct}})
_df_s = pd.DataFrame(_rows)
grp_miss_{fig_prefix} = _df_s.groupby("group", as_index=False).agg(
    n_samples=("sample_id", "count"),
    mean_nan_pct=("nan_pct", "mean"),
    sd_nan_pct=("nan_pct", "std"),
    mean_zero_pct=("zero_pct", "mean"),
    sd_zero_pct=("zero_pct", "std"),
).fillna(0.0)

fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.3))
_x = np.arange(len(grp_miss_{fig_prefix}))
axes[0].bar(_x, grp_miss_{fig_prefix}["mean_nan_pct"], yerr=grp_miss_{fig_prefix}["sd_nan_pct"], capsize=4, color="#C44E52", alpha=0.85)
axes[0].set_xticks(_x)
axes[0].set_xticklabels(grp_miss_{fig_prefix}["group"], rotation=35, ha="right", fontsize=8)
axes[0].set_ylabel("NaN Missingness (%)")
axes[0].set_title("{ds_id}: NaN Missingness by Group")
axes[1].bar(_x, grp_miss_{fig_prefix}["mean_zero_pct"], yerr=grp_miss_{fig_prefix}["sd_zero_pct"], capsize=4, color="#55A868", alpha=0.85)
axes[1].set_xticks(_x)
axes[1].set_xticklabels(grp_miss_{fig_prefix}["group"], rotation=35, ha="right", fontsize=8)
axes[1].set_ylabel("Zero-Value Rate (%)")
axes[1].set_title("{ds_id}: Zero-Value Rate by Group")
plt.tight_layout()
fig.savefig(str(SHARED_DIR / "figures" / "{fig_prefix}_group_missingness.png"), dpi=ANALYSIS_CFG["figure_dpi"])
plt.show()
plt.close(fig)

_valid_grps = [_g["nan_pct"].values for _, _g in _df_s.groupby("group") if len(_g) >= 2]
if len(_valid_grps) >= 2:
    try:
        _, _p_nan = stats.kruskal(*_valid_grps)
        print(f"{ds_id} group NaN% Kruskal-Wallis p={{_p_nan:.4g}}")
    except ValueError:
        pass"""),
        ("md", f"### {ds_id} — Missingness & Zero-Rate Across Groups (Table)"),
        ("code", f"""grp_miss_{fig_prefix}"""),
        ("md", f"### {ds_id} — Missingness vs Low Abundance (MNAR) & Condition-Specific Detection"),
        ("code", f"""_m = {mat_var}.apply(pd.to_numeric, errors="coerce")
_nan_rate = _m.isna().mean(axis=1) * 100
_zero_rate = ((_m == 0) & _m.notna()).mean(axis=1) * 100
_use_zero = bool(_nan_rate.max() == 0.0 and _zero_rate.max() > 0.0)
_miss_metric = _zero_rate if _use_zero else _nan_rate
_metric_lbl = "Zero Rate (%)" if _use_zero else "NaN Missingness (%)"
_obs_mask = (_m > 0) if _use_zero else _m.notna()
_mean_abund = _m.where(_obs_mask).mean(axis=1, skipna=True)
_fin_mask = np.isfinite(_mean_abund.values) & np.isfinite(_miss_metric.values)

_rho, _p_rho = (np.nan, np.nan)
if _fin_mask.sum() >= 5 and np.std(_miss_metric.values[_fin_mask]) > 0:
    _rho, _p_rho = stats.spearmanr(_mean_abund.values[_fin_mask], _miss_metric.values[_fin_mask])

_grp_series = pd.Series({{c: str({sgroups_var}.get(c, "Unknown")) for c in _m.columns}})
_case_g, _ctrl_g = {case_arg}, {ctrl_arg}
if _case_g and _ctrl_g and _case_g in _grp_series.values and _ctrl_g in _grp_series.values:
    _g1_lbl, _g2_lbl = _case_g, _ctrl_g
else:
    _top2 = _grp_series.value_counts().index.tolist()[:2]
    _g1_lbl, _g2_lbl = (_top2[0], _top2[1]) if len(_top2) == 2 else (_top2[0], _top2[0])

_c1 = _grp_series[_grp_series == _g1_lbl].index.tolist()
_c2 = _grp_series[_grp_series == _g2_lbl].index.tolist()
_det1, _det2 = _obs_mask[_c1].any(axis=1), _obs_mask[_c2].any(axis=1)
_det_counts = {{
    "Shared": int((_det1 & _det2).sum()),
    f"{{_g1_lbl}}_only": int((_det1 & ~_det2).sum()),
    f"{{_g2_lbl}}_only": int((~_det1 & _det2).sum()),
    "Undetected": int((~_det1 & ~_det2).sum()),
}}

fig, axes = plt.subplots(1, 2, figsize=(13, 4.4))
_log10_vis = (_fin_mask.any() and np.min(_mean_abund.values[_fin_mask]) >= 0 and np.max(_mean_abund.values[_fin_mask]) > ANALYSIS_CFG["linear_log_axis_threshold"])
_x_plot = np.log10(_mean_abund.values[_fin_mask] + 1.0) if _log10_vis else _mean_abund.values[_fin_mask]
axes[0].scatter(_x_plot, _miss_metric.values[_fin_mask], s=8, alpha=0.35, color="#4C72B0")
axes[0].set_xlabel("Mean Observed Abundance" + (" [log10(x+1) display]" if _log10_vis else ""))
axes[0].set_ylabel(_metric_lbl)
_rho_txt = f"Spearman rho={{_rho:.3f}}, p={{_p_rho:.2e}}" if np.isfinite(_rho) else "No missingness variance"
axes[0].set_title(f"{ds_id}: Low-Abundance vs {{_metric_lbl}}\\n({{_rho_txt}})")
axes[1].bar(list(_det_counts.keys()), list(_det_counts.values()), color=["#4C72B0", "#DD8452", "#55A868", "#8C8C8C"])
axes[1].set_ylabel("Number of Features")
axes[1].set_title(f"{ds_id}: Condition-Specific Detection\\n({{_g1_lbl}} vs {{_g2_lbl}})")
axes[1].tick_params(axis="x", rotation=20)
plt.tight_layout()
fig.savefig(str(SHARED_DIR / "figures" / "{fig_prefix}_missingness_mechanism.png"), dpi=ANALYSIS_CFG["figure_dpi"])
plt.show()
plt.close(fig)

_mnar_flag = bool(np.isfinite(_rho) and _rho < ANALYSIS_CFG["mnar_rho_threshold"] and _p_rho < ANALYSIS_CFG["fdr_threshold"])
print(f"{ds_id} Missingness Mechanism ({{_metric_lbl}}): {{_rho_txt}} -> Low-abundance MNAR={{_mnar_flag}}; Condition-specific={{_det_counts}}")"""),
    ]
    if include_pca:
        cells.extend([
            ("md", f"### {ds_id} — PCA Plot"),
            ("code", f"""_m = {mat_var}.apply(pd.to_numeric, errors="coerce").copy()
_m = _m.loc[_m.isna().mean(axis=1) <= ANALYSIS_CFG["pca_max_missingness"]]
_pca_df, _var_ratio = None, None
if _m.shape[0] >= 3 and _m.shape[1] >= 3:
    _medians = _m.median(axis=1, skipna=True)
    _valid = _medians.notna()
    _m = _m.loc[_valid]
    if _m.shape[0] >= 3:
        _m = _m.T.fillna(_medians.loc[_valid]).T
        _X = StandardScaler().fit_transform(_m.T.values)
        _n_comp = min(ANALYSIS_CFG["pca_n_components"], _X.shape[0], _X.shape[1])
        _pca = PCA(n_components=_n_comp, random_state=ANALYSIS_CFG["random_seed"])
        _coords = _pca.fit_transform(_X)
        _pca_df = pd.DataFrame(_coords, index=_m.columns, columns=[f"PC{{i+1}}" for i in range(_n_comp)])
        _var_ratio = _pca.explained_variance_ratio_

fig, ax = plt.subplots(figsize=(6.2, 4.6))
if _pca_df is not None and "PC1" in _pca_df.columns and "PC2" in _pca_df.columns:
    _groups = [{sgroups_var}.get(s, "Unknown") for s in _pca_df.index]
    _uniq = sorted(set(_groups))
    _cmap = plt.cm.tab10(np.linspace(0, 1, max(len(_uniq), 1)))
    for _gi, _g in enumerate(_uniq):
        _mask = [x == _g for x in _groups]
        ax.scatter(_pca_df.loc[_mask, "PC1"], _pca_df.loc[_mask, "PC2"], label=str(_g)[:22], color=_cmap[_gi], s=55, alpha=0.85)
    ax.set_xlabel(f"PC1 ({{_var_ratio[0]*100:.1f}}%)")
    ax.set_ylabel(f"PC2 ({{_var_ratio[1]*100:.1f}}%)")
    ax.set_title("{ds_id}: PCA {title_extra}")
    if len(_uniq) <= 12:
        ax.legend(fontsize=7, loc="best")
else:
    ax.text(0.5, 0.5, "Insufficient samples/features for PCA", ha="center", va="center")
    ax.set_title("{ds_id}: PCA N/A")
plt.tight_layout()
fig.savefig(str(SHARED_DIR / "figures" / "{fig_prefix}_PCA.png"), dpi=ANALYSIS_CFG["figure_dpi"])
plt.show()
plt.close(fig)"""),
        ])
    return cells


def de_cell(title: str, ds_id: str, mat_var: str, g1_expr: str, g2_expr: str, feat_expr: str = "None", out_var: str = "de", cols_show: str = '["feature", "log2FC", "pvalue", "FDR"]') -> list:
    return [
        ("md", title),
        ("code", f"""_fdr_thr = ANALYSIS_CFG["fdr_threshold"]
_top_n = ANALYSIS_CFG["top_de_display"]
_min_rep = ANALYSIS_CFG["min_group_replicates_for_de"]
_g1 = {g1_expr}
_g2 = {g2_expr}
_feat_names = {feat_expr}
_m = {mat_var}[_g1 + _g2]
_all_v = _m.values.ravel()
_fin_v = _all_v[np.isfinite(_all_v)]
_vscale = DATASETS_CFG["{ds_id}"].get("value_scale") or ("log2" if (DATASETS_CFG["{ds_id}"].get("transform") == "log2_x_plus_1" or (_fin_v.size > 0 and 1.0 < np.max(_fin_v) < ANALYSIS_CFG["geo_log2_range_cutoff"] and np.min(_fin_v) >= 0)) else "linear")
_eps = ANALYSIS_CFG["nsaf_pseudocount"] if (_fin_v.size > 0 and np.max(_fin_v) <= 1.0) else ANALYSIS_CFG["log2_pseudocount"]

_de_rows = []
for _idx in _m.index:
    _v1 = pd.to_numeric(_m.loc[_idx, _g1], errors="coerce").values.astype(float)
    _v2 = pd.to_numeric(_m.loc[_idx, _g2], errors="coerce").values.astype(float)
    _n1, _n2 = int(np.isfinite(_v1).sum()), int(np.isfinite(_v2).sum())
    if _n1 < _min_rep or _n2 < _min_rep:
        continue
    _m1, _m2 = float(np.nanmean(_v1)), float(np.nanmean(_v2))
    _lfc = (_m1 - _m2) if _vscale == "log2" else float(np.log2((max(_m1, 0.0) + _eps) / (max(_m2, 0.0) + _eps)))
    _tstat, _pval = stats.ttest_ind(_v1, _v2, equal_var=False, nan_policy="omit")
    if np.isnan(_pval):
        continue
    _feat = _feat_names.loc[_idx] if _feat_names is not None and _idx in _feat_names.index else _idx
    _de_rows.append({{"feature": str(_feat), "id": str(_idx), "log2FC": _lfc, "t_stat": float(_tstat), "pvalue": float(_pval), "n1": _n1, "n2": _n2}})

{out_var} = pd.DataFrame(_de_rows)
if not {out_var}.empty:
    {out_var} = {out_var}.sort_values("pvalue").reset_index(drop=True)
    _n = len({out_var})
    _ranks = np.arange(1, _n + 1)
    {out_var}["FDR"] = np.clip(np.minimum.accumulate(({out_var}["pvalue"].values * _n / _ranks)[::-1])[::-1], 0, 1)

print(f"{ds_id} DE: tested={{len({out_var})}}, FDR<{{_fdr_thr}}={{({out_var}['FDR'] < _fdr_thr).sum() if not {out_var}.empty else 0}}")
if not {out_var}.empty:
    display({out_var}.head(_top_n)[{cols_show}])"""),
    ]


def export_cell(title: str, ds_id: str, summary_expr: str, matrix_expr: str = "None", meta_expr: str = "None", de_expr: str = "None") -> list:
    return [
        ("md", title),
        ("code", f"""_ds_cfg = DATASETS_CFG.get("{ds_id}", {{}})
_summary = {summary_expr}
_summary["dataset_id"] = "{ds_id}"
_summary["compartment"] = _ds_cfg.get("compartment", "")
_summary.setdefault("species", _ds_cfg.get("species", "Homo sapiens"))
with open(SHARED_DIR / "eda_summaries" / "{ds_id}_summary.json", "w", encoding="utf-8") as _f:
    json.dump(_summary, _f, indent=2)
_mat_exp = {matrix_expr}
if _mat_exp is not None:
    _mat_exp.to_csv(SHARED_DIR / "processed_matrices" / "{ds_id}_matrix.csv.gz", compression="gzip")
_meta_exp = {meta_expr}
if _meta_exp is not None:
    _meta_exp.to_csv(SHARED_DIR / "sample_metadata" / "{ds_id}_metadata.csv", index=False)
_de_exp = {de_expr}
if _de_exp is not None and not _de_exp.empty:
    _de_exp.to_csv(SHARED_DIR / "eda_summaries" / "{ds_id}_de_results.csv", index=False)
DATASET_SUMMARIES["{ds_id}"] = _summary
DATASET_DES["{ds_id}"] = _de_exp.copy() if (_de_exp is not None and not _de_exp.empty) else pd.DataFrame()
with open(LOGS_DIR / "eda_pipeline.jsonl", "a", encoding="utf-8") as _lf:
    _lf.write(json.dumps({{
        "timestamp": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "stage": "EDA",
        "dataset": "{ds_id}",
        "status": "COMPLETED",
        "metrics": _summary,
        "notes": f"Compartment={{_summary['compartment']}}",
    }}) + "\\n")
print("Exported harmonized summary & artifacts for {ds_id}.")"""),
    ]


def make_nb(filename: str, cells_spec: list) -> Path:
    nb = nbf.v4.new_notebook()
    nb["cells"] = [
        nbf.v4.new_markdown_cell(src) if ctype == "md" else nbf.v4.new_code_cell(src)
        for ctype, src in cells_spec
    ]
    nb["metadata"]["kernelspec"] = {
        "display_name": "Python 3",
        "language": "python",
        "name": "python3",
    }
    path = NB_DIR / filename
    with open(path, "w", encoding="utf-8") as f:
        nbf.write(nb, f)
    return path


def exec_nb(path: Path, timeout: int = 600):
    with open(path, encoding="utf-8") as f:
        nb = nbf.read(f, as_version=4)
    ep = ExecutePreprocessor(timeout=timeout, kernel_name="python3")
    ep.preprocess(nb, {"metadata": {"path": str(NB_DIR)}})
    with open(path, "w", encoding="utf-8") as f:
        nbf.write(nb, f)
    print(f"EXECUTED OK (cwd=notebooks/): {path.name}", flush=True)


def build_all() -> list:
    cells = [
        ("md", "# Human AKI & Urinary EV Multi-Omics: Complete EDA, Missingness, Dataset Joining & Cross-Data Concordance\n"
               "- **Scope:** All 17 **human (`Homo sapiens`)** AKI, CKD (secondary comparison), kidney organoid, secretome, tubular EV, and clinical urinary EV datasets.\n"
               "- **Zero/NaN Policy:** `0` datapoints are preserved as `0.0` (never turned into `NaN`), no rows are dropped with `dropna`, and already-normalized datasets are left untransformed (`log2(X+1)` only on raw counts/area).\n"
               "- **Modularity:** Every dataset load, `head(5)`/`info()`/`describe()`, MISEV audit, distribution plot, group missingness plot/table, MNAR check, PCA, DE test, dataset joining test, and cross-data concordance figure runs its complete inline code in its own dedicated cell."),
        ("code", BOOTSTRAP_CODE),

        # =====================================================================
        # 1. PXD040812
        # =====================================================================
        ("md", "---\n## 1. PXD040812 — Whole 3D Kidney Organoid Proteomics (TNFα Injury)"),
        ("code", """cfg_01 = DATASETS_CFG["PXD040812"]
ds_dir_01 = DATA_DIR / cfg_01["subdir"]
df_long_01 = pd.read_csv(
    ds_dir_01 / cfg_01["quant_file"], sep="\\t",
    usecols=["R.Condition", "R.FileName", "R.Replicate", "PG.Genes", "PG.ProteinAccessions", "PG.Quantity"]
)
df_sdrf_01 = pd.read_csv(ds_dir_01 / cfg_01["sdrf_file"], sep="\\t")
_org01 = df_sdrf_01["characteristics[organism]"].loc[df_sdrf_01["characteristics[organism]"].notna()] if "characteristics[organism]" in df_sdrf_01.columns else pd.Series([cfg_01["species"]])
species_01 = str(_org01.iloc[0]) if len(_org01) > 0 else cfg_01["species"]
DATASET_SPECIES["PXD040812"] = species_01

gene_map_01 = df_long_01.groupby("PG.ProteinAccessions")["PG.Genes"].first()
mat_01_raw = df_long_01.pivot_table(index="PG.ProteinAccessions", columns="R.FileName", values="PG.Quantity", aggfunc="first")
mat_01 = np.log2(mat_01_raw + ANALYSIS_CFG["log2_pseudocount"]) if cfg_01.get("transform", "none") == "log2_x_plus_1" else mat_01_raw

meta_01 = df_long_01[["R.FileName", "R.Condition", "R.Replicate"]].drop_duplicates().sort_values("R.FileName").reset_index(drop=True)
meta_01[["organoid_line", "timepoint", "treatment"]] = meta_01["R.Condition"].str.extract(r"^([^-]+)-([^-]+)-(.+)$")
sgroups_01 = dict(zip(meta_01["R.FileName"], meta_01["timepoint"] + "_" + meta_01["treatment"]))
grp_sizes_01 = meta_01.groupby(["organoid_line", "timepoint", "treatment"]).size()

_m01g = mat_01.copy()
_m01g.insert(0, "gene_symbol", gene_map_01.reindex(_m01g.index).values)
DATASET_MATRICES["PXD040812"] = _m01g
DATASET_FEATURE_SETS["PXD040812"] = set(gene_map_01.loc[gene_map_01.notna()].astype(str).str.split(";").str[0].str.strip().str.upper()) - {"", "NAN"}

print(f"PXD040812 shape={mat_01.shape}, species={species_01}, min/max rep={int(grp_sizes_01.min())}/{int(grp_sizes_01.max())}, NaN%={mat_01.isna().mean().mean()*100:.3f}, Zero%={((mat_01==0)&mat_01.notna()).mean().mean()*100:.3f}")"""),
        *preview_cells("df_long_01", "PXD040812 Raw Spectronaut Long Export"),
        *preview_cells("mat_01", "PXD040812 Protein Matrix (PG.Quantity)"),
        *misev_cell("### PXD040812 — MISEV2023 & AKI Markers", 'gene_map_01.loc[gene_map_01.notna()].astype(str).str.split(";").explode()', out_var="misev_01"),
        *diagnostic_cells("PXD040812", "mat_01", "sgroups_01", "01_PXD040812", "(Organoid TNFa)", case_grp="48h_TNFa-50", ctrl_grp="48h_Ctrl"),
        *de_cell(
            "### PXD040812 — Differential Expression (48h TNFa-50 vs Ctrl)",
            "PXD040812", "mat_01",
            'meta_01[(meta_01["timepoint"] == DATASETS_CFG["PXD040812"]["de_contrast"]["timepoint"]) & (meta_01["treatment"] == DATASETS_CFG["PXD040812"]["de_contrast"]["case"])]["R.FileName"].tolist()',
            'meta_01[(meta_01["timepoint"] == DATASETS_CFG["PXD040812"]["de_contrast"]["timepoint"]) & (meta_01["treatment"] == DATASETS_CFG["PXD040812"]["de_contrast"]["control"])]["R.FileName"].tolist()',
            feat_expr="gene_map_01", out_var="de_01", cols_show='["feature", "id", "log2FC", "pvalue", "FDR"]'
        ),
        *export_cell(
            "### PXD040812 — Export Summary", "PXD040812",
            """{"species": species_01, "n_features": int(mat_01.shape[0]), "n_genes": int(len(DATASET_FEATURE_SETS["PXD040812"])),
 "n_samples": int(mat_01.shape[1]), "n_bio_replicates_per_group": int(grp_sizes_01.min()),
 "n_conditions": int(meta_01["R.Condition"].nunique()),
 "missing_pct": round(float(mat_01.isna().mean().mean() * 100), 3),
 "de_fdr05": int((de_01["FDR"] < ANALYSIS_CFG["fdr_threshold"]).sum()), "misev": misev_01,
 "statistical_feasibility": f"{'HIGH' if int(grp_sizes_01.min()) >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (n={int(grp_sizes_01.min())} per line/dose/time; {meta_01['organoid_line'].nunique()} organoid lines)"}""",
            matrix_expr='_m01g', meta_expr="meta_01", de_expr="de_01"
        ),

        # =====================================================================
        # 2. PXD029718 & PXD029696
        # =====================================================================
        ("md", "---\n## 2. PXD029718 — Whole Organoid Cell Proteomics (Paired TNFα Injury)"),
        ("code", """cfg_02a = DATASETS_CFG["PXD029718"]
df_02a = pd.read_csv(DATA_DIR / cfg_02a["subdir"] / cfg_02a["pg_file"], sep="\\t", low_memory=False)
for _col in ["Only identified by site", "Reverse", "Potential contaminant"]:
    if _col in df_02a.columns: df_02a = df_02a[df_02a[_col].isna() | (df_02a[_col] != "+")]
df_02a = df_02a.copy()
df_02a["uid"] = df_02a["Majority protein IDs"].fillna(df_02a["id"].astype(str)).astype(str).str.split(";").str[0]
df_02a["gene_symbol"] = df_02a["Gene names"].fillna("").astype(str).str.split(";").str[0]
df_02a = df_02a.drop_duplicates(subset=["uid"]).set_index("uid")
_lfq02a = [c for c in df_02a.columns if c.startswith("LFQ intensity ")]
mat_02a_raw = df_02a[_lfq02a].apply(pd.to_numeric, errors="coerce")
mat_02a_raw.columns = [c.replace("LFQ intensity ", "") for c in mat_02a_raw.columns]
mat_02a = np.log2(mat_02a_raw + ANALYSIS_CFG["log2_pseudocount"]) if cfg_02a.get("transform", "none") == "log2_x_plus_1" else mat_02a_raw

meta_02a = pd.DataFrame({"sample_id": list(mat_02a.columns)})
meta_02a["timepoint"] = meta_02a["sample_id"].str.extract(r"^(\\d+h)_")
meta_02a["treatment"] = meta_02a["sample_id"].str.extract(r"_([^_-]+)-")
meta_02a["group"] = meta_02a["timepoint"] + "_" + meta_02a["treatment"]
sgroups_02a = dict(zip(meta_02a["sample_id"], meta_02a["group"]))
min_rep_02a = int(meta_02a.groupby("group").size().min())
DATASET_SPECIES["PXD029718"] = cfg_02a["species"]
_m02ag = mat_02a.assign(gene_symbol=df_02a["gene_symbol"].reindex(mat_02a.index).values)[["gene_symbol", *mat_02a.columns]]
DATASET_MATRICES["PXD029718"] = _m02ag
DATASET_FEATURE_SETS["PXD029718"] = set(df_02a["gene_symbol"].astype(str).str.strip().str.upper()) - {"", "NAN"}
print(f"PXD029718 shape={mat_02a.shape}, min_rep={min_rep_02a}, NaN%={mat_02a.isna().mean().mean()*100:.2f}, Zero%={((mat_02a==0)&mat_02a.notna()).mean().mean()*100:.2f}")"""),
        *preview_cells("mat_02a", "PXD029718 Organoid Cells (LFQ Intensity)"),
        *misev_cell("### PXD029718 — MISEV2023 & AKI Markers", 'df_02a["gene_symbol"]', out_var="misev_02a"),
        *diagnostic_cells("PXD029718", "mat_02a", "sgroups_02a", "02a_PXD029718", "(Organoid Cells)", case_grp="48h_TNFa", ctrl_grp="48h_VC"),
        *de_cell(
            "### PXD029718 — Differential Expression (48h TNFa vs VC)", "PXD029718", "mat_02a",
            '[c for c in mat_02a.columns if DATASETS_CFG["PXD029718"]["de_contrast"]["case_substr"] in c]',
            '[c for c in mat_02a.columns if DATASETS_CFG["PXD029718"]["de_contrast"]["ctrl_substr"] in c]',
            feat_expr='df_02a["gene_symbol"]', out_var="de_02a"
        ),
        *export_cell(
            "### PXD029718 — Export Summary", "PXD029718",
            """{"species": cfg_02a["species"], "n_features": int(mat_02a.shape[0]), "n_samples": int(mat_02a.shape[1]),
 "n_bio_replicates_per_group": min_rep_02a, "missing_pct": round(float(mat_02a.isna().mean().mean()*100), 2),
 "de_fdr05": int((de_02a["FDR"] < ANALYSIS_CFG["fdr_threshold"]).sum()), "misev": misev_02a,
 "statistical_feasibility": f"{'HIGH' if min_rep_02a >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (n={min_rep_02a} per group across conditions)"}""",
            matrix_expr="_m02ag", meta_expr="meta_02a", de_expr="de_02a"
        ),

        ("md", "---\n## 3. PXD029696 — Organoid Secretome / Supernatant Proteomics"),
        ("code", """cfg_02b = DATASETS_CFG["PXD029696"]
df_02b = pd.read_csv(DATA_DIR / cfg_02b["subdir"] / cfg_02b["pg_file"], sep="\\t", low_memory=False)
for _col in ["Only identified by site", "Reverse", "Potential contaminant"]:
    if _col in df_02b.columns: df_02b = df_02b[df_02b[_col].isna() | (df_02b[_col] != "+")]
df_02b = df_02b.copy()
df_02b["uid"] = df_02b["Majority protein IDs"].fillna(df_02b["id"].astype(str)).astype(str).str.split(";").str[0]
df_02b["gene_symbol"] = df_02b["Gene names"].fillna("").astype(str).str.split(";").str[0]
df_02b = df_02b.drop_duplicates(subset=["uid"]).set_index("uid")
_lfq02b = [c for c in df_02b.columns if c.startswith("LFQ intensity ")]
mat_02b_raw = df_02b[_lfq02b].apply(pd.to_numeric, errors="coerce")
mat_02b_raw.columns = [c.replace("LFQ intensity ", "") for c in mat_02b_raw.columns]
mat_02b = np.log2(mat_02b_raw + ANALYSIS_CFG["log2_pseudocount"]) if cfg_02b.get("transform", "none") == "log2_x_plus_1" else mat_02b_raw

meta_02b = pd.DataFrame({"sample_id": list(mat_02b.columns)})
meta_02b["group"] = np.where(meta_02b["sample_id"].str.startswith("Media"), "Media_Blank",
                    np.where(meta_02b["sample_id"].str.contains("24h_TNFa"), "S_24h_TNFa",
                    np.where(meta_02b["sample_id"].str.contains("24h_VC"), "S_24h_VC",
                    np.where(meta_02b["sample_id"].str.contains("48h_TNFa"), "S_48h_TNFa",
                    np.where(meta_02b["sample_id"].str.contains("48h_VC"), "S_48h_VC", "Baseline_D25_D29")))))
sgroups_02b = dict(zip(meta_02b["sample_id"], meta_02b["group"]))
DATASET_SPECIES["PXD029696"] = cfg_02b["species"]
_m02bg = mat_02b.assign(gene_symbol=df_02b["gene_symbol"].reindex(mat_02b.index).values)[["gene_symbol", *mat_02b.columns]]
DATASET_MATRICES["PXD029696"] = _m02bg
DATASET_FEATURE_SETS["PXD029696"] = set(df_02b["gene_symbol"].astype(str).str.strip().str.upper()) - {"", "NAN"}
print(f"PXD029696 shape={mat_02b.shape}, NaN%={mat_02b.isna().mean().mean()*100:.2f}, Zero%={((mat_02b==0)&mat_02b.notna()).mean().mean()*100:.2f}")"""),
        *preview_cells("mat_02b", "PXD029696 Organoid Secretome (LFQ Intensity)"),
        *misev_cell("### PXD029696 — MISEV2023 & AKI Markers", 'df_02b["gene_symbol"]', out_var="misev_02b"),
        *diagnostic_cells("PXD029696", "mat_02b", "sgroups_02b", "02b_PXD029696", "(Organoid Secretome)", case_grp="S_48h_TNFa", ctrl_grp="S_48h_VC"),
        *de_cell(
            "### PXD029696 — Differential Expression (S_48h TNFa vs VC)", "PXD029696", "mat_02b",
            'meta_02b[meta_02b["group"] == DATASETS_CFG["PXD029696"]["de_contrast"]["case_group"]]["sample_id"].tolist()',
            'meta_02b[meta_02b["group"] == DATASETS_CFG["PXD029696"]["de_contrast"]["ctrl_group"]]["sample_id"].tolist()',
            feat_expr='df_02b["gene_symbol"]', out_var="de_02b"
        ),
        *export_cell(
            "### PXD029696 — Export Summary", "PXD029696",
            """{"species": cfg_02b["species"], "n_features": int(mat_02b.shape[0]), "n_samples": int(mat_02b.shape[1]),
 "n_bio_replicates_per_group": int((meta_02b["group"] == cfg_02b["de_contrast"]["case_group"]).sum()),
 "missing_pct": round(float(mat_02b.isna().mean().mean()*100), 2),
 "de_fdr05": int((de_02b["FDR"] < ANALYSIS_CFG["fdr_threshold"]).sum()) if not de_02b.empty else 0, "misev": misev_02b,
 "statistical_feasibility": f"{'HIGH' if (meta_02b['group'] == cfg_02b['de_contrast']['case_group']).sum() >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (n={(meta_02b['group'] == cfg_02b['de_contrast']['case_group']).sum()}/{(meta_02b['group'] == cfg_02b['de_contrast']['ctrl_group']).sum()} TNFa/VC + media blanks)"}""",
            matrix_expr="_m02bg", meta_expr="meta_02b", de_expr="de_02b"
        ),

        # =====================================================================
        # 4. PXD027142, PXD025838, PXD057360
        # =====================================================================
        ("md", "---\n## 4. PXD027142, PXD025838 & PXD057360 — Kidney Tubuloid EVs & Organoid Baselines\n### Part A: PXD027142"),
        ("code", """cfg_03a = DATASETS_CFG["PXD027142"]
df_03a = pd.read_csv(DATA_DIR / cfg_03a["subdir"] / cfg_03a["pg_exp1"], sep="\\t", low_memory=False)
for _col in ["Only identified by site", "Reverse", "Potential contaminant"]:
    if _col in df_03a.columns: df_03a = df_03a[df_03a[_col].isna() | (df_03a[_col] != "+")]
df_03a = df_03a.copy()
df_03a["uid"] = df_03a["Majority protein IDs"].astype(str).str.split(";").str[0]
df_03a["gene_symbol"] = df_03a["Gene names"].fillna("").astype(str).str.split(";").str[0]
df_03a = df_03a.drop_duplicates(subset=["uid"]).set_index("uid")
_lfq03a = [c for c in df_03a.columns if c.startswith("LFQ intensity ")]
mat_03a_raw = df_03a[_lfq03a].apply(pd.to_numeric, errors="coerce")
mat_03a_raw.columns = [c.replace("LFQ intensity ", "") for c in mat_03a_raw.columns]
mat_03a = np.log2(mat_03a_raw + ANALYSIS_CFG["log2_pseudocount"]) if cfg_03a.get("transform", "none") == "log2_x_plus_1" else mat_03a_raw
meta_03a = pd.DataFrame({"sample_id": list(mat_03a.columns), "group": [c.split("_")[0] for c in mat_03a.columns]})
sgroups_03a = dict(zip(meta_03a["sample_id"], meta_03a["group"]))
DATASET_SPECIES["PXD027142"] = cfg_03a["species"]
_m03ag = mat_03a.assign(gene_symbol=df_03a["gene_symbol"].reindex(mat_03a.index).values)[["gene_symbol", *mat_03a.columns]]
DATASET_MATRICES["PXD027142"] = _m03ag
DATASET_FEATURE_SETS["PXD027142"] = set(df_03a["gene_symbol"].astype(str).str.strip().str.upper()) - {"", "NAN"}
print(f"PXD027142 shape={mat_03a.shape}, groups={meta_03a['group'].value_counts().to_dict()}")"""),
        *preview_cells("mat_03a", "PXD027142 Tubuloid EV Exp1 (LFQ Intensity)"),
        *misev_cell("### PXD027142 — MISEV2023 & AKI Markers", 'df_03a["gene_symbol"]', out_var="misev_03a"),
        *diagnostic_cells("PXD027142", "mat_03a", "sgroups_03a", "03a_PXD027142", "(Tubuloid & RPTEC EVs)", case_grp="EV", ctrl_grp="CTRL"),
        *de_cell(
            "### PXD027142 — Differential Expression (EV vs CTRL)", "PXD027142", "mat_03a",
            'meta_03a[meta_03a["group"] == DATASETS_CFG["PXD027142"]["de_contrast"]["case_group"]]["sample_id"].tolist()',
            'meta_03a[meta_03a["group"] == DATASETS_CFG["PXD027142"]["de_contrast"]["ctrl_group"]]["sample_id"].tolist()',
            feat_expr='df_03a["gene_symbol"]', out_var="de_03a"
        ),
        *export_cell(
            "### PXD027142 — Export Summary", "PXD027142",
            """{"species": cfg_03a["species"], "n_features": int(mat_03a.shape[0]), "n_samples": int(mat_03a.shape[1]),
 "groups": meta_03a["group"].value_counts().to_dict(), "missing_pct": round(float(mat_03a.isna().mean().mean()*100), 2),
 "de_ev_vs_ctrl_fdr05": int((de_03a["FDR"] < ANALYSIS_CFG["fdr_threshold"]).sum()), "misev": misev_03a,
 "statistical_feasibility": f"{'HIGH' if min(meta_03a['group'].value_counts()) >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (groups={meta_03a['group'].value_counts().to_dict()})"}""",
            matrix_expr="_m03ag", meta_expr="meta_03a", de_expr="de_03a"
        ),

        ("md", "### Part B: PXD025838 — Kidney Organoid Developmental Baseline (Using `Gene Symbol` Column)"),
        ("code", """cfg_03b = DATASETS_CFG["PXD025838"]
df_03b = pd.read_excel(DATA_DIR / cfg_03b["subdir"] / cfg_03b["cell_file"], sheet_name="Proteins")
_os03b = df_03b["Description"].astype(str).str.extract(r"OS=([^\\]]+?)(?:\\s+OX=|\\]|$)")[0].loc[lambda s: s.notna()]
species_03b = str(_os03b.iloc[0]).strip() if len(_os03b) > 0 else "Unknown"
df_03b["gene_symbol"] = df_03b["Gene Symbol"].fillna("").astype(str).str.split(";").str[0].str.strip()
_ab03b = [c for c in df_03b.columns if str(c).startswith("Abundances (Normalized):")]
mat_03b_raw = df_03b[_ab03b].apply(pd.to_numeric, errors="coerce")
mat_03b = np.log2(mat_03b_raw + ANALYSIS_CFG["log2_pseudocount"]) if cfg_03b.get("transform", "none") == "log2_x_plus_1" else mat_03b_raw
mat_03b.index = df_03b["Accession"].astype(str)
mat_03b = mat_03b[~mat_03b.index.duplicated(keep="first")]
meta_03b = pd.DataFrame({"sample_id": _ab03b, "group": [c.split(",")[-1].strip() for c in _ab03b]})
sgroups_03b = dict(zip(meta_03b["sample_id"], meta_03b["group"]))
DATASET_SPECIES["PXD025838"] = species_03b
_gmap_03b = df_03b.drop_duplicates(subset=["Accession"]).set_index("Accession")["gene_symbol"]
_m03bg = mat_03b.assign(gene_symbol=_gmap_03b.reindex(mat_03b.index).values)[["gene_symbol", *mat_03b.columns]]
DATASET_MATRICES["PXD025838"] = _m03bg
DATASET_FEATURE_SETS["PXD025838"] = set(df_03b["gene_symbol"].astype(str).str.upper()) - {"", "NAN"}
print(f"PXD025838 Cell shape={mat_03b.shape}, unique Gene Symbols={len(DATASET_FEATURE_SETS['PXD025838'])}, NaN%={mat_03b.isna().mean().mean()*100:.2f}")"""),
        *preview_cells("mat_03b", "PXD025838 Organoid Cell Baseline (Normalized Abundances)"),
        *misev_cell("### PXD025838 — MISEV2023 & AKI Markers", 'df_03b["gene_symbol"]', out_var="misev_03b"),
        *diagnostic_cells("PXD025838", "mat_03b", "sgroups_03b", "03b_PXD025838", "(Organoid Baseline)"),
        *export_cell(
            "### PXD025838 — Export Summary", "PXD025838",
            """{"species": species_03b, "n_features": int(mat_03b.shape[0]), "n_genes": int(len(DATASET_FEATURE_SETS["PXD025838"])),
 "n_samples": int(mat_03b.shape[1]), "groups": meta_03b["group"].value_counts().to_dict(),
 "missing_pct": round(float(mat_03b.isna().mean().mean()*100), 2), "misev": misev_03b,
 "statistical_feasibility": f"{'HIGH' if min(meta_03b['group'].value_counts()) >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (groups={meta_03b['group'].value_counts().to_dict()})"}""",
            matrix_expr="_m03bg", meta_expr="meta_03b"
        ),

        ("md", "### Part C: PXD057360 — Kidney Organoid Extended Culture (d38 vs d22 DEPs)"),
        ("code", """cfg_03c = DATASETS_CFG["PXD057360"]
df_03c = pd.read_csv(DATA_DIR / cfg_03c["subdir"] / cfg_03c["d38_file"], sep="\\t", low_memory=False)
_inten03c = [c for c in df_03c.columns if c.startswith("LFQ intensity ")] or [c for c in df_03c.columns if "_R" in c]
mat_03c = df_03c[_inten03c].apply(pd.to_numeric, errors="coerce") if _inten03c else df_03c.select_dtypes(include=[np.number])
sgroups_03c = {c: ("d38" if "d38" in str(c) else ("d22" if "d22" in str(c) else "Extended_Culture")) for c in mat_03c.columns}
DATASET_SPECIES["PXD057360"] = cfg_03c["species"]
DATASET_FEATURE_SETS["PXD057360"] = set(df_03c["Gene.names"].loc[df_03c["Gene.names"].notna()].astype(str).str.split(";").str[0].str.strip().str.upper()) - {"", "NAN"}
print(f"PXD057360 rows={len(df_03c)}, unique_genes={len(DATASET_FEATURE_SETS['PXD057360'])}, significant={(df_03c['Significant']=='+').sum()}, sample_cols={len(mat_03c.columns)}")"""),
        *preview_cells("df_03c", "PXD057360 Perseus d38 vs d22 DEPs"),
        *misev_cell("### PXD057360 — MISEV2023 & AKI Markers", 'df_03c["Gene.names"].loc[df_03c["Gene.names"].notna()].astype(str).str.split(";").explode()', out_var="misev_03c"),
        *diagnostic_cells("PXD057360", "mat_03c", "sgroups_03c", "03c_PXD057360", "(Extended Culture)", include_pca=False),
        *export_cell(
            "### PXD057360 — Export Summary", "PXD057360",
            """{"species": cfg_03c["species"], "n_features": int(len(df_03c)), "n_samples": int(len(mat_03c.columns)),
 "sig_d38_vs_d22": int((df_03c["Significant"] == "+").sum()), "misev": misev_03c,
 "statistical_feasibility": "HIGH (Perseus DEPs across extended organoid culture timepoints)"}"""
        ),

        # =====================================================================
        # 5. PXD032107
        # =====================================================================
        ("md", "---\n## 5. PXD032107 — Human Podocytes ± TNFα Proteomics"),
        ("code", """cfg_04 = DATASETS_CFG["PXD032107"]
ds_dir_04 = DATA_DIR / cfg_04["subdir"]
df_04 = pd.read_csv(ds_dir_04 / cfg_04["pg_file"], sep="\\t", low_memory=False)
df_sdrf_04 = pd.read_csv(ds_dir_04 / cfg_04["sdrf_file"], sep="\\t")
_org04 = df_sdrf_04["characteristics[organism]"].loc[df_sdrf_04["characteristics[organism]"].notna()] if "characteristics[organism]" in df_sdrf_04.columns else pd.Series(["Unknown"])
species_04 = str(_org04.iloc[0]) if len(_org04) > 0 else "Unknown"
for _col in ["Only identified by site", "Reverse", "Potential contaminant"]:
    if _col in df_04.columns: df_04 = df_04[df_04[_col].isna() | (df_04[_col] != "+")]
df_04 = df_04.copy()
df_04["uid"] = df_04["Majority protein IDs"].astype(str).str.split(";").str[0]
df_04["gene_symbol"] = df_04["Gene names"].fillna("").astype(str).str.split(";").str[0]
df_04 = df_04.drop_duplicates(subset=["uid"]).set_index("uid")
_lfq04 = [c for c in df_04.columns if c.startswith("LFQ intensity ")]
mat_04_raw = df_04[_lfq04].apply(pd.to_numeric, errors="coerce")
mat_04_raw.columns = [c.replace("LFQ intensity ", "") for c in mat_04_raw.columns]
mat_04 = np.log2(mat_04_raw + ANALYSIS_CFG["log2_pseudocount"]) if cfg_04.get("transform", "none") == "log2_x_plus_1" else mat_04_raw
meta_04 = pd.DataFrame({"sample_id": list(mat_04.columns)})
meta_04["group"] = np.where(meta_04["sample_id"].str.contains("tnfa", case=False), "TNFa", "Vehicle")
sgroups_04 = dict(zip(meta_04["sample_id"], meta_04["group"]))
DATASET_SPECIES["PXD032107"] = species_04
_m04g = mat_04.assign(gene_symbol=df_04["gene_symbol"].reindex(mat_04.index).values)[["gene_symbol", *mat_04.columns]]
DATASET_MATRICES["PXD032107"] = _m04g
DATASET_FEATURE_SETS["PXD032107"] = set(df_04["gene_symbol"].astype(str).str.strip().str.upper()) - {"", "NAN"}
print(f"PXD032107 shape={mat_04.shape}, species={species_04}, groups={meta_04['group'].value_counts().to_dict()}")"""),
        *preview_cells("mat_04", "PXD032107 Podocyte TNFa (LFQ Intensity)"),
        *misev_cell("### PXD032107 — MISEV2023 & AKI Markers", 'df_04["gene_symbol"]', out_var="misev_04"),
        *diagnostic_cells("PXD032107", "mat_04", "sgroups_04", "04_PXD032107", "(Podocytes TNFa)", case_grp="TNFa", ctrl_grp="Vehicle"),
        *de_cell(
            "### PXD032107 — Differential Expression (TNFa vs Vehicle)", "PXD032107", "mat_04",
            'meta_04[meta_04["group"] == DATASETS_CFG["PXD032107"]["de_contrast"]["case_group"]]["sample_id"].tolist()',
            'meta_04[meta_04["group"] == DATASETS_CFG["PXD032107"]["de_contrast"]["ctrl_group"]]["sample_id"].tolist()',
            feat_expr='df_04["gene_symbol"]', out_var="de_04"
        ),
        *export_cell(
            "### PXD032107 — Export Summary", "PXD032107",
            """{"species": species_04, "n_features": int(mat_04.shape[0]), "n_samples": int(mat_04.shape[1]),
 "n_case": int((meta_04["group"] == cfg_04["de_contrast"]["case_group"]).sum()),
 "n_ctrl": int((meta_04["group"] == cfg_04["de_contrast"]["ctrl_group"]).sum()),
 "missing_pct": round(float(mat_04.isna().mean().mean()*100), 2),
 "de_fdr05": int((de_04["FDR"] < ANALYSIS_CFG["fdr_threshold"]).sum()), "misev": misev_04,
 "statistical_feasibility": f"{'HIGH' if min((meta_04['group'] == cfg_04['de_contrast']['case_group']).sum(), (meta_04['group'] == cfg_04['de_contrast']['ctrl_group']).sum()) >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (n={(meta_04['group'] == cfg_04['de_contrast']['case_group']).sum()} TNFa vs n={(meta_04['group'] == cfg_04['de_contrast']['ctrl_group']).sum()} PBS)"}""",
            matrix_expr="_m04g", meta_expr="meta_04", de_expr="de_04"
        ),

        # =====================================================================
        # 6. PXD082954
        # =====================================================================
        ("md", "---\n## 6. PXD082954 — Isolated Renal Proximal Tubule EV Proteomics (RPTEC/TERT1)"),
        ("code", """cfg_05 = DATASETS_CFG["PXD082954"]
ds_dir_05 = DATA_DIR / cfg_05["subdir"]
df_sdrf_05 = pd.read_csv(ds_dir_05 / cfg_05["sdrf_file"], sep="\\t")
_org05 = df_sdrf_05["characteristics[organism]"].loc[df_sdrf_05["characteristics[organism]"].notna()] if "characteristics[organism]" in df_sdrf_05.columns else pd.Series(["Unknown"])
species_05 = str(_org05.iloc[0]) if len(_org05) > 0 else "Unknown"
n_bio_05 = int(df_sdrf_05["characteristics[biological replicate]"].nunique()) if "characteristics[biological replicate]" in df_sdrf_05.columns else 1

df_05_raw = pd.read_excel(ds_dir_05 / cfg_05["xlsx_file"])
df_05 = df_05_raw.iloc[1:].copy().reset_index(drop=True)
df_05["gene_symbol"] = df_05["Description"].astype(str).str.extract(r"GN=([^\\s]+)")
df_05["Area_EV_plus"] = pd.to_numeric(df_05["Area"], errors="coerce")
df_05["Area_EV_minus"] = pd.to_numeric(df_05["Unnamed: 4"], errors="coerce")
df_05["Area_EV_plus_log2p1"] = np.log2(df_05["Area_EV_plus"] + ANALYSIS_CFG["log2_pseudocount"])
df_05["Area_EV_minus_log2p1"] = np.log2(df_05["Area_EV_minus"] + ANALYSIS_CFG["log2_pseudocount"])
df_05["log2FC_cytokine_vs_ctrl"] = df_05["Area_EV_plus_log2p1"] - df_05["Area_EV_minus_log2p1"]

mat_05 = df_05[["Area_EV_plus_log2p1", "Area_EV_minus_log2p1"]].copy()
mat_05.index = df_05["Accession"].astype(str)
sgroups_05 = {"Area_EV_plus_log2p1": "Cytokine_EV_plus", "Area_EV_minus_log2p1": "Control_EV_minus"}
DATASET_SPECIES["PXD082954"] = species_05
_m05g = df_05[["Accession", "gene_symbol", "Area_EV_plus_log2p1", "Area_EV_minus_log2p1"]].set_index("Accession")
DATASET_MATRICES["PXD082954"] = _m05g
DATASET_FEATURE_SETS["PXD082954"] = set(df_05["gene_symbol"].loc[df_05["gene_symbol"].notna()].astype(str).str.upper()) - {"", "NAN"}
print(f"PXD082954 SDRF runs={len(df_sdrf_05)}, bio_reps={n_bio_05}, proteins={len(df_05)}, species={species_05}")"""),
        *preview_cells("df_05", "PXD082954 RPTEC Isolated EV Proteomics"),
        *misev_cell("### PXD082954 — MISEV2023 & AKI Markers", 'df_05["gene_symbol"].loc[df_05["gene_symbol"].notna()]', out_var="misev_05"),
        *diagnostic_cells("PXD082954", "mat_05", "sgroups_05", "05_PXD082954", "(RPTEC EVs)", case_grp="Cytokine_EV_plus", ctrl_grp="Control_EV_minus", include_pca=False),
        ("md", "### PXD082954 — EV+ vs EV- Scatter & Top Cytokine-Induced Proteins"),
        ("code", """x_val = df_05["Area_EV_minus_log2p1"].values
y_val = df_05["Area_EV_plus_log2p1"].values
fin = np.isfinite(x_val) & np.isfinite(y_val)
pad = float(ANALYSIS_CFG["scatter_pad"])
lims = [float(min(x_val[fin].min(), y_val[fin].min()) - pad), float(max(x_val[fin].max(), y_val[fin].max()) + pad)]
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
axes[0].scatter(x_val[fin], y_val[fin], alpha=0.5, s=18)
axes[0].plot(lims, lims, "r--", lw=1)
axes[0].set_xlim(lims); axes[0].set_ylim(lims)
axes[0].set_xlabel("log2(Area + 1) Unstimulated RPTEC EV-")
axes[0].set_ylabel("log2(Area + 1) Cytokine-stimulated RPTEC EV+")
axes[0].set_title(f"PXD082954: RPTEC EV+ vs EV- (n={n_bio_05} bio rep)")
top_up = df_05[np.isfinite(df_05["log2FC_cytokine_vs_ctrl"])].sort_values("log2FC_cytokine_vs_ctrl", ascending=False).head(ANALYSIS_CFG["top_bar_features"])
axes[1].barh(top_up["gene_symbol"].fillna(top_up["Accession"])[::-1], top_up["log2FC_cytokine_vs_ctrl"][::-1], color="#DD8452")
axes[1].set_xlabel("log2 Fold Change (EV+ / EV-)")
axes[1].set_title("Top Cytokine-Induced Proteins in RPTEC EVs")
plt.tight_layout()
fig.savefig(str(SHARED_DIR / "figures" / "05_PXD082954_RPTEC_EV.png"), dpi=ANALYSIS_CFG["figure_dpi"])
plt.show()
plt.close(fig)"""),
        ("md", "### PXD082954 — Top Rank-Ordered EV Cargo Fold-Changes"),
        ("code", """de_05 = df_05[["gene_symbol", "Accession", "log2FC_cytokine_vs_ctrl", "Area_EV_plus", "Area_EV_minus"]].rename(
    columns={"gene_symbol": "feature", "Accession": "id", "log2FC_cytokine_vs_ctrl": "log2FC"}
).sort_values("log2FC", ascending=False)
display(de_05.head(ANALYSIS_CFG["top_de_display"]))"""),
        *export_cell(
            "### PXD082954 — Export Summary", "PXD082954",
            """{"species": species_05, "n_features": int(len(df_05)), "n_samples": 2, "n_raw_runs": int(len(df_sdrf_05)),
 "n_bio_replicates_per_group": n_bio_05, "missing_pct": round(float(mat_05.isna().mean().mean() * 100), 2), "misev": misev_05,
 "statistical_feasibility": f"{'LOW' if n_bio_05 < ANALYSIS_CFG['min_group_replicates_for_de'] else 'HIGH'} (n={n_bio_05} biological replicate; rank/validation reference only)"}""",
            matrix_expr='df_05[["Accession", "gene_symbol", "Area_EV_plus_log2p1", "Area_EV_minus_log2p1", "log2FC_cytokine_vs_ctrl"]].set_index("Accession")',
            meta_expr="df_sdrf_05", de_expr="de_05"
        ),

        # =====================================================================
        # 7. PXD065380
        # =====================================================================
        ("md", "---\n## 7. PXD065380 — Human Clinical Urinary EV Proteomics (DIA, NSAF Untransformed)"),
        ("code", """cfg_06 = DATASETS_CFG["PXD065380"]
files_06 = sorted((DATA_DIR / cfg_06["subdir"]).glob(cfg_06["tsv_glob"]))
_dfs06, _meta06 = [], []
for _fp in files_06:
    _sid = _fp.name.split("_")[0]
    _d = pd.read_csv(_fp, sep="\\t")
    _d["sample_id"] = _sid
    _dfs06.append(_d)
    _meta06.append({"sample_id": _sid, "file": _fp.name, "n_proteins": len(_d), "group": f"Group_{_sid[0]}", "sex": _sid[1:]})
long_06 = pd.concat(_dfs06, ignore_index=True)
meta_06 = pd.DataFrame(_meta06)
_os06 = long_06["Protein Description"].astype(str).str.extract(r"OS=(.+?)\\s+OX=")[0].loc[lambda s: s.notna()]
species_06 = str(_os06.iloc[0]).strip() if len(_os06) > 0 else "Unknown"
long_06["gene_symbol"] = long_06["Protein Description"].astype(str).str.extract(r"GN=([^\\s]+)")
gene_map_06 = long_06.groupby("Protein Accession")["gene_symbol"].first()
mat_06_raw = long_06.pivot_table(index="Protein Accession", columns="sample_id", values="NSAF Score", aggfunc="first")
mat_06 = np.log2(mat_06_raw + ANALYSIS_CFG["log2_pseudocount"]) if cfg_06.get("transform", "none") == "log2_x_plus_1" else mat_06_raw
sgroups_06 = dict(zip(meta_06["sample_id"], meta_06["group"]))
n_samp_06 = int(mat_06.shape[1])
core_06 = int((mat_06.notna().sum(axis=1) == n_samp_06).sum())
DATASET_SPECIES["PXD065380"] = species_06
_m06g = mat_06.assign(gene_symbol=gene_map_06.reindex(mat_06.index).values)[["gene_symbol", *mat_06.columns]]
DATASET_MATRICES["PXD065380"] = _m06g
DATASET_FEATURE_SETS["PXD065380"] = set(gene_map_06.loc[gene_map_06.notna()].astype(str).str.upper()) - {"", "NAN"}
print(f"PXD065380 NSAF shape={mat_06.shape}, species={species_06}, NaN%={mat_06.isna().mean().mean()*100:.2f}, Zero%={((mat_06==0)&mat_06.notna()).mean().mean()*100:.2f}, core={core_06}")"""),
        *preview_cells("mat_06", "PXD065380 Human Urinary EVs (NSAF)"),
        *misev_cell("### PXD065380 — MISEV2023 & AKI Markers", 'gene_map_06.loc[gene_map_06.notna()]', out_var="misev_06"),
        *diagnostic_cells("PXD065380", "mat_06", "sgroups_06", "06_PXD065380", "(Human Urinary EVs)", case_grp="Group_A", ctrl_grp="Group_B"),
        *export_cell(
            "### PXD065380 — Export Summary", "PXD065380",
            """{"species": species_06, "n_features": int(mat_06.shape[0]), "n_samples": n_samp_06,
 "core_all_samples_proteins": core_06, "missing_pct": round(float(mat_06.isna().mean().mean()*100), 2), "misev": misev_06,
 "statistical_feasibility": f"{'LOW-MODERATE' if (n_samp_06 // 2) < ANALYSIS_CFG['feasibility_high_min_reps'] or float(mat_06.isna().mean().mean()*100) > ANALYSIS_CFG['feasibility_max_missing_pct'] else 'MODERATE'} (n={n_samp_06} samples; uEV detectability & MISEV validation)"}""",
            matrix_expr="_m06g", meta_expr="meta_06"
        ),

        # =====================================================================
        # 8. GSE139061 & GSE30718
        # =====================================================================
        ("md", "---\n## 8. GSE139061 & GSE30718 — Human AKI Kidney Biopsy Cohorts\n### Part A: GSE139061 (RNA-seq QN)"),
        ("code", """cfg_08a = DATASETS_CFG["GSE139061"]
species_08a = "Unknown"
with gzip.open(DATA_DIR / cfg_08a["subdir"] / cfg_08a["series_file"], "rt", encoding="utf-8", errors="replace") as _sf:
    for _line in _sf:
        if _line.startswith("!Sample_organism_ch1"):
            species_08a = _line.rstrip("\\n").split("\\t")[1].strip().strip('"')
            break
        elif _line.startswith("!series_matrix_table_begin"):
            break
d_08a_raw = pd.read_csv(DATA_DIR / cfg_08a["subdir"] / cfg_08a["counts_file"])
d_08a_raw["Geneid"] = d_08a_raw["Geneid"].fillna("UNMAPPED").astype(str)
d_08a_num = d_08a_raw.drop_duplicates(subset=["Geneid"]).set_index("Geneid").apply(pd.to_numeric, errors="coerce")
d_08a = np.log2(d_08a_num + ANALYSIS_CFG["log2_pseudocount"]) if cfg_08a.get("transform", "none") == "log2_x_plus_1" else d_08a_num
aki_08a = [c for c in d_08a.columns if "AKI" in c]
ref_08a = [c for c in d_08a.columns if "REF" in c]
meta_08a = pd.DataFrame({"sample_id": list(d_08a.columns), "group": ["AKI" if "AKI" in c else "REF" for c in d_08a.columns]})
sgroups_08a = dict(zip(meta_08a["sample_id"], meta_08a["group"]))
DATASET_SPECIES["GSE139061"] = species_08a
DATASET_MATRICES["GSE139061"] = d_08a
DATASET_FEATURE_SETS["GSE139061"] = set(d_08a.index.astype(str).str.upper()) - {"", "NAN", "UNMAPPED"}
print(f"GSE139061 shape={d_08a.shape}, species={species_08a}, AKI={len(aki_08a)}, REF={len(ref_08a)}, Zero%={((d_08a==0)&d_08a.notna()).mean().mean()*100:.2f}")"""),
        *preview_cells("d_08a", "GSE139061 Human AKI Biopsy QN Matrix"),
        *diagnostic_cells("GSE139061", "d_08a", "sgroups_08a", "08a_GSE139061", "(Human AKI QN RNA-seq)", case_grp="AKI", ctrl_grp="REF"),
        *de_cell("### GSE139061 — Differential Expression (AKI vs REF)", "GSE139061", "d_08a", "aki_08a", "ref_08a", out_var="de_08a"),
        *export_cell(
            "### GSE139061 — Export Summary", "GSE139061",
            """{"species": species_08a, "n_features": int(d_08a.shape[0]), "n_samples": int(d_08a.shape[1]),
 "n_aki": len(aki_08a), "n_ref": len(ref_08a), "missing_pct": round(float(d_08a.isna().mean().mean()*100), 3),
 "de_fdr05": int((de_08a["FDR"] < ANALYSIS_CFG["fdr_threshold"]).sum()),
 "statistical_feasibility": f"{'HIGH' if min(len(aki_08a), len(ref_08a)) >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'LOW-MODERATE'} (n={d_08a.shape[1]}; {len(aki_08a)} AKI vs {len(ref_08a)} REF RNA-seq)"}""",
            matrix_expr="d_08a", meta_expr="meta_08a", de_expr="de_08a"
        ),

        ("md", "### Part B: GSE30718 — Human Transplant AKI Microarray (Affymetrix HG-U133_Plus_2)"),
        ("code", """cfg_08b = DATASETS_CFG["GSE30718"]
fp_08b = DATA_DIR / cfg_08b["subdir"] / cfg_08b["series_file"]
with gzip.open(fp_08b, "rt", encoding="utf-8", errors="replace") as _f:
    titles_08b, species_08b = [], "Unknown"
    for _line in _f:
        if _line.startswith("!Sample_title"):
            titles_08b = [x.strip().strip('"') for x in _line.rstrip("\\n").split("\\t")[1:]]
        elif _line.startswith("!Sample_organism_ch1"):
            species_08b = _line.rstrip("\\n").split("\\t")[1].strip().strip('"')
        elif _line.startswith("!series_matrix_table_begin"):
            break
d_08b_raw = pd.read_csv(fp_08b, sep="\\t", comment="!", low_memory=False)
d_08b = d_08b_raw[d_08b_raw.iloc[:, 0].notna() & (d_08b_raw.iloc[:, 0] != "!series_matrix_table_end")].set_index("ID_REF").apply(pd.to_numeric, errors="coerce")
grp_08b = ["AKI" if "Acute kidney" in t else ("Pristine" if "pristine" in t else "Nephrectomy") for t in titles_08b]
meta_08b = pd.DataFrame({"sample_id": list(d_08b.columns), "title": titles_08b, "group": grp_08b})
sgroups_08b = dict(zip(meta_08b["sample_id"], meta_08b["group"]))
DATASET_SPECIES["GSE30718"] = species_08b
DATASET_MATRICES["GSE30718"] = d_08b
DATASET_FEATURE_SETS["GSE30718"] = set(d_08b.index.astype(str))
print(f"GSE30718 shape={d_08b.shape}, species={species_08b}, groups={meta_08b['group'].value_counts().to_dict()}")"""),
        *preview_cells("d_08b", "GSE30718 Human Transplant AKI Matrix"),
        *diagnostic_cells("GSE30718", "d_08b", "sgroups_08b", "08b_GSE30718", "(Transplant AKI)", case_grp="AKI", ctrl_grp="Pristine"),
        *de_cell(
            "### GSE30718 — Differential Expression (AKI vs Pristine)", "GSE30718", "d_08b",
            'meta_08b[meta_08b["group"] == "AKI"]["sample_id"].tolist()',
            'meta_08b[meta_08b["group"] == "Pristine"]["sample_id"].tolist()',
            out_var="de_08b"
        ),
        *export_cell(
            "### GSE30718 — Export Summary", "GSE30718",
            """{"species": species_08b, "n_features": int(d_08b.shape[0]), "n_samples": int(d_08b.shape[1]),
 "groups": meta_08b["group"].value_counts().to_dict(), "missing_pct": round(float(d_08b.isna().mean().mean()*100), 3),
 "de_fdr05": int((de_08b["FDR"] < ANALYSIS_CFG["fdr_threshold"]).sum()),
 "statistical_feasibility": f"{'HIGH' if min(meta_08b['group'].value_counts()) >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (n={d_08b.shape[1]}; groups={meta_08b['group'].value_counts().to_dict()})"}""",
            meta_expr="meta_08b", de_expr="de_08b"
        ),

        # =====================================================================
        # 9. GSE104948 & GSE104954
        # =====================================================================
        ("md", "---\n## 9. GSE104948 & GSE104954 — Human CKD Biopsy Cohorts (Secondary Comparison)\n### Part A: GSE104948 (ERCB Glomerular)"),
        ("code", """cfg_09a = DATASETS_CFG["GSE104948"]
_ds09a = DATA_DIR / cfg_09a["subdir"]
_dfs09a, _meta09a, platforms_09a, species_09a = [], [], [], "Unknown"
for _fp in sorted(_ds09a.glob(cfg_09a["series_glob"])):
    _plat = _fp.name.split("-")[1].split("_")[0]
    platforms_09a.append(_plat)
    with gzip.open(_fp, "rt", encoding="utf-8", errors="replace") as _f:
        _titles = []
        for _line in _f:
            if _line.startswith("!Sample_title"):
                _titles = [x.strip().strip('"') for x in _line.rstrip("\\n").split("\\t")[1:]]
            elif _line.startswith("!Sample_organism_ch1"):
                species_09a = _line.rstrip("\\n").split("\\t")[1].strip().strip('"')
            elif _line.startswith("!series_matrix_table_begin"):
                break
    _d = pd.read_csv(_fp, sep="\\t", comment="!", low_memory=False)
    _d = _d[_d.iloc[:, 0].notna() & (_d.iloc[:, 0] != "!series_matrix_table_end")].set_index("ID_REF").apply(pd.to_numeric, errors="coerce")
    _dfs09a.append(_d)
    for _sid, _ttl in zip(_d.columns, _titles):
        _meta09a.append({"sample_id": _sid, "title": _ttl, "platform": _plat, "group": "LivingDonor" if ("LD" in _ttl or "Control" in _ttl or "Living" in _ttl) else "CKD"})
merged_09a = pd.concat(_dfs09a, axis=1)
meta_09a = pd.DataFrame(_meta09a)
sgroups_09a = dict(zip(meta_09a["sample_id"], meta_09a["group"]))
DATASET_SPECIES["GSE104948"] = species_09a
DATASET_MATRICES["GSE104948"] = merged_09a
DATASET_FEATURE_SETS["GSE104948"] = set(merged_09a.index.astype(str))
print(f"GSE104948 shape={merged_09a.shape}, species={species_09a}, platforms={platforms_09a}, groups={meta_09a['group'].value_counts().to_dict()}")"""),
        *preview_cells("merged_09a", "GSE104948 Merged Biopsy Expression Matrix"),
        *diagnostic_cells("GSE104948", "merged_09a", "sgroups_09a", "09a_GSE104948", "(ERCB Glomerular CKD)", case_grp="CKD", ctrl_grp="LivingDonor"),
        *export_cell(
            "### GSE104948 — Export Summary", "GSE104948",
            """{"species": species_09a, "n_features": int(merged_09a.shape[0]), "n_samples": int(merged_09a.shape[1]),
 "platforms": meta_09a["platform"].value_counts().to_dict(), "missing_pct": round(float(merged_09a.isna().mean().mean()*100), 3),
 "statistical_feasibility": f"{'HIGH' if min(meta_09a['group'].value_counts()) >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (n={merged_09a.shape[1]}; batch across {platforms_09a})"}""",
            meta_expr="meta_09a"
        ),

        ("md", "### Part B: GSE104954 (ERCB Tubulointerstitial)"),
        ("code", """cfg_09b = DATASETS_CFG["GSE104954"]
_ds09b = DATA_DIR / cfg_09b["subdir"]
_dfs09b, _meta09b, platforms_09b, species_09b = [], [], [], "Unknown"
for _fp in sorted(_ds09b.glob(cfg_09b["series_glob"])):
    _plat = _fp.name.split("-")[1].split("_")[0]
    platforms_09b.append(_plat)
    with gzip.open(_fp, "rt", encoding="utf-8", errors="replace") as _f:
        _titles = []
        for _line in _f:
            if _line.startswith("!Sample_title"):
                _titles = [x.strip().strip('"') for x in _line.rstrip("\\n").split("\\t")[1:]]
            elif _line.startswith("!Sample_organism_ch1"):
                species_09b = _line.rstrip("\\n").split("\\t")[1].strip().strip('"')
            elif _line.startswith("!series_matrix_table_begin"):
                break
    _d = pd.read_csv(_fp, sep="\\t", comment="!", low_memory=False)
    _d = _d[_d.iloc[:, 0].notna() & (_d.iloc[:, 0] != "!series_matrix_table_end")].set_index("ID_REF").apply(pd.to_numeric, errors="coerce")
    _dfs09b.append(_d)
    for _sid, _ttl in zip(_d.columns, _titles):
        _meta09b.append({"sample_id": _sid, "title": _ttl, "platform": _plat, "group": "LivingDonor" if ("LD" in _ttl or "Control" in _ttl or "Living" in _ttl) else "CKD"})
merged_09b = pd.concat(_dfs09b, axis=1)
meta_09b = pd.DataFrame(_meta09b)
sgroups_09b = dict(zip(meta_09b["sample_id"], meta_09b["group"]))
DATASET_SPECIES["GSE104954"] = species_09b
DATASET_MATRICES["GSE104954"] = merged_09b
DATASET_FEATURE_SETS["GSE104954"] = set(merged_09b.index.astype(str))
print(f"GSE104954 shape={merged_09b.shape}, species={species_09b}, platforms={platforms_09b}, groups={meta_09b['group'].value_counts().to_dict()}")"""),
        *preview_cells("merged_09b", "GSE104954 Merged Biopsy Expression Matrix"),
        *diagnostic_cells("GSE104954", "merged_09b", "sgroups_09b", "09b_GSE104954", "(ERCB Tubulointerstitial CKD)", case_grp="CKD", ctrl_grp="LivingDonor"),
        *export_cell(
            "### GSE104954 — Export Summary", "GSE104954",
            """{"species": species_09b, "n_features": int(merged_09b.shape[0]), "n_samples": int(merged_09b.shape[1]),
 "platforms": meta_09b["platform"].value_counts().to_dict(), "missing_pct": round(float(merged_09b.isna().mean().mean()*100), 3),
 "statistical_feasibility": f"{'HIGH' if min(meta_09b['group'].value_counts()) >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (n={merged_09b.shape[1]}; batch across {platforms_09b})"}""",
            meta_expr="meta_09b"
        ),

        # =====================================================================
        # 10. GSE278562, GSE336733, GSE312980
        # =====================================================================
        ("md", "---\n## 10. GSE278562, GSE336733 & GSE312980 — Kidney Organoid Hypoxia & Tubuloids\n### Part A: GSE278562 (Hypoxia RNA-seq)"),
        ("code", """cfg_10a = DATASETS_CFG["GSE278562"]
species_10a = "Unknown"
with gzip.open(DATA_DIR / cfg_10a["subdir"] / cfg_10a["series_file"], "rt", encoding="utf-8", errors="replace") as _sf:
    for _line in _sf:
        if _line.startswith("!Sample_organism_ch1"):
            species_10a = _line.rstrip("\\n").split("\\t")[1].strip().strip('"')
            break
        elif _line.startswith("!series_matrix_table_begin"):
            break
d_10a_raw = pd.read_csv(DATA_DIR / cfg_10a["subdir"] / cfg_10a["counts_file"])
d_10a_raw["gene_name"] = d_10a_raw["gene_name"].fillna(d_10a_raw["gene_id"]).astype(str)
d_10a = d_10a_raw.drop_duplicates(subset=["gene_name"]).set_index("gene_name")
cnt_cols_10a = [c for c in d_10a.columns if c not in ("gene_id", "chromosome")]
mat_10a_num = d_10a[cnt_cols_10a].apply(pd.to_numeric, errors="coerce")
mat_10a = np.log2(mat_10a_num + ANALYSIS_CFG["log2_pseudocount"]) if cfg_10a.get("transform", "none") == "log2_x_plus_1" else mat_10a_num
grp_10a = ["d20_norm" if c.startswith("GSM852780") or "d20_norm" in c else ("d25_norm" if c.startswith("GSM852781") or "d25_norm" in c else ("d20_hyp" if "d20_hyp" in c else "d25_hyp")) for c in cnt_cols_10a]
meta_10a = pd.DataFrame({"sample_id": cnt_cols_10a, "group": grp_10a, "condition": ["Hypoxia" if "hyp" in c else "Normoxia" for c in cnt_cols_10a]})
sgroups_10a = dict(zip(meta_10a["sample_id"], meta_10a["condition"]))
DATASET_SPECIES["GSE278562"] = species_10a
DATASET_MATRICES["GSE278562"] = mat_10a
DATASET_FEATURE_SETS["GSE278562"] = set(mat_10a.index.astype(str).str.upper()) - {"", "NAN"}
print(f"GSE278562 shape={mat_10a.shape}, species={species_10a}, zero%={(mat_10a==0).mean().mean()*100:.2f}, NaN%={mat_10a.isna().mean().mean()*100:.2f}")"""),
        *preview_cells("mat_10a", "GSE278562 Organoid Hypoxia log2(Counts + 1)"),
        *diagnostic_cells("GSE278562", "mat_10a", "sgroups_10a", "10a_GSE278562", "(Organoid Hypoxia)", case_grp="Hypoxia", ctrl_grp="Normoxia"),
        *de_cell(
            "### GSE278562 — Differential Expression (Hypoxia vs Normoxia)", "GSE278562", "mat_10a",
            '[c for c in cnt_cols_10a if "hyp" in c]',
            '[c for c in cnt_cols_10a if "hyp" not in c]',
            out_var="de_10a"
        ),
        *export_cell(
            "### GSE278562 — Export Summary", "GSE278562",
            """{"species": species_10a, "n_features": int(mat_10a.shape[0]), "n_samples": int(mat_10a.shape[1]),
 "zero_pct": round(float((mat_10a == 0).mean().mean() * 100), 2),
 "de_hyp_fdr05": int((de_10a["FDR"] < ANALYSIS_CFG["fdr_threshold"]).sum()),
 "statistical_feasibility": f"{'HIGH' if min(meta_10a['condition'].value_counts()) >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (n={mat_10a.shape[1]}; hypoxia={sum('hyp' in c for c in cnt_cols_10a)} vs normoxia={sum('hyp' not in c for c in cnt_cols_10a)})"}""",
            matrix_expr="mat_10a", meta_expr="meta_10a", de_expr="de_10a"
        ),

        ("md", "### Part B: GSE336733 — Paired Kidney Tissue vs 3D Tubuloids (TPM Untransformed)"),
        ("code", """cfg_10b = DATASETS_CFG["GSE336733"]
species_10b = "Unknown"
with gzip.open(DATA_DIR / cfg_10b["subdir"] / cfg_10b["series_file"], "rt", encoding="utf-8", errors="replace") as _sf:
    for _line in _sf:
        if _line.startswith("!Sample_organism_ch1"):
            species_10b = _line.rstrip("\\n").split("\\t")[1].strip().strip('"')
            break
        elif _line.startswith("!series_matrix_table_begin"):
            break
d_10b = pd.read_csv(DATA_DIR / cfg_10b["subdir"] / cfg_10b["tpm_file"], sep=r"\\s+").set_index("gene_id").apply(pd.to_numeric, errors="coerce")
meta_10b = pd.DataFrame({"sample_id": list(d_10b.columns), "group": ["A_Batch" if c.startswith("A") else "B_Batch" for c in d_10b.columns]})
sgroups_10b = dict(zip(meta_10b["sample_id"], meta_10b["group"]))
DATASET_SPECIES["GSE336733"] = species_10b
DATASET_MATRICES["GSE336733"] = d_10b
DATASET_FEATURE_SETS["GSE336733"] = set(d_10b.index.astype(str).str.split(".").str[0].str.upper())
print(f"GSE336733 TPM shape={d_10b.shape}, species={species_10b}, zero%={(d_10b==0).mean().mean()*100:.2f}")"""),
        *preview_cells("d_10b", "GSE336733 Kidney Tubuloid TPMs (Untransformed)"),
        *diagnostic_cells("GSE336733", "d_10b", "sgroups_10b", "10b_GSE336733", "(3D Tubuloids)", case_grp="A_Batch", ctrl_grp="B_Batch"),
        *export_cell(
            "### GSE336733 — Export Summary", "GSE336733",
            """{"species": species_10b, "n_features": int(d_10b.shape[0]), "n_samples": int(d_10b.shape[1]),
 "zero_pct": round(float((d_10b == 0).mean().mean() * 100), 2),
 "statistical_feasibility": f"{'HIGH' if min(meta_10b['group'].value_counts()) >= ANALYSIS_CFG['feasibility_high_min_reps'] else 'MODERATE'} (n={d_10b.shape[1]} paired tissue vs 3D kidney tubuloids)"}""",
            meta_expr="meta_10b"
        ),

        ("md", "### Part C: GSE312980 — 2D vs 3D Organoid scRNA-seq Cell Types"),
        ("code", """cfg_10c = DATASETS_CFG["GSE312980"]
species_10c = "Unknown"
with gzip.open(DATA_DIR / cfg_10c["subdir"] / cfg_10c["series_file"], "rt", encoding="utf-8", errors="replace") as _sf:
    for _line in _sf:
        if _line.startswith("!Sample_organism_ch1"):
            species_10c = _line.rstrip("\\n").split("\\t")[1].strip().strip('"')
            break
        elif _line.startswith("!series_matrix_table_begin"):
            break
d_10c = pd.read_csv(DATA_DIR / cfg_10c["subdir"] / cfg_10c["cell_types_file"], sep="\\t")
DATASET_SPECIES["GSE312980"] = species_10c
DATASET_FEATURE_SETS["GSE312980"] = set()
print("GSE312980 total cells:", len(d_10c), "| species:", species_10c, "| NaN cells:", int(d_10c.isna().any(axis=1).sum()))"""),
        *preview_cells("d_10c", "GSE312980 2D vs 3D Organoid scRNA-seq Cell Types"),
        ("md", "### GSE312980 — Top Cell-Type Distribution"),
        ("code", """display(d_10c.iloc[:, 1].value_counts().head(ANALYSIS_CFG["top_bar_features"]).to_frame("cell_count"))"""),
        *export_cell(
            "### GSE312980 — Export Summary", "GSE312980",
            """{"species": species_10c, "n_cells": int(len(d_10c)), "n_samples": 2, "n_bio_replicates_per_group": 1,
 "statistical_feasibility": "LOW (n=1 2D vs n=1 3D; cell-type reference only)"}"""
        ),

        # =====================================================================
        # 11. GSE197272
        # =====================================================================
        ("md", "---\n## 11. GSE197272 — Human AKI Urinary EV miRNA-seq (Clinical EV Biomarker Validation)"),
        ("code", """cfg_11 = DATASETS_CFG["GSE197272"]
ds_dir_11 = DATA_DIR / cfg_11["subdir"]
with gzip.open(ds_dir_11 / cfg_11["series_file"], "rt", encoding="utf-8", errors="replace") as _f:
    titles_11, aki_st_11, tp_st_11, species_11 = [], [], [], "Unknown"
    for _line in _f:
        if _line.startswith("!Sample_title"):
            titles_11 = [x.strip().strip('"') for x in _line.rstrip("\\n").split("\\t")[1:]]
        elif _line.startswith("!Sample_organism_ch1"):
            species_11 = _line.rstrip("\\n").split("\\t")[1].strip().strip('"')
        elif _line.startswith("!Sample_characteristics_ch1"):
            _vals = [x.strip().strip('"') for x in _line.rstrip("\\n").split("\\t")[1:]]
            if _vals and _vals[0].startswith("aki:"): aki_st_11 = [v.replace("aki: ", "") for v in _vals]
            elif _vals and _vals[0].startswith("time point:"): tp_st_11 = [v.replace("time point: ", "") for v in _vals]
meta_11 = pd.DataFrame({"sample_id": titles_11, "aki": aki_st_11, "time_point": tp_st_11})
meta_11["group"] = meta_11["aki"] + "_" + meta_11["time_point"]
sgroups_11 = dict(zip(meta_11["sample_id"], meta_11["aki"]))
d_11_num = pd.read_csv(ds_dir_11 / cfg_11["samples_file"]).set_index("locus")[meta_11["sample_id"]].apply(pd.to_numeric, errors="coerce")
d_11 = np.log2(d_11_num + ANALYSIS_CFG["log2_pseudocount"]) if cfg_11.get("transform", "none") == "log2_x_plus_1" else d_11_num
det_per_mirna_11 = d_11.notna().sum(axis=1)
min_det_11 = max(1, int(np.ceil(d_11.shape[1] * cfg_11["min_detection_fraction"])))
DATASET_SPECIES["GSE197272"] = species_11
DATASET_MATRICES["GSE197272"] = d_11
DATASET_FEATURE_SETS["GSE197272"] = set(d_11.index.astype(str))
print(f"GSE197272 shape={d_11.shape}, species={species_11}, NaN%={d_11.isna().mean().mean()*100:.2f}, detected_in_>={min_det_11}={(det_per_mirna_11 >= min_det_11).sum()}")"""),
        *preview_cells("d_11", "GSE197272 Human AKI Urinary EV miRNA log2(Counts + 1)"),
        *diagnostic_cells("GSE197272", "d_11", "sgroups_11", "11_GSE197272", "(uEV miRNA)", case_grp="Yes", ctrl_grp="No", include_pca=False),
        ("md", "### GSE197272 — Sparsity & Detection Frequency Plot"),
        ("code", """fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
det_samp = d_11.notna().sum(axis=0)
colors = ["#C44E52" if a == "Yes" else "#4C72B0" for a in meta_11["aki"]]
axes[0].bar(range(len(det_samp)), det_samp.values, color=colors)
axes[0].set_xticks(range(len(det_samp)))
axes[0].set_xticklabels(meta_11["sample_id"], rotation=60, fontsize=8)
axes[0].set_ylabel(f"Detected miRNAs (of {d_11.shape[0]})")
axes[0].set_title("GSE197272: miRNAs Detected per uEV Sample (Red=AKI)")
axes[1].hist(det_per_mirna_11.values, bins=int(d_11.shape[1]), color="#55A868", edgecolor="black")
axes[1].set_xlabel(f"# Samples Detecting miRNA (max {d_11.shape[1]})")
axes[1].set_ylabel("Number of miRNAs")
axes[1].set_title("GSE197272: miRNA Detection Frequency")
plt.tight_layout()
fig.savefig(str(SHARED_DIR / "figures" / "11_GSE197272_uEV_miRNA_sparsity.png"), dpi=ANALYSIS_CFG["figure_dpi"])
plt.show()
plt.close(fig)"""),
        *export_cell(
            "### GSE197272 — Export Summary", "GSE197272",
            """{"species": species_11, "n_features": int(d_11.shape[0]), "n_samples": int(d_11.shape[1]),
 "missing_pct": round(float(d_11.isna().mean().mean() * 100), 2),
 "mirnas_ge_min_det": int((det_per_mirna_11 >= min_det_11).sum()),
 "statistical_feasibility": f"{'LOW-MODERATE' if float(d_11.isna().mean().mean()*100) > ANALYSIS_CFG['feasibility_max_missing_pct'] else 'HIGH'} (n={d_11.shape[1]}, {d_11.isna().mean().mean()*100:.1f}% missing; targeted miRNA validation only)"}""",
            matrix_expr="d_11", meta_expr="meta_11"
        ),

        # =====================================================================
        # 12. DATASET JOINING & CONCATENATION ANALYSIS (ALL 17 HUMAN DATASETS)
        # =====================================================================
        ("md", "---\n## 12. Dataset Joining & Concatenation Analysis (All Present Human Datasets)\n"
               "### 12.1 Pairwise Feature-Retention Matrix (Gene-Symbol Datasets)"),
        ("code", """_sym_ds = [d for d in sorted(DATASET_FEATURE_SETS) if DATASETS_CFG.get(d, {}).get("id_space") == "gene_symbol"]
_ov_mat = pd.DataFrame(index=_sym_ds, columns=_sym_ds, dtype=float)
_cnt_mat = pd.DataFrame(index=_sym_ds, columns=_sym_ds, dtype=int)
for _a in _sym_ds:
    for _b in _sym_ds:
        _inter = len(DATASET_FEATURE_SETS[_a] & DATASET_FEATURE_SETS[_b])
        _denom = max(min(len(DATASET_FEATURE_SETS[_a]), len(DATASET_FEATURE_SETS[_b])), 1)
        _cnt_mat.loc[_a, _b] = _inter
        _ov_mat.loc[_a, _b] = round(_inter / _denom * 100.0, 1)
print("Pairwise Shared Gene Symbol Counts:")
display(_cnt_mat)"""),
        ("md", "### 12.2 Pairwise Feature-Retention (%) Heatmap"),
        ("code", """fig, ax = plt.subplots(figsize=(9.5, 7.2))
_im = ax.imshow(_ov_mat.values, cmap="YlGnBu", vmin=0, vmax=100, aspect="auto")
ax.set_xticks(range(len(_ov_mat.columns)))
ax.set_xticklabels([f"{c}\\n({len(DATASET_FEATURE_SETS[c])})" for c in _ov_mat.columns], rotation=45, ha="right", fontsize=8)
ax.set_yticks(range(len(_ov_mat.index)))
ax.set_yticklabels([f"{r} ({len(DATASET_FEATURE_SETS[r])})" for r in _ov_mat.index], fontsize=8)
for _i in range(len(_ov_mat.index)):
    for _j in range(len(_ov_mat.columns)):
        _val = _ov_mat.iloc[_i, _j]
        ax.text(_j, _i, f"{_val:.0f}%", ha="center", va="center", fontsize=7, color="white" if _val > 60 else "black")
ax.set_title("Pairwise Gene-Symbol Retention (% of Smaller Dataset)")
plt.colorbar(_im, ax=ax, label="% Retained")
plt.tight_layout()
fig.savefig(str(SHARED_DIR / "figures" / "12a_Pairwise_Joining_Retention_Heatmap.png"), dpi=ANALYSIS_CFG["figure_dpi"])
plt.show()
plt.close(fig)"""),
        ("md", "### 12.3 Multi-Dataset Joining Feasibility Table (Configured Compartment Groups)"),
        ("code", """_ret_thr = float(ANALYSIS_CFG["min_overlap_retention_pct"])
_join_rows = []
for _jg in ANALYSIS_CFG["joining_groups"]:
    _ds_list = [d for d in _jg["datasets"] if d in DATASET_FEATURE_SETS]
    if len(_ds_list) < 2:
        continue
    _inter = set.intersection(*[DATASET_FEATURE_SETS[d] for d in _ds_list])
    _union = set.union(*[DATASET_FEATURE_SETS[d] for d in _ds_list])
    _min_n = min(len(DATASET_FEATURE_SETS[d]) for d in _ds_list)
    _ret_pct = round(len(_inter) / max(_min_n, 1) * 100.0, 1)
    _tot_samp = sum(
        (DATASET_MATRICES[d].shape[1] - (1 if "gene_symbol" in DATASET_MATRICES[d].columns else 0))
        if d in DATASET_MATRICES else 0
        for d in _ds_list
    )
    _join_rows.append({
        "Joining_Group": _jg["name"],
        "Compartment_Scope": _jg["compartment_scope"],
        "ID_Space": _jg["id_space"],
        "N_Datasets": len(_ds_list),
        "Smallest_Dataset_Features": _min_n,
        "Inner_Join_Features": len(_inter),
        "Retention_%": _ret_pct,
        "Union_Features": len(_union),
        "Combined_Samples": _tot_samp,
        "Verdict": "VIABLE_NO_MAJOR_LOSS" if _ret_pct >= _ret_thr else "HIGH_FEATURE_LOSS",
    })
joining_df = pd.DataFrame(_join_rows)
joining_df.to_csv(SHARED_DIR / "eda_summaries" / "JOINING_FEASIBILITY_SUMMARY.csv", index=False)
display(joining_df)"""),
        ("md", "### 12.4 Execute Sample-Level Concatenation & Scale Alignment (Viable Configured Groups)"),
        ("code", """# Dynamically join every viable group (Retention_% >= min_overlap_retention_pct) without hardcoding datasets
VIABLE_JOINED_RAW = {}
VIABLE_JOINED_ALIGNED = {}
joined_summaries = []

for _jg in ANALYSIS_CFG["joining_groups"]:
    _gname = _jg["name"]
    _ds_list = [d for d in _jg["datasets"] if d in DATASET_MATRICES]
    if len(_ds_list) != len(_jg["datasets"]) or len(_ds_list) < 2:
        continue
    _min_n = min(len(DATASET_FEATURE_SETS[d]) for d in _ds_list)
    _inter_set = set.intersection(*[DATASET_FEATURE_SETS[d] for d in _ds_list])
    _ret_pct = len(_inter_set) / max(_min_n, 1) * 100.0
    if _ret_pct < float(ANALYSIS_CFG["min_overlap_retention_pct"]):
        continue

    _raw_parts, _aligned_parts = {}, {}
    for _d in _ds_list:
        _dm = DATASET_MATRICES[_d].copy()
        if _jg["id_space"] == "gene_symbol":
            if "gene_symbol" in _dm.columns:
                _dm["__fid"] = _dm["gene_symbol"].fillna("").astype(str).str.split(";").str[0].str.strip().str.upper()
                _dm = _dm[_dm["__fid"] != ""].groupby("__fid").median(numeric_only=True)
            else:
                _dm.index = _dm.index.astype(str).str.strip().str.upper()
                _dm = _dm[(_dm.index != "") & (_dm.index != "NAN")].select_dtypes(include=[np.number])
                _dm = _dm.groupby(level=0).median()
        else:
            _dm = _dm.select_dtypes(include=[np.number])
        _raw_parts[_d] = _dm

    _shared_ids = sorted(set.intersection(*[set(_m.index) for _m in _raw_parts.values()]))
    _raw_cat = pd.concat([_raw_parts[d].loc[_shared_ids].add_prefix(f"{d}__") for d in _ds_list], axis=1)

    _z_parts = []
    for _d in _ds_list:
        _sub = _raw_parts[_d].loc[_shared_ids]
        _v = _sub.values.ravel()
        _fin = _v[np.isfinite(_v)]
        _already_log2 = (
            DATASETS_CFG.get(_d, {}).get("value_scale") == "log2"
            or DATASETS_CFG.get(_d, {}).get("transform") == "log2_x_plus_1"
            or (_fin.size > 0 and np.min(_fin) >= 0 and np.max(_fin) <= ANALYSIS_CFG["geo_log2_range_cutoff"])
        )
        _logm = _sub if _already_log2 else np.log2(_sub.clip(lower=0.0) + ANALYSIS_CFG["log2_pseudocount"])
        _row_sd = _logm.std(axis=1, skipna=True).replace(0.0, 1.0).fillna(1.0)
        _zm = _logm.sub(_logm.mean(axis=1, skipna=True), axis=0).div(_row_sd, axis=0)
        _z_parts.append(_zm.add_prefix(f"{_d}__"))
    _aligned_cat = pd.concat(_z_parts, axis=1)

    VIABLE_JOINED_RAW[_gname] = _raw_cat
    VIABLE_JOINED_ALIGNED[_gname] = _aligned_cat
    joined_summaries.append({
        "Joining_Group": _gname,
        "ID_Space": _jg["id_space"],
        "Features": int(_raw_cat.shape[0]),
        "Samples": int(_raw_cat.shape[1]),
        "Post_Join_NaN_%": round(float(_raw_cat.isna().mean().mean() * 100), 2),
        "Post_Join_Zero_%": round(float(((_raw_cat == 0) & _raw_cat.notna()).mean().mean() * 100), 2),
    })

joined_summary_df = pd.DataFrame(joined_summaries)
display(joined_summary_df)"""),
        ("md", "### 12.5 Primary Viable Joined Proteomics Group: Unaligned vs Within-Study Z-Score PCA"),
        ("code", """_pca_grp_name = next((g["name"] for g in ANALYSIS_CFG["joining_groups"] if g["name"] in VIABLE_JOINED_RAW), None)
fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6))
if _pca_grp_name is not None:
    _j_raw = VIABLE_JOINED_RAW[_pca_grp_name]
    _j_aln = VIABLE_JOINED_ALIGNED[_pca_grp_name]
    _studies = sorted({c.split("__")[0] for c in _j_aln.columns})
    _cmap = plt.cm.tab10(np.linspace(0, 1, max(len(_studies), 1)))
    for _ax, _jmat, _ttl in [
        (axes[0], _j_raw, f"{_pca_grp_name[:38]}...\\nRaw Scale (Batch Dominated)"),
        (axes[1], _j_aln, f"{_pca_grp_name[:38]}...\\nWithin-Study Aligned (Z-Score)"),
    ]:
        _jm = _jmat.loc[_jmat.isna().mean(axis=1) <= ANALYSIS_CFG["pca_max_missingness"]].copy()
        _med = _jm.median(axis=1, skipna=True)
        _val = _med.notna()
        _jm = _jm.loc[_val].T.fillna(_med.loc[_val]).T
        _X = StandardScaler().fit_transform(_jm.T.values)
        _pca = PCA(n_components=min(2, _X.shape[0], _X.shape[1]), random_state=ANALYSIS_CFG["random_seed"]).fit(_X)
        _coords = _pca.transform(_X)
        _vr = _pca.explained_variance_ratio_
        for _si, _study in enumerate(_studies):
            _mask = [s.startswith(f"{_study}__") for s in _jm.columns]
            _ax.scatter(_coords[_mask, 0], _coords[_mask, 1], label=_study, color=_cmap[_si], s=55, alpha=0.85)
        _ax.set_xlabel(f"PC1 ({_vr[0]*100:.1f}%)")
        _ax.set_ylabel(f"PC2 ({_vr[1]*100:.1f}%)")
        _ax.set_title(_ttl, fontsize=9.5)
        _ax.legend()
plt.tight_layout()
fig.savefig(str(SHARED_DIR / "figures" / "12b_Organoid_Joining_Before_After_PCA.png"), dpi=ANALYSIS_CFG["figure_dpi"])
plt.show()
plt.close(fig)"""),

        # =====================================================================
        # 13. CROSS-DATASET CONCORDANCE & SHARED SIGNATURES
        # =====================================================================
        ("md", "---\n## 13. Cross-Dataset Concordance, Shared AKI/Organoid/EV Signatures & Master Synthesis\n"
               "### 13.1 Compile Master Cross-Dataset EDA Summary Table (From In-Memory Run State)"),
        ("code", """rows = []
misev_matrix = {}
comp_map = {}
marker_dataset_counts = {}
for _ds_id in DATASETS_CFG:
    if _ds_id not in DATASET_SUMMARIES:
        continue
    s = DATASET_SUMMARIES[_ds_id]
    comp_map[s["dataset_id"]] = s["compartment"]
    m = s.get("misev", {})
    rows.append({
        "Dataset": s["dataset_id"],
        "Compartment": s["compartment"],
        "Species": s.get("species", ""),
        "Features": s.get("n_features", s.get("n_cells", 0)),
        "Samples": s.get("n_samples", 0),
        "Missing_%": s.get("missing_pct", "N/A"),
        "MISEV_Cat1": m.get("n_cat1", 0),
        "MISEV_Cat2": m.get("n_cat2", 0),
        "MISEV_Cat3": m.get("n_cat3", 0),
        "AKI_Markers": m.get("n_aki_markers", 0),
        "Feasibility": s.get("statistical_feasibility", "")
    })
    if m:
        all_m = set(m.get("cat1_surface", []) + m.get("cat2_cytosol", []) + m.get("cat3_coisolated", []))
        misev_matrix[s["dataset_id"]] = {k: (1 if k in all_m else 0) for k in (MISEV_CAT1_SURFACE + MISEV_CAT2_CYTOSOL + MISEV_CAT3_COISOLATED)}
        for grp_k, cat_lbl in [
            ("cat1_surface", "MISEV_Cat1_Surface"),
            ("cat2_cytosol", "MISEV_Cat2_Cytosol"),
            ("cat3_coisolated", "MISEV_Cat3_Coisolated"),
            ("aki_maladaptive_markers", "AKI_Maladaptive_Marker"),
        ]:
            for g in m.get(grp_k, []):
                marker_dataset_counts.setdefault(g, {"gene": g, "category": cat_lbl, "datasets": set()})["datasets"].add(s["dataset_id"])

master_df = pd.DataFrame(rows)
master_df.to_csv(SHARED_DIR / "eda_summaries" / "MASTER_EDA_SUMMARY.csv", index=False)
print(f"Compiled MASTER_EDA_SUMMARY.csv ({len(master_df)} human datasets).")"""),
        *preview_cells("master_df", "Master Cross-Dataset EDA Summary"),
        ("md", "### 13.2 Full Master Cross-Dataset EDA Summary Table"),
        ("code", """display(master_df)"""),
        ("md", "### 13.3 Build Cross-Compartment Effect-Size (`log2FC`) Matrix (From In-Memory DE State)"),
        ("code", """lfc_dict = {}
for ds_id, d_orig in DATASET_DES.items():
    if d_orig is None or d_orig.empty or "log2FC" not in d_orig.columns or "feature" not in d_orig.columns:
        continue
    d = d_orig.copy()
    label = f"{ds_id} ({comp_map.get(ds_id, '')[:22]})"
    d["gene"] = d["feature"].astype(str).str.split(";").str[0].str.strip().str.upper()
    d = d[(d["gene"] != "") & (d["gene"] != "NAN")].drop_duplicates(subset=["gene"])
    lfc_dict[label] = d.set_index("gene")["log2FC"]

lfc_mat = pd.DataFrame(lfc_dict)
_min_overlap = int(ANALYSIS_CFG["min_de_overlap_genes"])
valid_cols = [c for c in lfc_mat.columns if lfc_mat[c].notna().sum() >= _min_overlap and lfc_mat.index.intersection(AKI_MALADAPTIVE_MARKERS).size > 0]
lfc_mat = lfc_mat[valid_cols]

min_ds = ANALYSIS_CFG["min_shared_datasets_for_corr"]
shared_lfc = lfc_mat[lfc_mat.notna().sum(axis=1) >= min_ds]
print(f"Valid DE datasets={len(lfc_mat.columns)}; genes with log2FC across >= {min_ds} datasets: {len(shared_lfc)}")"""),
        *preview_cells("lfc_mat", "Cross-Compartment log2FC Concordance Matrix"),
        ("md", "### 13.4 Cross-Compartment Spearman `log2FC` Correlation Matrix"),
        ("code", """corr = shared_lfc.replace([np.inf, -np.inf], np.nan).corr(method="spearman")
display(corr.round(3))"""),
        ("md", "### 13.5 AKI & Maladaptive Repair Markers Across Compartments"),
        ("code", """aki_sub = lfc_mat.loc[lfc_mat.index.intersection(AKI_MALADAPTIVE_MARKERS)]
aki_sub.to_csv(SHARED_DIR / "eda_summaries" / "AKI_Maladaptive_Markers_CrossDataset_log2FC.csv")
display(aki_sub.round(2))"""),
        ("md", "### 13.6 MISEV2023 Marker Presence & Cross-Compartment Concordance Heatmaps"),
        ("code", """fig, axes = plt.subplots(1, 2, figsize=(15, 5.5))
if misev_matrix:
    mm = pd.DataFrame(misev_matrix).T
    axes[0].imshow(mm.values, cmap="YlGn", aspect="auto")
    axes[0].set_yticks(range(len(mm.index)))
    axes[0].set_yticklabels(mm.index, fontsize=8)
    axes[0].set_xticks(range(len(mm.columns)))
    axes[0].set_xticklabels(mm.columns, rotation=75, fontsize=7)
    axes[0].set_title("MISEV2023 Cat 1-3 Marker Presence Across Human Proteomics Datasets")

vlim = float(np.nanmax(np.abs(corr.values[np.triu_indices_from(corr.values, k=1)]))) if corr.shape[0] > 1 else 0.5
vlim = max(0.3, min(1.0, round(vlim + 0.05, 2)))
im1 = axes[1].imshow(corr.values, cmap="RdBu_r", vmin=-vlim, vmax=vlim, aspect="auto")
axes[1].set_yticks(range(len(corr.index)))
axes[1].set_yticklabels(corr.index, fontsize=7)
axes[1].set_xticks(range(len(corr.columns)))
axes[1].set_xticklabels(corr.columns, rotation=45, ha="right", fontsize=7)
axes[1].set_title("Cross-Compartment Effect-Size (log2FC) Spearman Correlation")
plt.colorbar(im1, ax=axes[1], fraction=0.046)
plt.tight_layout()
fig.savefig(str(SHARED_DIR / "figures" / "12_Cross_Dataset_MISEV_and_Concordance.png"), dpi=ANALYSIS_CFG["figure_dpi"])
plt.show()
plt.close(fig)"""),
        ("md", "### 13.7 Multi-Dataset Shared MISEV & AKI Markers Summary"),
        ("code", """shared_markers_df = pd.DataFrame([
    {"gene": v["gene"], "category": v["category"], "n_datasets": len(v["datasets"])}
    for v in marker_dataset_counts.values()
    if len(v["datasets"]) >= int(ANALYSIS_CFG["kg_min_shared_datasets"])
]).sort_values(["n_datasets", "gene"], ascending=[False, True]).reset_index(drop=True)
display(shared_markers_df.head(ANALYSIS_CFG["kg_top_de_features"]))"""),
    ]

    return [make_nb(MASTER_NB_NAME, cells)]


if __name__ == "__main__":
    nbs = build_all()
    for p in nbs:
        exec_nb(p, timeout=600)
    print("UNIFIED_MASTER_NOTEBOOK_EXECUTED_FROM_NOTEBOOKS_CWD", flush=True)
