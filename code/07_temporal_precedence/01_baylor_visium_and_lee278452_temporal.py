"""
Temporal Order & Subclonal Precedence Analysis (2026-11-24) — Script 01:
Tests whether positional identity breakdown (ALX3 loss / ectopic HOX derepression)
precedes or follows genetic/proliferative malignancy across:
  1) Baylor Anterior Meningiomas (n=58 overall; n=30 NF2/22q) — Oncogenetic Event Precedence & McNemar Asymmetry
  2) UCSF Bulk RNA-seq (GSE183653, n=185) — Stage/Group Onset Ordering (WHO 1->2->3; Merlin-intact -> Immune -> Hypermitotic)
  3) Lee et al. 2025 Longitudinal snRNA-seq (GSE278452, 74,979 nuclei, 7 paired Primary vs Recurrent patients = 14 specimens)
     — Paired Primary->Recurrence evolution AND Within-Tumor Subclonal (chr1p-low vs high; Cycling+ vs Cycling-) analysis
  4) Maas et al. 2026 Spatial Visium (GSE313694, 42 sections / 37 unique tumors)
     — Intratumoral proliferative hotspots & chr1p-depleted spatial zones vs quiescent tumor regions
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import io as spio
from scipy import sparse, stats

warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
DATA = ROOT / "data"
OUT = ROOT / "results/temporal_order_20261124"
OUT.mkdir(parents=True, exist_ok=True)

CC_GENES = ["MKI67", "TOP2A", "BIRC5", "CCNB1", "CCNB2", "CDC20", "AURKA", "AURKB", "FOXM1", "PCNA"]
FB17_GENES = ["ALX3", "UBL4B", "ALX4", "EMX2", "SIX2", "TFAP2B", "MAB21L1", "ALX1", "TUBB2B",
              "PLXNC1", "CACNA2D3", "PPP1R36", "LDHC", "TKTL1", "PRKCG", "BTK", "KLHL13"]
NEO_HOX14 = ["HOXA2", "HOXA3", "HOXB2", "HOXB3", "HOXC4"]
HOX1_4_ALL = ["HOXA1", "HOXA2", "HOXA3", "HOXA4", "HOXB1", "HOXB2", "HOXB3", "HOXB4", "HOXC4", "HOXD1", "HOXD3", "HOXD4"]
HOX5_8 = ["HOXA5", "HOXA6", "HOXA7", "HOXB5", "HOXB6", "HOXB7", "HOXB8", "HOXC5", "HOXC6", "HOXC8", "HOXD8"]
HOX9_13 = ["HOXA9", "HOXA10", "HOXA11", "HOXA13", "HOXB9", "HOXB13", "HOXC9", "HOXC10", "HOXC11", "HOXC12", "HOXC13", "HOXD9", "HOXD10", "HOXD11", "HOXD12", "HOXD13"]
TOPIC17 = ["MGP", "ATP1B1", "COL8A1", "SLC26A7", "BMPER", "NPPC", "FXYD5", "MRLN", "SAMD11", "ADAMTSL3", "MFAP5", "KCNJ2", "FXYD7"]
TOPIC30 = ["SLC4A4", "KCNMA1", "SLC26A2", "EFEMP1", "SLC47A1", "ADAMTSL1", "LINGO2", "FGL2", "TLL1", "DNASE1L3", "SLC26A7", "PLXNA4", "PPDPFL", "NPNT", "DIRAS2"]


def mcnemar_exact_p(n_10: int, n_01: int) -> float:
    n_disc = n_10 + n_01
    if n_disc == 0:
        return 1.0
    return float(stats.binomtest(n_10, n_disc, 0.5, alternative="two-sided").pvalue)


# ==============================================================================
# 1. BAYLOR ANTERIOR MENINGIOMAS: ONCOGENETIC EVENT PRECEDENCE / SUPERSET TEST
# ==============================================================================
print("=== 1. BAYLOR ANTERIOR EVENT PRECEDENCE & McNEMAR ASYMMETRY ===", flush=True)
ant = pd.read_csv(ROOT / "results/revision_20261120/Baylor58_Anterior_Patient_Table.csv")
b110 = pd.read_csv(ROOT / "results/reaudit_20261118/bulk_logic/Baylor110_fresh_scores_metadata.csv")
hox_cols = [c for c in b110.columns if "HOX" in c]
ant = ant.merge(b110[["Sample"] + hox_cols], on="Sample", how="left")

hox14_col = next(c for c in hox_cols if "1_4" in c)
hox913_col = next(c for c in hox_cols if "9_13" in c)

for sub_name, df_s in [("Baylor_Anterior_All_n58", ant.copy()), ("Baylor_Anterior_NF2_22q_n30", ant[ant["NF2_22q"] == 1].copy())]:
    ev = pd.DataFrame(index=df_s.index)
    ev["NF2_22q_Alt"] = (df_s["NF2_22q"] == 1).astype(int)
    ev["Chr1p_Loss"] = (df_s["Loss1p"] == 1).astype(int)
    ev["CellCycle_High_Zgt0"] = (df_s["CellCycle_Z"] > 0.0).astype(int)
    ev["MIB1_ge5pct"] = (df_s["MIB_num"] >= 5.0).astype(float).where(df_s["MIB_num"].notna())
    ev["MenG_C"] = np.where(df_s["MenG"].isin(["MenG A", "MenG B", "MenG C"]), (df_s["MenG"] == "MenG C").astype(float), np.nan)
    ev["WHO_Grade_II"] = (df_s["Grade_High"] == 1).astype(int)
    ev["ALX3_RNA_lt10CPM"] = (df_s["ALX3_CPM"] < 10.0).astype(int)
    ev["ALX3_HyperMeth_gt045"] = (df_s["ALX3_All_Beta"] > 0.45).astype(int)
    ev["ALX3_Severe_lt5CPM"] = (df_s["ALX3_CPM"] < 5.0).astype(int)
    ev["HOX9_13_Zgt05"] = (df_s[hox913_col] > 0.5).astype(int)
    ev["HOX1_4_Zgt05"] = (df_s[hox14_col] > 0.5).astype(int)

    print(f"\n--- Event Prevalence in {sub_name} (n={len(df_s)}) ---")
    prev = pd.DataFrame({
        "Event": ev.columns,
        "n_valid": [int(ev[c].notna().sum()) for c in ev.columns],
        "n_pos": [int((ev[c] == 1).sum()) for c in ev.columns],
        "Pct_pos": [100.0 * float(ev[c].mean()) for c in ev.columns],
    }).sort_values("Pct_pos", ascending=False)
    print(prev.to_string(index=False))

    # Pairwise precedence between Malignancy/Genetic events and Positional Loss events
    mal_events = ["NF2_22q_Alt", "Chr1p_Loss", "CellCycle_High_Zgt0", "MIB1_ge5pct", "MenG_C", "WHO_Grade_II"]
    pos_events = ["ALX3_RNA_lt10CPM", "ALX3_HyperMeth_gt045", "ALX3_Severe_lt5CPM", "HOX9_13_Zgt05", "HOX1_4_Zgt05"]
    prec_rows = []
    for me in mal_events:
        if sub_name.endswith("n30") and me == "NF2_22q_Alt":
            continue
        for pe in pos_events:
            pair = ev[[me, pe]].dropna()
            a = pair[me].astype(int)
            b = pair[pe].astype(int)
            n_both = int(((a == 1) & (b == 1)).sum())
            n_mal_only = int(((a == 1) & (b == 0)).sum())
            n_pos_only = int(((a == 0) & (b == 1)).sum())
            n_neither = int(((a == 0) & (b == 0)).sum())
            p_mcn = mcnemar_exact_p(n_mal_only, n_pos_only)
            prec_idx = (n_mal_only - n_pos_only) / max(1, n_mal_only + n_pos_only)
            prec_rows.append({
                "Subset": sub_name,
                "Malignancy_Event": me,
                "Positional_Event": pe,
                "n_valid": len(pair),
                "Both_11": n_both,
                "MalOnly_10": n_mal_only,
                "PosOnly_01": n_pos_only,
                "Neither_00": n_neither,
                "P_Pos_given_Mal": n_both / max(1, n_both + n_mal_only),
                "P_Mal_given_Pos": n_both / max(1, n_both + n_pos_only),
                "Precedence_Asymmetry": prec_idx,
                "McNemar_Exact_P": p_mcn,
            })
    prec_df = pd.DataFrame(prec_rows)
    prec_df.to_csv(OUT / f"{sub_name}_precedence_matrix.csv", index=False)
    if sub_name.endswith("n30"):
        print("\n--- Key Precedence Pairs inside NF2/22q Anterior (n=30; MalOnly_10 > PosOnly_01 => Malignancy/1p is Superset/Earlier) ---")
        print(prec_df[["Malignancy_Event", "Positional_Event", "Both_11", "MalOnly_10", "PosOnly_01", "P_Mal_given_Pos", "McNemar_Exact_P"]].round(4).to_string(index=False))


# ==============================================================================
# 2. UCSF BULK RNA-SEQ (n=185): STAGE ONSET ACROSS WHO GRADES & MOLECULAR GROUPS
# ==============================================================================
print("\n=== 2. UCSF GSE183653 (n=185) STAGE-BY-STAGE ONSET ORDERING ===", flush=True)
u_meta = pd.read_csv(ROOT / "results/reaudit_20261118/bulk_logic/UCSF185_fresh_scores_metadata.csv")
tpm = pd.read_csv(DATA / "GSE183653_meningioma_tpm.csv.gz", index_col=0)
if tpm.index.duplicated().any():
    tpm = tpm.groupby(level=0).sum()
scol = "Sample" if "Sample" in u_meta.columns else u_meta.columns[0]
u_meta = u_meta[u_meta[scol].isin(tpm.columns)].copy().reset_index(drop=True)
T_sub = tpm[u_meta[scol].tolist()]
L_sub = np.log2(T_sub + 1.0)

u_meta["ALX3_TPM"] = T_sub.loc["ALX3"].values
u_meta["NeoHOX14_TPM"] = T_sub.loc[[g for g in NEO_HOX14 if g in T_sub.index]].sum(axis=0).values
u_meta["HOX9_13_TPM"] = T_sub.loc[[g for g in HOX9_13 if g in T_sub.index]].sum(axis=0).values
u_meta["CellCycle_TPM"] = T_sub.loc[[g for g in CC_GENES if g in T_sub.index]].mean(axis=0).values
u_meta["FB17_logMean"] = L_sub.loc[[g for g in FB17_GENES if g in L_sub.index]].mean(axis=0).values
u_meta["Topic17_logMean"] = L_sub.loc[[g for g in TOPIC17 if g in L_sub.index]].mean(axis=0).values
u_meta["Topic30_logMean"] = L_sub.loc[[g for g in TOPIC30 if g in L_sub.index]].mean(axis=0).values

w_col = next(c for c in u_meta.columns if "grade" in c.lower() or "who" in c.lower())
g_col = next(c for c in u_meta.columns if "group" in c.lower() or "subtype" in c.lower() or "mol" in c.lower())

for grp_by in [w_col, g_col]:
    u_sum = u_meta.groupby(grp_by, dropna=False).agg(
        n=(scol, "count"),
        CellCycle_TPM_med=("CellCycle_TPM", "median"),
        ALX3_TPM_med=("ALX3_TPM", "median"),
        Pct_ALX3_lt1TPM=("ALX3_TPM", lambda x: 100.0 * (x < 1.0).mean()),
        FB17_log_med=("FB17_logMean", "median"),
        NeoHOX14_TPM_med=("NeoHOX14_TPM", "median"),
        Pct_NeoHOX14_gt5TPM=("NeoHOX14_TPM", lambda x: 100.0 * (x > 5.0).mean()),
        HOX9_13_TPM_med=("HOX9_13_TPM", "median"),
        Pct_HOX9_13_gt5TPM=("HOX9_13_TPM", lambda x: 100.0 * (x > 5.0).mean()),
        Topic30_log_med=("Topic30_logMean", "median"),
    ).reset_index()
    print(f"\nUCSF stratified by {grp_by}:")
    print(u_sum.round(3).to_string(index=False))
    u_sum.to_csv(OUT / f"UCSF185_stage_onset_by_{grp_by}.csv", index=False)


# ==============================================================================
# 3. LEE ET AL. 2025 (GSE278452): 7 PAIRED PRIMARY->RECURRENCE + SUBCLONAL
# ==============================================================================
print("\n=== 3. LEE ET AL. 2025 (GSE278452: 7 PAIRED PRIMARY->RECURRENCE PATIENTS, 74,979 NUCLEI) ===", flush=True)
coords_df = pd.read_csv(ROOT / "results/revision_20261121_dosage/hg38_gene_coords.csv").drop_duplicates("Gene")
gene_coords = dict(zip(coords_df["Gene"], zip(coords_df["Chr"].astype(str), coords_df["Start"].astype(int))))

agg = pd.read_csv(DATA / "GSE278452_aggregation.csv.gz")
idx_to_samp = {i + 1: s for i, s in enumerate(agg["sample_id"].values)}
bar = pd.read_csv(DATA / "GSE278452_barcodes.tsv.gz", sep="\t", header=None)[0].values
cell_ids = [f"{idx_to_samp[int(b.rsplit('-', 1)[1])]}_{b.rsplit('-', 1)[0]}-1" for b in bar]

ct278 = pd.read_csv(DATA / "GSE278452_celltype_annotations.csv.gz")
qc278 = pd.read_csv(DATA / "GSE278452_qc_metrics_with_metadata.csv.gz")
meta278 = pd.DataFrame({"cell_id": cell_ids, "col_idx": np.arange(len(cell_ids))})
meta278 = meta278.merge(ct278, on="cell_id", how="left").merge(qc278, on="cell_id", how="left")
m_ann = meta278[meta278["cell_type"].notna()].copy().reset_index(drop=True)
print(f"GSE278452 annotated nuclei={len(m_ann)}; qc columns={list(qc278.columns)}", flush=True)

# Extract patient and Primary/Recurrent stage from sample name (e.g. MEN01-P vs MEN01-R)
lee_pb_ref = pd.read_csv(ROOT / "results/enhancement_20261118/sc_rnaseq/GSE278452_sample_compartment_pseudobulk.csv")
samp_stage = lee_pb_ref[["sample", "patient", "stage"]].drop_duplicates()
m_ann = m_ann.merge(samp_stage, on="sample", how="left")

feat278 = pd.read_csv(DATA / "GSE278452_features.tsv.gz", sep="\t", header=None)
genes278 = feat278[1].astype(str).values
g2idx = {g: i for i, g in enumerate(genes278)}

g_chr = np.array([gene_coords.get(g, ("UNK", 0))[0] for g in genes278])
g_pos = np.array([gene_coords.get(g, ("UNK", 0))[1] for g in genes278])

mtx_full = spio.mmread(str(DATA / "GSE278452_matrix.mtx.gz")).tocsr()
mtx = mtx_full[:, m_ann["col_idx"].values].tocsr()
del mtx_full

expr_rate = np.asarray((mtx > 0).mean(axis=1)).ravel() >= 0.02
idx_1p = np.where((g_chr == "1") & (g_pos > 0) & (g_pos < 121700000) & expr_rate & (~np.isin(genes278, ["ALX3", "UBL4B", "SLC6A17"])))[0]
idx_1q = np.where((g_chr == "1") & (g_pos >= 125000000) & expr_rate)[0]
idx_22q = np.where((g_chr == "22") & (g_pos >= 15000000) & expr_rate)[0]
idx_14q = np.where((g_chr == "14") & (g_pos >= 18200000) & expr_rate)[0]
idx_ref = np.where(np.isin(g_chr, [str(x) for x in [2,3,4,5,7,8,9,11,12,13,15,16,17,18,19,20,21]]) & expr_rate)[0]

tot_umi = np.asarray(mtx.sum(axis=0)).ravel().astype(float)
u_ref = np.asarray(mtx[idx_ref, :].sum(axis=0)).ravel().astype(float)
u_1p = np.asarray(mtx[idx_1p, :].sum(axis=0)).ravel().astype(float)
u_1q = np.asarray(mtx[idx_1q, :].sum(axis=0)).ravel().astype(float)
u_22q = np.asarray(mtx[idx_22q, :].sum(axis=0)).ravel().astype(float)
u_14q = np.asarray(mtx[idx_14q, :].sum(axis=0)).ravel().astype(float)

def sum_genes(glist):
    ix = [g2idx[g] for g in glist if g in g2idx]
    if not ix:
        return np.zeros(mtx.shape[1], dtype=float)
    return np.asarray(mtx[ix, :].sum(axis=0)).ravel().astype(float)

m_ann["tot_umi"] = tot_umi
m_ann["u_ref"] = u_ref
m_ann["u_1p"] = u_1p
m_ann["u_1q"] = u_1q
m_ann["u_22q"] = u_22q
m_ann["u_14q"] = u_14q
m_ann["frac_1p"] = np.where(u_ref > 0, u_1p / u_ref, np.nan)
m_ann["frac_22q"] = np.where(u_ref > 0, u_22q / u_ref, np.nan)
m_ann["u_ALX3"] = sum_genes(["ALX3"])
m_ann["u_ALX4"] = sum_genes(["ALX4"])
m_ann["u_FB17"] = sum_genes(FB17_GENES)
m_ann["u_NeoHOX14"] = sum_genes(NEO_HOX14)
m_ann["u_HOXD3"] = sum_genes(["HOXD3"])
m_ann["u_HOX58"] = sum_genes(HOX5_8)
m_ann["u_HOX913"] = sum_genes(HOX9_13)
m_ann["u_CC10"] = sum_genes(CC_GENES)
m_ann["u_MKI67"] = sum_genes(["MKI67"])
m_ann["u_TOP2A"] = sum_genes(["TOP2A"])
m_ann["u_Topic17"] = sum_genes(TOPIC17)
m_ann["u_Topic30"] = sum_genes(TOPIC30)

# Diploid reference per patient (Endothelial + Macrophage + NK/T + B + Dendritic)
dip_types = {"Endothelial cells", "Macrophage", "NK/T cells", "B cell", "Dendritic cell"}
pat_dip = {}
for pat, gdf in m_ann[m_ann["cell_type"].isin(dip_types)].groupby("patient"):
    r_s = gdf["u_ref"].sum()
    pat_dip[pat] = {
        "f1p": gdf["u_1p"].sum() / r_s,
        "f1q": gdf["u_1q"].sum() / r_s,
        "f22q": gdf["u_22q"].sum() / r_s,
        "f14q": gdf["u_14q"].sum() / r_s,
    }

# 3A. Paired Primary vs Recurrence table across all 7 patients (14 specimens)
lee_spec_rows = []
cancer_df = m_ann[m_ann["cell_type"] == "Cancer cells"].copy()
for (pat, stg, samp), gdf in cancer_df.groupby(["patient", "stage", "sample"]):
    tu = gdf["tot_umi"].sum()
    ru = gdf["u_ref"].sum()
    dip = pat_dip[pat]
    lee_spec_rows.append({
        "patient": pat,
        "stage": stg,
        "sample": samp,
        "n_cancer_nuclei": len(gdf),
        "tot_umi": tu,
        "log2_chr22q": float(np.log2((gdf["u_22q"].sum() / ru) / dip["f22q"])),
        "log2_chr1p": float(np.log2((gdf["u_1p"].sum() / ru) / dip["f1p"])),
        "log2_chr14q": float(np.log2((gdf["u_14q"].sum() / ru) / dip["f14q"])),
        "log2_chr1q": float(np.log2((gdf["u_1q"].sum() / ru) / dip["f1q"])),
        "ALX3_CPM": float(1e6 * gdf["u_ALX3"].sum() / tu),
        "ALX4_CPM": float(1e6 * gdf["u_ALX4"].sum() / tu),
        "FB17_CPM": float(1e6 * gdf["u_FB17"].sum() / tu),
        "NeoHOX14_CPM": float(1e6 * gdf["u_NeoHOX14"].sum() / tu),
        "HOX58_CPM": float(1e6 * gdf["u_HOX58"].sum() / tu),
        "HOX913_CPM": float(1e6 * gdf["u_HOX913"].sum() / tu),
        "HOXD3_CPM": float(1e6 * gdf["u_HOXD3"].sum() / tu),
        "CellCycle10_CPM": float(1e6 * gdf["u_CC10"].sum() / tu),
        "MKI67_CPM": float(1e6 * gdf["u_MKI67"].sum() / tu),
        "TOP2A_CPM": float(1e6 * gdf["u_TOP2A"].sum() / tu),
        "Pct_Cycling_CCge2": float(100.0 * (gdf["u_CC10"] >= 2).mean()),
        "Topic17_CPM": float(1e6 * gdf["u_Topic17"].sum() / tu),
        "Topic30_CPM": float(1e6 * gdf["u_Topic30"].sum() / tu),
    })
lee_spec_df = pd.DataFrame(lee_spec_rows).sort_values(["patient", "stage"])
lee_spec_df.to_csv(OUT / "GSE278452_14specimens_Primary_vs_Recurrent_Cancer.csv", index=False)

# Build paired Primary -> Recurrent deltas across the 7 patients
p_df = lee_spec_df[lee_spec_df["stage"].str.lower().str.startswith("prim")].set_index("patient")
r_df = lee_spec_df[~lee_spec_df["stage"].str.lower().str.startswith("prim")].set_index("patient")
common_p = sorted(set(p_df.index) & set(r_df.index))
pair_rows = []
for pat in common_p:
    pr, rc = p_df.loc[pat], r_df.loc[pat]
    # Single-nucleus Wilcoxon for chr1p fraction shift between R and P cancer nuclei (>=1000 UMI)
    c_p = cancer_df[(cancer_df["patient"] == pat) & (cancer_df["sample"] == pr["sample"]) & (cancer_df["tot_umi"] >= 1000)]["frac_1p"]
    c_r = cancer_df[(cancer_df["patient"] == pat) & (cancer_df["sample"] == rc["sample"]) & (cancer_df["tot_umi"] >= 1000)]["frac_1p"]
    p_1p_cell = float(stats.mannwhitneyu(c_r, c_p).pvalue) if (len(c_p) >= 20 and len(c_r) >= 20) else np.nan
    pair_rows.append({
        "patient": pat,
        "n_P": int(pr["n_cancer_nuclei"]), "n_R": int(rc["n_cancer_nuclei"]),
        "chr1p_P": pr["log2_chr1p"], "chr1p_R": rc["log2_chr1p"], "d_chr1p": rc["log2_chr1p"] - pr["log2_chr1p"], "cell_1p_MW_P": p_1p_cell,
        "chr14q_P": pr["log2_chr14q"], "chr14q_R": rc["log2_chr14q"], "d_chr14q": rc["log2_chr14q"] - pr["log2_chr14q"],
        "CC10_P": pr["CellCycle10_CPM"], "CC10_R": rc["CellCycle10_CPM"], "dlog2_CC10": np.log2((rc["CellCycle10_CPM"] + 1) / (pr["CellCycle10_CPM"] + 1)),
        "ALX3_P": pr["ALX3_CPM"], "ALX3_R": rc["ALX3_CPM"], "dlog2_ALX3": np.log2((rc["ALX3_CPM"] + 1) / (pr["ALX3_CPM"] + 1)),
        "FB17_P": pr["FB17_CPM"], "FB17_R": rc["FB17_CPM"], "dlog2_FB17": np.log2((rc["FB17_CPM"] + 1) / (pr["FB17_CPM"] + 1)),
        "NeoHOX14_P": pr["NeoHOX14_CPM"], "NeoHOX14_R": rc["NeoHOX14_CPM"], "dlog2_NeoHOX14": np.log2((rc["NeoHOX14_CPM"] + 1) / (pr["NeoHOX14_CPM"] + 1)),
        "HOX913_P": pr["HOX913_CPM"], "HOX913_R": rc["HOX913_CPM"], "dlog2_HOX913": np.log2((rc["HOX913_CPM"] + 1) / (pr["HOX913_CPM"] + 1)),
        "Topic30_P": pr["Topic30_CPM"], "Topic30_R": rc["Topic30_CPM"], "dlog2_Topic30": np.log2((rc["Topic30_CPM"] + 1) / (pr["Topic30_CPM"] + 1)),
    })
pair_df = pd.DataFrame(pair_rows)
pair_df.to_csv(OUT / "GSE278452_7Pairs_Longitudinal_Evolution.csv", index=False)
print("\n--- GSE278452 7 Paired Primary -> Recurrence Cancer Evolution ---")
print(pair_df[["patient", "n_P", "n_R", "chr1p_P", "chr1p_R", "CC10_P", "CC10_R", "ALX3_P", "ALX3_R", "NeoHOX14_P", "NeoHOX14_R", "HOX913_P", "HOX913_R"]].round(2).to_string(index=False))

# 3B. Within-Specimen Subclonal Analysis in GSE278452 (chr1p-Low vs chr1p-High AND Cycling+ vs Cycling-)
subc_rows = []
for samp, gdf in cancer_df[cancer_df["tot_umi"] >= 1000].groupby("sample"):
    if len(gdf) < 100:
        continue
    pat = gdf["patient"].iloc[0]
    stg = gdf["stage"].iloc[0]
    q33, q67 = gdf["frac_1p"].quantile([1/3, 2/3])
    lo1p = gdf[gdf["frac_1p"] <= q33]
    hi1p = gdf[gdf["frac_1p"] >= q67]
    cyc_pos = gdf[gdf["u_CC10"] >= 2]
    cyc_neg = gdf[gdf["u_CC10"] == 0]

    def p_cpm(d, col):
        s = d["tot_umi"].sum()
        return float(1e6 * d[col].sum() / s) if s > 0 else np.nan

    subc_rows.append({
        "sample": samp, "patient": pat, "stage": stg, "n_qc1000": len(gdf),
        "ALX3_1pLow": p_cpm(lo1p, "u_ALX3"), "ALX3_1pHigh": p_cpm(hi1p, "u_ALX3"),
        "FB17_1pLow": p_cpm(lo1p, "u_FB17"), "FB17_1pHigh": p_cpm(hi1p, "u_FB17"),
        "NeoHOX14_1pLow": p_cpm(lo1p, "u_NeoHOX14"), "NeoHOX14_1pHigh": p_cpm(hi1p, "u_NeoHOX14"),
        "HOX913_1pLow": p_cpm(lo1p, "u_HOX913"), "HOX913_1pHigh": p_cpm(hi1p, "u_HOX913"),
        "CC10_1pLow": p_cpm(lo1p, "u_CC10"), "CC10_1pHigh": p_cpm(hi1p, "u_CC10"),
        "n_CycPos": len(cyc_pos), "n_CycNeg": len(cyc_neg),
        "ALX3_CycPos": p_cpm(cyc_pos, "u_ALX3"), "ALX3_CycNeg": p_cpm(cyc_neg, "u_ALX3"),
        "NeoHOX14_CycPos": p_cpm(cyc_pos, "u_NeoHOX14"), "NeoHOX14_CycNeg": p_cpm(cyc_neg, "u_NeoHOX14"),
        "HOX913_CycPos": p_cpm(cyc_pos, "u_HOX913"), "HOX913_CycNeg": p_cpm(cyc_neg, "u_HOX913"),
        "frac1p_CycPos": float(cyc_pos["u_1p"].sum() / max(1.0, cyc_pos["u_ref"].sum())),
        "frac1p_CycNeg": float(cyc_neg["u_1p"].sum() / max(1.0, cyc_neg["u_ref"].sum())),
    })
subc278 = pd.DataFrame(subc_rows)
subc278.to_csv(OUT / "GSE278452_within_specimen_subclonal_1p_and_cycling.csv", index=False)
print("\n--- GSE278452 Within-Tumor Subclonal Summary (14 specimens) ---")
print(subc278[["sample", "n_qc1000", "ALX3_1pLow", "ALX3_1pHigh", "CC10_1pLow", "CC10_1pHigh", "ALX3_CycPos", "ALX3_CycNeg", "NeoHOX14_CycPos", "NeoHOX14_CycNeg"]].round(2).to_string(index=False))


# ==============================================================================
# 4. MAAS VISIUM (GSE313694, 42 SECTIONS / 37 TUMORS): INTRATUMORAL SPATIAL FOCI
# ==============================================================================
print("\n=== 4. MAAS VISIUM (GSE313694) INTRATUMORAL PROLIFERATIVE FOCI vs QUIESCENT ZONES ===", flush=True)
v44 = pd.read_csv(ROOT / "results/enhancement_20261118/spatial_visium/Visium_44_sections_summary.csv")
v42 = v44[v44["cohort"] == "GSE313694"].copy().reset_index(drop=True)
vis_dir = DATA / "enhancement_20261118/spatial_visium/GSE313694"
h5_files = {p.name.split("_")[0]: p for p in vis_dir.glob("*_raw_feature_bc_matrix.h5")}

vis_foci_rows = []
for row in v42.itertuples():
    fp = h5_files.get(row.gsm)
    if fp is None:
        continue
    with h5py.File(fp, "r") as f:
        grp = f["matrix"]
        X = sparse.csc_matrix((grp["data"][:], grp["indices"][:], grp["indptr"][:]), shape=tuple(grp["shape"][:])).tocsr()
        gnames = [x.decode("utf-8", errors="ignore") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in grp["features"]["name"][:]]
    v_g2i = {}
    for idx_g, gn in enumerate(gnames):
        if gn not in v_g2i:
            v_g2i[gn] = idx_g

    spot_umi = np.asarray(X.sum(axis=0)).ravel().astype(float)
    sstr2_u = np.asarray(X[v_g2i["SSTR2"], :].todense()).ravel().astype(float) if "SSTR2" in v_g2i else np.zeros_like(spot_umi)
    # Keep high-confidence neoplastic-enriched tissue spots (UMI >= 1000 & SSTR2 >= 1)
    keep = (spot_umi >= 1000) & (sstr2_u >= 1)
    if keep.sum() < 100:
        continue
    Xk = X[:, keep]
    uk = spot_umi[keep]

    def v_sum(gl):
        ix = [v_g2i[g] for g in gl if g in v_g2i]
        return np.asarray(Xk[ix, :].sum(axis=0)).ravel().astype(float) if ix else np.zeros_like(uk)

    cc_u = v_sum(CC_GENES)
    alx_u = v_sum(["ALX3"])
    fb_u = v_sum([g for g in FB17_GENES if g != "UBL4B"])
    nhox_u = v_sum(NEO_HOX14)
    hox913_u = v_sum(HOX9_13)
    t30_u = v_sum(TOPIC30)

    cc_cpm = 1e6 * cc_u / uk
    q80 = np.quantile(cc_cpm, 0.80)
    hi_cc = cc_cpm >= q80
    lo_cc = cc_cpm < q80
    if hi_cc.sum() < 20 or lo_cc.sum() < 20:
        continue

    vis_foci_rows.append({
        "gsm": row.gsm,
        "unique_tumor": row.unique_tumor,
        "MC_bulk": row.MC_bulk,
        "WHO_grade": row.WHO_grade,
        "n_spots": int(keep.sum()),
        "ALX3_overall_CPM": float(1e6 * alx_u.sum() / uk.sum()),
        "ALX3_ProlifTop20_CPM": float(1e6 * alx_u[hi_cc].sum() / uk[hi_cc].sum()),
        "ALX3_QuiescBot80_CPM": float(1e6 * alx_u[lo_cc].sum() / uk[lo_cc].sum()),
        "NeoHOX14_ProlifTop20_CPM": float(1e6 * nhox_u[hi_cc].sum() / uk[hi_cc].sum()),
        "NeoHOX14_QuiescBot80_CPM": float(1e6 * nhox_u[lo_cc].sum() / uk[lo_cc].sum()),
        "HOX913_ProlifTop20_CPM": float(1e6 * hox913_u[hi_cc].sum() / uk[hi_cc].sum()),
        "HOX913_QuiescBot80_CPM": float(1e6 * hox913_u[lo_cc].sum() / uk[lo_cc].sum()),
        "Topic30_ProlifTop20_CPM": float(1e6 * t30_u[hi_cc].sum() / uk[hi_cc].sum()),
        "Topic30_QuiescBot80_CPM": float(1e6 * t30_u[lo_cc].sum() / uk[lo_cc].sum()),
    })

vis_df = pd.DataFrame(vis_foci_rows)
vis_tum = vis_df.groupby(["unique_tumor", "MC_bulk", "WHO_grade"], as_index=False).mean(numeric_only=True)
vis_tum.to_csv(OUT / "Maas_Visium_Intratumoral_ProliferativeFoci_vs_Quiescent.csv", index=False)

# Paired Wilcoxon across ALX3-expressing tumors (overall ALX3 >= 5 CPM)
alx_pos_vis = vis_tum[vis_tum["ALX3_overall_CPM"] >= 5.0].copy()
for m_lbl, c_hi, c_lo in [
    ("ALX3 (in ALX3>=5 CPM tumors)", "ALX3_ProlifTop20_CPM", "ALX3_QuiescBot80_CPM"),
    ("NeoHOX14 (all tumors)", "NeoHOX14_ProlifTop20_CPM", "NeoHOX14_QuiescBot80_CPM"),
    ("HOX913 (all tumors)", "HOX913_ProlifTop20_CPM", "HOX913_QuiescBot80_CPM"),
    ("Topic30 (all tumors)", "Topic30_ProlifTop20_CPM", "Topic30_QuiescBot80_CPM"),
]:
    d_use = alx_pos_vis if "ALX3>=" in m_lbl else vis_tum
    x_hi = np.log2(d_use[c_hi].values + 1.0)
    x_lo = np.log2(d_use[c_lo].values + 1.0)
    diff = x_hi - x_lo
    wp = float(stats.wilcoxon(diff).pvalue) if np.any(diff != 0) else 1.0
    print(f"  Visium {m_lbl} (n={len(d_use)} unique tumors): ProlifTop20 med={np.median(d_use[c_hi]):.2f} vs QuiescBot80 med={np.median(d_use[c_lo]):.2f} CPM | med dlog2={np.median(diff):+.3f}, Wilcoxon P={wp:.4g}")

print("\nDONE Script 01.", flush=True)
