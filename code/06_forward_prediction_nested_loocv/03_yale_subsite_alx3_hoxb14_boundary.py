"""
Revision 2026-11-21 — Analysis 3:
Comprehensive Audit of Yale Anatomical Sub-Location Granularity and
Anterior-to-Posterior Transition of ALX3 and HOXB1–4 (RNA GSE84263,
DNA Methylation GSE91375, H3K27ac ChIP-seq GSE91372/GSE85132), with
confounder control (WHO grade, 1p loss, NF2/22q) and Baylor RNA cross-check.
"""
from __future__ import annotations

import csv
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
DATA = ROOT / "data"
EXT_D = DATA / "revision_20261117/external_last_search"
EXT_R = ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata"
AUDIT_CE = ROOT / "results/manuscript_audit_20261120_v2/cell_external"
R19 = ROOT / "results/revision_20261119"
R20 = ROOT / "results/revision_20261120"
BLK = ROOT / "results/reaudit_20261118/bulk_logic"
OUT = ROOT / "results/revision_20261121"
OUT.mkdir(parents=True, exist_ok=True)

HOXB1_4 = ["HOXB1", "HOXB2", "HOXB3", "HOXB4"]
HOXA1_4 = ["HOXA1", "HOXA2", "HOXA3", "HOXA4"]
HOX1_4 = ["HOXA1", "HOXA2", "HOXA3", "HOXA4", "HOXB1", "HOXB2", "HOXB3", "HOXB4", "HOXC4", "HOXD1", "HOXD3", "HOXD4"]
TSS_SET = {"TSS200", "TSS1500", "5'UTR", "1stExon"}


def analyze_yale_rna():
    print("==================================================================")
    print("1. YALE RNA MICROARRAY (GSE84263, n=96 clinically linked, all WHO I)")
    print("==================================================================")
    meta = pd.read_csv(EXT_R / "GSE84263_corrected_sample_scores.csv")
    linked = meta[meta["clinical_joined"].astype(str).str.lower() == "true"].copy()
    q = pd.read_csv(AUDIT_CE / "Yale_RNA_raw_target_probe_matrix.csv.gz")

    # Pivot per-probe signal and detection_p
    sig_p = q.pivot_table(index="GSM", columns="probe", values="signal", aggfunc="first")
    det_p = q.pivot_table(index="GSM", columns="probe", values="detection_p", aggfunc="first")

    # Map gene-level values carefully:
    # Check active probes vs all probes!
    # ALX3: ILMN_1729325 & ILMN_2191902 (both active, 91% & 84% det)
    # HOXB1: ILMN_1718079 (11.6% det)
    # HOXB2: ILMN_1810274 (43.0% det, max 8.66)
    # HOXB3: ILMN_1881865 (59.5% det) vs ILMN_1689874 (1.7% dead probe)
    # HOXB4: ILMN_1654331 (9.1% det)
    # HOXA2: ILMN_1799836 (19.8% det, max 8.55) & ILMN_2107068 (7.4%, max 8.03)
    # HOXC4: ILMN_1719975 (80.2% det, max 9.61)
    # HOXD3: ILMN_1798076 (65.3% det)
    df = linked.copy()
    df["NF2_22q"] = df["NF2_or22q_reported"].astype(str).str.lower().isin(["true", "1", "yes"]).astype(int)
    df["Loss1p"] = df["reported_1p_loss_four_CNV_fields"].astype(str).str.lower().isin(["true", "1", "yes"]).astype(int)
    df["ALX3_mean2p"] = sig_p.loc[df["GSM"], ["ILMN_1729325", "ILMN_2191902"]].mean(axis=1).values
    df["ALX3_p1"] = sig_p.loc[df["GSM"], "ILMN_1729325"].values
    df["ALX3_det"] = (det_p.loc[df["GSM"], ["ILMN_1729325", "ILMN_2191902"]].min(axis=1) < 0.05).astype(int).values

    df["HOXB1_sig"] = sig_p.loc[df["GSM"], "ILMN_1718079"].values
    df["HOXB1_det"] = (det_p.loc[df["GSM"], "ILMN_1718079"] < 0.05).astype(int).values
    df["HOXB2_sig"] = sig_p.loc[df["GSM"], "ILMN_1810274"].values
    df["HOXB2_det"] = (det_p.loc[df["GSM"], "ILMN_1810274"] < 0.05).astype(int).values
    df["HOXB3_act_sig"] = sig_p.loc[df["GSM"], "ILMN_1881865"].values
    df["HOXB3_act_det"] = (det_p.loc[df["GSM"], "ILMN_1881865"] < 0.05).astype(int).values
    df["HOXB3_med_sig"] = sig_p.loc[df["GSM"], ["ILMN_1881865", "ILMN_1689874"]].mean(axis=1).values
    df["HOXB4_sig"] = sig_p.loc[df["GSM"], "ILMN_1654331"].values
    df["HOXB4_det"] = (det_p.loc[df["GSM"], "ILMN_1654331"] < 0.05).astype(int).values

    df["HOXA2_sig"] = sig_p.loc[df["GSM"], "ILMN_1799836"].values
    df["HOXA2_det"] = (det_p.loc[df["GSM"], "ILMN_1799836"] < 0.05).astype(int).values
    df["HOXC4_sig"] = sig_p.loc[df["GSM"], "ILMN_1719975"].values
    df["HOXD3_sig"] = sig_p.loc[df["GSM"], "ILMN_1798076"].values

    # Composite HOXB1-4 (both raw mean using active HOXB3 probe, and cohort-Z mean)
    hoxb_cols = ["HOXB1_sig", "HOXB2_sig", "HOXB3_act_sig", "HOXB4_sig"]
    df["HOXB1_4_mean_sig"] = df[hoxb_cols].mean(axis=1)
    df["HOXB1_4_Z"] = df[hoxb_cols].apply(lambda s: (s - s.mean()) / s.std(ddof=1)).mean(axis=1)
    df["HOXB2_3_mean_sig"] = df[["HOXB2_sig", "HOXB3_act_sig"]].mean(axis=1)

    # Order subsites cleanly into:
    #   (A) Unified Anterior -> Posterior continuum
    #   (B) Ventral Skull Base axis: ASB -> ASB_STANT -> MSB_lat -> MSB_mid -> MSB_med -> Tentorial -> PF_antmed -> CPA -> PF*
    #   (C) Dorsal Supratentorial Convexity axis: ST_ant -> ST_mid_ant -> ST_mid_post -> ST_post -> ST_mid_tent -> PF
    order_all = [
        "ASB", "ASB_STANT", "ST_ant", "ST_mid_ant",
        "MSB_lat", "MSB_mid", "MSB_med",
        "ST_mid_post", "ST_post",
        "ST_mid_tent", "Tentorial",
        "PF_antmed", "CPA", "PF*",
        "Ventricular", "ST_iv", "Multiple", "ST_*",
    ]
    rows = []
    for loc in order_all:
        sub = df[df["Location"] == loc]
        if len(sub) == 0:
            continue
        rows.append({
            "Location": loc, "n": len(sub),
            "NF2_22q_n": int(sub["NF2_22q"].sum()),
            "Loss1p_n": int(sub["Loss1p"].sum()),
            "ALX3_med": float(sub["ALX3_mean2p"].median()),
            "ALX3_mean": float(sub["ALX3_mean2p"].mean()),
            "ALX3_det_pct": 100.0 * float(sub["ALX3_det"].mean()),
            "HOXB1_med": float(sub["HOXB1_sig"].median()),
            "HOXB2_med": float(sub["HOXB2_sig"].median()),
            "HOXB2_max": float(sub["HOXB2_sig"].max()),
            "HOXB2_det_pct": 100.0 * float(sub["HOXB2_det"].mean()),
            "HOXB3_med": float(sub["HOXB3_act_sig"].median()),
            "HOXB3_det_pct": 100.0 * float(sub["HOXB3_act_det"].mean()),
            "HOXB4_med": float(sub["HOXB4_sig"].median()),
            "HOXB1_4_Z_med": float(sub["HOXB1_4_Z"].median()),
            "HOXB1_4_Z_mean": float(sub["HOXB1_4_Z"].mean()),
            "HOXA2_med": float(sub["HOXA2_sig"].median()),
            "HOXA2_max": float(sub["HOXA2_sig"].max()),
            "HOXC4_med": float(sub["HOXC4_sig"].median()),
            "HOXD3_med": float(sub["HOXD3_sig"].median()),
        })
    tab = pd.DataFrame(rows)
    tab.to_csv(OUT / "Yale_GSE84263_RNA_Subsite_ALX3_HOXB1_4.csv", index=False)
    print(tab[["Location", "n", "NF2_22q_n", "Loss1p_n", "ALX3_med", "ALX3_det_pct", "HOXB2_med", "HOXB2_max", "HOXB2_det_pct", "HOXB3_med", "HOXB1_4_Z_med", "HOXA2_med"]].round(2).to_string(index=False))

    # Print individual tumors in boundary / posterior zones (ST_mid_post, ST_post, ST_mid_tent, Tentorial, PF_antmed, CPA, PF*)
    bnd = df[df["Location"].isin(["ST_mid_ant", "ST_mid_post", "ST_post", "ST_mid_tent", "Tentorial", "PF_antmed", "CPA", "PF*"])].copy()
    bnd["loc_rank"] = bnd["Location"].map({k: i for i, k in enumerate(order_all)})
    bnd = bnd.sort_values(["loc_rank", "ALX3_mean2p"], ascending=[True, False])
    bnd.to_csv(OUT / "Yale_GSE84263_Boundary_and_Posterior_Individual_Tumors.csv", index=False)
    print("\n--- Yale RNA Individual Tumors across Dorsal Mid/Post -> Tentorial -> Posterior Fossa ---")
    print(bnd[["Sample ID", "Location", "Mutation", "NF2_22q", "Loss1p", "ALX3_mean2p", "ALX3_det", "HOXB2_sig", "HOXB2_det", "HOXB3_act_sig", "HOXB1_4_Z", "HOXA2_sig"]].round(2).to_string(index=False))

    # Also check MSB_med / MSB_mid / MSB_lat individually for any HOXB2-high or ALX3-low tumors!
    msb = df[df["Location"].isin(["MSB_lat", "MSB_mid", "MSB_med"])].copy()
    print(f"\n--- Yale RNA Middle Skull Base (n={len(msb)}): ALX3<5.0 count={(msb['ALX3_mean2p']<5.0).sum()}, HOXB2>5.5 count={(msb['HOXB2_sig']>5.5).sum()} ---")
    msb_hi = msb[(msb["ALX3_mean2p"] < 5.0) | (msb["HOXB2_sig"] > 5.5)]
    if len(msb_hi) > 0:
        print(msb_hi[["Sample ID", "Location", "Mutation", "NF2_22q", "Loss1p", "ALX3_mean2p", "ALX3_det", "HOXB2_sig", "HOXB3_act_sig", "HOXA2_sig"]].round(2).to_string(index=False))

    # Ordered trend tests & changepoint scan along:
    # (1) Dorsal convexity axis (ST_ant=1, ST_mid_ant=2, ST_mid_post=3, ST_post=4, Tentorial/ST_mid_tent=5, PF=6)
    # (2) Ventral skull base axis (ASB=1, MSB_lat=2, MSB_mid=3, MSB_med=4, Tentorial=5, PF=6)
    dorsal_map = {"ST_ant": 1, "ST_mid_ant": 2, "ST_mid_post": 3, "ST_post": 4, "ST_mid_tent": 5, "Tentorial": 5, "PF_antmed": 6, "CPA": 6, "PF*": 6}
    ventral_map = {"ASB": 1, "ASB_STANT": 1, "MSB_lat": 2, "MSB_mid": 3, "MSB_med": 4, "Tentorial": 5, "ST_mid_tent": 5, "PF_antmed": 6, "CPA": 6, "PF*": 6}
    trend_rows = []
    for axis_name, amap in [("Dorsal_Convexity_to_PF", dorsal_map), ("Ventral_SkullBase_to_PF", ventral_map)]:
        sub = df[df["Location"].isin(amap.keys())].copy()
        sub["ord"] = sub["Location"].map(amap)
        for subset_lbl, ssub in [("All_WHO1", sub), ("1p_Intact_only", sub[sub["Loss1p"] == 0])]:
            for feat in ["ALX3_mean2p", "HOXB2_sig", "HOXB3_act_sig", "HOXB1_4_Z", "HOXA2_sig"]:
                rho, p = stats.spearmanr(ssub["ord"], ssub[feat])
                trend_rows.append({"Assay": "Yale_RNA", "Axis": axis_name, "Subset": subset_lbl, "Feature": feat, "n": len(ssub), "Spearman_rho": float(rho), "P": float(p)})
            # Breakpoint scan (split <= k vs > k for k in 1..5)
            for feat in ["ALX3_mean2p", "HOXB2_sig", "HOXB1_4_Z"]:
                for k in range(1, 6):
                    g1 = ssub.loc[ssub["ord"] <= k, feat].values
                    g2 = ssub.loc[ssub["ord"] > k, feat].values
                    if len(g1) >= 2 and len(g2) >= 2:
                        u, mp = stats.mannwhitneyu(g1, g2, alternative="two-sided")
                        # Variance explained R2 of step function
                        mu1, mu2 = g1.mean(), g2.mean()
                        yall = np.concatenate([g1, g2])
                        sst = float(np.sum((yall - yall.mean()) ** 2))
                        sse = float(np.sum((g1 - mu1) ** 2) + np.sum((g2 - mu2) ** 2))
                        r2_step = 1.0 - sse / sst if sst > 0 else np.nan
                        trend_rows.append({
                            "Assay": "Yale_RNA_StepScan", "Axis": axis_name, "Subset": f"{subset_lbl}_cut<={k}",
                            "Feature": feat, "n": len(yall), "Spearman_rho": r2_step, "P": float(mp),
                            "Mean_Rostral": float(mu1), "Mean_Caudal": float(mu2), "n_Rostral": len(g1), "n_Caudal": len(g2),
                        })
    return df, pd.DataFrame(trend_rows)


def analyze_yale_dna():
    print("\n==================================================================")
    print("2. YALE DNA METHYLATION (GSE91375, n=57 clinically linked)")
    print("==================================================================")
    yd = pd.read_csv(EXT_R / "GSE91375_corrected_sample_scores.csv")
    yd = yd[yd["clinical_joined"].astype(str).str.lower() == "true"].copy()

    # Load 450K annotation for ALX3, HOXB1-4, HOXA1-4, HOX1-4
    target_genes = set(HOX1_4 + ["ALX3", "TFAP2B", "ALX1", "ALX4"])
    ann_rows = []
    with gzip.open(DATA / "GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz", "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("IlmnID,"):
                hdr = next(csv.reader([line]))
                break
        for r in csv.DictReader(f, fieldnames=hdr):
            if r["IlmnID"] == "[Controls]":
                break
            genes = (r.get("UCSC_RefGene_Name") or "").split(";")
            groups = (r.get("UCSC_RefGene_Group") or "").split(";")
            for g in set(genes) & target_genes:
                regs = {groups[i] for i, z in enumerate(genes) if z == g and i < len(groups)}
                is_tss = bool(regs & TSS_SET)
                ann_rows.append({"Probe_ID": r["IlmnID"], "Gene": g, "is_TSS": is_tss})
    ann = pd.DataFrame(ann_rows)
    # Apply static clean probe filter (autosomal, cg*, non-cross-reactive)
    METH17 = ROOT / "results/revision_20261117/methylation"
    D17 = DATA / "revision_20261117/methylation"
    cross = set(pd.read_csv(D17 / "Chen2013_crossreactive450K.csv").iloc[:, 0])
    snp = pd.read_csv(METH17 / "minfi_450K_hg19_SNP_annotation.csv").set_index("Probe_ID")
    valid_p = {
        p for p in ann["Probe_ID"].unique()
        if p.startswith("cg") and p not in cross and p in snp.index
        and snp.loc[p, "chr"] not in ["chrX", "chrY"]
        and not (snp.loc[p, "CpG_maf"] >= 0.05 or snp.loc[p, "SBE_maf"] >= 0.05)
    }
    ann = ann[ann["Probe_ID"].isin(valid_p)].copy()
    union_p = set(ann["Probe_ID"].unique())

    # Stream GSE91375 processed beta matrix
    mat = {}
    header = None
    with gzip.open(EXT_D / "GSE91376_GSE91375_series_matrix.txt.gz", "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith('"ID_REF"'):
                header = [x.strip('"') for x in line.rstrip("\n").split("\t")][1:]
            elif header and line.startswith('"cg'):
                v = line.rstrip("\n").split("\t")
                pid = v[0].strip('"')
                if pid in union_p:
                    mat[pid] = [float(x) if x not in ["NA", "null", ""] else np.nan for x in v[1:]]
    beta = pd.DataFrame.from_dict(mat, orient="index", columns=header)

    def get_beta_score(genes, ctx="All"):
        sub = ann[ann["Gene"].isin(genes) & ann["Probe_ID"].isin(beta.index)]
        if ctx == "TSS":
            sub = sub[sub["is_TSS"]]
        elif ctx == "nonTSS":
            sub = sub[~sub["is_TSS"]]
        pids = sorted(sub["Probe_ID"].unique())
        return yd["GSM"].map(beta.loc[pids].mean(axis=0)).values, len(pids)

    yd["ALX3_All_beta"], n_alx = get_beta_score(["ALX3"], "All")
    yd["HOXB1_4_All_beta"], n_hb_all = get_beta_score(HOXB1_4, "All")
    yd["HOXB1_4_TSS_beta"], n_hb_tss = get_beta_score(HOXB1_4, "TSS")
    yd["HOXB1_4_nonTSS_beta"], n_hb_nt = get_beta_score(HOXB1_4, "nonTSS")
    for g in HOXB1_4:
        yd[f"{g}_All_beta"], ng = get_beta_score([g], "All")
    yd["HOXA1_4_All_beta"], _ = get_beta_score(HOXA1_4, "All")
    yd["TFAP2B_All_beta"], _ = get_beta_score(["TFAP2B"], "All")
    yd["NF2_22q"] = yd["NF2_or22q_reported"].astype(str).str.lower().isin(["true", "1", "yes"]).astype(int)
    yd["Loss1p"] = yd["reported_1p_loss_four_CNV_fields"].astype(str).str.lower().isin(["true", "1", "yes"]).astype(int)
    yd["Grade_num"] = pd.to_numeric(yd["WHO.Grade"], errors="coerce")
    print(f"Yale DNA clean probes: ALX3={n_alx}, HOXB1-4 All={n_hb_all} (TSS={n_hb_tss}, nonTSS={n_hb_nt})")

    order_dna = ["ASB", "ST_ant", "ST_mid_ant", "MSB_lat", "MSB_mid", "MSB_med", "ST_mid_post", "ST_post", "PF_antmed", "PF_postlat", "Spinal", "Ventricular"]
    rows = []
    for loc in order_dna:
        sub = yd[yd["Location"] == loc]
        if len(sub) == 0:
            continue
        sub_g1 = sub[(sub["Grade_num"] == 1) & (sub["Loss1p"] == 0)]
        rows.append({
            "Location": loc, "n": len(sub),
            "WHO2_n": int((sub["Grade_num"] >= 2).sum()),
            "NF2_22q_n": int(sub["NF2_22q"].sum()),
            "Loss1p_n": int(sub["Loss1p"].sum()),
            "ALX3_beta_med": float(sub["ALX3_All_beta"].median()),
            "ALX3_beta_mean": float(sub["ALX3_All_beta"].mean()),
            "ALX3_beta_G1_1pIntact_med": float(sub_g1["ALX3_All_beta"].median()) if len(sub_g1) > 0 else np.nan,
            "n_G1_1pIntact": len(sub_g1),
            "TFAP2B_beta_med": float(sub["TFAP2B_All_beta"].median()),
            "HOXB1_4_All_med": float(sub["HOXB1_4_All_beta"].median()),
            "HOXB1_4_TSS_med": float(sub["HOXB1_4_TSS_beta"].median()),
            "HOXB1_4_nonTSS_med": float(sub["HOXB1_4_nonTSS_beta"].median()),
            "HOXB2_med": float(sub["HOXB2_All_beta"].median()),
            "HOXB3_med": float(sub["HOXB3_All_beta"].median()),
        })
    tab = pd.DataFrame(rows)
    tab.to_csv(OUT / "Yale_GSE91375_DNA_Subsite_ALX3_HOXB1_4.csv", index=False)
    print(tab.round(3).to_string(index=False))

    # Print individual DNA tumors in ST_mid_ant, ST_mid_post, ST_post, PF_antmed, PF_postlat, Spinal
    bnd = yd[yd["Location"].isin(["ST_mid_ant", "ST_mid_post", "ST_post", "PF_antmed", "PF_postlat", "Spinal"])].copy()
    bnd["loc_rank"] = bnd["Location"].map({k: i for i, k in enumerate(order_dna)})
    bnd = bnd.sort_values(["loc_rank", "ALX3_All_beta"])
    bnd.to_csv(OUT / "Yale_GSE91375_Boundary_and_Posterior_Individual_Tumors.csv", index=False)
    print("\n--- Yale DNA Individual Tumors across ST_mid_ant -> ST_post -> PF -> Spinal ---")
    print(bnd[["Sample ID", "Location", "WHO.Grade", "Mutation", "NF2_22q", "Loss1p", "ALX3_All_beta", "TFAP2B_All_beta", "HOXB1_4_All_beta", "HOXB1_4_nonTSS_beta"]].round(3).to_string(index=False))

    return yd


def analyze_baylor_subsite_crosscheck():
    print("\n==================================================================")
    print("3. BAYLOR RNA-SEQ CROSS-CHECK (n=104 unique cranial + 2 spinal)")
    print("==================================================================")
    b104 = pd.read_csv(R19 / "cranial_deep/Baylor104_survival_input.csv")
    b110 = pd.read_csv(BLK / "Baylor110_fresh_scores_metadata.csv")
    cpm = pd.read_pickle(BLK / "Baylor110_fresh_CPM.pkl")
    if cpm.shape[0] == 110:
        cpm = cpm.T

    # Use unique 104 cranial + 2 spinal (106 total) for clean AP trajectory
    df = b104.merge(b110[["Sample", "Location_Clean"]], on="Sample", how="left")
    sp2 = b110[b110["Location_Clean"] == "Thoracic Spine"][["Sample", "Location_Clean"]].copy()
    sp2["Op_Site_3tier"] = "Spinal"
    sp2["Loss1p"] = b110.loc[sp2.index, "Loss1p"].values if "Loss1p" in b110.columns else 0
    sp2["Grade_High"] = (b110.loc[sp2.index, "Grade"] > 1).astype(int).values if "Grade" in b110.columns else 0
    df_all = pd.concat([df[["Sample", "Location_Clean", "Op_Site_3tier", "Loss1p", "Grade_High", "ALX3_All_Beta"]], sp2[["Sample", "Location_Clean", "Op_Site_3tier", "Loss1p", "Grade_High"]]], ignore_index=True)

    for g in ["ALX3", "TFAP2B", "ALX1", "ALX4", "HOXB1", "HOXB2", "HOXB3", "HOXB4", "HOXA2", "HOXA3", "HOXC4", "HOXD3"]:
        df_all[f"log2_{g}"] = np.log2(cpm.loc[g, df_all["Sample"].values].values + 1.0)
        df_all[f"CPM_{g}"] = cpm.loc[g, df_all["Sample"].values].values
    df_all["HOXB1_4_CPM_sum"] = df_all[[f"CPM_{g}" for g in HOXB1_4]].sum(axis=1)
    df_all["HOXB1_4_meanlog"] = df_all[[f"log2_{g}" for g in HOXB1_4]].mean(axis=1)

    order_b = [
        "Anterior Skull Base", "Frontal Convexity", "Frontal", "Parafalcine",
        "Sphenoid Wing", "Temporal", "Cavernous Sinus/Middle Fossa",
        "Parietal", "Occipital",
        "Tentorial/Cerebellar", "Cerebellar", "Petroclival", "posterior fosa",
        "Clival", "Foramen magnum", "Thoracic Spine",
    ]
    rows = []
    for loc in order_b:
        sub = df_all[df_all["Location_Clean"] == loc]
        if len(sub) == 0:
            continue
        sub_g1 = sub[(sub["Grade_High"] == 0) & (sub["Loss1p"] == 0)]
        rows.append({
            "Location": loc, "n": len(sub),
            "Loss1p_n": int(sub["Loss1p"].fillna(0).sum()),
            "ALX3_CPM_med": float(sub["CPM_ALX3"].median()),
            "ALX3_CPM_G1_1pIntact_med": float(sub_g1["CPM_ALX3"].median()) if len(sub_g1) > 0 else np.nan,
            "n_G1_1pIntact": len(sub_g1),
            "ALX3_Beta_med": float(sub["ALX3_All_Beta"].median()) if sub["ALX3_All_Beta"].notna().any() else np.nan,
            "HOXB1_4_CPM_med": float(sub["HOXB1_4_CPM_sum"].median()),
            "HOXB2_CPM_med": float(sub["CPM_HOXB2"].median()),
            "HOXB3_CPM_med": float(sub["CPM_HOXB3"].median()),
            "HOXB4_CPM_med": float(sub["CPM_HOXB4"].median()),
            "HOXA2_CPM_med": float(sub["CPM_HOXA2"].median()),
            "HOXA3_CPM_med": float(sub["CPM_HOXA3"].median()),
        })
    btab = pd.DataFrame(rows)
    btab.to_csv(OUT / "Baylor104_Subsite_ALX3_HOXB1_4_CrossCheck.csv", index=False)
    print(btab.round(2).to_string(index=False))


def main():
    df_rna, trend_df = analyze_yale_rna()
    trend_df.to_csv(OUT / "Yale_GSE84263_Trend_and_StepScan.csv", index=False)
    print("\n--- Yale RNA Ordered Axis Trend Tests ---")
    print(trend_df[trend_df["Assay"] == "Yale_RNA"][["Axis", "Subset", "Feature", "n", "Spearman_rho", "P"]].round(4).to_string(index=False))
    print("\n--- Yale RNA Optimal Step-Change Breakpoint Scan (All WHO I) ---")
    sc = trend_df[(trend_df["Assay"] == "Yale_RNA_StepScan") & (trend_df["Subset"].str.startswith("All_WHO1"))].copy()
    print(sc[["Axis", "Subset", "Feature", "n_Rostral", "n_Caudal", "Mean_Rostral", "Mean_Caudal", "Spearman_rho", "P"]].rename(columns={"Spearman_rho": "Step_R2"}).round(4).to_string(index=False))

    analyze_yale_dna()
    analyze_baylor_subsite_crosscheck()


if __name__ == "__main__":
    main()
