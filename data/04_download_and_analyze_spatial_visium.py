"""
Download and analyze all 42 human meningioma 10x Genomics Visium spatial transcriptomics
sections from GSE313694 (Maas et al., Nature Genetics 2026) plus 2 brain-invasive human
meningioma Visium sections from GSE299374.

Strict statistical discipline:
- Filter raw Visium grids strictly to in_tissue == 1 (from spatial/tissue_positions*) AND total_UMI >= 200.
- Control all within-section spot-level colocalization tests for spot sequencing depth log2(total_UMI).
- Aggregate multi-slide sections (e.g. SC_Cohort_02 Slide 1/2, SC_Cohort_03, SC_Cohort_47) to unique tumor IDs
  before cross-tumor hypothesis testing (zero pseudoreplication).
"""
import os
import re
import io
import gzip
import json
import tarfile
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
import h5py
from scipy import sparse, stats

ROOT = r"<MENINGIOMA_ROOT>/"
DATA_SPATIAL = os.path.join(ROOT, "data", "enhancement_20261118", "spatial_visium")
OUT_SPATIAL = os.path.join(ROOT, "results", "enhancement_20261118", "spatial_visium")
os.makedirs(os.path.join(DATA_SPATIAL, "GSE313694"), exist_ok=True)
os.makedirs(os.path.join(DATA_SPATIAL, "GSE299374"), exist_ok=True)
os.makedirs(OUT_SPATIAL, exist_ok=True)

HOX1_4 = ["HOXA1","HOXA2","HOXA3","HOXA4","HOXB1","HOXB2","HOXB3","HOXB4","HOXC4","HOXD1","HOXD3","HOXD4"]
HOX5_8 = ["HOXA5","HOXA6","HOXA7","HOXB5","HOXB6","HOXB7","HOXB8","HOXC5","HOXC6","HOXC8","HOXD8"]
HOX9_13 = ["HOXA9","HOXA10","HOXA11","HOXA13","HOXB9","HOXB13","HOXC9","HOXC10","HOXC11","HOXC12","HOXC13","HOXD9","HOXD10","HOXD11","HOXD12","HOXD13"]

MODULES = {
    "MOD_Neoplastic_Meningioma": ["SSTR2", "PTGDS", "PGR", "MUC1", "CLDN11", "TJP1"],
    "MOD_Vascular_Endothelial": ["PECAM1", "VWF", "CLDN5", "FLT1", "CDH5", "ENG"],
    "MOD_Fibrous_Collagen": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"],
    "MOD_Macrophage_Myeloid": ["CD163", "CD68", "C1QA", "C1QB", "CSF1R", "TYROBP"],
    "MOD_CNS_Parenchyma": ["GFAP", "AQP4", "MBP", "PLP1", "SNAP25", "SYT1"],
    "SET_HOX1_4": HOX1_4,
    "SET_HOX5_8": HOX5_8,
    "SET_HOX9_13": HOX9_13,
}
SINGLE_GENES = ["ALX3", "TFAP2A", "TFAP2B", "TWIST1", "SOX9", "FOXC1", "FOXC2",
                "HOXD3", "HOXB2", "HOXA3", "HOXC6", "HOXA7", "HOXD10",
                "SSTR2", "PROX1", "SLC22A6", "CRABP2", "ALPL", "CCN3", "VSIR", "NF2",
                "PECAM1", "VWF", "COL1A1", "DCN", "CD163", "GFAP", "MBP", "SNAP25"]

def fetch_text(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 ResearchAudit/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return r.read().decode("utf-8", errors="replace")

def download_url(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 1024:
        return dest
    http_url = url.replace("ftp://ftp.ncbi.nlm.nih.gov/", "https://ftp.ncbi.nlm.nih.gov/")
    tmp_dest = dest + ".part"
    req = urllib.request.Request(http_url, headers={"User-Agent": "Mozilla/5.0 ResearchAudit/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r, open(tmp_dest, "wb") as out:
        while True:
            chunk = r.read(512 * 1024)
            if not chunk:
                break
            out.write(chunk)
    os.replace(tmp_dest, dest)
    return dest

print("=== 1. Fetching GSM manifest for GSE313694 (n=42) and GSE299374 (n=2) ===")
s_txt = fetch_text("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313694&targ=self&form=text&view=brief")
gsms_313 = [l.split("=")[1].strip() for l in s_txt.splitlines() if l.startswith("!Series_sample_id")]
print(f"GSE313694 GSM count: {len(gsms_313)}")

def fetch_gsm_info(gsm):
    txt = fetch_text(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}&targ=self&form=text&view=brief")
    title = ""
    supps = []
    chars = []
    for line in txt.splitlines():
        if line.startswith("!Sample_title ="):
            title = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_supplementary_file"):
            v = line.split("=", 1)[1].strip()
            if v and v != "NONE":
                supps.append(v)
        elif line.startswith("!Sample_characteristics"):
            chars.append(line.split("=", 1)[1].strip())
    return {"gsm": gsm, "title": title, "supps": supps, "chars": "; ".join(chars)}

with ThreadPoolExecutor(max_workers=8) as ex:
    gsm_infos_313 = list(ex.map(fetch_gsm_info, gsms_313))
gsm_infos_313.sort(key=lambda x: x["gsm"])

# Also GSE299374
gsm_infos_299 = [fetch_gsm_info("GSM9038185"), fetch_gsm_info("GSM9038186")]

# Download all GSE313694 .h5 and spatial.tar.gz files + GSE299374 files
dl_tasks = []
for info in gsm_infos_313:
    for u in info["supps"]:
        fn = os.path.basename(u)
        dl_tasks.append((u, os.path.join(DATA_SPATIAL, "GSE313694", fn)))
for info in gsm_infos_299:
    for u in info["supps"]:
        fn = os.path.basename(u)
        dl_tasks.append((u, os.path.join(DATA_SPATIAL, "GSE299374", fn)))

print(f"Downloading {len(dl_tasks)} spatial files across 44 Visium sections...")
done_n = 0
with ThreadPoolExecutor(max_workers=6) as ex:
    futs = {ex.submit(download_url, u, d): os.path.basename(d) for u, d in dl_tasks}
    for fut in as_completed(futs):
        fn = futs[fut]
        try:
            fut.result()
            done_n += 1
            if done_n % 15 == 0 or done_n == len(dl_tasks):
                print(f"  Downloaded {done_n}/{len(dl_tasks)} files (latest: {fn})")
        except Exception as e:
            print(f"  ERROR downloading {fn}: {e}")

# Load Maas 2026 sample table to join Bulk Methylation Class, WHO Grade, Visium Method, and snRNA-seq alias
maas_meta = pd.read_csv(os.path.join(ROOT, "results", "followup_2_3_20261116", "Maas2026_public_sample_information.csv"))
maas_map = {str(r["Sample Name"]).strip(): r for _, r in maas_meta.iterrows()}

def parse_spatial_tar(tar_path):
    """Return DataFrame indexed by barcode with in_tissue, array_row, array_col, pxl_row, pxl_col."""
    with tarfile.open(tar_path, "r:*") as tf:
        pos_member = None
        for m in tf.getmembers():
            bn = os.path.basename(m.name)
            if bn in ("tissue_positions_list.csv", "tissue_positions.csv"):
                pos_member = m
                break
        if pos_member is None:
            for m in tf.getmembers():
                if "tissue_positions" in m.name and m.name.endswith(".csv"):
                    pos_member = m
                    break
        if pos_member is None:
            raise RuntimeError(f"No tissue_positions CSV in {tar_path}: {tf.getnames()}")
        raw = tf.extractfile(pos_member).read().decode("utf-8")
        first_line = raw.splitlines()[0]
        if "in_tissue" in first_line or "barcode" in first_line:
            df = pd.read_csv(io.StringIO(raw))
            df.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"][:len(df.columns)]
        else:
            df = pd.read_csv(io.StringIO(raw), header=None,
                             names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"])
        df["barcode"] = df["barcode"].astype(str)
        df["in_tissue"] = pd.to_numeric(df["in_tissue"], errors="coerce").fillna(0).astype(int)
        return df.set_index("barcode")

def read_10x_h5(h5_path):
    """Return (csc_matrix [genes x barcodes], barcodes list, gene_names list)."""
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = tuple(grp["shape"][:])
        barcodes = [b.decode("utf-8") if isinstance(b, bytes) else str(b) for b in grp["barcodes"][:]]
        feats = grp["features"]
        gnames = [g.decode("utf-8") if isinstance(g, bytes) else str(g) for g in feats["name"][:]]
    mat = sparse.csc_matrix((data, indices, indptr), shape=shape)
    return mat, barcodes, gnames

def partial_spearman(x, y, cov):
    """Rank-based partial correlation controlling for cov (log2 total UMI)."""
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rc = stats.rankdata(cov)
    # Residualize rx and ry on [1, rc]
    X = np.column_stack([np.ones_like(rc), rc])
    bx, _, _, _ = np.linalg.lstsq(X, rx, rcond=None)
    by, _, _, _ = np.linalg.lstsq(X, ry, rcond=None)
    ex = rx - X @ bx
    ey = ry - X @ by
    if np.std(ex) < 1e-12 or np.std(ey) < 1e-12:
        return np.nan, np.nan
    r, p = stats.pearsonr(ex, ey)
    return float(r), float(p)

print("\n=== 2. Analyzing all 42 GSE313694 + 2 GSE299374 Spatial Visium Sections ===")
section_rows = []
coloc_rows = []
saved_spot_tables = []

def process_section(cohort, gsm, title, unique_tumor, mc_bulk, who_grade, visium_method, snrna_alias, mat, barcodes, gnames, pos_df):
    # Align barcodes with tissue_positions
    bc_series = pd.Index(barcodes)
    common_bc = bc_series.intersection(pos_df.index)
    if len(common_bc) == 0:
        # Try stripping -1 suffix if needed
        bc_strip = pd.Index([b.split("-")[0] for b in barcodes])
        pos_strip = pos_df.copy()
        pos_strip.index = [b.split("-")[0] for b in pos_df.index]
        common_s = bc_strip.intersection(pos_strip.index)
        idx_mat = [i for i, b in enumerate(bc_strip) if b in common_s]
        sub_pos = pos_strip.loc[bc_strip[idx_mat]]
    else:
        idx_mat = [i for i, b in enumerate(barcodes) if b in pos_df.index]
        sub_pos = pos_df.loc[[barcodes[i] for i in idx_mat]]

    mat_sub = mat[:, idx_mat]
    in_t = (sub_pos["in_tissue"].values == 1)
    tot_umi_all = np.asarray(mat_sub.sum(axis=0)).ravel()
    n_genes_all = np.asarray((mat_sub > 0).sum(axis=0)).ravel()

    keep = in_t & (tot_umi_all >= 200) & (n_genes_all >= 100)
    n_in_tissue_raw = int(in_t.sum())
    n_spots = int(keep.sum())
    if n_spots < 20:
        print(f"  [WARN] {gsm} ({title}): only {n_spots} QC spots!")
        return

    mat_qc = mat_sub[:, keep].tocsr()
    pos_qc = sub_pos.iloc[np.where(keep)[0]].copy()
    tot_umi = tot_umi_all[keep].astype(np.float64)
    log_umi = np.log2(tot_umi + 1.0)
    sec_tot_umi = float(tot_umi.sum())

    # Map gene names to row indices (sum duplicates)
    sym_map = {}
    for ri, g in enumerate(gnames):
        sym_map.setdefault(g, []).append(ri)

    def get_gene_vec(gene_list):
        r_idx = []
        for g in gene_list:
            r_idx.extend(sym_map.get(g, []))
        if not r_idx:
            return np.zeros(n_spots, dtype=np.float64), False
        v = np.asarray(mat_qc[r_idx, :].sum(axis=0)).ravel().astype(np.float64)
        return v, True

    sec_info = {
        "cohort": cohort, "gsm": gsm, "title": title, "unique_tumor": unique_tumor,
        "MC_bulk": mc_bulk, "WHO_grade": who_grade, "Visium_method": visium_method,
        "matched_snRNA_alias": snrna_alias,
        "n_spots_in_tissue_raw": n_in_tissue_raw, "n_spots_qc": n_spots,
        "section_total_umi": int(sec_tot_umi), "median_spot_umi": float(np.median(tot_umi)),
    }

    spot_expr = {}
    for g in SINGLE_GENES:
        vec, present = get_gene_vec([g])
        spot_cpm = 1e6 * vec / tot_umi
        spot_log = np.log2(1.0 + spot_cpm)
        spot_expr[g] = spot_log
        spot_expr[g + "_umi"] = vec
        sec_info[f"{g}_present_probe"] = int(present)
        sec_info[f"{g}_umi_sum"] = int(vec.sum())
        sec_info[f"{g}_pct_spots"] = 100.0 * float((vec > 0).mean())
        sec_info[f"{g}_section_cpm"] = 1e6 * float(vec.sum()) / sec_tot_umi
        sec_info[f"{g}_section_log2cpm1"] = float(np.log2(1.0 + 1e6 * float(vec.sum()) / sec_tot_umi))

    for mname, mgenes in MODULES.items():
        vec, present = get_gene_vec(mgenes)
        spot_cpm = 1e6 * vec / tot_umi
        spot_log = np.log2(1.0 + spot_cpm)
        spot_expr[mname] = spot_log
        spot_expr[mname + "_umi"] = vec
        sec_info[f"{mname}_umi_sum"] = int(vec.sum())
        sec_info[f"{mname}_pct_spots"] = 100.0 * float((vec > 0).mean())
        sec_info[f"{mname}_section_cpm"] = 1e6 * float(vec.sum()) / sec_tot_umi
        sec_info[f"{mname}_section_log2cpm1"] = float(np.log2(1.0 + 1e6 * float(vec.sum()) / sec_tot_umi))

    section_rows.append(sec_info)

    # Compute UMI-controlled partial Spearman correlations within section for ALX3, HOXD3, SET_HOX1_4, TFAP2A
    comp_targets = ["SSTR2", "MOD_Neoplastic_Meningioma", "MOD_Vascular_Endothelial",
                    "MOD_Fibrous_Collagen", "MOD_Macrophage_Myeloid", "MOD_CNS_Parenchyma"]
    for focal in ["ALX3", "HOXD3", "SET_HOX1_4", "SET_HOX5_8", "TFAP2A", "TFAP2B"]:
        f_umi = spot_expr[focal + "_umi"]
        n_pos = int((f_umi > 0).sum())
        if n_pos < 10:
            continue
        f_val = spot_expr[focal]
        row_c = {
            "cohort": cohort, "gsm": gsm, "unique_tumor": unique_tumor,
            "MC_bulk": mc_bulk, "WHO_grade": who_grade, "Visium_method": visium_method,
            "focal_feature": focal, "n_spots_qc": n_spots, "n_pos_spots": n_pos,
            "pct_pos_spots": 100.0 * n_pos / n_spots,
        }
        for ctarg in comp_targets:
            r_part, p_part = partial_spearman(f_val, spot_expr[ctarg], log_umi)
            row_c[f"partial_rho_vs_{ctarg}"] = r_part
            row_c[f"partial_p_vs_{ctarg}"] = p_part
        # Also ratio of mean CPM in SSTR2-high (top quartile) vs Vascular-high (top quartile)
        vasc_top = spot_expr["MOD_Vascular_Endothelial"] >= np.percentile(spot_expr["MOD_Vascular_Endothelial"], 75)
        neo_top = spot_expr["MOD_Neoplastic_Meningioma"] >= np.percentile(spot_expr["MOD_Neoplastic_Meningioma"], 75)
        fib_top = spot_expr["MOD_Fibrous_Collagen"] >= np.percentile(spot_expr["MOD_Fibrous_Collagen"], 75)
        mac_top = spot_expr["MOD_Macrophage_Myeloid"] >= np.percentile(spot_expr["MOD_Macrophage_Myeloid"], 75)
        row_c["mean_log2cpm_in_NeoplasticQ4"] = float(f_val[neo_top].mean())
        row_c["mean_log2cpm_in_VascularQ4"] = float(f_val[vasc_top].mean())
        row_c["mean_log2cpm_in_FibrousQ4"] = float(f_val[fib_top].mean())
        row_c["mean_log2cpm_in_MacrophageQ4"] = float(f_val[mac_top].mean())
        coloc_rows.append(row_c)

    # Save spot coordinates + key features for matched snRNA+Visium sections, high-ALX3 sections, or GSE299374
    if cohort == "GSE299374" or snrna_alias != "" or sec_info["ALX3_pct_spots"] >= 5.0:
        sp_df = pos_qc[["array_row", "array_col", "pxl_row", "pxl_col"]].copy()
        sp_df["gsm"] = gsm
        sp_df["unique_tumor"] = unique_tumor
        sp_df["MC_bulk"] = mc_bulk
        sp_df["total_umi"] = tot_umi
        for k in ["ALX3", "HOXD3", "SET_HOX1_4", "TFAP2A", "SSTR2", "PECAM1", "COL1A1", "CD163",
                  "MOD_Neoplastic_Meningioma", "MOD_Vascular_Endothelial", "MOD_Fibrous_Collagen",
                  "MOD_Macrophage_Myeloid", "MOD_CNS_Parenchyma"]:
            sp_df[k] = np.round(spot_expr[k], 4)
        saved_spot_tables.append(sp_df)

# Process GSE313694 (42 sections)
for info in gsm_infos_313:
    gsm = info["gsm"]
    title = info["title"]
    # Extract SC_Cohort_XX or MNG_Sample_XX from title
    m = re.search(r"(SC_Cohort_\d+|MNG_Sample_\d+)", title)
    unique_tumor = m.group(1) if m else title
    mrow = maas_map.get(unique_tumor, {})
    mc_bulk = str(mrow.get("Bulk Methylation Class", "")) if isinstance(mrow, pd.Series) else ""
    who_g = str(mrow.get("WHO Grade", "")) if isinstance(mrow, pd.Series) else ""
    v_meth = str(mrow.get("Visium (Method)", "")) if isinstance(mrow, pd.Series) else ""
    sn_alias = str(mrow.get("Sample Alias (snRNA-seq)", "")) if isinstance(mrow, pd.Series) else ""
    if sn_alias == "nan":
        sn_alias = ""

    h5_files = [os.path.join(DATA_SPATIAL, "GSE313694", os.path.basename(u)) for u in info["supps"] if u.endswith(".h5")]
    tar_files = [os.path.join(DATA_SPATIAL, "GSE313694", os.path.basename(u)) for u in info["supps"] if "spatial" in u]
    if not h5_files or not tar_files:
        print(f"  Skipping {gsm}: missing h5 or spatial.tar.gz")
        continue
    mat, barcodes, gnames = read_10x_h5(h5_files[0])
    pos_df = parse_spatial_tar(tar_files[0])
    process_section("GSE313694", gsm, title, unique_tumor, mc_bulk, who_g, v_meth, sn_alias, mat, barcodes, gnames, pos_df)

# Process GSE299374 (2 brain-invasive sections)
from scipy.io import mmread
for info in gsm_infos_299:
    gsm = info["gsm"]
    title = info["title"]
    d299 = os.path.join(DATA_SPATIAL, "GSE299374")
    f_mtx = [os.path.join(d299, os.path.basename(u)) for u in info["supps"] if "matrix.mtx" in u][0]
    f_bc = [os.path.join(d299, os.path.basename(u)) for u in info["supps"] if "barcodes.tsv" in u][0]
    f_ft = [os.path.join(d299, os.path.basename(u)) for u in info["supps"] if "features.tsv" in u][0]
    f_pos = [os.path.join(d299, os.path.basename(u)) for u in info["supps"] if "tissue_positions" in u][0]

    mat = mmread(f_mtx).tocsc()
    barcodes = pd.read_csv(f_bc, header=None)[0].astype(str).tolist()
    ft_df = pd.read_csv(f_ft, sep="\t", header=None)
    gnames = (ft_df[1] if ft_df.shape[1] > 1 else ft_df[0]).astype(str).tolist()
    with gzip.open(f_pos, "rt", encoding="utf-8") as fh:
        raw = fh.read()
    if "in_tissue" in raw.splitlines()[0]:
        p_df = pd.read_csv(io.StringIO(raw))
        p_df.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"][:len(p_df.columns)]
    else:
        p_df = pd.read_csv(io.StringIO(raw), header=None,
                           names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"])
    p_df["barcode"] = p_df["barcode"].astype(str)
    p_df["in_tissue"] = pd.to_numeric(p_df["in_tissue"], errors="coerce").fillna(0).astype(int)
    p_df = p_df.set_index("barcode")
    process_section("GSE299374", gsm, title, title, "Brain_Invasive", "NA", "Visium", "", mat, barcodes, gnames, p_df)

sec_df = pd.DataFrame(section_rows)
coloc_df = pd.DataFrame(coloc_rows)
sec_df.to_csv(os.path.join(OUT_SPATIAL, "Visium_44_sections_summary.csv"), index=False)
coloc_df.to_csv(os.path.join(OUT_SPATIAL, "Visium_within_section_UMI_controlled_colocalization.csv"), index=False)
if saved_spot_tables:
    pd.concat(saved_spot_tables, ignore_index=True).to_csv(
        os.path.join(OUT_SPATIAL, "Visium_representative_and_ALX3pos_spot_coordinates.csv.gz"),
        index=False, compression="gzip"
    )

print(f"\n=== Completed Spatial Visium Analysis across {len(sec_df)} sections ({sec_df['unique_tumor'].nunique()} unique tumors)! ===")
print("ALX3probe presence across sections:", sec_df["ALX3_present_probe"].value_counts().to_dict())
print("\nTop 15 Visium sections by ALX3 % positive spots:")
print(sec_df.sort_values("ALX3_pct_spots", ascending=False)[
    ["cohort","gsm","unique_tumor","MC_bulk","WHO_grade","Visium_method","matched_snRNA_alias","n_spots_qc","ALX3_umi_sum","ALX3_pct_spots","ALX3_section_cpm","HOXD3_pct_spots","SSTR2_pct_spots"]
].head(15).to_string(index=False))

# Unique-tumor aggregated colocalization tests for ALX3 vs HOXD3 vs SET_HOX1_4!
print("\n=== Unique-Tumor Aggregated Partial Spearman Colocalization (controlling for log2 total UMI) ===")
for feat in ["ALX3", "HOXD3", "SET_HOX1_4", "TFAP2A"]:
    sub = coloc_df[coloc_df["focal_feature"] == feat].copy()
    if len(sub) == 0:
        continue
    # Average across multi-slide replicates within unique_tumor first!
    num_cols = [c for c in sub.columns if c.startswith("partial_rho_") or c.startswith("mean_log2cpm_")]
    ut = sub.groupby("unique_tumor", as_index=False)[num_cols].mean()
    print(f"\nFeature: {feat} (n={len(ut)} unique tumors with >=10 expressing spots, from {len(sub)} sections)")
    for c in [col for col in num_cols if col.startswith("partial_rho_")]:
        vals = ut[c].dropna().values
        med = float(np.median(vals))
        mean_v = float(np.mean(vals))
        p_w = stats.wilcoxon(vals).pvalue if len(vals) >= 6 else np.nan
        print(f"  {c:42s}: mean={mean_v:+.4f}, median={med:+.4f}, n_tumors={len(vals)}, Wilcoxon p={p_w:.3e}")
    if len(ut) >= 6:
        diff_nv = ut["partial_rho_vs_MOD_Neoplastic_Meningioma"] - ut["partial_rho_vs_MOD_Vascular_Endothelial"]
        p_nv = stats.wilcoxon(diff_nv.dropna()).pvalue
        print(f"  Paired contrast (Neoplastic_rho - Vascular_rho): median diff={np.median(diff_nv):+.4f}, Wilcoxon p={p_nv:.3e}")
