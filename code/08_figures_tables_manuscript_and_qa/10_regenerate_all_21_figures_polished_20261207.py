r"""
Revision 2026-12-07 — Comprehensive Figure Typography, Notation, Reference-Line,
Decimal-Precision, and Small-N Policy Standardization across ALL 21 Figures
(Main Figs. 1–9 + Supplementary Figs. 1–12).

Execution order (strictly preserving lineage so no legacy sync overwrites updated plots):
1. Run `03_lock_tableS15_and_fig9_stats.py` first so Main Fig. 9 is rendered.
2. Render ALL Main Figs. 1–7 (+ standalone Fig. 7f) from `02a_generate_f4p_main_figs_v3.py`.
3. Render Main Fig. 8 from `03_generate_f4p_figures_20261123.py`.
4. Render ALL Supplementary Figs. 1–8 and SuppFig. 10 (from `make_sfig9()`) in
   `02b_generate_f4p_supp_figs_v3.py`.
5. Render Supplementary Fig. 12 (from `make_suppfig11()`) in `04_generate_f4p_figures_20261122.py`.
6. Render Supplementary Figs. 9 & 11 and export ALL 21 verified 600-dpi LZW TIFF + PNG
   from `05_generate_final_600dpi_tiff_png_figures.py`.
7. Assemble clean combined flat folders:
   - `All_Figures_Polished_20261207_PNG_600dpi/`
   - `All_Figures_Polished_20261207_TIFF_600dpi/`
"""
from __future__ import annotations

import importlib.util
import re
import shutil
import sys
import warnings
from pathlib import Path

import pandas as pd
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
OUT_24_MAIN = ROOT / "figures/revision_20261124_f4p/main"
OUT_24_SUPP = ROOT / "figures/revision_20261124_f4p/supplementary"


def load_module_from_path(mod_name: str, path: Path):
    spec = importlib.util.spec_from_file_location(mod_name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[mod_name] = mod
    spec.loader.exec_module(mod)
    return mod


def natural_fig_key(stem: str) -> tuple[int, int, str]:
    m_main = re.match(r"^Fig(\d+)_", stem)
    if m_main:
        return (0, int(m_main.group(1)), stem)
    m_supp = re.match(r"^SuppFig(\d+)_", stem)
    if m_supp:
        return (1, int(m_supp.group(1)), stem)
    return (2, 999, stem)


def main() -> None:
    sys.path.insert(0, str(ROOT / "scripts/revision_20261120_v3"))
    sys.path.insert(0, str(ROOT / "scripts/revision_20261121"))

    print("=== STEP 1: Render Main Fig. 9 (03_lock_tableS15_and_fig9_stats.py) ===", flush=True)
    load_module_from_path(
        "lock_fig9",
        ROOT / "scripts/temporal_order_20261124/03_lock_tableS15_and_fig9_stats.py",
    )

    print("\n=== STEP 2: Render Main Figs. 1–7 + Fig. 7f (02a_generate_f4p_main_figs_v3.py) ===", flush=True)
    m02a = load_module_from_path(
        "gen_main_v3",
        ROOT / "scripts/revision_20261120_v3/02a_generate_f4p_main_figs_v3.py",
    )
    m02a.apply_f4p_style(font_size=14.5, axes_linewidth=2.2)
    m02a.OUT_MAIN = OUT_24_MAIN
    m02a.make_fig1()
    m02a.make_fig2()
    m02a.make_fig3()
    m02a.make_fig4()
    m02a.make_fig5()
    m02a.make_fig6()
    m02a.make_fig7()
    m02a.make_fig7f_standalone()

    main_v3_stems = (
        "Fig1_Spinal_HOX_gradient_EWAS_confounders",
        "Fig2_Cranial_GW_ALX3_1p_chromatin_polarity",
        "Fig3_External_Yale_continuum_and_exact_inference",
        "Fig4_Exploratory_clival_HOX1_4_endothelial_and_codrivers",
        "Fig5_Normal_meninges_layers_RFS_and_batch_rescue",
        "Fig6_Anterior_ALX3_Retention_vs_TwoHit_Erosion",
        "Fig7_SingleNucleus_CNV_HOX_dissociation_and_Spatial",
        "Fig7f_GSE299374_Spatial_Maps_Enlarged",
    )
    for stem in main_v3_stems:
        for ext in (".png", ".pdf", ".svg"):
            src_f = OUT_24_MAIN / f"{stem}{ext}"
            for sync_dir in (
                ROOT / "figures/revision_20261120_v3_f4p/main",
                ROOT / "figures/revision_20261122_f4p/main",
                ROOT / "figures/revision_20261123_f4p/main",
            ):
                if sync_dir.exists():
                    shutil.copy2(src_f, sync_dir / src_f.name)

    print("\n=== STEP 3: Render Main Fig. 8 (03_generate_f4p_figures_20261123.py) ===", flush=True)
    m23 = load_module_from_path(
        "gen_fig8_23",
        ROOT / "scripts/revision_20261123/03_generate_f4p_figures_20261123.py",
    )
    m23.OUT_MAIN = OUT_24_MAIN
    m23.make_fig8()
    for ext in (".png", ".pdf", ".svg"):
        src_f8 = OUT_24_MAIN / f"Fig8_Forward_Positional_Recovery_Spinal_LOOCV_and_Vinsland_ZeroShot{ext}"
        dst_23 = ROOT / "figures/revision_20261123_f4p/main" / src_f8.name
        if dst_23.parent.exists():
            shutil.copy2(src_f8, dst_23)

    print("\n=== STEP 4: Render Supplementary Figs. 1–8 & 10 (02b_generate_f4p_supp_figs_v3.py) ===", flush=True)
    m02b = load_module_from_path(
        "gen_supp_v3",
        ROOT / "scripts/revision_20261120_v3/02b_generate_f4p_supp_figs_v3.py",
    )
    m02b.apply_f4p_style(font_size=14.5, axes_linewidth=2.2)
    m02b.OUT_SUPP = OUT_24_SUPP
    m02b.make_sfig1()
    m02b.make_sfig2()
    m02b.make_sfig3()
    m02b.make_sfig4()
    m02b.make_sfig5()
    m02b.make_sfig6()
    m02b.make_sfig7()
    m02b.make_sfig8()
    # Render make_sfig9() into revision_20261120_v3_f4p/supplementary first, then copy as SuppFig10 into OUT_24_SUPP
    m02b.OUT_SUPP = ROOT / "figures/revision_20261120_v3_f4p/supplementary"
    m02b.make_sfig9()

    supp_v3_stems = (
        "SuppFig1_Spinal_QC_nonlinearity_and_CpG_islands",
        "SuppFig2_Spinal_39HOX_atlas_and_all4_paralog_interactions",
        "SuppFig3_Baylor_SNP_CNV_purity_and_spinal_controls",
        "SuppFig4_AllCranial_GW_DE_EWAS_GradeI_and_1p",
        "SuppFig5_Yale_probes_drivers_and_ChIPseq_occupancy",
        "SuppFig6_Clival_stability_partition_LOGO_and_Baylor17",
        "SuppFig7_UCSF_3x3_joint_and_Merlin_rescue_batch_power",
        "SuppFig8_Anterior_ALX3_Erosion_Sensitivities_and_Ben2",
    )
    for stem in supp_v3_stems:
        for ext in (".png", ".pdf", ".svg"):
            src_f = OUT_24_SUPP / f"{stem}{ext}"
            for sync_dir in (
                ROOT / "figures/revision_20261120_v3_f4p/supplementary",
                ROOT / "figures/revision_20261122_f4p/supplementary",
                ROOT / "figures/revision_20261123_f4p/supplementary",
            ):
                if sync_dir.exists():
                    shutil.copy2(src_f, sync_dir / src_f.name)

    for ext in (".png", ".pdf", ".svg"):
        src_s10 = (
            ROOT
            / "figures/revision_20261120_v3_f4p/supplementary"
            / f"SuppFig9_SingleNucleus_CNV_perNucleus_and_Multiregional_ICCs{ext}"
        )
        assert src_s10.exists(), f"Missing {src_s10}"
        dst_s10 = OUT_24_SUPP / f"SuppFig10_SingleNucleus_CNV_perNucleus_and_Multiregional_ICCs{ext}"
        shutil.copy2(src_s10, dst_s10)
        dst_23 = ROOT / "figures/revision_20261123_f4p/supplementary" / dst_s10.name
        if dst_23.parent.exists():
            shutil.copy2(src_s10, dst_23)
    print("Synced SuppFig10_SingleNucleus_CNV_perNucleus_and_Multiregional_ICCs", flush=True)

    print("\n=== STEP 5: Render Supplementary Fig. 12 (04_generate_f4p_figures_20261122.py -> SuppFig12) ===", flush=True)
    m22 = load_module_from_path(
        "gen_figs_22",
        ROOT / "scripts/revision_20261122/04_generate_f4p_figures_20261122.py",
    )
    m22.make_suppfig11()
    for ext in (".png", ".pdf", ".svg"):
        src_s12 = (
            ROOT
            / "figures/revision_20261122_f4p/supplementary"
            / f"SuppFig11_Exploratory_Yale_Baylor_TwoStep_Anatomical_Boundary{ext}"
        )
        assert src_s12.exists(), f"Missing {src_s12}"
        dst_24 = OUT_24_SUPP / f"SuppFig12_Exploratory_Yale_Baylor_TwoStep_Anatomical_Boundary{ext}"
        shutil.copy2(src_s12, dst_24)
        dst_23 = ROOT / "figures/revision_20261123_f4p/supplementary" / dst_24.name
        if dst_23.parent.exists():
            shutil.copy2(src_s12, dst_23)
    print("Copied regenerated SuppFig12 into figures/revision_20261124_f4p/supplementary/", flush=True)

    print("\n=== STEP 6: Render Supplementary Figs. 9 & 11 + Export All 21 600-dpi TIFF & PNG ===", flush=True)
    m05 = load_module_from_path(
        "gen_600dpi_24",
        ROOT / "scripts/revision_20261124_review/05_generate_final_600dpi_tiff_png_figures.py",
    )
    m05.regen_suppfig9()
    m05.regen_suppfig11()
    m05.convert_all_21_to_600dpi_tiff()

    print("\n=== STEP 7: Assemble Combined Flat Folders (All 21 Figures) ===", flush=True)
    src_tif_dir = ROOT / "figures/final_submission_20261124_600dpi/TIFF_600dpi"
    src_png_dir = ROOT / "figures/final_submission_20261124_600dpi/PNG_600dpi"

    flat_png_dir = ROOT / "All_Figures_Polished_20261207_PNG_600dpi"
    flat_tif_dir = ROOT / "All_Figures_Polished_20261207_TIFF_600dpi"
    for d in (flat_png_dir, flat_tif_dir):
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True, exist_ok=True)

    png_files = sorted(src_png_dir.glob("*.png"), key=lambda p: natural_fig_key(p.stem))
    tif_files = sorted(src_tif_dir.glob("*.tif"), key=lambda p: natural_fig_key(p.stem))
    assert len(png_files) == 21 and len(tif_files) == 21, f"Expected 21 PNG & 21 TIF, got {len(png_files)} & {len(tif_files)}"

    rows = []
    for idx, (pp, tp) in enumerate(zip(png_files, tif_files), start=1):
        assert pp.stem == tp.stem, f"Mismatch {pp.stem} vs {tp.stem}"
        shutil.copy2(pp, flat_png_dir / pp.name)
        shutil.copy2(tp, flat_tif_dir / tp.name)
        with Image.open(flat_tif_dir / tp.name) as im_t:
            dpi_t = im_t.info.get("dpi", (0, 0))
            w_t, h_t = im_t.size
        with Image.open(flat_png_dir / pp.name) as im_p:
            dpi_p = im_p.info.get("dpi", (0, 0))
            w_p, h_p = im_p.size
        assert round(dpi_t[0]) == 600 and round(dpi_p[0]) == 600, f"DPI check failed on {pp.stem}: {dpi_t}, {dpi_p}"
        assert (w_t, h_t) == (w_p, h_p), f"Size mismatch on {pp.stem}"
        rows.append({
            "Order": idx,
            "Figure_Stem": pp.stem,
            "Width_px": w_t,
            "Height_px": h_t,
            "DPI": 600,
            "PNG_MB": round(pp.stat().st_size / (1024 * 1024), 2),
            "TIFF_MB": round(tp.stat().st_size / (1024 * 1024), 2),
        })

    df_out = pd.DataFrame(rows)
    out_manifest = ROOT / "results/revision_20261124_review/All_21_Figures_Polished_20261207_Manifest.csv"
    df_out.to_csv(out_manifest, index=False, encoding="utf-8-sig")
    print(f"\nSUCCESS: Assembled 21 PNGs in {flat_png_dir}", flush=True)
    print(f"SUCCESS: Assembled 21 TIFFs in {flat_tif_dir}", flush=True)
    print(df_out.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
