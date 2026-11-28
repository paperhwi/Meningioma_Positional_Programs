r"""
Independent Final Package Audit for `<MENINGIOMA_ROOT>/Meningioma_position_20261126`
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import openpyxl
import pandas as pd
from docx import Document
from PIL import Image

Image.MAX_IMAGE_PIXELS = None

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
PKG = ROOT / "Meningioma_position_20261126"


def main():
    # 1. Exact 4 top-level items check
    top = sorted(p.name for p in PKG.iterdir())
    assert top == [
        "Meningioma_Position_Manuscript_20261126.docx",
        "code",
        "figures",
        "tables",
    ], f"Top-level mismatch: {top}"

    # 2. Manuscript DOCX checks
    docx_path = PKG / "Meningioma_Position_Manuscript_20261126.docx"
    doc = Document(str(docx_path))
    full_txt = "\n".join(p.text for p in doc.paragraphs)
    h1s = [p.text for p in doc.paragraphs if p.style.name == "Heading 1"]
    assert h1s == ["Results", "Methods", "References", "Figure legends"], h1s
    assert len(doc.tables) == 1 and len(doc.tables[0].rows) == 27

    idx_res = next(i for i, p in enumerate(doc.paragraphs) if p.style.name == "Heading 1" and p.text == "Results")
    idx_meth = next(i for i, p in enumerate(doc.paragraphs) if p.style.name == "Heading 1" and p.text == "Methods")
    idx_ref = next(i for i, p in enumerate(doc.paragraphs) if p.style.name == "Heading 1" and p.text == "References")
    idx_leg = next(i for i, p in enumerate(doc.paragraphs) if p.style.name == "Heading 1" and p.text == "Figure legends")

    res_h2s = [p.text for p in doc.paragraphs[idx_res:idx_meth] if p.style.name == "Heading 2"]
    meth_h2s = [p.text for p in doc.paragraphs[idx_meth:idx_ref] if p.style.name == "Heading 2"]
    ref_paras = [p.text for p in doc.paragraphs[idx_ref + 1 : idx_leg] if p.text.strip()]
    leg_paras = [p.text for p in doc.paragraphs[idx_leg + 1 :] if p.style.name == "Normal" and p.text.strip()]

    assert len(res_h2s) == 9, f"Expected 9 Results subsections, got {len(res_h2s)}"
    assert len(meth_h2s) == 6, f"Expected 6 Methods subsections, got {len(meth_h2s)}"
    assert len(ref_paras) == 27, f"Expected 27 References, got {len(ref_paras)}"
    assert len(leg_paras) == 21, f"Expected 21 Figure legend paragraphs, got {len(leg_paras)}"

    meth_words = len("\n".join(p.text for p in doc.paragraphs[idx_meth + 1 : idx_ref]).split())
    assert 1200 <= meth_words <= 1850, f"Methods should be concise (~1,500 words), got {meth_words}"

    required_concepts = [
        "two discrete classes",
        "site-normalized baselines",
        "sub-stratifying early 1p-deleted anterior meningiomas",
        "anatomical fingerprints",
        "grade/plasticity gating",
        "irreversible early cytogenetic losses",
        "posterior-like calls",
        "histologically WHO grade 1 tumors with 1p loss",
        "14 of 17 MenG-classified attenuated",
        "MAE = 2.80",
        "MAE = 2.03",
        "https://github.com/paperhwi/Meningioma_Positional_Programs",
    ]
    for req in required_concepts:
        assert req in full_txt, f"Missing required concept in DOCX: {req}"

    for bad in ["*", "`", "{{", "}}", "^^SUP:", "misclass", "benign 1p", "benign who grade"]:
        assert bad not in full_txt.lower(), f"Forbidden token in DOCX: {bad}"

    # 3. Figures folder check (9 Main + 12 Supplementary, 600 dpi TIFF & PNG)
    mt = sorted((PKG / "figures/Main_Figures/TIFF_600dpi").glob("*.tif"))
    mp = sorted((PKG / "figures/Main_Figures/PNG_600dpi").glob("*.png"))
    st = sorted((PKG / "figures/Supplementary_Figures/TIFF_600dpi").glob("*.tif"))
    sp = sorted((PKG / "figures/Supplementary_Figures/PNG_600dpi").glob("*.png"))
    assert len(mt) == 9 and len(mp) == 9 and len(st) == 12 and len(sp) == 12
    for img_p in mt + mp + st + sp:
        with Image.open(img_p) as im:
            dpi = im.info.get("dpi", (0, 0))
            assert round(dpi[0]) >= 600 and round(dpi[1]) >= 600, (img_p, dpi)

    # 4. Tables folder check (54-sheet XLSX + 54 CSVs)
    xlsx_p = PKG / "tables/Supplementary_Tables_20261126.xlsx"
    wb = openpyxl.load_workbook(xlsx_p, data_only=True)
    csvs = sorted((PKG / "tables/csv_sheets").glob("*.csv"))
    assert len(wb.sheetnames) == 54 and len(csvs) == 54

    # 5. Code folder check (zero __pycache__, all 8 modules present)
    pycaches = list((PKG / "code").rglob("__pycache__"))
    assert len(pycaches) == 0, f"Unexpected __pycache__ in code/: {pycaches}"
    code_mods = sorted(p.name for p in (PKG / "code").iterdir() if p.is_dir())
    assert len([m for m in code_mods if re.match(r"^0[1-8]_", m)]) == 8, code_mods

    summary = {
        "top_level_items": top,
        "docx_headings": h1s,
        "results_subsections": len(res_h2s),
        "methods_subsections": len(meth_h2s),
        "methods_prose_words": meth_words,
        "references": len(ref_paras),
        "figure_legends": len(leg_paras),
        "main_figures_600dpi": {"tiff": len(mt), "png": len(mp)},
        "supp_figures_600dpi": {"tiff": len(st), "png": len(sp)},
        "supplementary_tables": {"xlsx_sheets": len(wb.sheetnames), "csv_files": len(csvs)},
        "code_modules": code_mods,
        "status": "ALL_CHECKS_PASSED_100%",
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
