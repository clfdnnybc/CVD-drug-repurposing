#!/usr/bin/env python3
""" 09 Manuscript | Build Additional file 1 and 2

Purpose : Build Additional file 1 (tables, xlsx) and Additional file 2 (figures, pdf).
Inputs  : results/tables/supplementary; results/figures/supplementary_figures; manuscript/legends_JTM.md
Outputs : manuscript/Additional_file_1.xlsx; Additional_file_2.pdf
Paper   : Additional files
Origin  : author's original analysis script (manuscript_assets/scripts/build_supplementary.py)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from paths import *  # noqa: F401,F403

"""Build the two JTM additional files from manuscript/supplementary/.

  Additional_file_2.pdf   all Supplementary Figures, one A4 page each, caption below
  Additional_file_1.xlsx  all Supplementary Tables, one sheet each (title / legend / data)

Legends are read from manuscript/legends_JTM.md so they stay in sync.
usage: python build_supplementary.py
"""
import json, os, re
import fitz
import openpyxl
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter

FIGD = os.path.join(FIGURES, "supplementary_figures")
TABD = os.path.join(TABLES, "supplementary")
MD = os.path.join(ROOT, "manuscript", "legends_JTM.md")
OUTDIR = os.path.join(ROOT, "manuscript")
FREG = "/usr/share/fonts/opentype/urw-base35/NimbusSans-Regular.otf"
FBOLD = "/usr/share/fonts/opentype/urw-base35/NimbusSans-Bold.otf"
W, H = 595.28, 841.89


def parse_legends():
    t = open(MD, encoding="utf-8").read()
    figs = {a: re.sub(r"\s+", " ", b).strip()
            for a, b in re.findall(r"\*\*Figure (S\d+)\.\*\*\s*(.+?)(?=\n\n|\Z)", t, re.S)}
    tabs = {a: re.sub(r"\s+", " ", b).strip()
            for a, b in re.findall(r"\*\*Table (S\d+[a-c]?)\.\*\*\s*(.+?)(?=\n\n|\Z)", t, re.S)}
    return figs, tabs


def natural(s):
    return [int(x) for x in re.findall(r"\d+", s)]


def build_figures(figs):
    files = {}
    for p in os.listdir(FIGD):
        m = re.match(r"FigS?(\d+)_", p)
        if m:
            files[str(int(m.group(1)))] = os.path.join(FIGD, p)
    order = sorted(files, key=int)
    doc = fitz.open()

    p = doc.new_page(width=W, height=H)
    p.insert_font(fontname="NSB", fontfile=FBOLD)
    p.insert_font(fontname="NS", fontfile=FREG)
    p.insert_textbox(fitz.Rect(60, 90, W-60, 150), "Supplementary Information",
                     fontsize=20, fontname="NSB", align=1)
    p.insert_textbox(fitz.Rect(60, 150, W-60, 200),
                     "Additional file 2 — Supplementary Figures S1–S%d" % len(order),
                     fontsize=12, fontname="NS", align=1)
    y = 225
    p.insert_text((60, y), "Contents", fontsize=10, fontname="NSB"); y += 18
    for n in order:
        txt = "Figure S%s. %s" % (n, figs.get("S"+n, ""))
        words, cur = txt.split(), ""
        for w in words:
            if len(cur)+len(w)+1 <= 105: cur = (cur+" "+w).strip()
            else:
                if y > 800:
                    p = doc.new_page(width=W, height=H)
                    p.insert_font(fontname="NS", fontfile=FREG); y = 60
                p.insert_text((60, y), cur, fontsize=8, fontname="NS"); y += 10
                cur = w
        if cur:
            p.insert_text((60, y), cur, fontsize=8, fontname="NS"); y += 10
        y += 3

    for n in order:
        src = fitz.open(files[n]) if files[n].lower().endswith(".pdf") else None
        page = doc.new_page(width=W, height=H)
        page.insert_font(fontname="NS", fontfile=FREG)
        top, side, cap_h = 45, 45, 130
        aw, ah = W-2*side, H-top-cap_h-40
        if src is not None:
            r = src[0].rect
            s = min(aw/r.width, ah/r.height)
            fw, fh = r.width*s, r.height*s
            x0 = (W-fw)/2
            page.show_pdf_page(fitz.Rect(x0, top, x0+fw, top+fh), src, 0)
            src.close()
        else:
            px = fitz.Pixmap(files[n])
            s = min(aw/px.width, ah/px.height)
            fw, fh = px.width*s, px.height*s
            x0 = (W-fw)/2
            page.insert_image(fitz.Rect(x0, top, x0+fw, top+fh), filename=files[n])
        page.insert_textbox(fitz.Rect(side, top+fh+14, W-side, H-30),
                            "Figure S%s. %s" % (n, figs.get("S"+n, "")),
                            fontsize=8.2, fontname="NS", lineheight=1.35)
    out = os.path.join(OUTDIR, "Additional_file_2.pdf")
    doc.save(out, garbage=4, deflate=True)
    print("saved:", out, doc.page_count, "pages")


def build_tables(tabs):
    wb = openpyxl.Workbook(); wb.remove(wb.active)
    files = {}
    for p in os.listdir(TABD):
        m = re.match(r"TableS(\d+[a-c]?)_", p)
        if m: files[m.group(1)] = os.path.join(TABD, p)
    for tid in sorted(files, key=natural):
        body = tabs.get("S"+tid, "")
        i = body.find(". ")
        title, desc = (body[:i+1], body[i+1:].lstrip()) if i > 0 else (body, "")
        ws = wb.create_sheet(title=("TableS"+tid)[:31])
        ws.cell(1, 1, "Table S%s. %s" % (tid, title)).font = Font(bold=True, size=11)
        ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=8)
        if desc:
            ws.cell(2, 1, desc).font = Font(size=9, italic=True)
            ws.cell(2, 1).alignment = Alignment(wrap_text=True)
            ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=8)
        start = 4 if desc else 3
        import csv
        rows = list(csv.reader(open(files[tid], encoding="utf-8")))
        for r, row in enumerate(rows):
            for c, v in enumerate(row[:60]):
                cell = ws.cell(start+r, c+1, v)
                if r == 0: cell.font = Font(bold=True, size=9)
        ncol = min(max((len(r) for r in rows), default=1), 12)
        for c in range(1, ncol+1):
            w = max([len(str(x)) for x in [rows[0][c-1]] + [r[c-1] for r in rows[1:40] if len(r) >= c]] or [8])
            ws.column_dimensions[get_column_letter(c)].width = min(max(9, w+1), 42)
        ws.freeze_panes = ws.cell(start+1, 1)
    out = os.path.join(OUTDIR, "Additional_file_1.xlsx")
    wb.save(out)
    print("saved:", out, len(wb.sheetnames), "sheets")


if __name__ == "__main__":
    figs, tabs = parse_legends()
    print("legends:", len(figs), "figures,", len(tabs), "tables")
    build_figures(figs)
    build_tables(tabs)
