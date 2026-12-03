#!/usr/bin/env python3
""" 09 Manuscript | Assemble the main-figure PDF

Purpose : Assemble the eight main figures into one PDF with legends.
Inputs  : results/figures/submission; manuscript/manuscript.docx
Outputs : results/figures/main_figures.pdf
Paper   : Additional files
Origin  : author's original analysis script (manuscript_assets/scripts/build_main_figures.py)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from paths import *  # noqa: F401,F403

"""Build main_figures.pdf: cover + one page per main figure with a bold-titled legend.

Reads the current manuscript for figure legends, so the PDF stays in sync.
usage: python build_main_figures.py [manuscript.docx]
"""
import json, os, re, sys, zipfile
import xml.etree.ElementTree as ET
import fitz

FIGD = os.path.join(FIGURES, "submission")
OUT  = os.path.join(FIGURES, "main_figures.pdf")
DOCX = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "manuscript", "manuscript.docx")

FREG = "/usr/share/fonts/opentype/urw-base35/NimbusSans-Regular.otf"
FBOLD = "/usr/share/fonts/opentype/urw-base35/NimbusSans-Bold.otf"
W, H = 595.28, 841.89

NS = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
with zipfile.ZipFile(DOCX) as z:
    root = ET.fromstring(z.read("word/document.xml"))
legs = {}
for p in root.iter(NS + 'p'):
    t = ''.join(n.text or '' for n in p.iter(NS + 't')).strip()
    m = re.match(r'^Figure (\d)\.\s*(.*)', t)
    if m:
        legs[m.group(1)] = m.group(2)
print("legends found:", sorted(legs))


def wrap(txt, width=108):
    words, lines, cur = txt.split(), [], ""
    for w in words:
        if len(cur) + len(w) + 1 <= width:
            cur = (cur + " " + w).strip()
        else:
            lines.append(cur); cur = w
    if cur:
        lines.append(cur)
    return lines


doc = fitz.open()
p = doc.new_page(width=W, height=H)
p.insert_font(fontname="NSB", fontfile=FBOLD)
p.insert_font(fontname="NS", fontfile=FREG)
p.insert_textbox(fitz.Rect(60, 90, W - 60, 150), "Main Figures",
                 fontsize=20, fontname="NSB", align=1)
p.insert_textbox(fitz.Rect(60, 150, W - 60, 200),
                 "Figures 1–8 (final submission version)",
                 fontsize=12, fontname="NS", align=1)
y = 235
p.insert_text((60, y), "Contents", fontsize=10, fontname="NSB"); y += 18
for n in range(1, len(legs) + 1):
    title = legs[str(n)].split(".")[0] + "."
    for ln in wrap("Figure %d. %s" % (n, title), 100):
        p.insert_text((60, y), ln, fontsize=8.4, fontname="NS"); y += 11
    y += 4

for n in range(1, len(legs) + 1):
    src = fitz.open(os.path.join(FIGD, f"Fig{n}.pdf"))
    r = src[0].rect
    page = doc.new_page(width=W, height=H)
    page.insert_font(fontname="NS", fontfile=FREG)
    page.insert_font(fontname="NSB", fontfile=FBOLD)
    top, side = 45, 45
    avail_w, avail_h = W - 2 * side, H - top - 40
    body = legs[str(n)]
    i = body.find(". ")
    title, rest = (body[:i + 1], body[i + 1:].lstrip()) if i > 0 else (body, "")
    cap_h = len(wrap("Figure %d. %s %s" % (n, title, rest), 105)) * 9.6 + 26
    s = min(avail_w / r.width, (avail_h - cap_h) / r.height)
    fw, fh = r.width * s, r.height * s
    x0 = (W - fw) / 2
    page.show_pdf_page(fitz.Rect(x0, top, x0 + fw, top + fh), src, 0)
    src.close()
    html = ('<div style="font-family:sans-serif;font-size:8.2pt;line-height:1.35;color:#111;">'
            f'<b>Figure {n}. {title}</b> {rest}</div>')
    page.insert_htmlbox(fitz.Rect(side, top + fh + 16, W - side, H - 30), html)

doc.save(OUT, garbage=4, deflate=True)
print("saved:", OUT, round(os.path.getsize(OUT) / 1e6, 2), "MB, pages:", doc.page_count)
