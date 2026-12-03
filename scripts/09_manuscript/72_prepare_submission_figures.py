#!/usr/bin/env python3
""" 09 Manuscript | Crop and fit figures

Purpose : Crop whitespace and fit each figure to the 170 x 225 mm limit.
Inputs  : results/figures/panels/Fig*.pdf
Outputs : results/figures/submission/Fig*.pdf
Paper   : Additional files
Origin  : author's original analysis script (manuscript_assets/scripts/prepare_submission_figures.py)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from paths import *  # noqa: F401,F403

"""Crop whitespace and fit main-text figures to JTM limits (170 x 225 mm).

usage: python prepare_submission_figures.py <src_dir> <out_dir>
Reads Fig1.pdf … Fig8.pdf from src_dir, writes cropped/fitted copies to out_dir.
"""
import os, re, subprocess, sys

W, H = 481.89, 637.80     # 170 x 225 mm in points
PAD = 5.67                # 2 mm


def bbox(path):
    r = subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=bbox", path],
                       capture_output=True, text=True)
    m = re.search(r"%%HiResBoundingBox:\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", r.stderr)
    return tuple(float(x) for x in m.groups())


def process(src, dst, pad=PAD):
    x0, y0, x1, y1 = bbox(src)
    x0 -= pad; y0 -= pad; x1 += pad; y1 += pad
    w, h = x1 - x0, y1 - y0
    subprocess.run(["gs", "-q", "-o", "/tmp/_crop.pdf", "-sDEVICE=pdfwrite",
                    f"-dDEVICEWIDTHPOINTS={w:.2f}", f"-dDEVICEHEIGHTPOINTS={h:.2f}",
                    "-dFIXEDMEDIA", "-c",
                    f"<</PageOffset [{-x0:.2f} {-y0:.2f}]>> setpagedevice", "-f", src],
                   check=True)
    s = min(W / w, H / h, 1.0)
    tw, th = w * s, h * s
    subprocess.run(["gs", "-q", "-o", dst, "-sDEVICE=pdfwrite", "-dFIXEDMEDIA",
                    "-dPDFFitPage", f"-dDEVICEWIDTHPOINTS={tw:.2f}",
                    f"-dDEVICEHEIGHTPOINTS={th:.2f}", "-f", "/tmp/_crop.pdf"], check=True)
    return tw * 25.4 / 72, th * 25.4 / 72


if __name__ == "__main__":
    src_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    out_dir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(FIGURES, "submission")
    os.makedirs(out_dir, exist_ok=True)
    for f in sorted(os.listdir(src_dir)):
        if not re.match(r"Fig\d+\.pdf$", f):
            continue
        w, h = process(os.path.join(src_dir, f), os.path.join(out_dir, f))
        print(f"  {f}: {w:.0f} × {h:.0f} mm")
