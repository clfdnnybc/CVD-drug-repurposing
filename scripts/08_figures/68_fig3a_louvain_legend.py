"""Add a Louvain-community legend to Fig. 3A (PPI network).

The network is drawn by 03_postgwas/15_ppi_network.R, which colours nodes with
hcl(h = seq(15, 375, length = 14)[1:13], c = 55, l = 86)[module]. This script
overlays a matching legend in the empty lower-right corner of the page.

usage: python 68_fig3a_louvain_legend.py Fig3A_PPI_network.pdf Fig3A_with_legend.pdf
"""
import sys
import pymupdf as fitz

COL = {1:'#FFC3BF',3:'#EDD68D',4:'#CDE08E',5:'#A6E7A2',6:'#7FECBF',7:'#65ECDF',
       8:'#75E7FA',9:'#A0DEFF',10:'#CFD2FF',11:'#F5C6FF',12:'#FFBEFB',13:'#FFBDDF'}
LAB = {1:'TGF-beta',3:'Lipid',4:'MAPK',5:'ECM/FGF',6:'Transcription',7:'Coagulation',
       8:'PI3K',9:'Repression',10:'Ribosome',11:'Trafficking',12:'ER stress',13:'Chromatin'}

def main(src, dst):
    doc = fitz.open(src); page = doc[0]
    x0, y0, x1, y1 = 315.5, 252.5, 446.5, 349.5
    page.draw_rect(fitz.Rect(x0, y0, x1, y1), color=(0.75, 0.75, 0.75), fill=(1, 1, 1), width=0.5)
    page.insert_text((x0 + 4.5, y0 + 9.5), "Louvain community",
                     fontsize=6.5, fontname="hebo", color=(0, 0, 0))
    mods = [1,3,4,5,6,7,8,9,10,11,12,13]
    cw, rh = (x1 - x0 - 9) / 2, (y1 - y0 - 14) / 6
    for i, m in enumerate(mods):
        cx = x0 + 4.5 + (i // 6) * cw
        cy = y0 + 13.5 + (i % 6) * rh
        rgb = tuple(int(COL[m][j:j+2], 16) / 255 for j in (1, 3, 5))
        page.draw_circle(fitz.Point(cx + 3, cy + 3.1), 3.1, color=None, fill=rgb)
        page.insert_text((cx + 9, cy + 5.5), LAB[m], fontsize=6.1, fontname="helv", color=(0, 0, 0))
    doc.save(dst)

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
