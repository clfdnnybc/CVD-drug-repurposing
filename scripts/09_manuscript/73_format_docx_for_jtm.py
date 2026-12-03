#!/usr/bin/env python3
""" 09 Manuscript | Apply JTM manuscript formatting

Purpose : Apply JTM submission formatting to a .docx (margins, spacing, line/page numbers).
Inputs  : manuscript/manuscript.docx
Outputs : manuscript/manuscript_JTM.docx
Paper   : Additional files
Origin  : author's original analysis script (manuscript_assets/scripts/format_docx_for_jtm.py)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from paths import *  # noqa: F401,F403

"""Apply JTM/BMC manuscript formatting to a .docx.

- page margins 2.54 cm
- double line spacing (body default)
- continuous line numbers in every section
- centred page number in every section footer (creates footer1.xml if missing)
- 12 pt Times New Roman default

usage: python format_docx_for_jtm.py <in.docx> <out.docx>
"""
import os, re, shutil, sys, tempfile, zipfile
import xml.etree.ElementTree as ET

SIZE_HALF_POINTS = 24          # 12 pt


def patch_styles(xml: str) -> str:
    if '<w:sz w:val="24"/>' not in xml:
        xml = xml.replace('<w:rPrDefault><w:rPr>',
                          f'<w:rPrDefault><w:rPr><w:sz w:val="{SIZE_HALF_POINTS}"/>'
                          f'<w:szCs w:val="{SIZE_HALF_POINTS}"/>')
    if 'w:line="480"' not in xml:
        xml = xml.replace('<w:pPrDefault/>',
                          '<w:pPrDefault><w:pPr><w:spacing w:line="480" w:lineRule="auto"/></w:pPr></w:pPrDefault>')
    return xml


FOOTER = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
          '<w:ftr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
          '<w:p><w:pPr><w:jc w:val="center"/></w:pPr>'
          '<w:r><w:fldChar w:fldCharType="begin"/></w:r>'
          '<w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>'
          '<w:r><w:fldChar w:fldCharType="end"/></w:r></w:p></w:ftr>')

REL = ('<Relationship Id="rId900" Type="http://schemas.openxmlformats.org/officeDocument/2006/'
       'relationships/footer" Target="footer1.xml"/>')
OVERRIDE = ('<Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-'
            'officedocument.wordprocessingml.footer+xml"/>')


def patch_document(xml: str) -> str:
    xml = (xml.replace('w:top="720"', 'w:top="1440"')
              .replace('w:right="720"', 'w:right="1440"')
              .replace('w:bottom="720"', 'w:bottom="1440"')
              .replace('w:left="720"', 'w:left="1440"'))

    def fix(m):
        s = m.group(0)
        if 'footerReference' not in s:
            s = s.replace('<w:sectPr>',
                          '<w:sectPr><w:footerReference w:type="default" r:id="rId900"/>')
        if 'lnNumType' not in s:
            s = s.replace('</w:sectPr>',
                          '<w:lnNumType w:countBy="1" w:restart="continuous"/></w:sectPr>')
        return s
    return re.sub(r'<w:sectPr.*?</w:sectPr>', fix, xml, flags=re.S)


def main(src, dst):
    tmp = tempfile.mkdtemp()
    with zipfile.ZipFile(src) as z:
        z.extractall(tmp)
    wd = os.path.join(tmp, 'word')
    for part, fn in [('styles.xml', patch_styles), ('document.xml', patch_document)]:
        p = os.path.join(wd, part)
        open(p, 'w', encoding='utf-8').write(fn(open(p, encoding='utf-8').read()))
    open(os.path.join(wd, 'footer1.xml'), 'w', encoding='utf-8').write(FOOTER)
    rp = os.path.join(wd, '_rels', 'document.xml.rels')
    rels = open(rp, encoding='utf-8').read()
    if 'footer1.xml' not in rels:
        open(rp, 'w', encoding='utf-8').write(rels.replace('</Relationships>', REL + '</Relationships>'))
    cp = os.path.join(tmp, '[Content_Types].xml')
    ct = open(cp, encoding='utf-8').read()
    if 'footer1.xml' not in ct:
        open(cp, 'w', encoding='utf-8').write(ct.replace('</Types>', OVERRIDE + '</Types>'))
    if os.path.exists(dst):
        os.remove(dst)
    with zipfile.ZipFile(dst, 'w', zipfile.ZIP_DEFLATED) as z:
        for root, _, files in os.walk(tmp):
            for f in files:
                full = os.path.join(root, f)
                z.write(full, os.path.relpath(full, tmp))
    shutil.rmtree(tmp)
    print('saved:', dst)


if __name__ == '__main__':
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
