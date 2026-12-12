#!/usr/bin/env python3
"""Figure 1 composite writer.

Composes panels a (graphical abstract), b (validation forest), and c
(Kaplan-Meier cumulative incidence) onto a 183 mm vector PDF/SVG and 600 dpi
PNG/TIFF. Requires pypdf, lxml, rsvg-convert, pdftocairo, pdftotext, and
ImageMagick.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import subprocess
import tempfile
from pathlib import Path

from lxml import etree as E
from pypdf import PdfReader, PdfWriter, Transformation

ROOT = next(q for q in Path(__file__).resolve().parents if (q / '.here').exists())
ASSETS = ROOT / '01_clinical_trinetx/03_figures/assets'
OUT_BASE = Path(os.environ.get('OUT_DIR', str(ROOT / '01_clinical_trinetx/outputs')))
TEMPLATE_SVG = Path(os.environ.get('FIG1_BASE_SVG', str(ASSETS / 'Figure1_template.svg')))
PANEL_A_PDF = Path(os.environ.get('FIG1_PANEL_A', str(ASSETS / 'Figure1a_graphical_abstract.pdf')))
PANEL_B_PDF = Path(os.environ.get('FIG1_PANEL_B', str(OUT_BASE / 'figure1/fig1b_validation_forest.pdf')))
PANEL_C_PDF = Path(os.environ.get('FIG1_PANEL_C', str(OUT_BASE / 'figure1/fig1c_km.pdf')))
OUT = OUT_BASE / 'figure1'
FLOW_CSV = ROOT / '01_clinical_trinetx/data_aggregates/platform_flow.csv'

WIDTH_MM, DPI, LETTER_PT, MARGIN = 183.0, 600, 8.0, 1.0
PT = 72 / 25.4


def _bph_millions() -> float:
    with FLOW_CSV.open(newline='') as fh:
        for r in csv.DictReader(fh):
            if r['step'] == 'bph_base':
                return float(r['patients']) / 1e6
    raise RuntimeError(f'bph_base not found in {FLOW_CSV}')


def main() -> None:
    ap = argparse.ArgumentParser(description='Assemble composite Figure 1 from panels a, b, and c.')
    ap.add_argument('--base-svg', type=Path, default=TEMPLATE_SVG, help='Template SVG providing panel frame coordinates')
    ap.add_argument('--panel-a', type=Path, default=PANEL_A_PDF, help='Vector PDF for Panel a (graphical abstract)')
    args = ap.parse_args()
    base_svg, panel_a = args.base_svg, args.panel_a

    for p in (base_svg, panel_a, PANEL_B_PDF, PANEL_C_PDF):
        if not p.exists():
            raise FileNotFoundError(f'Required Figure 1 input missing: {p}')

    r = E.parse(str(base_svg)).getroot()
    assert r.get('viewBox') == '0 0 215.9 279.4'
    byid = lambda i: r.xpath('//*[@id="%s"]' % i)[0]
    mat = lambda e: [float(v) for v in re.findall(r'-?[\d.]+(?:e-?\d+)?', e.get('transform'))]

    # Panel frames in page mm from template transforms
    g5, g2, g1 = byid('g5'), byid('g2'), byid('g1')
    assert g5.get('transform') == 'translate(-0.25241672,2.5241672)'
    dx, dy = -0.25241672, 2.5241672
    assert g1.get('transform') == 'matrix(0.35277778,0,0,0.35277778,24.967842,17.842911)'
    m2 = mat(g2)
    assert m2[0] == m2[3] and m2[1] == m2[2] == 0 and abs(m2[0] - 0.36588224) < 1e-8
    s_a = m2[0] * 0.35277778
    frames = {'a': (panel_a, (720, 504), m2[4] + m2[0] * 24.967842 + dx, m2[5] + m2[0] * 17.842911 + dy, s_a)}

    for key, gid, src, wh in (('b', 'g4', PANEL_B_PDF, (522, 360)), ('c', 'g3', PANEL_C_PDF, (522, 684))):
        g = byid(gid)
        m = mat(g)
        assert m[0] == m[3] and m[1] == m[2] == 0, gid
        frames[key] = (src, wh, m[4] + dx, m[5] + dy, m[0])

    # Scale Panel b to fit its frame width while preserving its native aspect ratio
    _, (bw, _), bx, by, bs = frames['b']
    nb = PdfReader(str(PANEL_B_PDF)).pages[0].mediabox
    nw, nh = float(nb.width), float(nb.height)
    frames['b'] = (PANEL_B_PDF, (nw, nh), bx, by, bs * bw / nw)

    x0 = min(f[2] for f in frames.values()) - MARGIN
    x1 = max(f[2] + f[1][0] * f[4] for f in frames.values()) + MARGIN
    k = WIDTH_MM / (x1 - x0)
    letters = {t: (float(byid(t)[0].get('x')), float(byid(t)[0].get('y')), byid(t)[0].text) for t in ('text5', 'text6', 'text7')}
    assert sorted(v[2] for v in letters.values()) == ['a', 'b', 'c']
    _c = next(v for v in letters.values() if v[2] == 'c')
    _inset = _c[0] - frames['c'][2]
    letters = {t: (max(x, frames[s][2] + _inset), y, s) for t, (x, y, s) in letters.items()}
    cap = LETTER_PT / PT / k
    y0 = min(min(f[3] for f in frames.values()), min(v[1] for v in letters.values()) - cap) - MARGIN
    y1 = max(f[3] + f[1][1] * f[4] for f in frames.values()) + MARGIN
    Wpt, Hpt = WIDTH_MM * PT, (y1 - y0) * k * PT

    w = PdfWriter()
    page = w.add_blank_page(width=Wpt, height=Hpt)
    for _, (src, wh, fx, fy, s) in frames.items():
        sc = s * k * PT
        tx = (fx - x0) * k * PT
        ty = Hpt - (fy - y0) * k * PT - wh[1] * sc
        page.merge_transformed_page(PdfReader(str(src)).pages[0], Transformation().scale(sc, sc).translate(tx, ty))

    svg = (
        '<svg xmlns="http://www.w3.org/2000/svg" width="%.4fpt" height="%.4fpt" viewBox="0 0 %.4f %.4f">' % (Wpt, Hpt, Wpt, Hpt)
        + ''.join('<text x="%.3f" y="%.3f" font-family="Arial" font-weight="bold" font-size="%.1f">%s</text>'
                  % ((x - x0) * k * PT, (y - y0) * k * PT, LETTER_PT, t) for x, y, t in letters.values())
        + '</svg>'
    )
    with tempfile.TemporaryDirectory() as td:
        ls, lp = Path(td) / 'letters.svg', Path(td) / 'letters.pdf'
        ls.write_text(svg)
        subprocess.run(['rsvg-convert', '-f', 'pdf', '-o', str(lp), str(ls)], check=True)
        lpage = PdfReader(str(lp)).pages[0]
        page.merge_transformed_page(
            lpage, Transformation().scale(Wpt / float(lpage.mediabox.width), Hpt / float(lpage.mediabox.height))
        )

    OUT.mkdir(parents=True, exist_ok=True)
    pdf = OUT / 'Figure1.pdf'
    w.add_metadata({'/Title': 'Figure 1', '/Producer': '01_clinical_trinetx/03_figures/assemble_figure1.py'})
    with open(pdf, 'wb') as fh:
        w.write(fh)
    subprocess.run(['pdftocairo', '-svg', str(pdf), str(OUT / 'Figure1.svg')], check=True)
    subprocess.run(['pdftocairo', '-png', '-r', str(DPI), '-singlefile', str(pdf), str(OUT / 'Figure1')], check=True)
    png = OUT / 'Figure1.png'
    subprocess.run(['magick', 'mogrify', '-units', 'PixelsPerInch', '-density', str(DPI), str(png)], check=True)
    subprocess.run(['magick', str(png), '-compress', 'LZW', str(OUT / 'Figure1.tif')], check=True)

    txt = subprocess.run(['pdftotext', str(pdf), '-'], capture_output=True, text=True, check=True).stdout
    assert ('TriNetX: ~%.1fM' % _bph_millions()) in txt and 'Epic Cosmos: ~' in txt
    assert all(re.search(r'(?m)^%s$' % s, txt) for s in 'abc'), 'a panel letter is missing from the page'
    dims = subprocess.run(['magick', 'identify', '-format', '%wx%h', str(png)], capture_output=True, text=True).stdout
    print('Figure 1: %.1f x %.1f mm (layout scale %.4f); PNG/TIFF %s px at %d dpi' % (Wpt / PT, Hpt / PT, k, dims, DPI))


if __name__ == '__main__':
    main()
