"""Figure 2 composite at Nature Medicine double-column width (183 mm).

Renders each panel natively at its composite slot size using its producer
script and assembles them 1:1 (without rescaling) into
``05_displays/figures/Figure2.{svg,pdf,png}`` (or ``FIG2_OUT_DIR``):
  a  03_tissue_plausibility/05_figures/fig2/a_baseline_walchli.R
  b  03_tissue_plausibility/05_figures/fig2/b_in_gbm_raincloud.R
  c  03_tissue_plausibility/05_figures/fig2/c_umap_singlecell.R
  d  03_tissue_plausibility/05_figures/fig2/d_spatial_grid.R
  e  03_tissue_plausibility/05_figures/fig2/e_survival.R

Run:
  python3 03_tissue_plausibility/05_figures/composites/assemble_figure2.py [--no-render]
"""
import base64
import copy
import hashlib
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from lxml import etree as ET

ROOT = next(q for q in Path(__file__).resolve().parents if (q / '.here').exists())

OUT = Path(os.environ.get('FIG2_OUT_DIR', ROOT / '05_displays/figures'))
PANELS = ROOT / '03_tissue_plausibility/outputs/fig2_nm183'
INTER = ROOT / '03_tissue_plausibility/outputs'
GBMAP_MD5 = '19d7953a4d57da32b755578ec3e25f67'
SVGNS = 'http://www.w3.org/2000/svg'

W = 183.0                       # mm, Nature Medicine double column
LET = 3.2                       # mm above each row for the panel letter
PT = 25.4 / 72                  # mm per pt
SLOT_A = (0.0, LET, 90.0, 70.0)      # slots (x, y, w, h), mm
SLOT_C = (92.0, LET, 91.0, 70.0)
SLOT_B = (0.0, SLOT_A[1] + SLOT_A[3] + 1.0 + LET, W, 36.0)
D_Y = SLOT_B[1] + SLOT_B[3] + 1.0 + LET
TILE_W, TILE_H = 42.0, 30.0
D_TILES = [  # sub-label, producer file, column, row
    ('i', 'fig2d_i_SRD5A1_P131_B1', 0, 0),
    ('ii', 'fig2d_ii_AR_P131_B1', 1, 0),
    ('iii', 'fig2d_iii_Joint_P131_B1', 2, 0),
    ('iv', 'fig2d_iv_CC_P131_B1', 0, 1),
    ('v', 'fig2d_v_Proliferation_P131_B1', 1, 1),
    ('vi', 'fig2d_vi_Hypoxia_P131_B1', 2, 1),
]
D7 = (3 * TILE_W + 2.0, D_Y, W - 3 * TILE_W - 2.0, 2 * TILE_H)
SLOT_E = (0.0, D_Y + 2 * TILE_H + 1.5 + LET, W, 63.0)
H = round(SLOT_E[1] + SLOT_E[3], 3)

DRAW = ('circle', 'line', 'polygon', 'polyline', 'path', 'rect', 'ellipse', 'image')


def _parse_len_mm(val):
    if val is None:
        return None
    s = val.strip()
    if s.endswith('mm'):
        return float(s[:-2])
    if s.endswith('pt'):
        return float(s[:-2]) * PT
    if s.endswith('px'):
        return float(s[:-2]) * PT
    return float(s) * PT


def _panel_rect(svg_path, target_w_mm, target_h_mm, tol_mm=0.6):
    """Return (x_mm, y_mm, w_mm, h_mm) of the tile's data-area <rect>."""
    root = ET.parse(str(svg_path)).getroot()
    for el in root.iter('{%s}rect' % SVGNS):
        try:
            w = float(el.get('width', '0')) * PT
            h = float(el.get('height', '0')) * PT
            if abs(w - target_w_mm) <= tol_mm and abs(h - target_h_mm) <= tol_mm:
                x = float(el.get('x', '0')) * PT
                y = float(el.get('y', '0')) * PT
                return (x, y, w, h)
        except ValueError:
            continue
    return (0.0, 0.0, target_w_mm, target_h_mm)


def _check_svg_spec(svg_path):
    """Lightweight self-contained SVG geometry and typography check."""
    root = ET.parse(str(svg_path)).getroot()
    vb = [float(x) for x in root.get('viewBox', '0 0 0 0').split()]
    width_mm = _parse_len_mm(root.get('width')) or (vb[2] if len(vb) == 4 else 0.0)
    height_mm = _parse_len_mm(root.get('height')) or (vb[3] if len(vb) == 4 else 0.0)
    families = set()
    sizes_pt = []
    for el in root.iter('{%s}text' % SVGNS):
        style = el.get('style', '')
        fam = el.get('font-family')
        if not fam:
            m = re.search(r'font-family\s*:\s*([^;]+)', style)
            if m:
                fam = m.group(1)
        if fam:
            families.add(fam.strip().strip('"\''))
        fs = el.get('font-size')
        if not fs:
            m = re.search(r'font-size\s*:\s*([^;]+)', style)
            if m:
                fs = m.group(1).strip()
        if fs:
            m_num = re.match(r'^([0-9.]+)\s*(px|pt|mm)?$', fs)
            if m_num:
                val = float(m_num.group(1))
                unit = m_num.group(2) or 'px'
                # Inside nested pt-scaled svglite SVGs, px == pt; on the mm root canvas, px == mm.
                in_nested = any(
                    a is not root and a.tag == '{%s}svg' % SVGNS
                    for a in el.iterancestors()
                )
                if unit == 'pt':
                    pt_val = val
                elif unit == 'mm':
                    pt_val = val / PT
                else:
                    pt_val = val if in_nested else (val / PT)
                sizes_pt.append(round(pt_val, 3))
    return {
        'width_mm': round(width_mm, 3),
        'height_mm': round(height_mm, 3),
        'families': sorted(families),
        'min_pt': min(sizes_pt) if sizes_pt else 0.0,
        'max_pt': max(sizes_pt) if sizes_pt else 0.0,
        'below_5pt': [s for s in sizes_pt if s < 4.95],
        'n_text': len(sizes_pt),
    }


def run_producers():
    gbmap_env = os.environ.get('GBM_GBMAP_UMAP_CSV', '')
    if gbmap_env:
        gbmap_path = Path(gbmap_env)
        assert hashlib.md5(gbmap_path.read_bytes()).hexdigest() == GBMAP_MD5, (
            'GBmap UMAP subsample differs from the verified Figure 2c input'
        )
    env = dict(os.environ, FIG2_PANEL_OUT=str(PANELS), FIG2_SUBTAG_PT='7')
    c_extra = dict(
        FIG2C_W_MM=SLOT_C[2],
        FIG2C_H_MM=SLOT_C[3],
        GBM_WAL_MISSING_EXPR_POLICY='exclude',
    )
    if gbmap_env:
        c_extra['GBM_GBMAP_UMAP_CSV'] = gbmap_env
    jobs = [
        ('03_tissue_plausibility/05_figures/fig2/a_baseline_walchli.R',
         dict(FIG2A_W_MM=SLOT_A[2], FIG2A_H_MM=SLOT_A[3], FIG2A_LEGEND_REL=1.6)),
        ('03_tissue_plausibility/05_figures/fig2/b_in_gbm_raincloud.R',
         dict(FIG2B_W_MM=SLOT_B[2], FIG2B_H_MM=SLOT_B[3])),
        ('03_tissue_plausibility/05_figures/fig2/c_umap_singlecell.R', c_extra),
        ('03_tissue_plausibility/05_figures/fig2/d_spatial_grid.R',
         dict(FIG2D_OUT_DIR=PANELS / 'fig2d', FIG2D_SUB_W_MM=TILE_W, FIG2D_SUB_H_MM=TILE_H,
              FIG2D_PANEL_MM=21, FIG2D_3D_W_MM=D7[2], FIG2D_3D_H_MM=D7[3],
              FIG2D_3D_CEX=0.7, FIG2D_COMPACT=1)),
        ('03_tissue_plausibility/05_figures/fig2/e_survival.R',
         dict(FIG2E_H_MM=SLOT_E[3])),
    ]
    for script, extra in jobs:
        r = subprocess.run(
            ['Rscript', str(ROOT / script)],
            cwd=ROOT,
            env={**env, **{k: str(v) for k, v in extra.items()}},
            capture_output=True,
            text=True,
        )
        if r.returncode:
            sys.exit(f'{script} failed:\n{r.stderr[-2000:]}')
    # Cross-check panel tables against standalone outputs when present.
    for a, b in [
        (INTER / 'fig2b/fig2b_headline_numbers.csv', PANELS / 'fig2b_headline_numbers.csv'),
        (INTER / 'fig2d/fig2d_anchor_headline_P131_B1.csv', PANELS / 'fig2d/fig2d_anchor_headline_P131_B1.csv'),
        (INTER / 'fig2e_survival/source_forest_HGG_IDH_WT_male_SRD5A1.csv',
         PANELS / 'source_forest_HGG_IDH_WT_male_SRD5A1.csv'),
    ]:
        if a.exists() and b.exists():
            assert sorted(a.read_text().splitlines()) == sorted(b.read_text().splitlines()), (a, b)


def embed(parent, path, slot, prefix):
    """Place a producer SVG 1:1 (pt -> mm) at the slot origin; prefix IDs to avoid collisions."""
    s = ET.parse(str(path)).getroot()
    for e in s.iter():
        if not isinstance(e.tag, str):
            continue
        if e.get('id'):
            e.set('id', prefix + e.get('id'))
        for k, v in list(e.attrib.items()):
            if 'url(#' in v:
                e.set(k, v.replace('url(#', 'url(#' + prefix))
            elif v.startswith('#') and k.endswith('href'):
                e.set(k, '#' + prefix + v[1:])
    vb = [float(x) for x in s.get('viewBox').split()]
    w, h = vb[2] * PT, vb[3] * PT                      # svglite canvases are in pt
    assert abs(w - slot[2]) < 0.05 and abs(h - slot[3]) < 0.05, (path.name, w, h, slot)
    s.set('x', '%.3f' % slot[0])
    s.set('y', '%.3f' % slot[1])
    s.set('width', '%.3f' % w)
    s.set('height', '%.3f' % h)
    parent.append(s)


def flatten_dense(path, dpi=600):
    """Rasterize dense 3D scatter artwork at `dpi` while keeping all text vector."""
    src = ET.parse(str(path)).getroot()
    keep = lambda e: any(a.tag.split('}')[-1] in ('defs', 'clipPath') for a in e.iterancestors())
    art = copy.deepcopy(src)
    for t in [e for e in art.iter('{%s}text' % SVGNS)]:
        t.getparent().remove(t)
    with tempfile.TemporaryDirectory() as td:
        sv, pn = Path(td) / 'art.svg', Path(td) / 'art.png'
        ET.ElementTree(art).write(str(sv), encoding='UTF-8', xml_declaration=True)
        subprocess.run(
            ['rsvg-convert', '-b', 'white', '-d', str(dpi), '-p', str(dpi), '-o', str(pn), str(sv)],
            check=True,
        )
        png = pn.read_bytes()
    out = copy.deepcopy(src)
    for e in [
        e for e in out.iter()
        if isinstance(e.tag, str) and e.tag.split('}')[-1] in DRAW and not keep(e)
    ]:
        e.getparent().remove(e)
    vb = src.get('viewBox').split()
    img = ET.Element(
        '{%s}image' % SVGNS, x='0', y='0', width=vb[2], height=vb[3], preserveAspectRatio='none'
    )
    img.set('{http://www.w3.org/1999/xlink}href', 'data:image/png;base64,' + base64.b64encode(png).decode())
    out.insert(0, img)
    dst = path.with_name(path.stem + '_flat600.svg')
    ET.ElementTree(out).write(str(dst), encoding='UTF-8', xml_declaration=True)
    n_txt = (len(list(src.iter('{%s}text' % SVGNS))), len(list(out.iter('{%s}text' % SVGNS))))
    assert n_txt[0] == n_txt[1] and n_txt[0] > 0, n_txt
    return dst


def text(parent, x, y, s, size_pt, bold=False, anchor='start'):
    t = ET.SubElement(parent, '{%s}text' % SVGNS, x='%.3f' % x, y='%.3f' % y)
    t.set(
        'style',
        'font-family:Arial;font-size:%.4fpx;font-weight:%s;fill:#000000;text-anchor:%s'
        % (size_pt * PT, 'bold' if bold else 'normal', anchor),
    )
    t.text = s
    return t


def build():
    r = ET.Element('{%s}svg' % SVGNS, nsmap={None: SVGNS})
    r.set('width', '%.3fmm' % W)
    r.set('height', '%.3fmm' % H)
    r.set('viewBox', '0 0 %.3f %.3f' % (W, H))
    ET.SubElement(r, '{%s}rect' % SVGNS, x='0', y='0', width='%.3f' % W, height='%.3f' % H, fill='#ffffff')
    embed(r, PANELS / 'fig2a_baseline_walchli.svg', SLOT_A, 'a_')
    embed(r, PANELS / 'fig2c_umap_singlecell.svg', SLOT_C, 'c_')
    embed(r, PANELS / 'fig2b_in_gbm_raincloud.svg', SLOT_B, 'b_')
    for lab, stem, col, row in D_TILES:
        embed(r, PANELS / 'fig2d' / f'{stem}.svg', (col * TILE_W, D_Y + row * TILE_H, TILE_W, TILE_H), f'd{lab}_')
    embed(r, flatten_dense(PANELS / 'fig2d/fig2d_anchor_3d_edge_P131_B1.svg'), D7, 'd7_')
    embed(r, PANELS / 'fig2e_composite.svg', SLOT_E, 'e_')
    # Panel letters a-e: Arial bold 8 pt, above the top-left of each slot.
    for lab, (x, y) in dict(a=SLOT_A[:2], b=SLOT_B[:2], c=SLOT_C[:2], d=(0.0, D_Y), e=SLOT_E[:2]).items():
        text(r, x + 0.2, y - 0.5, lab, 8, bold=True)
    # Panel d sub-labels i-vii: Arial bold 6 pt at each tile's top-left corner.
    for lab, _, col, row in D_TILES:
        text(r, col * TILE_W + 0.4, D_Y + row * TILE_H + 2.3, lab, 6, bold=True)
    text(r, D7[0] + 0.4, D7[1] + 2.3, 'vii', 6, bold=True)
    # Verify sub-label vii sits clear of the 3D wireframe box.
    _r3 = ET.parse(str(PANELS / 'fig2d/fig2d_anchor_3d_edge_P131_B1.svg')).getroot()
    _seg = [tuple(float(l.get(k)) * PT for k in ('x1', 'y1', 'x2', 'y2')) for l in _r3.iter('{%s}line' % SVGNS)]
    _vii = (0.4, 2.3 - 0.716 * 6 * PT, 0.4 + 2.2, 2.3)
    _gap = min(
        max(_vii[0] - max(x1, x2), min(x1, x2) - _vii[2], _vii[1] - max(y1, y2), min(y1, y2) - _vii[3])
        for x1, y1, x2, y2 in _seg
    )
    assert _gap >= 1.5, ('vii overlaps 3D box', _gap)
    # Vertical CC legend beside tile d(iv), aligned with colorbar column of tiles i/ii/iii/v/vi.
    CC_ITEMS = [
        ('#AAA345', 'CC-1 Hypoxic'),
        ('#6974C0', 'CC-2 Vascular'),
        ('#AA457E', 'CC-3 Proliferative'),
        ('#C2C9CC', 'CC-4 AC-like'),
    ]
    g = ET.SubElement(r, '{%s}g' % SVGNS, id='cc_legend_vert')
    cc_x = 24.4
    cc_y0 = D_Y + TILE_H + 10.5
    cc_dy = 4.2
    for idx_c, (color, label) in enumerate(CC_ITEMS):
        cy = cc_y0 + idx_c * cc_dy
        ET.SubElement(
            g, '{%s}circle' % SVGNS, cx='%.3f' % cc_x, cy='%.3f' % cy, r='0.85',
            style='fill:%s;stroke:none' % color,
        )
        text(g, cc_x + 1.9, cy + 0.65, label, 5.2)
    # Verify column alignment across rows of panel d.
    pr = {(col, row): _panel_rect(PANELS / 'fig2d' / f'{stem}.svg', 21.0, 21.0) for _, stem, col, row in D_TILES}
    d_dev = max(abs((col * TILE_W + pr[col, 0][0]) - (col * TILE_W + pr[col, 1][0])) for col in range(3))
    OUT.mkdir(parents=True, exist_ok=True)
    svg_out = OUT / 'Figure2.svg'
    pdf_out = OUT / 'Figure2.pdf'
    png_out = OUT / 'Figure2.png'
    ET.ElementTree(r).write(str(svg_out), encoding='UTF-8', xml_declaration=True)
    subprocess.run(['rsvg-convert', '-f', 'pdf', '-o', str(pdf_out), str(svg_out)], check=True)
    subprocess.run(['rsvg-convert', '-b', 'white', '-d', '300', '-p', '300', '-o', str(png_out), str(svg_out)], check=True)
    rec = _check_svg_spec(svg_out)
    rec['vii_clear_of_3d_box_mm'] = round(_gap, 2)
    rec['d_left_edge_dev_mm'] = round(d_dev, 3)
    assert rec['width_mm'] == W and rec['height_mm'] <= 247 and not rec['below_5pt'], rec
    assert rec['d_left_edge_dev_mm'] <= 0.5, rec['d_left_edge_dev_mm']
    return rec


if __name__ == '__main__':
    if '--no-render' not in sys.argv:
        run_producers()
    rec = build()
    print(
        'Figure 2: %.1f x %.1f mm; text %.2f-%.2f pt; d left-edge deviation %.3f mm'
        % (rec['width_mm'], rec['height_mm'], rec['min_pt'], rec['max_pt'], rec['d_left_edge_dev_mm'])
    )
