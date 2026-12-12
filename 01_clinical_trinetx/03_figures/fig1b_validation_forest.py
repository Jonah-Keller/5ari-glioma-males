#!/usr/bin/env python3
"""Figure 1b: Dutasteride vs finasteride hazard ratios across TriNetX and Epic Cosmos.

Reads summary tables from 01_clinical_trinetx/data_aggregates/ and
02_clinical_cosmos/data_aggregates/ and writes PDF, SVG, and PNG to OUT_DIR
(default: 01_clinical_trinetx/outputs/figure1/).
"""
from __future__ import annotations

import csv
import os
from dataclasses import dataclass
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = next(q for q in Path(__file__).resolve().parents if (q / '.here').exists())
OUT_DIR = Path(os.environ.get('OUT_DIR', str(ROOT / '01_clinical_trinetx/outputs'))) / 'figure1'
OUT_STEM = OUT_DIR / 'fig1b_validation_forest'
WIDTH_IN, HEIGHT_IN = 5.2, 2.0
FOREST_BLUE = '#4A6B8E'


@dataclass
class ForestRow:
    label: str
    est: float | None
    lo: float | None
    hi: float | None
    indent: int = 0


def fmt_half_up(x: float) -> str:
    """Round half-up to two decimal places."""
    return str(Decimal(str(x)).quantize(Decimal('0.01'), rounding=ROUND_HALF_UP))


def tnx_platform_dut_vs_fin() -> tuple[float, float, float]:
    with (ROOT / '01_clinical_trinetx/data_aggregates/platform_psm.csv').open(newline='') as fh:
        hits = [r for r in csv.DictReader(fh) if r['analysis'] == 'dut_vs_fin' and r['outcome'] == 'TMZ']
    assert len(hits) == 1
    r = hits[0]
    return float(r['hr']), float(r['hr_lo']), float(r['hr_hi'])


def tnx_target_trial(contrast: str = 'PP-IPCW', ratio: int = 4) -> tuple[float, float, float]:
    with (ROOT / '01_clinical_trinetx/data_aggregates/target_trial/per_protocol.csv').open(newline='') as fh:
        hits = [r for r in csv.DictReader(fh)
                if r['contrast'] == contrast and int(r['ratio_target']) == ratio]
    assert len(hits) == 1
    r = hits[0]
    return float(r['hr']), float(r['lo']), float(r['hi'])


def cosmos_per_protocol() -> tuple[float, float, float]:
    """Read Epic Cosmos 1:20 per-protocol IPCW temozolomide estimate from CSV."""
    p = ROOT / '02_clinical_cosmos/data_aggregates/cosmos_per_protocol_tmz.csv'
    with p.open(newline='') as fh:
        hits = [r for r in csv.DictReader(fh) if r.get('model') == 'pp_ipcw']
    assert len(hits) == 1, f'Expected 1 pp_ipcw row in {p}, got {len(hits)}'
    r = hits[0]
    return float(r['estimate']), float(r['lcl']), float(r['ucl'])


ROWS = [
    ('Temozolomide-treated glioma', 0, None),
    ('TriNetX, platform cohort', 1, tnx_platform_dut_vs_fin),
    ('TriNetX, per-protocol', 1, lambda: tnx_target_trial('PP-IPCW', 4)),
    ('Epic Cosmos, per-protocol', 1, cosmos_per_protocol),
]


def build_figure() -> tuple[plt.Figure, list[ForestRow]]:
    rows = [ForestRow(lab, *(src() if src else (None, None, None)), indent) for lab, indent, src in ROWS]

    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 7.5,
        'axes.linewidth': 0.6,
        'pdf.fonttype': 42,
        'svg.fonttype': 'none',
    })

    fig, (ax_txt, ax_for) = plt.subplots(
        1, 2, figsize=(WIDTH_IN, HEIGHT_IN),
        gridspec_kw={'width_ratios': [1.65, 1.0], 'wspace': 0.06},
    )

    n_rows = len(rows)
    ys = np.arange(n_rows)[::-1].astype(float)
    y_head = n_rows - 0.15
    y_rule = n_rows - 0.55
    ylim = (-0.65, n_rows + 0.25)

    # Left table panel
    ax_txt.set_xlim(0.0, 1.0)
    ax_txt.set_ylim(*ylim)
    ax_txt.axis('off')
    ax_txt.text(0.0, y_head, 'Endpoint and database', fontweight='bold', va='center', ha='left')
    ax_txt.text(1.0, y_head, 'Hazard ratio (95% CI)', fontweight='bold', va='center', ha='right')
    ax_txt.plot([0.0, 1.0], [y_rule, y_rule], color='black', lw=0.6)

    for y, r in zip(ys, rows):
        x0 = 0.04 * r.indent
        weight = 'bold' if r.est is None else 'normal'
        ax_txt.text(x0, y, r.label, fontweight=weight, va='center', ha='left')
        if r.est is not None:
            est_txt = f'{fmt_half_up(r.est)} ({fmt_half_up(r.lo)}\u2013{fmt_half_up(r.hi)})'
            ax_txt.text(1.0, y, est_txt, va='center', ha='right')

    # Right forest panel
    xlim = (0.125, 2.0)
    xticks = [0.125, 0.25, 0.5, 1.0, 2.0]
    xtick_labels = ['0.125', '0.25', '0.5', '1', '2']
    ax_for.set_xscale('log')
    ax_for.set_xlim(*xlim)
    ax_for.set_ylim(*ylim)
    ax_for.plot(list(xlim), [y_rule, y_rule], color='black', lw=0.6, clip_on=False)
    ax_for.axvline(1.0, color='black', ls=':', lw=0.6)

    for y, r in zip(ys, rows):
        if r.est is None:
            continue
        ax_for.plot([r.lo, r.hi], [y, y], color=FOREST_BLUE, lw=1.2)
        ax_for.plot(r.est, y, marker='s', markersize=4.5, color=FOREST_BLUE, markeredgecolor=FOREST_BLUE)

    ax_for.set_xticks(xticks)
    ax_for.set_xticklabels(xtick_labels)
    ax_for.xaxis.set_minor_locator(plt.NullLocator())
    ax_for.set_yticks([])
    for spine in ('top', 'left', 'right'):
        ax_for.spines[spine].set_visible(False)
    ax_for.set_xlabel('Hazard ratio (dutasteride vs finasteride)', labelpad=4)

    fig.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.24)
    return fig, rows


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, rows = build_figure()
    outs = []
    for ext in ('pdf', 'svg', 'png'):
        p = OUT_STEM.with_suffix(f'.{ext}')
        fig.savefig(p, dpi=300 if ext == 'png' else None, facecolor='white')
        outs.append(p)
    plt.close(fig)
    for r in rows:
        if r.est is not None:
            print(f'{r.label}: {fmt_half_up(r.est)} ({fmt_half_up(r.lo)}\u2013{fmt_half_up(r.hi)})')
    def _fmt_path(o: Path) -> str:
        try:
            return str(o.relative_to(ROOT))
        except ValueError:
            return str(o)

    print('fig1b_validation_forest written:', *[_fmt_path(o) for o in outs])


if __name__ == '__main__':
    main()
