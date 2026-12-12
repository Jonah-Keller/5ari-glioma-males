#!/usr/bin/env python3
"""E-values for the primary and secondary 5-ARI glioma estimates (Supplementary Table 23).

Method: VanderWeele & Ding (Ann Intern Med 2017;167:268-274), rare-outcome HR formula.
Reads the TriNetX platform PSM and Cox aggregate tables and writes
05_displays/tables/ST23_evalues.csv.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

ROOT = next(q for q in Path(__file__).resolve().parents if (q / '.here').exists())
AGG = ROOT / '01_clinical_trinetx/data_aggregates'
DISPLAY_OUT = ROOT / '05_displays/tables/ST23_evalues.csv'


def evalue(hr: float) -> float:
    rr = 1.0 / hr if hr < 1.0 else hr
    return rr + math.sqrt(rr * (rr - 1.0))


def evalue_limit(lo: float, hi: float, hr: float) -> float:
    limit = hi if hr < 1.0 else lo
    if (hr < 1.0 and limit >= 1.0) or (hr >= 1.0 and limit <= 1.0):
        return 1.0
    return evalue(limit)


def load_psm(analysis: str, outcome: str) -> tuple[float, float, float]:
    with (AGG / 'platform_psm.csv').open(newline='') as fh:
        hits = [r for r in csv.DictReader(fh) if r['analysis'] == analysis and r['outcome'] == outcome]
    assert len(hits) == 1, (analysis, outcome, len(hits))
    r = hits[0]
    return float(r['hr']), float(r['hr_lo']), float(r['hr_hi'])


def load_cox(model: str, covariate: str) -> tuple[float, float, float]:
    with (AGG / 'platform_cox.csv').open(newline='') as fh:
        hits = [r for r in csv.DictReader(fh) if r['model'] == model and r['covariate'] == covariate]
    assert len(hits) == 1, (model, covariate, len(hits))
    r = hits[0]
    return float(r['hr']), float(r['lo']), float(r['hi'])


def main() -> None:
    estimates = [
        ('Dutasteride vs untreated BPH, matched', 'Supplementary Table 7', *load_psm('dut_vs_untreated', 'TMZ'), 'Secondary matched'),
        ('Dutasteride vs finasteride, matched', 'Supplementary Table 7', *load_psm('dut_vs_fin', 'TMZ'), 'Primary active-comparator'),
        ('Dutasteride, mutually adjusted Cox', 'Supplementary Table 6', *load_cox('bph_cox_glioma', 'Dutasteride'), 'Principal Cox model'),
        ('Any 5-ARI vs untreated BPH, matched', 'Supplementary Table 7', *load_psm('any5ari_vs_untreated', 'TMZ'), 'Secondary matched'),
        ('Prior irradiation (benchmark)', 'Supplementary Table 6', *load_cox('bph_cox_glioma', 'Personal history of irradiation'), 'Positive benchmark'),
    ]
    rows = []
    for label, source_table, hr, lo, hi, role in estimates:
        rows.append({
            'Estimate': label,
            'Source table': source_table,
            'Role': role,
            'HR': f'{hr:.3f}',
            '95% CI lower': f'{lo:.3f}',
            '95% CI upper': f'{hi:.3f}',
            'E-value (point)': f'{evalue(hr):.2f}',
            'E-value (CI limit)': f'{evalue_limit(lo, hi, hr):.2f}',
        })
    DISPLAY_OUT.parent.mkdir(parents=True, exist_ok=True)
    with DISPLAY_OUT.open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(f'wrote {DISPLAY_OUT.relative_to(ROOT)} ({len(rows)} rows)')


if __name__ == '__main__':
    main()
