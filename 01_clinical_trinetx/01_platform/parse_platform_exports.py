#!/usr/bin/env python3
"""Parse TriNetX platform Export All folders into figure JSON aggregates.

Reads unzipped Export All directories under TNX_EXPORT_DIR together with
platform_psm.csv, and writes baseline covariate SMDs (baseline.json,
Supplementary Fig. 1) and Kaplan-Meier survival curves and risk tables
(km_curves.json, Fig. 1c) for dut_vs_untreated and dut_vs_fin.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
from pathlib import Path

ROOT = next(q for q in Path(__file__).resolve().parents if (q / '.here').exists())
CURATED = ROOT / '01_clinical_trinetx/data_aggregates/platform_psm.csv'
DEFAULT_OUT_DIR = ROOT / '01_clinical_trinetx/data_aggregates/platform_exports'
TICKS_DAYS = [0, 730, 1460, 2190, 2920, 3650]  # 0, 2, ..., 10 years


def parse_float(x) -> float | None:
    try:
        v = float(str(x).strip().rstrip('%'))
        return None if math.isnan(v) else v
    except Exception:
        return None


def parse_int(x) -> int | None:
    try:
        return int(str(x).replace(',', '').strip())
    except Exception:
        return None


def _lines(p: Path) -> list[str]:
    return p.read_text(encoding='utf-8-sig', errors='replace').splitlines()


def _table(lines: list[str], header_prefix: str) -> list[dict]:
    """Read a header-driven CSV block into dicts keyed by column name."""
    for i, line in enumerate(lines):
        if line.startswith(header_prefix):
            hdr = next(csv.reader([line]))
            out = []
            for raw in lines[i + 1:]:
                if not raw.strip() or raw.strip() == '" "':
                    break
                vals = next(csv.reader([raw]))
                if len(vals) < 2:
                    continue
                out.append(dict(zip(hdr, vals)))
            return out
    return []


def parse_baseline(p: Path) -> list[dict] | None:
    if not p.exists():
        return None
    rows = _table(_lines(p), 'Characteristic ID,')
    out, seen = [], set()
    for d in rows:
        name = (d.get('Characteristic Name') or '').strip()
        if not name:
            continue
        key = (d.get('Characteristic ID', '').strip(), name, d.get('Category', '').strip())
        if key in seen:
            continue
        seen.add(key)
        g = lambda k: d.get(k, '')
        out.append({
            'id': key[0], 'char': name, 'category': key[2],
            'c1_before_n': parse_int(g('Cohort 1 Before: Patient Count')),
            'c1_before_pct': parse_float(g('Cohort 1 Before: % of Cohort')),
            'smd_before': parse_float(g('Before: Standardized Mean Difference')),
            'c1_after_n': parse_int(g('Cohort 1 After: Patient Count')),
            'smd_after': parse_float(g('After: Standardized Mean Difference')),
        })
    return out or None


def parse_km_graph(p: Path) -> dict | None:
    if not p.exists():
        return None
    rows = _table(_lines(p), 'Time (Days),')
    if not rows:
        return None
    hdr = list(rows[0].keys())

    def col(pattern: str) -> str | None:
        return next((h for h in hdr if re.search(pattern, h)), None)

    c1 = col(r'^Cohort 1: Survival Probability$')
    c2 = col(r'^Cohort 2: Survival Probability$')
    out = {'time': [], 'c1': {'surv': []}, 'c2': {'surv': []}}
    for r in rows:
        t = parse_float(r.get('Time (Days)'))
        if t is None:
            continue
        out['time'].append(t)
        out['c1']['surv'].append(parse_float(r.get(c1)))
        out['c2']['surv'].append(parse_float(r.get(c2)))
    return out if out['time'] else None


def parse_followup_atrisk(p: Path) -> list[dict] | None:
    """Convert follow-up histogram counts to numbers at risk at each bin start."""
    if not p.exists():
        return None
    rows = _table(_lines(p), 'Time (Days),Cohort1:')
    bins = []
    for r in rows:
        t = parse_int(r.get('Time (Days)'))
        a = parse_int(r.get('Cohort1: Patients'))
        b = parse_int(r.get('Cohort2: Patients'))
        if None not in (t, a, b):
            bins.append((t, a, b))
    if not bins:
        return None
    tot1, tot2 = sum(b[1] for b in bins), sum(b[2] for b in bins)
    c1 = c2 = 0
    out = []
    for t, a, b in bins:
        out.append({'time': t, 'c1_at_risk': tot1 - c1, 'c2_at_risk': tot2 - c2})
        c1 += a
        c2 += b
    return out


def require_export_dir() -> Path:
    raw = os.environ.get('TNX_EXPORT_DIR', '').strip()
    if not raw:
        raise RuntimeError(
            'Set TNX_EXPORT_DIR to the directory containing raw TriNetX Export All folders '
            '(dut_vs_untreated_tmz, dut_vs_fin_tmz).'
        )
    exp = Path(raw)
    if not exp.is_dir():
        raise FileNotFoundError(f'TNX_EXPORT_DIR does not exist: {exp}')
    return exp


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description='Parse TriNetX platform Export All folders into figure JSON aggregates.'
    )
    parser.add_argument(
        '--out-dir',
        type=Path,
        default=DEFAULT_OUT_DIR,
        help='Output directory for baseline.json and km_curves.json (default: %(default)s)',
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    exp = require_export_dir()
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    runs = [
        r for r in csv.DictReader(CURATED.open())
        if r['outcome_num'] == '1' and r['analysis'] in ('dut_vs_untreated', 'dut_vs_fin')
    ]
    km, tables = {}, {}
    for r in runs:
        d = exp / f"{r['analysis']}_tmz"
        assert d.exists(), f'export folder missing: {d.name}'
        rows = parse_baseline(d / 'Baseline_Patient_Characteristics.csv')
        assert rows, f'no baseline table in {d.name}'
        first_row = next(x for x in rows if x['c1_after_n'])
        assert first_row['c1_after_n'] == int(r['matched_n']), (d.name, first_row['c1_after_n'], r['matched_n'])
        tables[r['analysis']] = {'rows': [
            {
                'code': x['id'],
                'char': x['char'] + (f": {x['category']}" if x['category'] else ''),
                'smd_before': x['smd_before'],
                'smd_after': x['smd_after'],
            }
            for x in rows if None not in (x['c1_before_n'], x['c1_before_pct'], x['smd_after'])
        ]}
        g = parse_km_graph(d / 'Outcome_1_Result_b_KM_graph.csv')
        risk = parse_followup_atrisk(d / 'Follow_up_time_metrics_matched_results_graph.csv')
        assert g and risk, f'no KM curve or follow-up histogram in {d.name}'
        table = []
        for td in TICKS_DAYS:
            at = next((x for x in reversed(risk) if x['time'] <= td), risk[0])
            table.append({'years': td // 365, 'treat_n': at['c1_at_risk'], 'ref_n': at['c2_at_risk']})
        km[r['analysis']] = {
            'time': g['time'], 'treat': {'surv': g['c1']['surv']}, 'ref': {'surv': g['c2']['surv']},
            'risk_table': table,
        }
    (out_dir / 'km_curves.json').write_text(json.dumps(km))
    (out_dir / 'baseline.json').write_text(json.dumps(tables, indent=1) + '\n')
    print(f'baseline.json & km_curves.json written to {out_dir} for {sorted(km)}')


if __name__ == '__main__':
    main()
