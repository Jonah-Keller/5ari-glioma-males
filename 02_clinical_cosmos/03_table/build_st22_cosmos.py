#!/usr/bin/env python3
"""Build Supplementary Table 22 (Epic Cosmos 1:20 external validation).

Tables generated:
  A  estimates: temozolomide-treated glioma, recorded C71 diagnosis,
     per-protocol sensitivity (censored at switch; IPCW and unweighted),
     and three negative controls;
  B  cohort flow of the primary temozolomide analysis;
  C  baseline balance of the primary matched cohort (36 covariates).

Counts follow the Epic Cosmos 1-10 small-cell rule: counts of 1-10 are
masked as '1-10' (rendered with an en-dash), and rows differing from the
primary cohort by 1-10 events are marked 'withheld'.

Inputs: 02_clinical_cosmos/data_aggregates/cosmos_*.csv
Outputs: 05_displays/tables/ST22_cosmos/ST22_{A_estimates,B_flow,C_balance}.csv
"""
from pathlib import Path
import argparse
import csv

ROOT = next(q for q in Path(__file__).resolve().parents if (q / '.here').exists())
AGG_DIR = ROOT / '02_clinical_cosmos/data_aggregates'
DEFAULT_OUT = ROOT / '05_displays/tables/ST22_cosmos'

PRIMARY = 'primary_tmz'
EN_DASH = '–'


def read_csv(name: str):
    with (AGG_DIR / name).open(newline='', encoding='utf-8') as fh:
        return list(csv.DictReader(fh))


def format_masked_count(v: str) -> str:
    """Released event/patient count: '1-10'/'1–10' stays masked, empty/NA/withheld is withheld, else 0 or >= 11."""
    v = (v or '').strip().replace(',', '')
    if v in ('', 'NA', 'nan', 'withheld'):
        return 'withheld'
    if v in ('1-10', '1' + EN_DASH + '10'):
        return '1' + EN_DASH + '10'
    n = int(float(v))
    assert n == 0 or n > 10, f'unmasked small cell: {n}'
    return f'{n:,}'


def format_hr(v: str) -> str:
    return f'{float(v):.3f}'


def build_estimates_table():
    est = read_csv('cosmos_estimates.csv')
    pp_rows = read_csv('cosmos_per_protocol_tmz.csv')
    matched_counts = read_csv('cosmos_matched_counts.csv')

    def get_cox_row(run, outcome):
        r = [x for x in est if x['run_label'] == run and x['outcome'] == outcome and x['model'] == 'itt_cox']
        assert len(r) == 1, (run, outcome, len(r))
        return r[0]

    def get_matched_counts(run):
        r = [x for x in matched_counts if x['run_label'] == run]
        assert len(r) == 1, (run, len(r))
        return format_masked_count(r[0]['n_dut']), format_masked_count(r[0]['n_fin'])

    rows = [['Analysis', 'Outcome', 'HR (dutasteride vs finasteride)', '95% CI lower', '95% CI upper',
             'Events, dutasteride', 'Events, finasteride', 'Matched dutasteride (n)', 'Matched finasteride (n)']]
    spec = [('Intention-to-treat analogue (primary)', 'Glioma, temozolomide-treated', PRIMARY, 'tmz'),
            ('Intention-to-treat analogue', 'Recorded glioma diagnosis (C71)', 'secondary_c71', 'c71')]
    for lab, out, run, outcome in spec:
        r = get_cox_row(run, outcome)
        rows.append([lab, out, format_hr(r['estimate']), format_hr(r['lcl']), format_hr(r['ucl']),
                     format_masked_count(r['events_dut']), format_masked_count(r['events_fin']), *get_matched_counts(run)])

    # Per-protocol sensitivity: same matched set as primary, follow-up censored at switch to comparator 5-ARI.
    pp = {}
    for x in pp_rows:
        assert x['model'] not in pp, f"duplicate per-protocol model: {x['model']}"
        pp[x['model']] = x
    assert set(pp) == {'pp_ipcw', 'pp_unweighted'}, sorted(pp)
    for key, lab in (('pp_ipcw', 'Per-protocol (censored at switch), IPCW-weighted'),
                     ('pp_unweighted', 'Per-protocol (censored at switch), unweighted')):
        r = pp[key]
        rows.append([lab, 'Glioma, temozolomide-treated', format_hr(r['estimate']), format_hr(r['lcl']), format_hr(r['ucl']),
                     format_masked_count(r['events_dut']), format_masked_count(r['events_fin']), *get_matched_counts(PRIMARY)])

    for outcome, out in (('nc_c67', 'Negative control: bladder cancer (C67)'),
                         ('nc_crc', 'Negative control: colorectal cancer (C18' + EN_DASH + 'C20)'),
                         ('nc_c43', 'Negative control: melanoma (C43)')):
        run = 'negative_control_' + outcome.split('_')[1]
        r = get_cox_row(run, outcome)
        rows.append(['Intention-to-treat analogue', out, format_hr(r['estimate']), format_hr(r['lcl']), format_hr(r['ucl']),
                     format_masked_count(r['events_dut']), format_masked_count(r['events_fin']), *get_matched_counts(run)])
    return rows


FLOW = [('eligible_new_users', 'New users meeting the eligibility criteria'),
        ('excluded_prostate_cancer_c61', 'Excluded: prostate cancer (C61)'),
        ('excluded_genital_absence_z907_net', 'Excluded: acquired absence of genital organs (Z90.7), not already excluded'),
        ('eligible_for_matching', 'Eligible for matching'),
        ('matched_1to20', 'Propensity-score matched')]


def build_flow_table():
    flow = read_csv('cosmos_cohort_flow.csv')
    flow_by_step = {x['step']: x for x in flow}
    rows = [['Step', 'Dutasteride (n)', 'Finasteride (n)']]
    for step, lab in FLOW:
        rows.append([lab, format_masked_count(flow_by_step[step]['dut']), format_masked_count(flow_by_step[step]['fin'])])
    steps = ('eligible_new_users', 'excluded_prostate_cancer_c61',
             'excluded_genital_absence_z907_net', 'eligible_for_matching')
    for arm, label in (('dut', 'dutasteride'), ('fin', 'finasteride')):
        if all(flow_by_step[s][arm].strip().isdigit() for s in steps):
            n_new, n_c61, n_z907, n_elig = (int(flow_by_step[s][arm]) for s in steps)
            assert n_new - n_c61 - n_z907 == n_elig, f'flow does not add up ({label})'
    return rows


LABELS = {'age': 'Age, years, mean (SD)', 'race_white': 'Race: White', 'race_black': 'Race: Black', 'race_asian': 'Race: Asian',
          'race_unknown': 'Race: unknown', 'bmi_25_30': 'BMI 25' + EN_DASH + '30 kg/m²', 'bmi_30': 'BMI ≥30 kg/m²', 'bmi_missing': 'BMI missing',
          'bmi_unknown': 'BMI timing unknown', 'hypertension': 'Hypertension', 't2dm': 'Type 2 diabetes', 'ckd': 'Chronic kidney disease',
          'depression': 'Depression', 'nicotine': 'Nicotine dependence', 'alcohol': 'Alcohol-related disorders', 'allergic_rhin': 'Allergic rhinitis',
          'asthma': 'Asthma', 'atopic_derm': 'Atopic dermatitis', 'prior_irrad': 'Prior irradiation', 'hx_malignancy': 'History of malignancy',
          'tamsulosin': 'Tamsulosin', 'prazosin': 'Prazosin', 'prior_finasteride': 'Prior finasteride'}


def build_balance_table():
    balance_rows = read_csv('cosmos_baseline_balance.csv')
    rows = [['Covariate', 'Finasteride (matching-weighted)', 'Dutasteride', 'SMD before matching', 'SMD after matching']]
    for x in balance_rows:
        v = x['variable']
        base = v[:-len('_timing_unknown')] if v.endswith('_timing_unknown') else v
        lab = LABELS[base] + (', timing unknown' if v.endswith('_timing_unknown') else '')
        if x['type'] == 'continuous':
            fin_fmt, dut_fmt = ('{:.1f} ({:.1f})'.format(*map(float, s.split('~'))) for s in (x['fin'], x['dut']))
        else:
            vals = []
            for s in (x['fin'], x['dut']):
                st = (s or '').strip()
                if st in ('', 'NA', 'nan', 'withheld'):
                    vals.append('withheld')
                elif st in ('1-10', '1' + EN_DASH + '10'):
                    vals.append('1' + EN_DASH + '10')
                else:
                    k = int(st.split(':')[0])
                    assert k == 0 or k > 10, f'unmasked small cell: {k}'
                    vals.append(f"{float(st.split(':')[1]):.1f}%")
            fin_fmt, dut_fmt = vals
        rows.append([lab, fin_fmt, dut_fmt, f"{float(x['smd_before']):.3f}", f"{float(x['smd_after']):.3f}"])
    return rows


def write_csv_table(out_dir: Path, name: str, rows):
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / name).open('w', newline='', encoding='utf-8') as fh:
        csv.writer(fh, lineterminator='\n').writerows(rows)
    print(name, 'rows:', len(rows) - 1)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='Build Epic Cosmos Supplementary Table 22 (A, B, C).')
    ap.add_argument('--out-dir', type=Path, default=DEFAULT_OUT, help='Output directory for ST22 CSV tables')
    args = ap.parse_args()
    write_csv_table(args.out_dir, 'ST22_A_estimates.csv', build_estimates_table())
    write_csv_table(args.out_dir, 'ST22_B_flow.csv', build_flow_table())
    write_csv_table(args.out_dir, 'ST22_C_balance.csv', build_balance_table())
