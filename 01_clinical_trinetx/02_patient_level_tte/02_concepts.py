#!/usr/bin/env python3
"""Concept dictionary for the TriNetX patient-level target-trial pipeline.

Writes concepts.csv consumed by 03_marts.py and 07_sensitivities.R, defining
the BPH anchor, 5-ARI exposures, temozolomide and C71 outcomes, baseline
matching covariates, and negative-control outcomes.
"""
import csv
import os

ROWS = []


def add_concept(concept, role, table, system, match, pattern):
    ROWS.append(dict(concept=concept, role=role, table=table, system=system,
                     match=match, pattern=pattern))


def add_diagnosis(concept, role, icd10=(), icd9=()):
    for p in icd10:
        add_concept(concept, role, "diagnosis", "ICD-10-CM", "prefix", p)
    for p in icd9:
        add_concept(concept, role, "diagnosis", "ICD-9-CM", "prefix", p)


def add_medication(concept, role, cuis):
    for c in cuis:
        add_concept(concept, role, "medication_ingredient", "RxNorm", "exact", c)


def add_procedure(concept, role, hcpcs=()):
    for c in hcpcs:
        add_concept(concept, role, "procedure", "HCPCS", "exact", c)


# Cohort anchor
add_diagnosis("bph", "anchor", ["N40.0", "N40.1"], ["600."])

# Exposures (RxNorm ingredients)
add_medication("dutasteride",  "exposure", ["228790"])
add_medication("finasteride",  "exposure", ["25025"])
add_medication("testosterone", "exposure", ["10379"])  # excluded prior to index

# Outcomes: temozolomide (primary) and temozolomide or C71 (sensitivity)
add_medication("temozolomide", "outcome", ["37776"])  # primary outcome (RxNorm)
add_procedure("tmz_hcpcs",    "outcome", hcpcs=["J8700", "J9328"])  # medical-benefit temozolomide
add_diagnosis("glioma_malig", "outcome", ["C71"], ["191."])  # temozolomide or C71 sensitivity

# Baseline matching covariates
add_diagnosis("hypertension",  "covariate", ["I10"],   ["401"])
add_diagnosis("t2dm",          "covariate", ["E11"],   ["250."])
add_diagnosis("ckd",           "covariate", ["N18"],   ["585"])
add_diagnosis("depression",    "covariate", ["F32"],   ["311"])
add_diagnosis("nicotine",      "covariate", ["F17"],   ["305.1"])
add_diagnosis("alcohol",       "covariate", ["F10"],   ["303", "305.0"])
add_diagnosis("allergic_rhin", "covariate", ["J30"],   ["477"])
add_diagnosis("asthma",        "covariate", ["J45"],   ["493"])
add_diagnosis("atopic_derm",   "covariate", ["L20"],   ["691.8"])
add_diagnosis("prior_irrad",   "covariate", ["Z92.3"], ["V15.3"])
add_diagnosis("hx_malignancy", "covariate", ["Z85"],   ["V10"])
add_medication("tamsulosin",    "covariate", ["77492"])
add_medication("prazosin",      "covariate", ["8629"])

# Named negative-control cancers (C67, C18-C20, C43)
add_diagnosis("bladder_ca",    "negcontrol", ["C67"], ["188"])
add_diagnosis("colorectal_ca", "negcontrol", ["C18", "C19", "C20"], ["153", "154.0", "154.1"])
add_diagnosis("melanoma",      "negcontrol", ["C43"], ["172"])

# Empirical negative-control outcomes for calibration (62 candidates, 61 estimable)
EMPIRICAL_NC_CODES = (
    "C15 C16 C22 C25 C34 C45 C49 C64 C73 C82 C81 C90 C91 C92 C95 "
    "I21 I26 I27 I33 I35 I42 I47 I48 I63 I70 I71 I80 E03 E05 E27 "
    "A04 A09 A41 B18 B35 H66 J20 M10 M17 M54 M75 M81 L40 "
    "G20 G30 G35 G40 G45 G47 G50 G56 G62 H81 K21 K25 K50 K57 K74 K80 K85 N17 N20"
).split()
for c in EMPIRICAL_NC_CODES:
    add_diagnosis(f"nc_{c}", "negcontrol_empirical", [c])

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "concepts.csv")
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(ROWS[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(ROWS)
print(f"{len(ROWS)} rows, {len({r['concept'] for r in ROWS})} concepts -> {out}")
