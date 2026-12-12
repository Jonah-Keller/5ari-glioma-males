#!/usr/bin/env python3
"""Build analysis marts (patient, concept, encounter, BMI) from raw Parquet.

Writes ZSTD Parquet marts under TNX_VOLUME/marts/ for the bph_5ari extract and
verifies table row counts and core concept presence.
"""
import csv
import os
import sys
import time

import duckdb

VOLUME = os.environ.get("TNX_VOLUME", "").strip()
if not VOLUME:
    raise RuntimeError("Set TNX_VOLUME to the TriNetX workspace directory")
PARQUET_DIR = os.path.join(VOLUME, "parquet")
OUT = os.path.join(VOLUME, "marts")
os.makedirs(OUT, exist_ok=True)
HERE = os.path.dirname(os.path.abspath(__file__))
DATASETS = ["bph_5ari"]

THREADS = int(os.environ.get("TNX_THREADS", "10").strip() or "10")
if THREADS < 1:
    raise ValueError(f"TNX_THREADS must be >= 1, got {THREADS}")
MEMORY_LIMIT = os.environ.get("TNX_MEMORY_LIMIT", "8GB").strip() or "8GB"

con = duckdb.connect()
tmp_sql = os.path.join(VOLUME, "tmp").replace("'", "''")
mem_sql = MEMORY_LIMIT.replace("'", "''")
os.makedirs(os.path.join(VOLUME, "tmp"), exist_ok=True)
con.execute(f"SET temp_directory='{tmp_sql}'")
con.execute(f"SET memory_limit='{mem_sql}'")
con.execute("SET preserve_insertion_order=false")
con.execute(f"SET threads={THREADS}")


def say(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# Load concept dictionary into DuckDB
with open(os.path.join(HERE, "concepts.csv"), newline="") as fh:
    concepts = list(csv.DictReader(fh))
con.execute("CREATE TABLE concepts (concept VARCHAR, tbl VARCHAR, system VARCHAR, match VARCHAR, pattern VARCHAR)")
con.executemany(
    "INSERT INTO concepts VALUES (?,?,?,?,?)",
    [(c["concept"], c["table"], c["system"], c["match"], c["pattern"]) for c in concepts],
)
say(f"concepts: {len(concepts)} rows")


def parquet_subquery(ds, table):
    return f"(SELECT '{ds}' AS ds, * FROM '{PARQUET_DIR}/{ds}/{table}.parquet')"


PARSE_YYYYMMDD_SQL = "try_strptime(NULLIF({c}, ''), '%Y%m%d')::DATE"


def concept_sql(ds):
    parts = []
    for tbl, datecol, codesys in [
        ("diagnosis", "date", "code_system"),
        ("procedure", "date", "code_system"),
        ("medication_ingredient", "start_date", "code_system"),
    ]:
        parts.append(f"""
          SELECT t.patient_id, c.concept, {PARSE_YYYYMMDD_SQL.format(c='t.' + datecol)} AS d
          FROM {parquet_subquery(ds, tbl)} t
          JOIN concepts c ON c.tbl = '{tbl}' AND c.system = t.{codesys}
           AND ((c.match='exact'  AND t.code = c.pattern)
             OR (c.match='prefix' AND starts_with(t.code, c.pattern)))""")
    return " UNION ALL ".join(parts)


# 1. Patient mart
for ds in DATASETS:
    dest = f"{OUT}/mart_patient_{ds}.parquet"
    if os.path.exists(dest):
        say(f"[{ds}] patient mart already present; skipping")
        continue
    say(f"[{ds}] patient mart")
    con.execute(f"""
      CREATE OR REPLACE TABLE facts_{ds} AS
      SELECT patient_id, max(d) AS last_fact FROM (
        SELECT patient_id, {PARSE_YYYYMMDD_SQL.format(c='start_date')} AS d FROM {parquet_subquery(ds, 'encounter')}
        UNION ALL SELECT patient_id, {PARSE_YYYYMMDD_SQL.format(c='date')}       FROM {parquet_subquery(ds, 'diagnosis')}
        UNION ALL SELECT patient_id, {PARSE_YYYYMMDD_SQL.format(c='date')}       FROM {parquet_subquery(ds, 'procedure')}
        UNION ALL SELECT patient_id, {PARSE_YYYYMMDD_SQL.format(c='start_date')} FROM {parquet_subquery(ds, 'medication_ingredient')}
        UNION ALL SELECT patient_id, {PARSE_YYYYMMDD_SQL.format(c='date')}       FROM {parquet_subquery(ds, 'lab_result')}
        UNION ALL SELECT patient_id, {PARSE_YYYYMMDD_SQL.format(c='date')}       FROM {parquet_subquery(ds, 'vitals_signs')}
      -- Plausibility date bounds (1990-01-01 to 2026-12-31) exclude sentinel/corrupt EHR dates
      ) WHERE d IS NOT NULL AND d BETWEEN DATE '1990-01-01' AND DATE '2026-12-31'
      GROUP BY patient_id""")
    con.execute(f"""
      COPY (
        SELECT p.ds, p.patient_id, p.race,
               try_cast(NULLIF(p.year_of_birth,'') AS INTEGER) AS yob,
               try_cast(NULLIF(p.month_year_death,'') AS INTEGER) AS death_yyyymm,
               f.last_fact,
               strptime(d.date_created, '%Y%m%d')::DATE AS dataset_created
        FROM {parquet_subquery(ds, 'patient')} p
        LEFT JOIN facts_{ds} f USING (patient_id)
        CROSS JOIN (SELECT date_created::VARCHAR AS date_created FROM read_csv('{PARQUET_DIR}/{ds}/dataset_details.csv', all_varchar=true)) d
      ) TO '{dest}' (FORMAT PARQUET, COMPRESSION ZSTD)""")

# 2. Concept mart
for ds in DATASETS:
    dest = f"{OUT}/mart_concept_{ds}.parquet"
    if os.path.exists(dest):
        say(f"[{ds}] concept mart already present; skipping")
        continue
    say(f"[{ds}] concept mart")
    con.execute(f"""
      COPY (
        SELECT '{ds}' AS ds, patient_id, concept, min(d) AS first_date
        FROM ({concept_sql(ds)}) WHERE d IS NOT NULL
        GROUP BY patient_id, concept
      ) TO '{dest}' (FORMAT PARQUET, COMPRESSION ZSTD)""")

# 3. Encounter mart
for ds in DATASETS:
    dest = f"{OUT}/mart_encounter_{ds}.parquet"
    if os.path.exists(dest):
        say(f"[{ds}] encounter mart already present; skipping")
        continue
    say(f"[{ds}] encounter mart")
    con.execute(f"""
      COPY (
        SELECT DISTINCT '{ds}' AS ds, patient_id, {PARSE_YYYYMMDD_SQL.format(c='start_date')} AS d
        FROM {parquet_subquery(ds, 'encounter')}
        WHERE {PARSE_YYYYMMDD_SQL.format(c='start_date')} IS NOT NULL
      ) TO '{dest}' (FORMAT PARQUET, COMPRESSION ZSTD)""")

# 4. BMI mart
for ds in DATASETS:
    dest = f"{OUT}/mart_bmi_{ds}.parquet"
    if os.path.exists(dest):
        say(f"[{ds}] bmi mart already present; skipping")
        continue
    say(f"[{ds}] bmi mart")
    con.execute(f"""
      COPY (
        SELECT '{ds}' AS ds, patient_id, {PARSE_YYYYMMDD_SQL.format(c='date')} AS d,
               try_cast(NULLIF(value,'') AS DOUBLE) AS bmi
        FROM {parquet_subquery(ds, 'vitals_signs')}
        -- BMI codes: LOINC 39156-5 and TriNetX curated code 9083, restricted to plausible values (10-80 kg/m^2)
        WHERE (code = '39156-5' OR code = '9083') AND try_cast(NULLIF(value,'') AS DOUBLE) BETWEEN 10 AND 80
      ) TO '{dest}' (FORMAT PARQUET, COMPRESSION ZSTD)""")

# Row-count verification
ok = True
for ds in DATASETS:
    n_pat = con.execute(f"SELECT count(*) FROM '{OUT}/mart_patient_{ds}.parquet'").fetchone()[0]
    n_src = con.execute(f"SELECT count(*) FROM '{PARQUET_DIR}/{ds}/patient.parquet'").fetchone()[0]
    n_con = con.execute(f"SELECT count(DISTINCT concept) FROM '{OUT}/mart_concept_{ds}.parquet'").fetchone()[0]
    has_out = con.execute(f"SELECT count(*) FROM '{OUT}/mart_concept_{ds}.parquet' WHERE concept='temozolomide'").fetchone()[0] > 0
    has_bph = con.execute(f"SELECT count(*) FROM '{OUT}/mart_concept_{ds}.parquet' WHERE concept='bph'").fetchone()[0] > 0
    good = (n_pat == n_src) and has_out and has_bph
    ok &= good
    say(f"[{ds}] patient rows {n_pat:,} vs source {n_src:,}; concepts present {n_con}; "
        f"temozolomide {'present' if has_out else 'ABSENT'}; bph {'present' if has_bph else 'ABSENT'} -> {'PASS' if good else 'FAIL'}")
say("ALL PASS" if ok else "SOME FAILED")
sys.exit(0 if ok else 1)
