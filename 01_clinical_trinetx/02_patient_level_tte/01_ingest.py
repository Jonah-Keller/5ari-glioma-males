#!/usr/bin/env python3
"""Stream TriNetX CSV extracts from zip archives into ZSTD Parquet.

Reads the extract archive specified by TNX_ZIP_FILE and writes Parquet tables
under TNX_VOLUME/parquet/bph_5ari/, verifying row counts against manifest.csv.
"""
import csv
import io
import os
import subprocess
import sys
import tempfile
import time
import uuid

import duckdb

def _require_env(name: str) -> str:
    value = os.environ.get(name, "").strip()
    if not value:
        raise RuntimeError(f"Set {name} before running {os.path.basename(__file__)}")
    return value


VOLUME = _require_env("TNX_VOLUME")
ZIP_FILE = _require_env("TNX_ZIP_FILE")
THREADS = int(os.environ.get("TNX_THREADS", "10").strip() or "10")
if THREADS < 1:
    raise ValueError(f"TNX_THREADS must be >= 1, got {THREADS}")
MEMORY_LIMIT = os.environ.get("TNX_MEMORY_LIMIT", "10GB").strip() or "10GB"
ZIPS = {"bph_5ari": ZIP_FILE}
OUT = os.path.join(VOLUME, "parquet")
TMP = os.path.join(VOLUME, "tmp")
SMALL = ["readme.txt", "manifest.csv", "cohort_details.csv", "dataset_details.csv"]


def unzip_text(zpath, member):
    return subprocess.run(
        ["unzip", "-p", zpath, member], check=True, capture_output=True
    ).stdout.decode("utf-8-sig")


def reusable_parquet(con, dest, want, errlog, say):
    """Reuse validated Parquet files; preserve interrupted outputs before rebuilding."""
    if not os.path.exists(dest):
        return False
    try:
        have = con.execute("SELECT count(*) FROM read_parquet(?)", [dest]).fetchone()[0]
    except duckdb.Error as exc:
        message = str(exc).lower()
        if not any(
            token in message
            for token in ("magic bytes", "parquet footer", "footer length", "too small to be a parquet")
        ):
            raise
        errlog.write(f"Existing Parquet validation failed: {os.path.basename(dest)}\n{type(exc).__name__}: {exc}\n\n")
        errlog.flush()
        reason = "incomplete Parquet footer"
    else:
        if have == want:
            say(f"{os.path.basename(dest):<32} already present  rows {have:>12,} / {want:>12,}  PASS")
            return True
        reason = "manifest row-count mismatch"
    backup = dest + ".interrupted-" + uuid.uuid4().hex
    os.rename(dest, backup)
    say(f"{os.path.basename(dest):<32} rebuilding ({reason}); previous file preserved inside TNX_VOLUME")
    return False


def ingest(name, zpath):
    out = os.path.join(OUT, name)
    os.makedirs(out, exist_ok=True)
    errlog = open(os.path.join(out, "INGEST_ERRORS.txt"), "a")
    report = open(os.path.join(out, "INGEST_REPORT.txt"), "a")

    def say(msg):
        line = f"{time.strftime('%H:%M:%S')}  {name}  {msg}"
        print(line, flush=True)
        report.write(line + "\n")
        report.flush()

    for m in SMALL:
        with open(os.path.join(out, m), "w") as fh:
            fh.write(unzip_text(zpath, m))
    manifest = list(csv.DictReader(io.StringIO(unzip_text(zpath, "manifest.csv"))))
    say(f"start: {len(manifest)} files in manifest")

    con = duckdb.connect()
    tmp_sql = TMP.replace("'", "''")
    mem_sql = MEMORY_LIMIT.replace("'", "''")
    con.execute(f"SET temp_directory='{tmp_sql}'")
    con.execute(f"SET memory_limit='{mem_sql}'")
    con.execute("SET preserve_insertion_order=false")
    con.execute(f"SET threads={THREADS}")

    ok = True
    for row in manifest:
        f = row["file"]
        want = int(row["row_count"])
        dest = os.path.join(out, f.replace(".csv", ".parquet"))
        if f in SMALL or not f.endswith(".csv"):
            continue
        if reusable_parquet(con, dest, want, errlog, say):
            continue
        say(f"{f:<32} starting import")
        t0 = time.time()
        with tempfile.NamedTemporaryFile(prefix="tnx_", suffix=".fifo", dir=tempfile.gettempdir(), delete=False) as tf:
            fifo = tf.name
        os.unlink(fifo)
        os.mkfifo(fifo)
        # Child process opens the FIFO for writing asynchronously so DuckDB can open it for reading without deadlocking.
        proc = subprocess.Popen(["sh", "-c", 'exec unzip -p "$1" "$2" > "$3"', "_", zpath, f, fifo])
        fifo_sql = fifo.replace("'", "''")
        dest_sql = dest.replace("'", "''")
        try:
            try:
                con.execute(f"""
                    COPY (SELECT * FROM read_csv('{fifo_sql}', header=true, all_varchar=true,
                                                 quote='"', escape='"', null_padding=true))
                    TO '{dest_sql}' (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 1000000)""")
            except Exception:
                proc.terminate()
                raise
            have = con.execute(f"SELECT count(*) FROM '{dest_sql}'").fetchone()[0]
            status = "PASS" if have == want else "FAIL"
            ok &= have == want
            mb = os.path.getsize(dest) / 1e6
            say(f"{f:<32} rows {have:>12,} / {want:>12,}  {status}  {mb:8.0f} MB  {time.time()-t0:6.0f} s")
        except Exception as e:
            if proc.poll() is None:
                proc.terminate()
            errlog.write(f"{f}\n{type(e).__name__}: {e}\n\n")
            errlog.flush()
            say(f"{f:<32} FAIL: parse error logged to INGEST_ERRORS.txt")
            ok = False
            if os.path.exists(dest):
                os.remove(dest)
        finally:
            if proc.poll() is None:
                proc.terminate()
            proc.wait()
            if os.path.exists(fifo):
                os.remove(fifo)
    say("ALL PASS" if ok else "SOME FAILED")
    return ok


if __name__ == "__main__":
    os.makedirs(TMP, exist_ok=True)
    names = sys.argv[1:] or list(ZIPS)
    results = {n: ingest(n, ZIPS[n]) for n in names}
    sys.exit(0 if all(results.values()) else 1)
