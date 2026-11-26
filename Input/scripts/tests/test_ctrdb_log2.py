"""Tests for ctrdb_log2.py -- the stored-scale conversion of ctrdb.sqlite.

Run from the repository root:

    python3 -m pytest Input/scripts/tests/test_ctrdb_log2.py -q

Every test builds a throwaway SQLite file, so nothing here touches the real
Input/ctrdb.sqlite.

Manifest columns: ``applied_rule`` is what this script does to the source
(counts -> log2); ``log2_rule`` is what the R loader applies today, which is
``identity`` everywhere once the file is log2.
"""

from __future__ import annotations

import importlib.util
import sqlite3
from pathlib import Path

import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "ctrdb_log2.py"
HEADER = "cohort,table_name,platform,source_scale,applied_rule,log2_rule,usable,note\n"


@pytest.fixture(scope="module")
def ctrdb_log2():
    spec = importlib.util.spec_from_file_location("ctrdb_log2", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def make_db(path: Path, tables: dict[str, tuple[str, str, list[tuple]]]) -> sqlite3.Connection:
    """Build a tiny ctrdb-shaped database.

    ``tables`` maps table name -> (column type, feature_id, rows). The column
    type matters: count tables are declared INTEGER in the real database and
    must come out REAL.
    """
    con = sqlite3.connect(path)
    for name, (coltype, feature_id, rows) in tables.items():
        samples = [f"S{i}" for i in range(len(rows[0]))]
        cols = ", ".join(f'"{s}" {coltype}' for s in samples)
        con.execute(f'CREATE TABLE "{name}" ("feature_id" TEXT, {cols})')
        marks = ", ".join("?" * (len(samples) + 1))
        con.executemany(f'INSERT INTO "{name}" VALUES ({marks})',
                        [(feature_id, *r) for r in rows])
        con.execute(f'CREATE INDEX "idx_{name}_feature_id" ON "{name}" (feature_id)')
    con.commit()
    return con


def read_all(con: sqlite3.Connection, table: str):
    return con.execute(f'SELECT * FROM "{table}" ORDER BY rowid').fetchall()


def write_manifest(path: Path, *rows: str) -> Path:
    path.write_text(HEADER + "".join(r + "\n" for r in rows))
    return path


# --------------------------------------------------------------------------
# pure functions
# --------------------------------------------------------------------------

def test_log2p1_matches_the_r_rule(ctrdb_log2):
    """log2(max(x, 0) + 1): the rule dromas_apply_log2() applied at read time."""
    got = ctrdb_log2.transform_values([0, 1, 3, 10, 1000], "log2p1")
    assert got.tolist() == [0.0, 1.0, 2.0, np.log2(11), np.log2(1001)]


def test_log2cpm1_normalises_each_sample_by_its_own_library_size(ctrdb_log2):
    """log2(x / colsum(x) * 1e6 + 1): the depth normalisation for RNA-seq
    counts.  The same count in a deeper sample must give the smaller value."""
    arr = np.array([[0, 1, 3], [10, 1000, 6399328]], dtype=float)
    got = ctrdb_log2.transform_matrix(arr, "log2cpm1")
    want = np.log2(arr / arr.sum(axis=0) * 1e6 + 1)
    assert np.allclose(got, want)
    # a count of 1 in a 1,001-read library is a higher CPM than a count of 3
    # in a 6.4M-read library; a raw count comparison would say the opposite
    assert got[0, 1] > got[0, 2]


def test_log2cpm1_refuses_zero_total_samples(ctrdb_log2):
    with pytest.raises(ValueError, match="zero total counts"):
        ctrdb_log2.transform_matrix(np.zeros((2, 2)), "log2cpm1")


def test_log2p1_marks_null_as_nan_and_to_cells_turns_it_back_into_null(ctrdb_log2):
    """A NULL must survive the round trip. transform_values works in numpy,
    where missing is NaN; to_cells is the database boundary, where missing
    is None. Test the seam that matters, not the numpy convention."""
    got = ctrdb_log2.transform_values([None, 5, None], "log2p1")
    assert np.isnan(got[[0, 2]]).all() and not np.isnan(got[1])
    assert [x is None for x in ctrdb_log2.to_cells(got)] == [True, False, True]


def test_inf_is_dropped_rather_than_stored(ctrdb_log2):
    """SQLite has no Inf. A non-finite source value becomes NULL instead of
    an error halfway through a table."""
    got = ctrdb_log2.transform_values([float("inf"), float("-inf"), 2.0], "log2p1")
    assert [x is None for x in ctrdb_log2.to_cells(got)] == [True, True, False]


def test_log2clamp1_clamps_negatives_and_fractions_to_zero(ctrdb_log2):
    """MAS5 signal: everything below 1 collapses to log2(1) = 0 (lossy)."""
    got = ctrdb_log2.transform_values([-318.0, -0.5, 0.0, 0.4, 1.0, 2048.0], "log2clamp1")
    assert got.tolist()[:4] == [0.0, 0.0, 0.0, 0.0]
    assert got.tolist()[4:] == [0.0, 11.0]


def test_identity_returns_values_untouched(ctrdb_log2):
    src = [4.0104, np.nan, 14.2]
    got = ctrdb_log2.transform_values(src, "identity")
    assert got[0] == 4.0104 and got[2] == 14.2 and np.isnan(got[1])


def test_unknown_rule_is_refused_not_guessed(ctrdb_log2):
    with pytest.raises(ValueError, match="unknown log2_rule"):
        ctrdb_log2.transform_values([1.0, 2.0], "log10")


# --------------------------------------------------------------------------
# manifest
# --------------------------------------------------------------------------

def test_manifest_is_read_verbatim(ctrdb_log2, tmp_path):
    csv = write_manifest(
        tmp_path / "c.csv",
        "GSE1,GSE1,Microarray,log2,identity,identity,TRUE,",
        "GSE2,GSE2,RNAseq,counts,log2p1,identity,TRUE,",
        "GSE3,GSE3,Microarray,constant,identity,identity,FALSE,degenerate",
        'GSE4,GSE4,Microarray,log2,identity,identity,TRUE,"degenerate table: every value lies in [4.01, 4.05], no signal"',
    )
    m = ctrdb_log2.read_manifest(csv)
    assert [r["table_name"] for r in m] == ["GSE1", "GSE2", "GSE3", "GSE4"]
    assert m[1]["source_scale"] == "counts"
    assert m[2]["usable"] is False
    assert m[3]["note"].startswith("degenerate table")


def test_the_build_follows_applied_rule_even_when_log2_rule_is_identity(ctrdb_log2, tmp_path):
    """The manifest records two different rules per cohort. ``applied_rule``
    is what this script does to the source; ``log2_rule`` is what the loader
    does today. After the file is log2 the loader's rule is identity, and the
    build must still convert the raw source -- otherwise the manifest could
    not be used to rebuild the file from the backup.
    """
    db = tmp_path / "c.sqlite"
    make_db(db, {"GSE2": ("INTEGER", "A", [(5, 1000), (5, 0)])}).close()
    csv = write_manifest(tmp_path / "c.csv",
                         "GSE2,GSE2,RNAseq,counts,log2cpm1,identity,TRUE,")
    out = tmp_path / "o.sqlite"
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                            "--out", str(out)]) == 0
    # column totals are 10 and 1000; the first row becomes
    # log2(5/10*1e6 + 1) and log2(1000/1000*1e6 + 1)
    got = read_all(sqlite3.connect(out), "GSE2")[0][1:]
    assert got == (pytest.approx(np.log2(500001)), pytest.approx(np.log2(1000001)))


def test_every_database_table_must_be_in_the_manifest(ctrdb_log2, tmp_path):
    """A table the manifest does not know is an error: converting it would
    mean guessing its scale, which is exactly the bug this script replaces."""
    db = tmp_path / "c.sqlite"
    make_db(db, {"GSE_KNOWN": ("REAL", "A", [(1.0, 2.0)]),
                 "GSE_UNKNOWN": ("REAL", "A", [(1.0, 2.0)])}).close()
    csv = write_manifest(tmp_path / "c.csv",
                         "GSE_KNOWN,GSE_KNOWN,Microarray,log2,identity,identity,TRUE,")
    rc = ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                          "--out", str(tmp_path / "o.sqlite"), "--check"])
    assert rc == 1
    assert not (tmp_path / "o.sqlite").exists()


def test_table_already_on_the_log2_scale_is_refused(ctrdb_log2, tmp_path):
    """Guard against the double log. A table whose applied_rule is log2p1 but
    whose values are already log2 has been converted before; the script stops
    instead of logging it again."""
    db = tmp_path / "c.sqlite"
    make_db(db, {"GSE2": ("REAL", "A", [(0.0, float(np.log2(101)))])}).close()
    csv = write_manifest(tmp_path / "c.csv",
                         "GSE2,GSE2,RNAseq,counts,log2p1,identity,TRUE,")
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                            "--out", str(tmp_path / "o.sqlite"), "--check"]) == 1


def test_a_sparse_already_logged_table_is_refused_under_cpm_too(ctrdb_log2, tmp_path):
    """The double-conversion guard must not rely on max > 30 alone: a sparse
    count table can sit below it.  The non-integer test is what catches a
    stored log2 table here."""
    db = tmp_path / "c.sqlite"
    make_db(db, {"GSE2": ("REAL", "A", [(0.0, 2.3, 5.7)])}).close()
    csv = write_manifest(tmp_path / "c.csv",
                         "GSE2,GSE2,RNAseq,counts,log2cpm1,identity,TRUE,")
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                            "--out", str(tmp_path / "o.sqlite"), "--check"]) == 1


# --------------------------------------------------------------------------
# whole-database conversion
# --------------------------------------------------------------------------

MANIFEST_ROWS = (
    "GSE_ARRAY,GSE_ARRAY,Microarray,log2,identity,identity,TRUE,",
    "GSE_COUNT,GSE_COUNT,RNAseq,counts,log2cpm1,identity,TRUE,",
    "GSE_MAS5,GSE_MAS5,Microarray,mas5,log2clamp1,identity,TRUE,",
    "GSE_CONST,GSE_CONST,Microarray,constant,identity,identity,FALSE,degenerate table",
)
TABLES = {
    # already log2: copied as stored, NULL preserved
    "GSE_ARRAY": ("REAL", "A", [(4.25, 14.2, None), (7.0, 8.5, 9.125)]),
    # raw counts declared INTEGER, as in the real TCGA_* tables
    "GSE_COUNT": ("INTEGER", "A", [(0, 1, 3), (10, 1000, 6399328)]),
    # MAS5 signal with negatives and fractions (the cells that are lossy)
    "GSE_MAS5": ("REAL", "A", [(-318.0, 0.4, 2048.0)]),
    # the degenerate cohort: unusable, so it must not be converted
    "GSE_CONST": ("REAL", "A", [(4.0104, 4.0461, 4.02)]),
}


def build(tmp_path, ctrdb_log2, *extra: str) -> tuple[Path, Path, Path]:
    db = tmp_path / "c.sqlite"
    make_db(db, TABLES).close()
    csv = write_manifest(tmp_path / "c.csv", *MANIFEST_ROWS)
    out = tmp_path / "o.sqlite"
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                            "--out", str(out), *extra]) == 0
    return out, db, csv


@pytest.fixture
def converted(tmp_path, ctrdb_log2):
    out, db, _ = build(tmp_path, ctrdb_log2)
    return sqlite3.connect(out), db


def test_counts_table_becomes_log2_cpm_and_its_column_type_becomes_real(converted):
    con, _ = converted
    rows = read_all(con, "GSE_COUNT")
    # library sizes are 10, 1001 and 6,399,331
    assert rows[0][1] == 0.0
    assert rows[0][2] == pytest.approx(9.96578573)
    assert rows[0][3] == pytest.approx(0.55463699)
    assert rows[1][1] == pytest.approx(19.93157001)
    assert rows[1][2] == pytest.approx(19.93012804)
    assert rows[1][3] == pytest.approx(19.93156934)
    types = {c[1]: c[2] for c in con.execute("PRAGMA table_info(GSE_COUNT)")}
    assert set(types.values()) == {"TEXT", "REAL"}, types


def test_identity_table_is_copied_verbatim_including_null(converted):
    con, _ = converted
    rows = read_all(con, "GSE_ARRAY")
    assert rows[0][3] is None
    assert rows[1] == ("A", 7.0, 8.5, 9.125)


def test_unusable_table_is_left_as_stored(converted):
    """GSE59515-type tables are not converted: the loader refuses them, and
    logging a constant table would only change the constant."""
    con, _ = converted
    assert read_all(con, "GSE_CONST")[0][1:] == (4.0104, 4.0461, 4.02)


def test_unusable_flag_wins_over_a_converting_rule(ctrdb_log2, tmp_path):
    """``usable`` is what stops a conversion, not the rule being identity.

    GSE59515 happens to carry identity today, so the guard above cannot tell
    the two apart. A cohort marked unusable under log2p1 must still be copied
    as stored -- otherwise a future degenerate cohort would be logged.
    """
    db = tmp_path / "c.sqlite"
    make_db(db, {"GSE_BAD": ("REAL", "A", [(7.0, 8.0)])}).close()
    csv = write_manifest(tmp_path / "c.csv",
                         "GSE_BAD,GSE_BAD,RNAseq,counts,log2p1,identity,FALSE,degenerate table")
    out = tmp_path / "o.sqlite"
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                            "--out", str(out)]) == 0
    con = sqlite3.connect(out)
    # 7.0 and 8.0 are below the log2 ceiling, so this also proves the
    # double-log guard did not fire on an unusable table
    assert read_all(con, "GSE_BAD")[0][1:] == (7.0, 8.0)
    assert con.execute(
        "SELECT converted FROM ctrdb_cohorts WHERE table_name='GSE_BAD'"
    ).fetchone() == (0,)


def test_layout_is_preserved(converted):
    con, _ = converted
    info = con.execute("PRAGMA table_info(GSE_COUNT)").fetchall()
    assert [c[1] for c in info] == ["feature_id", "S0", "S1", "S2"]
    assert con.execute(
        "SELECT name FROM sqlite_master WHERE type='index' AND tbl_name='GSE_COUNT'"
    ).fetchall() == [("idx_GSE_COUNT_feature_id",)]
    assert sorted(r[0] for r in con.execute(
        "SELECT name FROM sqlite_master WHERE type='table'")) == [
        "GSE_ARRAY", "GSE_CONST", "GSE_COUNT", "GSE_MAS5",
        "ctrdb_cohorts", "ctrdb_meta"]


def test_meta_table_states_the_stored_scale_and_the_applied_rule(converted):
    con, _ = converted
    meta = dict(con.execute("SELECT key, value FROM ctrdb_meta").fetchall())
    assert meta["expression_scale"] == "log2"
    assert meta["unusable_tables"] == "GSE_CONST"
    rows = {r[0]: r for r in con.execute(
        "SELECT table_name, source_scale, applied_rule, converted FROM ctrdb_cohorts")}
    assert rows["GSE_COUNT"][1:] == ("counts", "log2cpm1", 1)
    assert rows["GSE_MAS5"][1:] == ("mas5", "log2clamp1", 1)
    assert rows["GSE_ARRAY"][1:] == ("log2", "identity", 0)
    assert rows["GSE_CONST"][1:] == ("constant", "identity", 0)
    rules = dict(con.execute(
        "SELECT table_name, log2_rule FROM ctrdb_cohorts").fetchall())
    assert set(rules.values()) == {"identity"}


def test_check_writes_nothing(ctrdb_log2, tmp_path):
    db = tmp_path / "c.sqlite"
    make_db(db, TABLES).close()
    csv = write_manifest(tmp_path / "c.csv", *MANIFEST_ROWS)
    out = tmp_path / "o.sqlite"
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                            "--out", str(out), "--check"]) == 0
    assert not out.exists()


def test_source_database_is_never_modified(converted):
    con, db = converted
    src = sqlite3.connect(db)
    assert read_all(src, "GSE_COUNT")[1][1:] == (10, 1000, 6399328)
    assert src.execute(
        "SELECT count(*) FROM sqlite_master WHERE name LIKE 'ctrdb_%'").fetchone()[0] == 0


def test_refuses_to_overwrite_an_existing_output(ctrdb_log2, tmp_path):
    db = tmp_path / "c.sqlite"
    make_db(db, TABLES).close()
    csv = write_manifest(tmp_path / "c.csv", *MANIFEST_ROWS)
    out = tmp_path / "o.sqlite"
    out.write_bytes(b"not a database")
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                            "--out", str(out)]) == 1
    assert out.read_bytes() == b"not a database"


def test_a_missing_file_is_an_error_code_not_a_traceback(ctrdb_log2, tmp_path):
    """main() is a command: a bad path is reported on stderr and exits 1, the
    same way every other refused state is, so a caller can branch on it."""
    csv = write_manifest(tmp_path / "c.csv", *MANIFEST_ROWS)
    assert ctrdb_log2.main(["--db", str(tmp_path / "nope.sqlite"),
                            "--manifest", str(csv), "--check"]) == 1
    db = tmp_path / "c.sqlite"
    make_db(db, TABLES).close()
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(tmp_path / "nope.csv"),
                            "--check"]) == 1


def test_verify_passes_on_its_own_output_and_fails_on_a_drifted_one(converted, ctrdb_log2, tmp_path):
    """--verify re-reads the output and compares every cell with what the
    rule produces from the source. It is the acceptance test."""
    con, db = converted
    con.close()
    csv = write_manifest(tmp_path / "c.csv", *MANIFEST_ROWS)
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                            "--verify", str(tmp_path / "o.sqlite")]) == 0
    # corrupt one cell: the comparison must catch it
    bad = sqlite3.connect(tmp_path / "o.sqlite")
    bad.execute("UPDATE GSE_COUNT SET S1 = 99 WHERE rowid = 1")
    bad.commit()
    bad.close()
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                            "--verify", str(tmp_path / "o.sqlite")]) == 1


def test_verify_refuses_a_source_that_is_already_converted(ctrdb_log2, tmp_path):
    """--verify compares a built file with the rule applied to --db. Pointed
    at the log2 file instead of the raw backup, it would apply log2p1 to
    values that are already log2 and report a false mismatch. The same
    double-log guard that protects the build protects the comparison."""
    db = tmp_path / "c.sqlite"
    make_db(db, {"GSE2": ("REAL", "A", [(0.0, float(np.log2(1001)))])}).close()
    csv = write_manifest(tmp_path / "c.csv",
                         "GSE2,GSE2,RNAseq,counts,log2p1,identity,TRUE,")
    assert ctrdb_log2.main(["--db", str(db), "--manifest", str(csv),
                            "--verify", str(db)]) == 1
