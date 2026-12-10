"""Every database root is read, and both copies are offered with their paths.

A site keeps the shared databases and a user may hold one of their own. Until
now one root won and was the only one the tool could see, so a user who had run
`setup-databases` never saw the site's again.

Two rules, and the second is the one that matters:
  * the dropdown lists what every root holds, each with its path, so two of the
    same name are told apart by where they are;
  * the DEFAULT, before anyone has chosen, skips a copy that is not fit to run
    on -- a half-built or wrong database must not shadow a good one, which is
    how NCAH's viral-database-in-the-standard-slot read as an empty sample.

Run directly:  <conda>/bin/python backend/app/test_db_search_path.py
"""
from __future__ import annotations

import importlib
import os
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[1]))

FAILED = []
GB = 1024 ** 3


def check(label, ok):
    print(("  OK  " if ok else "  FAIL") + "  " + label)
    if not ok:
        FAILED.append(label)


def _db(d: Path, hash_gb: float, *, whole=True) -> Path:
    d.mkdir(parents=True, exist_ok=True)
    names = ["taxo.k2d", "opts.k2d", "hash.k2d"] if whole else ["hash.k2d"]
    for n in names:
        with open(d / n, "wb") as f:
            f.truncate(int(hash_gb * GB) if n == "hash.k2d" else 4096)
    return d


def _config_with(roots):
    os.environ["BDTOOLS_DB_ROOTS"] = os.pathsep.join(str(r) for r in roots)
    os.environ.setdefault("BDTOOLS_DB_ROOT", str(roots[0]))
    import app.config as C
    return importlib.reload(C)


def test_default_skips_a_broken_copy():
    print("the default: the first copy fit to run on, not the first copy")
    saved = {k: os.environ.get(k) for k in ("BDTOOLS_DB_ROOTS", "BDTOOLS_DB_ROOT")}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            mine, site = Path(tmp) / "mine", Path(tmp) / "site"
            _db(mine / "kraken2" / "k2_standard_08gb", 0.65)   # NCAH's viral DB
            _db(site / "kraken2" / "k2_standard_08gb", 7)
            C = _config_with([mine, site])
            check("my 0.65 GB copy does not win",
                  C._default_db("kraken_db") != str(mine / "kraken2" / "k2_standard_08gb"))
            check("the site's whole one does",
                  C._default_db("kraken_db") == str(site / "kraken2" / "k2_standard_08gb"))

        with tempfile.TemporaryDirectory() as tmp:
            mine, site = Path(tmp) / "mine", Path(tmp) / "site"
            _db(mine / "kraken2" / "k2_standard_08gb", 7)
            _db(site / "kraken2" / "k2_standard_08gb", 7)
            C = _config_with([mine, site])
            check("with both whole, mine is still nearest and wins",
                  C._default_db("kraken_db") == str(mine / "kraken2" / "k2_standard_08gb"))

        with tempfile.TemporaryDirectory() as tmp:
            only = Path(tmp) / "only"
            _db(only / "kraken2" / "k2_standard_08gb", 0.65)
            C = _config_with([only])
            check("one broken copy and nothing else still names it, so the "
                  "checks can say what is wrong with it",
                  C._default_db("kraken_db") == str(only / "kraken2" / "k2_standard_08gb"))
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def test_dropdown_lists_every_root():
    print("the dropdown: both copies, each with its path")
    saved = {k: os.environ.get(k) for k in ("BDTOOLS_DB_ROOTS", "BDTOOLS_DB_ROOT")}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            mine, site = Path(tmp) / "mine", Path(tmp) / "site"
            a = _db(mine / "kraken2" / "k2_standard_08gb", 0.65)
            b = _db(site / "kraken2" / "k2_standard_08gb", 7)
            c = _db(site / "kraken2" / "k2_viral", 0.6)
            half = _db(site / "kraken2" / "half_extracted", 7, whole=False)
            _config_with([mine, site])
            import app.main as M
            importlib.reload(M)
            found = M._roots_kraken_dbs()
            check("the user's copy is listed", str(a) in found)
            check("the site's copy of the SAME name is listed too", str(b) in found)
            check("so both are offered, told apart by their path", len(set(found)) >= 2)
            check("another database in the same root is listed", str(c) in found)
            check("a half-extracted directory is not offered", str(half) not in found)
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


if __name__ == "__main__":
    test_default_skips_a_broken_copy()
    test_dropdown_lists_every_root()
    print(("\nFAILED: " + ", ".join(FAILED)) if FAILED else "\nAll database search-path checks passed.")
    sys.exit(1 if FAILED else 0)
