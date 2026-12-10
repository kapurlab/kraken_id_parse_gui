import json
import os
from pathlib import Path
from typing import Any, Dict

def _user_config_dir() -> Path:
    xdg = os.environ.get("XDG_CONFIG_HOME", "").strip()
    if xdg:
        return Path(xdg) / "kraken_id_parse_gui"
    return Path.home() / ".config" / "kraken_id_parse_gui"


DATA_DIR = _user_config_dir()
CONFIG_PATH = DATA_DIR / "config.json"

# Where this deployment keeps its shared data. The launcher exports both values
# (bdtools bin/lib/site_paths.py resolves them from the site's configuration), so
# the tool ASKS the deployment instead of containing a path.
#
# These used to be absolute literals from the site this tool was written on. That
# is correct on exactly one machine and fails silently everywhere else: the
# directory simply isn't there, so a fresh user's Settings page looked configured
# while pointing at something that could never exist — and the only remedy was for
# every user to retype both paths, or for an admin to fake up the original site's
# directory layout.
_DB_ROOT = os.environ.get("BDTOOLS_DB_ROOT", "").strip()
# Every root a database may be READ from, nearest first; _DB_ROOT alone is the
# one a download is written to. A site keeps the shared copies and a user may
# hold one of their own, and before this whichever root won that single answer
# was the only copy the tool could see.
_DB_ROOTS = [r.strip() for r in os.environ.get("BDTOOLS_DB_ROOTS", "").split(os.pathsep)
             if r.strip()] or ([_DB_ROOT] if _DB_ROOT else [])
_PROJECTS_ROOT = os.environ.get("BDTOOLS_SHARED_PROJECTS_ROOT", "").strip()

# Conventional layout under the database root, matching `bdtools setup-databases`.
_DB_SUBPATHS = {
    "kraken_db": "kraken2/k2_standard_08gb",
    "blast_db": "blast/ref_prok_rep_genomes",
}

# The literals those defaults were before they became env-derived. Kept ONLY to
# recognize and heal configs that inherited them via first-run persistence on
# machines where they never existed (see load_config).
_STALE_DB_DEFAULTS = {
    "kraken_db": "/srv/kapurlab/databases/kraken2/k2_standard_08gb",
    "blast_db": "/srv/kapurlab/databases/blast/ref_prok_rep_genomes",
}


# kraken2 reads three files and aborts on the first one missing; hash.k2d also
# has to be the size the standard build carries. NCAH, 2026-12-10: k2_viral had
# been unpacked into the folder named k2_standard_08gb, so all three files were
# there, kraken2 ran, and 0.1% of a TB sample classified — which reads as an
# empty sample. A copy like that must never be chosen over a good one in another
# root. The umbrella grades it the same way (bin/lib/requirements.py min_bytes).
_KRAKEN_MARKERS = ("taxo.k2d", "opts.k2d", "hash.k2d")
_KRAKEN_MIN_HASH = 4 * 1024 ** 3


def _db_usable(key: str, candidate: Path) -> bool:
    """Whether this copy is fit to run on, so a broken one does not shadow a
    good one in a root further down."""
    if key == "kraken_db":
        for marker in _KRAKEN_MARKERS:
            if not (candidate / marker).is_file():
                return False
        try:
            return (candidate / "hash.k2d").stat().st_size >= _KRAKEN_MIN_HASH
        except OSError:
            return False
    # A BLAST database is a file PREFIX, not a directory: its parent holding
    # <name>.* is the most that can be said without opening them.
    return bool(candidate.parent.is_dir() and list(candidate.parent.glob(candidate.name + ".*")))


def _default_db(key: str) -> str:
    """A default only when we can point at something real.

    An empty string means "not configured", which the GUI surfaces as a prompt to
    set it. That is a better first experience than a plausible-looking path that
    was never going to resolve. BLAST databases are a file *prefix* rather than a
    directory, so test the parent.
    """
    rel = _DB_SUBPATHS[key]
    present = ""
    for root in _DB_ROOTS:
        candidate = Path(root) / rel
        if _db_usable(key, candidate):
            return str(candidate)
        if not present and (candidate.is_dir() or candidate.parent.is_dir()):
            present = str(candidate)
    # Nothing fit anywhere: the nearest copy that is at least there, so the
    # Settings page names a real path and the checks say what is wrong with it,
    # rather than reading as "not configured".
    return present


_DEFAULT_SHARED_PROJECTS_ROOT = (
    _PROJECTS_ROOT if _PROJECTS_ROOT and Path(_PROJECTS_ROOT).is_dir() else ""
)

DEFAULTS: Dict[str, Any] = {
    "projects_root": str(Path.home() / "projects"),
    "shared_projects_root": _DEFAULT_SHARED_PROJECTS_ROOT,
    "saved_project_roots": [],
    "kraken_db": _default_db("kraken_db"),
    "blast_db": _default_db("blast_db"),
    # Every Kraken2 DB the user has pointed this tool at, so switching between
    # databases is a dropdown pick instead of re-typing paths. kraken_db is the
    # active one; entries are removable in Settings. The vSNP GUI reads this
    # same list to offer per-run DB switching.
    "saved_kraken_dbs": [],
    # The same idea for BLAST databases. blast_db is the active one; the vSNP
    # GUI reads this list so a Kraken run launched from THERE can pick a BLAST
    # database too, instead of silently using whatever this tool last set.
    "saved_blast_dbs": [],
}


def load_config() -> Dict[str, Any]:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    if not CONFIG_PATH.exists():
        save_config(DEFAULTS)
    with open(CONFIG_PATH, "r", encoding="utf-8") as f:
        cfg = json.load(f)
    # One-time seed: the DB dropdowns list exactly saved_kraken_dbs (nothing is
    # discovered on disk anymore), so a config written before that list existed
    # gets its working databases carried into it — once. A key that is present
    # but empty means the user removed everything; that choice is respected.
    # Same one-time seed for BLAST databases: a config written before the list
    # existed carries its working database into it once.
    if "saved_blast_dbs" not in cfg:
        seed_b = []
        for cand in (cfg.get("blast_db", ""), DEFAULTS.get("blast_db", "")):
            cand = str(cand or "").strip()
            if cand and cand not in seed_b:
                seed_b.append(cand)
        cfg["saved_blast_dbs"] = seed_b
        save_config(cfg)
    if "saved_kraken_dbs" not in cfg:
        seed = []
        for cand in (cfg.get("kraken_db", ""), DEFAULTS.get("kraken_db", "")):
            cand = str(cand or "").strip()
            if cand and cand not in seed and (Path(cand) / "hash.k2d").is_file():
                seed.append(cand)
        cfg["saved_kraken_dbs"] = seed
        save_config(cfg)
    for k, v in DEFAULTS.items():
        cfg.setdefault(k, v)
    # Heal configs that inherited the era of hard-coded DB defaults on a machine
    # where they never existed: they were written by this tool's own first-run
    # persistence, not chosen by the user, so blanking them is a correction — a
    # path the user really typed is left alone even if currently unreachable.
    changed = False
    for key, stale in _STALE_DB_DEFAULTS.items():
        val = str(cfg.get(key, "") or "").strip()
        if val == stale and not Path(stale).parent.is_dir():
            cfg[key] = ""
            changed = True
    if changed:
        save_config(cfg)
    return cfg


def save_config(cfg: Dict[str, Any]) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    with open(CONFIG_PATH, "w", encoding="utf-8") as f:
        json.dump(cfg, f, indent=2, sort_keys=True)
