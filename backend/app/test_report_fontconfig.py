"""The PDF renderer points fontconfig at this env's own configuration.

conda keeps fontconfig's config inside the env and relies on an activation hook
to point at it. bdtools launches every tool by absolute path, never through
`conda activate`, so without this the report renders in a fallback font and the
run log fills with "Fontconfig error: Cannot load default config file" (NCAH,
2026-12-10, Reed's Kraken parse). The report was always complete; the lines are
noise that reads like a failure.

Run directly:  <conda>/bin/python backend/app/test_report_fontconfig.py
"""
from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))

from reporting import pdf_renderer as R  # noqa: E402

FAILED = []


def check(label, ok):
    print(("  OK  " if ok else "  FAIL") + "  " + label)
    if not ok:
        FAILED.append(label)


def _clear():
    for k in ("FONTCONFIG_FILE", "FONTCONFIG_PATH"):
        os.environ.pop(k, None)
    R._SAID_FONTS = False


def test_points_at_this_env():
    print("fontconfig: the env's own configuration is used when it is there")
    saved = {k: os.environ.get(k) for k in ("FONTCONFIG_FILE", "FONTCONFIG_PATH")}
    try:
        _clear()
        conf = Path(sys.prefix) / "etc" / "fonts" / "fonts.conf"
        got = R._font_config()
        if conf.is_file() and os.access(conf, os.R_OK):
            check("it returns this env's fonts.conf", got == str(conf))
            check("and sets FONTCONFIG_FILE to it",
                  os.environ.get("FONTCONFIG_FILE") == str(conf))
            check("and FONTCONFIG_PATH to its folder",
                  os.environ.get("FONTCONFIG_PATH") == str(conf.parent))
        else:
            check("no fonts.conf in this env: it says so rather than guessing", got == "")

        # Whatever the caller set wins: a site may point at its own fonts.
        _clear()
        os.environ["FONTCONFIG_FILE"] = "/somewhere/else/fonts.conf"
        check("an existing FONTCONFIG_FILE is left alone",
              R._font_config() == "/somewhere/else/fonts.conf")
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def test_says_once_when_missing(monkey_prefix=None):
    print("fontconfig: a missing configuration is explained once, not every call")
    saved = {k: os.environ.get(k) for k in ("FONTCONFIG_FILE", "FONTCONFIG_PATH")}
    real_prefix = sys.prefix
    try:
        with tempfile.TemporaryDirectory() as tmp:
            _clear()
            sys.prefix = tmp                      # an env with no etc/fonts
            import io, contextlib
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                first = R._font_config()
                second = R._font_config()
            check("it does not invent a path", first == "" and second == "")
            text = err.getvalue()
            check("it names the file it looked for", "fonts.conf" in text)
            check("it says the report is still complete", "are complete" in text)
            check("and says it once, not per call", text.count("fallback") == 1)
    finally:
        sys.prefix = real_prefix
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        R._SAID_FONTS = False


def test_runs_before_weasyprint_loads():
    print("fontconfig: it is set BEFORE WeasyPrint is imported, not after")
    src = (Path(R.__file__)).read_text()
    body = src.split("def _render_with_weasyprint(", 1)[1]
    call = body.find("_font_config()")
    imp = body.find("from weasyprint import HTML")
    check("the renderer calls it", call != -1)
    check("and does so before the import (fontconfig loads with the library)",
          call != -1 and imp != -1 and call < imp)


if __name__ == "__main__":
    test_points_at_this_env()
    test_says_once_when_missing()
    test_runs_before_weasyprint_loads()
    print("\nFAILED: " + ", ".join(FAILED) if FAILED else "\nAll fontconfig tests passed.")
    sys.exit(1 if FAILED else 0)
