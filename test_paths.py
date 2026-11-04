# test_paths.py — defaults resolve against the repository, not the cwd.
#
# Before 2026-11-03 trend.py opened vars.in, cache/, data/ and plots/ by
# relative path: run from anywhere but the repo root it crashed on vars.in,
# or silently started an empty cache and wrote data/ elsewhere.
#
# Run:  python3 -m pytest test_paths.py
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import trend_utils as trend  # noqa: E402


def test_defaults_are_repo_paths():
    for p in (trend.VARS_FILE, trend.CACHE_DIR, trend.DATA_DIR, trend.PLOTS_DIR):
        assert os.path.isabs(p) and p.startswith(HERE)


def test_vars_read_from_another_cwd(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert trend.read_request_var()[0]                    # atm read list
    alt = tmp_path / "vars.in"
    with open(trend.VARS_FILE) as src:
        alt.write_text(src.read())
    assert trend.read_request_var(str(alt))[0] == trend.read_request_var()[0]


def test_trend_help_from_another_cwd(tmp_path):
    p = subprocess.run([sys.executable, os.path.join(HERE, "trend.py"), "--help"],
                       cwd=tmp_path, capture_output=True, text=True)
    assert p.returncode == 0 and "--vars" in p.stdout
