"""The interactive page web/cell-explorer.html: its JavaScript model gives the same numbers as the package, and
its data block is the one scripts/build_web_page.py writes from the package."""
import importlib.util
import json
import shutil
import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"


def _load_script(name):
    sys.path.insert(0, str(SCRIPTS))           # the scripts import scripts/_path.py
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _assert_close(shown, want, path="DATA"):
    """Equal structure and values. Copied values to 1e-9 relative; fit results to 1e-4, since the least-squares
    solution moves in its last digits between SciPy versions and platforms (the page shows 2-3 digits)."""
    if isinstance(want, dict):
        assert isinstance(shown, dict) and set(shown) == set(want), f"{path}: keys differ"
        for k in want:
            _assert_close(shown[k], want[k], f"{path}.{k}")
    elif isinstance(want, list):
        assert isinstance(shown, list) and len(shown) == len(want), f"{path}: length differs"
        for i, (s, w) in enumerate(zip(shown, want)):
            _assert_close(s, w, f"{path}[{i}]")
    elif isinstance(want, float) and not isinstance(shown, bool):
        rel = 1e-4 if path.startswith("DATA.fit.") else 1e-9
        assert shown == pytest.approx(want, rel=rel, abs=1e-12), f"{path}: {shown} != {want}"
    else:
        assert shown == want, f"{path}: {shown!r} != {want!r}"


@pytest.mark.skipif(shutil.which("node") is None, reason="Node.js is needed to run the page's JavaScript")
def test_page_model_matches_package():
    verify = _load_script("verify_web_page")
    report, unsolved = verify.run(n_cases=400)
    for key, (n, bad) in report.items():
        assert bad == 0, f"{bad} of {n} {key} differ"
        assert unsolved[key] < n / 10, f"too few {key} with a solution to test"


def test_page_data_block_is_current():
    """The data block of the page (scenarios, digitized data, fit results) is what build_web_page.py writes now."""
    build = _load_script("build_web_page")
    page = build.PAGE.read_text(encoding="utf-8")
    block = page.split(build.BEGIN, 1)[1].split(build.END, 1)[0].strip()
    assert block.startswith("const DATA = ") and block.endswith(";")
    shown = json.loads(block[len("const DATA = "):-1])
    want = json.loads(json.dumps(build.page_data()))    # the same JSON types as on the page
    _assert_close(shown, want)
