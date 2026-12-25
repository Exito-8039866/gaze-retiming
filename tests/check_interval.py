"""Cross-check the browser solver and its CSV guard on generated shots, offline."""
from pathlib import Path
import json
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from freeze44 import make
from ref44 import independently_solve, read
from verify44v2 import run


def check():
    if not __debug__:
        raise RuntimeError("Run without -O to keep the exact checks enabled.")
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        fixtures = folder / "cases.json"
        outputs = folder / "observed.json"
        data = make()
        assert data["settings"] == 118 and data["trajectories"] == 115
        fixtures.write_text(json.dumps(data), encoding="utf-8")
        independently_solve(data["cases"], folder / "reference")
        subprocess.run(["node", HERE / "actual44.js", HERE.parent / "docs/interval.js",
                        fixtures, outputs], cwd=folder, check=True)
        stats = run(data["cases"], folder / "reference", read(outputs), folder / "checks")
        expected = dict(errors=0, passing_checks=118, gates=472, exported=268,
                        blocked=204, round_recheck=92, fields_checked=17532)
        for field, value in expected.items():
            assert stats[field] == value, (field, stats[field], value)
        subprocess.run(["node", HERE / "check-transfer.js", folder], cwd=folder, check=True)
        print("PASS", expected)


if __name__ == "__main__":
    check()
