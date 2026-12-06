"""T7: results table and figures on a small fixture. Plain asserts; run as a script:  python tests/test_record.py
Fixture: tests/fixtures/kt_digits_small.json is 6 sizes from a scratch search run (tag renamed "fixture") plus a
second, made-up run "fixture2" and made-up twin counts for sizes 2 to 4 (fixture data only, not results).
The programs are run into a temporary folder: kt_record.json/.md with exactly 13 columns, no README change, and the
four figures. A copy with only a test-tagged run must be ignored."""
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FIX = ROOT / "tests" / "fixtures"
SOFT = ROOT / "software"


def run(script, *args):
    r = subprocess.run([sys.executable, str(SOFT / script), *args], capture_output=True, text=True, cwd=str(ROOT))
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def main():
    readme_before = (ROOT / "README.md").read_bytes()
    with tempfile.TemporaryDirectory() as tmp:
        res, fig = Path(tmp) / "results", Path(tmp) / "figures"
        res.mkdir()
        shutil.copy(FIX / "kt_digits_small.json", res / "kt_digits.json")
        shutil.copy(FIX / "kt_finalists_fixture.json", res / "kt_finalists_fixture.json")
        shutil.copy(FIX / "kt_verified.json", res / "kt_verified.json")
        shutil.copy(FIX / "kt_factors.json", res / "kt_factors.json")
        out = run("kt_record.py", "--results", str(res))
        assert "6 sizes from 2 run(s)" in out, out
        out += run("kt_figures.py", "--results", str(res), "--figures", str(fig))
        for f in ("kt_record.json", "kt_record.md"):
            assert (res / f).exists(), f
        rows = [ln for ln in (res / "kt_record.md").read_text(encoding="utf-8").splitlines() if ln.startswith("|")]
        assert len(rows) == 2 + 6, len(rows)
        assert all(ln.count("|") - 1 == 13 for ln in rows), [ln.count("|") - 1 for ln in rows]
        js = json.loads((res / "kt_record.json").read_text(encoding="utf-8"))
        assert sorted(map(int, js["sizes"])) == [1, 2, 3, 4, 5, 6]
        assert "exact" in rows[3] and "count z=" in rows[3], rows[3]       # size 2: exact + interval + count
        for f in ("kt_best_c2.png", "kt_singles.png", "kt_runs.png", "kt_count.png"):
            assert (fig / f).stat().st_size > 10000, f
        assert "(conditional, GRH)" in rows[3] and "(conditional, RH)" in rows[3], rows[3]
        # no counts, one run, no finalists/verified/factors files: figures skipped, files tolerated
        d = json.loads((res / "kt_digits.json").read_text(encoding="utf-8"))
        d["runs"] = {"fixture": d["runs"]["fixture"]}
        for r in d["runs"]["fixture"].values():
            for b in r["best"]:
                for key in ("twins_found", "twins_expected", "count_z", "twins_n_below", "C2_from_count"):
                    b.pop(key, None)
        res2, fig2 = Path(tmp) / "res2", Path(tmp) / "fig2"
        res2.mkdir()
        (res2 / "kt_digits.json").write_text(json.dumps(d), encoding="utf-8")
        out2 = run("kt_record.py", "--results", str(res2)) + run("kt_figures.py", "--results", str(res2),
                                                                "--figures", str(fig2))
        assert "kt_count.png skipped" in out2, out2
        assert not (fig2 / "kt_count.png").exists() and not (fig2 / "kt_runs.png").exists()
        assert (fig2 / "kt_best_c2.png").exists() and (fig2 / "kt_singles.png").exists()
        md2 = (res2 / "kt_record.md").read_text(encoding="utf-8")
        assert "none yet" in md2 and "not checked" in md2
        # README rewrite keeps CRLF and adds markers once; no .tmp left behind
        sys.path.insert(0, str(SOFT))
        import kt_record as kr
        rd = Path(tmp) / "README.md"
        rd.write_bytes(b"# T\r\n\r\ntext\r\n")
        kr.README = rd
        best, _ = kr.build(str(res2))
        kr.readme(best)
        kr.readme(best)
        raw = rd.read_bytes()
        assert raw.count(b"<!-- table:start -->") == 1 and b"\r\n" in raw
        assert b"\n" not in raw.replace(b"\r\n", b""), "bare LF written"
        assert not list(Path(tmp).rglob("*.tmp"))
        # a test-tagged run is ignored
        d = json.loads((res / "kt_digits.json").read_text(encoding="utf-8"))
        d["runs"] = {"test_x": d["runs"]["fixture"]}
        (res / "kt_digits.json").write_text(json.dumps(d), encoding="utf-8")
        r = subprocess.run([sys.executable, str(SOFT / "kt_record.py"), "--results", str(res)], capture_output=True,
                           text=True)
        assert "0 sizes" in r.stdout, r.stdout
    assert (ROOT / "README.md").read_bytes() == readme_before, "README changed by a fixture run"
    print("T7 PASS")


if __name__ == "__main__":
    main()
