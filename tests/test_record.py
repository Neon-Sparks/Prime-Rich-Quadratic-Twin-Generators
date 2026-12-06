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
        # a run refined to 10^7 under a non-test tag does not crash the table or the figures (skipped with a note)
        d = json.loads((FIX / "kt_digits_small.json").read_text(encoding="utf-8"))
        r2 = json.loads(json.dumps(d["runs"]["fixture"]))
        for rec in r2.values():
            for b in rec["best"]:
                for key in ("C2_1e8", "C_P_1e8", "C_Q_1e8"):
                    b.pop(key, None)
                b["C2_1e7"] = 99.0
        d["runs"]["run7"] = r2
        res3, fig3 = Path(tmp) / "res3", Path(tmp) / "fig3"
        res3.mkdir()
        (res3 / "kt_digits.json").write_text(json.dumps(d), encoding="utf-8")
        out3 = run("kt_record.py", "--results", str(res3)) + run("kt_figures.py", "--results", str(res3),
                                                                "--figures", str(fig3))
        assert "6 sizes from 2 run(s)" in out3 and "99.0" not in (res3 / "kt_record.md").read_text(encoding="utf-8")
        # a best k whose factor record says NOT squarefree is left out; the next entry of the size is taken
        fac = json.loads((FIX / "kt_factors.json").read_text(encoding="utf-8"))
        fac["78"]["squarefree"] = "NOT squarefree"
        res4 = Path(tmp) / "res4"
        res4.mkdir()
        shutil.copy(FIX / "kt_digits_small.json", res4 / "kt_digits.json")
        (res4 / "kt_factors.json").write_text(json.dumps(fac), encoding="utf-8")
        run("kt_record.py", "--results", str(res4))
        row2 = [ln for ln in (res4 / "kt_record.md").read_text(encoding="utf-8").splitlines() if ln.startswith("| 2 |")][0]
        assert not row2.startswith("| 2 | 78 |") and "NOT squarefree: k = 78" in row2, row2
        # refine_to below 10^8: refused for an ordinary tag (CLI and kt_digits.check_settings), accepted for "test_x"
        sys.path.insert(0, str(SOFT))
        import kt_digits as kd
        r = subprocess.run([sys.executable, str(SOFT / "kt_digits.py"), "run", "1", "1", "0.1", "--tag", "run2",
                            "--refine-to", "1e7", "--cpu"], capture_output=True, text=True, cwd=str(ROOT))
        assert r.returncode != 0 and "below 10^8" in r.stderr, (r.returncode, r.stderr)
        for bad in (("run2", 3000, 10 ** 7), ("run2", 100, 10 ** 8), ("test_x", 40000, 10 ** 8)):
            try:
                kd.check_settings(*bad)
                raise AssertionError(bad)
            except ValueError:
                pass
        kd.check_settings("test_x", 3000, 10 ** 7)
        kd.check_settings("run2", 3000, 10 ** 8)
        # resuming a tag with other settings is refused and leaves the stored settings alone
        res5 = Path(tmp) / "res5"
        kd.set_results_dir(str(res5))
        try:
            assert kd.run(1, 1, 0.05, tag="test_s", refine_to=10 ** 5, cpu=True) is True
            try:
                kd.run(1, 2, 0.05, tag="test_s", refine_to=10 ** 6, cpu=True)
                raise AssertionError("settings change accepted")
            except ValueError as e:
                assert "refine_to = 100000" in str(e) and "refine_to = 1000000" in str(e), str(e)
            assert kd.load()["run_settings"]["test_s"]["refine_to"] == 10 ** 5
            assert kd.run(1, 2, 0.05, tag="test_s", refine_to=10 ** 5, cpu=True) is True      # same settings resume
        finally:
            import _paths
            kd.set_results_dir(_paths.RESULTS)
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
