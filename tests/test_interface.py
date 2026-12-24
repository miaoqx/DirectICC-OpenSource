"""CLI behavior and export contracts, without a GUI or network."""

import csv
import io
import json
import re
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import replace
from importlib.resources import files
from pathlib import Path

import numpy as np

from directicc import __version__, compute, export, save_case, summary, synthetic_case
from directicc.cli import main


class LocalRun(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.out = self.root / "results"

    def command(self, *args):
        stdout, stderr = io.StringIO(), io.StringIO()
        with redirect_stdout(stdout), redirect_stderr(stderr):
            try:
                code = main(list(map(str, args)))
            except SystemExit as exc:
                code = exc.code
        self.assertNotIn("Traceback", stderr.getvalue())
        return code, stdout.getvalue(), stderr.getvalue()

    def test_help_version_channels(self):
        self.assertIn("verify", self.command("--help")[1])
        self.assertIn(__version__, self.command("--version")[1])
        self.assertEqual(self.command("channels", "M1", "--kappa", -1), (0, "-1 2\n", ""))
        self.assertEqual(self.command("channels", "E0", "--kappa", -1)[0], 2)

    def test_bundled_demo_matches_viewer_and_radial_terms(self):
        # Keep the offline example in sync with the installed template. Inspect
        # the stored data directly, independent of local SciPy constants.
        path = Path(__file__).resolve().parents[1] / "examples" / "synthetic-e2.html"
        html = path.read_text(encoding="utf-8")
        template = files("directicc").joinpath("viewer.html").read_text(encoding="utf-8")
        before, after = template.split("__DIRECTICC_DATA__")
        self.assertTrue(html.startswith(before) and html.endswith(after))
        data = json.loads(html[len(before):len(html) - len(after)])
        info = data["summary"]
        self.assertEqual(info["directicc"], __version__)
        self.assertIs(info["synthetic"], True)
        self.assertEqual((info["multipole"], info["initial_kappa"]), ("E2", -1))
        self.assertEqual(info["missing_kappa"], [])
        self.assertEqual(set(data["profiles"]), {"2", "-3"})
        parts = info["partials"]
        self.assertCountEqual([(p["kappa"], p["model"]) for p in parts],
                              [(k, model) for k in (2, -3) for model in ("SC", "NP")])
        for p in parts:
            curve = data["profiles"][str(p["kappa"])]
            self.assertIn(info["surface_r_a0"], curve["r_a0"])
            self.assertTrue(np.isfinite(list(curve.values())).all())
            for component in ("re", "im"):
                amplitude = p["amplitude"][component]
                self.assertEqual(curve[f"{p['model']}_cumulative_{component}"][-1], amplitude)
                terms = [coefficient * p[area]["radial"][j][component]
                         for area in ("inner", "outer")
                         for j, coefficient in enumerate(p["coefficients"])]
                self.assertAlmostEqual(sum(terms), amplitude,
                                       delta=1e-12 * sum(map(abs, terms)))
        for model in ("SC", "NP"):
            total = info["totals"][model]
            self.assertEqual(total["status"], "PASS")
            self.assertTrue(total["complete"])
            value = sum(p["alpha"] for p in parts if p["model"] == model)
            self.assertAlmostEqual(value, total["alpha"], delta=1e-14 * value)

    def test_example_to_report(self):
        inputs = self.root / "inputs"
        self.assertEqual(self.command("example", inputs, "--multipole", "E2")[0], 0)
        code, out, err = self.command("run", inputs / "case.json", "-o", self.out,
                                      "--samples", 96, "--strict")
        self.assertEqual((code, err), (0, ""))
        self.assertIn("SYNTHETIC", out)
        self.assertIn("report.html", out)
        self.assertEqual({p.name for p in self.out.iterdir()},
                         {"summary.json", "channels.csv", "profile_2.csv", "profile_-3.csv", "report.html"})
        info = json.loads((self.out / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(info["directicc"], __version__)
        self.assertEqual(info["missing_kappa"], [])
        self.assertEqual(info["allowed_kappa"], [2, -3])
        self.assertTrue(info["synthetic"])
        with (self.out / "channels.csv").open(encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 4)
        for row, p in zip(rows, info["partials"]):
            self.assertEqual(float(row["M_re"]), p["amplitude"]["re"])
            self.assertEqual(float(row["M_im"]), p["amplitude"]["im"])
            self.assertEqual(int(row["kappa"]), p["kappa"])
            self.assertEqual(row["model"], p["model"])
            self.assertEqual(row["status"], "PASS")
            self.assertEqual(len(p["inner"]["radial"]), 3)
        html = (self.out / "report.html").read_text(encoding="utf-8")
        self.assertNotIn("__DIRECTICC_DATA__", html)
        self.assertIn("default-src 'none'", html)
        self.assertNotRegex(html, r"(?i)https?://|\bfetch\(|\bXMLHttpRequest\b|<script[^>]+src=")
        self.assertNotIn(str(inputs), html)
        data = re.search(r'<script type="application/json" id="dataset">(.*?)</script>', html)
        self.assertIsNotNone(data)
        embedded = json.loads(data.group(1))
        self.assertEqual(embedded["summary"], info)
        for k, values in embedded["profiles"].items():
            with (self.out / f"profile_{k}.csv").open(encoding="utf-8", newline="") as stream:
                curve = list(csv.DictReader(stream))
            self.assertLessEqual(len(curve), 96)
            self.assertEqual(set(curve[0]), set(values))
            for name, numbers in values.items():
                self.assertEqual([float(row[name]) for row in curve], numbers)

    def test_strict_incomplete_and_summary_only(self):
        case = synthetic_case()
        path = save_case(replace(case, continuum=case.continuum[:1]), self.root / "subset")
        code, out, err = self.command("run", path, "-o", self.out, "--strict", "--summary-only")
        self.assertEqual((code, err), (3, ""))
        self.assertIn("missing kappa: -3", out)
        self.assertEqual({p.name for p in self.out.iterdir()}, {"summary.json", "channels.csv"})
        info = json.loads((self.out / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(info["missing_kappa"], [-3])
        self.assertFalse(info["totals"]["SC"]["complete"])
        self.assertEqual(info["totals"]["NP"]["status"], "PARTIAL")
        self.assertEqual(self.command("run", path, "-o", self.root/"subset2", "--summary-only")[0], 0)

    def test_review_zero_meaningful_json(self):
        case = synthetic_case("M1")
        def zero_small(w):
            return replace(w, F=np.zeros_like(w.F))
        case = replace(case, bound=zero_small(case.bound), continuum=tuple(map(zero_small, case.continuum)))
        path = save_case(case, self.root / "zeros")
        code, out, err = self.command("run", path, "-o", self.out, "--strict")
        self.assertEqual((code, err), (3, ""))
        self.assertIn("REVIEW", out)
        text = (self.out / "summary.json").read_text(encoding="utf-8")
        self.assertNotRegex(text, "NaN|Infinity")
        self.assertIsNone(json.loads(text)["partials"][0]["condition"])

    def test_invalid_run_and_existing_output(self):
        inputs = self.root / "example"
        path = save_case(synthetic_case(), inputs)
        for args in [
            ("example", inputs), ("run", path, "-o", inputs), ("run", inputs/"missing", "-o", self.out),
            ("run", path, "-o", self.out, "--samples", 0), ("run", path, "-o", self.out, "--samples", 8193),
            ("run", path, "-o", self.out, "--samples", 100, "--summary-only"),
        ]:
            code, out, err = self.command(*args)
            self.assertEqual((code, out), (2, ""))
            self.assertTrue(err)
            self.assertFalse(self.out.exists())
        (inputs/"bound.csv").write_text("r_a0,G,F\n1,2,NaN\n", encoding="utf-8")
        code, _, err = self.command("run", path, "-o", self.out)
        self.assertEqual(code, 2)
        self.assertIn("bound.csv: line 2", err)
        self.assertFalse(self.out.exists())

    def test_python_summary_default_is_numeric_only(self):
        result = compute(synthetic_case("M2"))
        saved = export(result, self.out)
        expected = json.loads(json.dumps(summary(result), allow_nan=False))
        self.assertEqual(json.loads((saved/"summary.json").read_text(encoding="utf-8")), expected)
        self.assertFalse((saved/"report.html").exists())
        self.assertTrue(all(g["profile_points"] == 0 for g in expected["grids"]))
