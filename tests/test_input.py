"""Exercise both the array API and the portable manifest boundary."""

import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np

from directicc import Case, RadialWave, load_case, read_wave, save_case, synthetic_case
from directicc.files import new_directory


class ArrayTests(unittest.TestCase):
    def setUp(self):
        self.r = np.arange(8, dtype=float)
        self.g = self.r * 0.1
        self.f = self.r * 0.01

    def test_arrays_are_copied(self):
        wave = RadialWave(-1, self.r, self.g, self.f)
        self.r[-1] = 1000
        self.assertEqual(wave.r_a0[-1], 7)
        with self.assertRaises(ValueError):
            wave.G[:] = 4

    def test_invalid_vectors(self):
        for g in (self.g[:-1], self.g[:, None], self.g.astype(complex), self.g.astype(bool),
                  self.g.astype(str), [0] * 7 + [np.inf], [1.0]*8):
            with self.subTest(dtype=type(g)), self.assertRaises(ValueError):
                RadialWave(-1, self.r, g, self.f)
        with self.assertRaisesRegex(ValueError, "identically zero"):
            RadialWave(-1, self.r, [0]*8, [0]*8)
        for r in (self.r - 1, self.r[::-1], [0,1,2,3,4,4,6,7], [0]*7+[np.nan]):
            with self.assertRaises(ValueError):
                RadialWave(1, r, self.g, self.f)
        with self.assertRaisesRegex(ValueError, "at least 8"):
            RadialWave(1, self.r[:-1], self.g[:-1], self.f[:-1])

    def test_case_rejects_incompatible_metadata(self):
        case = synthetic_case()
        for key in ("photon_energy_keV", "radius_fm"):
            for v in (True, 0, -1, np.inf, np.nan, "10", None):
                with self.subTest(key=key, value=v), self.assertRaises(ValueError):
                    replace(case, **{key: v})
        first = case.continuum[0]
        for waves in ((), (first, first), (case.bound,), ("file",), None):
            with self.assertRaises(ValueError):
                replace(case, continuum=waves)
        with self.assertRaises(ValueError):
            replace(case, radius_fm=1e8)
        with self.assertRaises(ValueError):
            replace(case, radius_fm=0.001)
        with self.assertRaises(ValueError):
            replace(case, synthetic=1)

    def test_missing_fit_support(self):
        case = synthetic_case()
        r = np.geomspace(2e-6, 2e5, 8)
        wave = RadialWave(2, r, self.g, self.f)
        with self.assertRaisesRegex(ValueError, "seven continuum points"):
            replace(case, continuum=(wave,))
        bad_start = replace(wave, r_a0=np.linspace(0, 3, 8))
        with self.assertRaisesRegex(ValueError, "bound r"):
            replace(case, continuum=(bad_start,))


class FileTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.case = synthetic_case()
        self.path = save_case(self.case, self.root / "输入 example")
        self.obj = json.loads(self.path.read_text(encoding="utf-8"))

    def write(self, obj):
        self.path.write_text(json.dumps(obj), encoding="utf-8")

    def test_save_load_roundtrip_and_bom(self):
        for path in self.path.parent.iterdir():
            path.write_bytes(b"\xef\xbb\xbf" + path.read_bytes())
        actual = load_case(self.path)
        self.assertIsInstance(actual, Case)
        self.assertTrue(actual.synthetic)
        self.assertEqual(actual.multipole, "E2")
        self.assertEqual(actual.photon_energy_keV, self.case.photon_energy_keV)
        self.assertEqual(actual.radius_fm, self.case.radius_fm)
        for u, v in zip((actual.bound, *actual.continuum), (self.case.bound, *self.case.continuum)):
            self.assertEqual(u.kappa, v.kappa)
            for name in ("r_a0", "G", "F"):
                np.testing.assert_array_equal(getattr(u, name), getattr(v, name))

    def test_strict_json(self):
        self.path.write_text('{"schema":1,"schema":2}', encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "duplicate JSON"):
            load_case(self.path)
        for patch in ({"normalization": "unknown"}, {"schema": True}, {"schema": 2},
                      {"continuum": None}, {"continuum": []}, {"continuum": "file.csv"},
                      {"synthetic": "false"}, {"bound": {}}, {"energy": 10}):
            self.write({**self.obj, **patch})
            with self.subTest(patch=patch), self.assertRaises(ValueError):
                load_case(self.path)
        for key in self.obj:
            self.write({k:v for k,v in self.obj.items() if k != key})
            if key == "synthetic":
                self.assertFalse(load_case(self.path).synthetic)
            else:
                with self.assertRaisesRegex(ValueError, "missing required"):
                    load_case(self.path)

    def test_filename_containment(self):
        for name in ("../wave.csv", "sub/wave.csv", "sub\\wave.csv", "/wave.csv", "C:wave.csv",
                     "wave.csv:stream", "NUL.csv", "outside.dat", "missing.csv", "", 7):
            self.obj["bound"]["file"] = name
            self.write(self.obj)
            with self.subTest(name=name), self.assertRaises(ValueError):
                load_case(self.path)
        self.obj["bound"]["file"] = self.obj["continuum"][0]["file"]
        self.write(self.obj)
        with self.assertRaisesRegex(ValueError, "separate CSV"):
            load_case(self.path)

    def test_malformed_wave_rows(self):
        path = self.root / "input.csv"
        examples = [
            ("radius,G,F\n", "header"), ("r_a0,G,F\n", "at least 8"),
            ("r_a0,G,F\n1,2\n", "line 2"), ("r_a0,G,F\n1,NaN,3\n", "non-finite"),
            ("r_a0,G,F\n1,1e999,3\n", "non-finite"), ("r_a0,G,F\n1,2+3j,3\n", "real"),
            ("r_a0,G,F\n1,2,3\n1,2,3\n", "line 3"),
            ("r_a0,G,F\n2,1,3\n1,2,3\n", "increasing"),
            ("r_a0,G,F\n-1,2,3\n", "nonnegative"), ("r_a0,G,F\n\n", "line 2"),
        ]
        for body, message in examples:
            path.write_text(body, encoding="utf-8")
            with self.subTest(body=body), self.assertRaisesRegex(ValueError, message):
                read_wave(path, -1)

    def test_no_overwrite_or_partial_result(self):
        previous = self.path.read_bytes()
        with self.assertRaises(FileExistsError):
            save_case(self.case, self.path.parent)
        self.assertEqual(self.path.read_bytes(), previous)
        failed = self.root / "failed"
        with self.assertRaisesRegex(ValueError, "test"):
            with new_directory(failed) as stage:
                (stage / "unfinished").write_text("test")
                raise ValueError("test failure")
        self.assertFalse(failed.exists())
        self.assertEqual(list(self.root.iterdir()), [self.path.parent])
