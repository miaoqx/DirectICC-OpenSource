"""Keep the installed distribution, citation and exported viewer consistent."""

from importlib.metadata import distribution
from importlib.resources import files
from pathlib import Path
import re
import tempfile
import unittest

from directicc import __version__, compute, export, synthetic_case


ROOT = Path(__file__).resolve().parents[1]
PROFILE = "https://github.com/miaoqx"
AUTHOR = "Qingxiang Miao"


class ReleaseTests(unittest.TestCase):
    def test_installed_metadata(self):
        package = distribution("directicc")
        metadata = package.metadata
        self.assertEqual(package.version, __version__)
        self.assertEqual(metadata["Author"], AUTHOR)
        self.assertIn("Author profile, " + PROFILE, metadata.get_all("Project-URL", []))
        self.assertEqual(metadata["License-Expression"], "MIT")
        self.assertEqual(metadata.get_all("License-File"), ["LICENSE"])
        entry = [item.value for item in package.entry_points
                 if item.group == "console_scripts" and item.name == "directicc"]
        self.assertEqual(entry, ["directicc.cli:main"])

    def test_wheel_contains_source_license(self):
        package = distribution("directicc")
        notices = [p for p in package.files or ()
                   if p.as_posix().endswith(".dist-info/licenses/LICENSE")]
        self.assertEqual(len(notices), 1)
        notice = notices[0].read_text(encoding="utf-8")
        self.assertEqual(notice, (ROOT / "LICENSE").read_text(encoding="utf-8"))
        self.assertIn("Copyright (c) 2026 " + AUTHOR, notice)

    def test_citation_and_readmes(self):
        # Match key fields without adding a YAML dependency to the package.
        citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8").splitlines()
        for line in ('cff-version: "1.2.0"', 'type: software',
                     'title: "DirectICC Open Source"', f'version: "{__version__}"',
                     '  - family-names: "Miao"', '    given-names: "Qingxiang"',
                     f'    website: "{PROFILE}"', 'license: "MIT"'):
            self.assertIn(line, citation)
        for name in ("README.md", "README.zh-CN.md"):
            readme = (ROOT / name).read_text(encoding="utf-8")
            with self.subTest(name=name):
                self.assertIn("DirectICC Open Source " + __version__, readme)
                self.assertIn(f"[{AUTHOR} (@miaoqx)]({PROFILE})", readme)
                self.assertIn("directicc==" + __version__, readme)
                for target in ("LICENSE", "CITATION.cff", "CONTRIBUTING.md", "CHANGELOG.md"):
                    self.assertIn(f"]({target})", readme)

    def test_exported_viewer_carries_mit_notice(self):
        expected = (ROOT / "LICENSE").read_text(encoding="utf-8").strip()
        template = files("directicc").joinpath("viewer.html").read_text(encoding="utf-8")
        example = (ROOT / "examples/synthetic-e2.html").read_text(encoding="utf-8")
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "report"
            export(compute(synthetic_case(), samples=64), target)
            report = (target / "report.html").read_text(encoding="utf-8")
        for label, html in (("template", template), ("example", example), ("export", report)):
            with self.subTest(label=label):
                notices = re.findall(r'<pre id="license-text">(.*?)</pre>', html, re.S)
                self.assertEqual([text.strip() for text in notices], [expected])
                self.assertIn('data-i="scope"', html)
                self.assertIn("查看器代码", html)
                self.assertIn("embedded viewer code", html)
                self.assertNotRegex(html, r'https?://|<script\b[^>]*\bsrc\s*=')
