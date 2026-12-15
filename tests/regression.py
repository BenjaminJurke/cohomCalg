"""End-to-end tests for simultaneous secondary cohomology contributions."""

import re
import subprocess
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
BIN = HERE.parent / "bin"
EXE = BIN / "cohomcalg"


class CohomologyTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.input = Path(directory.name) / "case.in"

    def compute(self, source, *options):
        self.input.write_text(source)
        result = subprocess.run(
            [str(EXE), "--checkserre", *options, self.input.name],
            cwd=self.input.parent, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        return result

    def test_equal_factors_and_cache(self):
        source = (HERE / "blowups.in").read_text()
        expected = "{True,{{0,1,1,0},{{1,1*a*b*c*g},{2,1*a*b*c*g}}}}"
        result = self.compute(source, "--integrated")
        self.assertEqual(result.stdout.strip(), expected)

        cache = self.input.with_suffix(".in.monoms")
        saved = cache.read_bytes()
        cached = self.compute(source, "--noreduction", "--integrated")
        self.assertIn("Using monomial file", cached.stderr)
        self.assertEqual(cached.stdout.strip(), expected)

        # A v0.32 cache can be missing the whole contribution. Discard it.
        header = saved.split()[0]
        cache.write_bytes(header + b" 10001 3 unique_monoms 0 ambiguous_monoms 0 ")
        result = self.compute(source, "--integrated")
        self.assertEqual(result.stdout.strip(), expected)
        self.assertEqual(cache.read_bytes(), saved)

        # The order of generators determines signs but cannot change homology.
        ideal = re.search(r"srideal \[(.*?)\]", source)[1]
        reordered = source.replace(ideal, ", ".join(reversed(ideal.split(", "))))
        result = self.compute(reordered, "--integrated", "--nomonomfile")
        self.assertEqual(result.stdout.strip(), expected)
        self.assertIn("ResultingCohomologies = {{0,1,1,0}}",
                      self.compute(source, "--mathematica").stdout)

    def test_unequal_factors(self):
        result = self.compute((HERE / "unequal.in").read_text(), "--integrated")
        self.assertEqual(result.stdout.strip(),
                         "{True,{{0,2,1,0},{{1,2*a*b*c*g*i},{2,1*a*b*c*g*i}}}}")

    def test_su7_and_serre_dual(self):
        # The supplied fan with a Cartier divisor and its Serre dual.
        source = (BIN / "P31SU7.in").read_text().split("ambientcohom O(")[0]
        source += """
ambientcohom O(-9,0,5,1,-3,2,-2,3,-2);
ambientcohom O(9,-6,-5,-3,2,-3,1,-4,1);
"""
        out = self.compute(source, "--integrated").stdout
        self.assertIn("{{0,1,16,3,41,0},", out)
        self.assertIn("{{0,41,3,16,1,0},", out)
        self.assertIn("{1,1*s2*s6*s7*v1*y}", out)
        self.assertIn("{2,1*s2*s6*s7*v1*y}", out)

    def test_projective_plane(self):
        source = (BIN / "CP2.in").read_text().split("ambientcohom O(")[0]
        source += "ambientcohom O(65535);\nambientcohom O(100000);\n"
        out = self.compute(source, "--integrated").stdout
        for d in (65535, 100000):
            self.assertIn("{%d,0,0}" % ((d + 1) * (d + 2) // 2), out)


if __name__ == "__main__":
    unittest.main()
