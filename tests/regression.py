"""End-to-end tests for secondary cohomology and lattice point counts."""

import math
import os
import re
import subprocess
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
BIN = HERE.parent / "bin"
EXE = BIN / ("cohomcalg.exe" if os.name == "nt" else "cohomcalg")
# 'make sanitize' tests another executable.
EXE = Path(os.environ.get("COHOMCALG", EXE)).resolve()


class CohomologyTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.input = Path(directory.name) / "case.in"

    def invoke(self, source, *options, leaks=False):
        self.input.write_text(source)
        env = dict(os.environ)
        if leaks:
            env["ASAN_OPTIONS"] = env.get("ASAN_OPTIONS", "") + ":detect_leaks=0"
        result = subprocess.run(
            [str(EXE), "--checkserre", *options, self.input.name],
            cwd=self.input.parent, capture_output=True, text=True, env=env,
        )
        # Crashes and sanitizer reports lead to other exit codes.
        self.assertIn(result.returncode, (0, 1), result.stderr)
        return result

    def compute(self, source, *options):
        result = self.invoke(source, *options)
        self.assertEqual(result.returncode, 0, result.stderr)
        return result

    def dimensions(self, source):
        output = self.compute(source, "--nomonomfile", "--integrated").stdout
        return [list(map(int, row.split(","))) for row in re.findall(r"\{\{([0-9,]+)\},\{", output)]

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

    def test_monomial_file_keeps_other_files(self):
        vertices = "vertex a | GLSM: (1);\nvertex b | GLSM: (1);\nsrideal [a*b];\nambientcohom O(1);\n"
        target = self.input.with_name("notes.txt")
        source = vertices + 'monomialfile "notes.txt";\n'
        expected = "{True,{{2,0},{{0,1*1}}}}"
        # The contents of these files do not start like a monomial file.
        for contents in (b"x", b"Some notes\n" * 20):
            with self.subTest(contents=contents[:10]):
                target.write_bytes(contents)
                result = self.compute(source, "--integrated")
                self.assertEqual(result.stdout, expected)
                self.assertIn("'notes.txt' is not a monomial file and is left unchanged.", result.stderr)
                self.assertEqual(target.read_bytes(), contents)
        # The input file itself is another possible target.
        source = vertices + 'monomialfile "case.in";\n'
        self.assertEqual(self.compute(source, "--integrated").stdout, expected)
        self.assertEqual(self.input.read_text(), source)

        # New and empty files are written. An incomplete monomial file is replaced.
        source = vertices + 'monomialfile "notes.txt";\n'
        target.unlink()
        self.compute(source)
        saved = target.read_bytes()
        for contents in (b"", saved[:5], saved[:-5]):
            with self.subTest(length=len(contents)):
                target.write_bytes(contents)
                self.assertEqual(self.compute(source, "--integrated").stdout, expected)
                self.assertEqual(target.read_bytes(), saved)
        self.assertIn("Using monomial file", self.compute(source).stderr)

    def test_unequal_factors(self):
        result = self.compute((HERE / "unequal.in").read_text(), "--integrated")
        self.assertEqual(result.stdout.strip(),
                         "{True,{{0,2,1,0},{{1,2*a*b*c*g*i},{2,1*a*b*c*g*i}}}}")

    def test_del_pezzo_manual_examples(self):
        # The same three isolated vertices give a factor of two for one
        # rationom in the first example and six in the equivariant example.
        source = (BIN / "dP3.in").read_text().split("ambientcohom O(")[0]
        source += """
ambientcohom O(-3,-1,-1,-1);
ambientcohom O(-5,-1,-1,-1);
"""
        result = self.compute(source, "--integrated", "--nomonomfile")
        self.assertEqual(result.stdout.strip(),
                         "{True,{{0,2,0},{{1,2*u1*u2*u3}}},{{0,12,0},{{1,2*u1*u2*u3}}}}")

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

    def test_su8_union_table(self):
        # The 39 generators describe 2**39 subsets. Check the actual work
        # directly so the regression is independent of CPU speed.
        source = (BIN / "P31SU8.in").read_text()
        result = self.compute(source, "--verbose1")
        self.assertIn("7468 supports, 57234 occupied bins, 369065 additions", result.stdout)
        # The first pair tests divisorial sheaves. The second pair realizes
        # cancellation and unequal factors with Cartier classes in the manual.
        source += """
ambientcohom O(4,-1,-2,1,0,-1,0,0,0,1);
ambientcohom O(4,-3,-2,0,0,-2,0,0,-1,-1);
ambientcohom O(-1,0,2,-1,0,1,-1,0,1,0);
ambientcohom O(4,0,-2,1,1,-2,1,0,0,-1);
"""
        cached = self.compute(source, "--integrated")
        self.assertIn("Using monomial file", cached.stderr)
        self.assertEqual(cached.stdout.strip(),
                         "{True,{{1,0,0,0,0,0},{{0,1*1}}},"
                         "{{0,1,1,0,0,0},{{1,1*s2*s3*s8*z},{2,1*s2*s3*s8*z}}},"
                         "{{0,2,1,0,0,0},{{1,2*s2*s3*s6*x*z},{2,1*s2*s3*s6*x*z}}},"
                         "{{0,1,1,0,0,0},{{1,1*s1*s4*s7*s8*v1},{2,1*s1*s4*s7*s8*v1}}},"
                         "{{15,2,1,0,0,0},{{0,1*1},{1,2*s2*s3*s6*x*z},{2,1*s2*s3*s6*x*z}}}}")

    def test_generator_limit(self):
        # Repeating the same generator leaves the ideal of P^1 unchanged.
        # The nonempty union now accounts for 2**63 - 1 selections.
        source = """
vertex a | GLSM: (1);
vertex b | GLSM: (1);
srideal [%s];
ambientcohom O(-2);
""" % ",".join(["a*b"] * 63)
        result = self.compute(source, "--verbose4")
        self.assertIn(f"{2**63 - 1} total", result.stdout)
        self.assertIn(f"C^-29={math.comb(63, 31)}", result.stdout)
        self.assertRegex(result.stdout, r"dim H\^i.*= \(\s*0,\s*1\s*\)")

    def test_wide_product(self):
        # The four blowups times P^54 use all 63 coordinates. The fan has
        # over 2**54 faces. The generator resolution stays small. Tensoring
        # with O(-55) shifts both nonzero groups up by 54 degrees.
        source = (HERE / "blowups.in").read_text()
        source = re.sub(r"(GLSM: .*?)\);", r"\1,0);", source)
        names = [f"zz{i}" for i in range(55)]
        vertices = "".join(f"vertex {v} | GLSM: (0,0,0,0,0,1);\n" for v in names)
        source = source.replace("srideal", vertices + "srideal")
        source = source.replace("];", "," + "*".join(names) + "];")
        source = source.replace("9, 16);", "9, 16,-55);")
        self.assertEqual(self.dimensions(source), [[0] * 55 + [1, 1, 0]])

    def test_nonunit_charge_basis(self):
        # P^1 x P^1 with det = 1 but no unit pivot. The product formula
        # predicts the dimensions independently of the counting algorithm.
        source = """
vertex a | GLSM: (2,3);
vertex b | GLSM: (2,3);
vertex c | GLSM: (3,5);
vertex d | GLSM: (3,5);
srideal [a*b,c*d];
"""
        expected = []
        for a in (-4, -2, -1, 0, 4):
            for b in (-5, -2, -1, 0, 3):
                source += f"ambientcohom O({2*a + 3*b},{3*a + 5*b});\n"
                row = [0, 0, 0]
                row[(a < 0) + (b < 0)] = abs((a + 1) * (b + 1))
                expected.append(row)
        self.assertEqual(self.dimensions(source), expected)

    def test_integer_lifts(self):
        # Real projection alone overcounts solutions to 2x + 3y = d.
        source = "vertex x | GLSM:(2); vertex y | GLSM:(3); srideal [x*y];"

        def solutions(d):
            return sum((d - 3*y) % 2 == 0 for y in range(d // 3 + 1))

        degrees = range(-25, 21)
        source += "".join(f"ambientcohom O({d});\n" for d in degrees)
        self.assertEqual(self.dimensions(source), [[solutions(d), solutions(-5-d)] for d in degrees])

    def test_polylib_fallback(self):
        # Substitution produces a coefficient of 1 - 50000**2.
        source = """
vertex a | GLSM: (1,50000);
vertex b | GLSM: (1,50000);
vertex c | GLSM: (50000,1);
vertex d | GLSM: (50000,1);
srideal [a*b,c*d];
ambientcohom O(0,0);
"""
        result = self.compute(source, "--verbose2")
        self.assertIn("4 by PolyLib", result.stdout)
        self.assertRegex(result.stdout, r"dim H\^i.*= \(\s*1,\s*0,\s*0\s*\)")

    def test_polylib_overflow(self):
        # P^1 x ... x P^1 in a basis whose inverse has entries up to 10**20.
        # The uncaught PolyLib exception used to abort the program.
        rows = [[int(i == j) + 100000 * int(i == j + 1) for i in range(5)] for j in range(5)]
        charges = [",".join(str(row[i]) for row in rows) for i in range(5)]
        source = "".join(f"vertex {v}{i} | GLSM: ({q});\n" for i, q in enumerate(charges) for v in "ab")
        source += "srideal [" + ",".join(f"a{i}*b{i}" for i in range(5)) + "];\nambientcohom O(0,0,0,0,0);\n"
        # The jump out of PolyLib leaks its memory. No other test may leak.
        result = self.invoke(source, "--integrated", "--nomonomfile", leaks=True)
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(result.stdout, '{False,"Internal error while computing the cohomology"}')
        self.assertIn("ERROR: Arithmetic overflow while counting the rationals.", result.stderr)
        # Smaller charges give the same geometry without overflow.
        self.assertEqual(self.dimensions(source.replace("100000", "1000")), [[1, 0, 0, 0, 0, 0]])

    def test_projective_plane_large_counts(self):
        source = (BIN / "CP2.in").read_text().split("ambientcohom O(")[0]
        # A 32-bit PolyLib fails for the first degree but silently wraps
        # for the second. Exercise both independently.
        for d in (65535, 100000):
            with self.subTest(degree=d):
                result = self.compute(source + f"ambientcohom O({d});\n", "--integrated")
                self.assertIn("{%d,0,0}" % ((d + 1) * (d + 2) // 2), result.stdout)

    def test_dependent_charges(self):
        # No permutation gives PolyLib two independent pivots.
        result = self.invoke("""
vertex a = (1, 0) | GLSM: (1, 1);
vertex b = (0, 1) | GLSM: (1, 1);
vertex c = (-1, 0) | GLSM: (1, 1);
vertex d = (0, -1) | GLSM: (1, 1);
srideal [a*c, b*d];
ambientcohom O(0,0);
""", "--integrated", "--nomonomfile")
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("is your input geometry valid?", result.stderr)
        self.assertTrue(result.stdout.startswith("{False,"), result.stdout)

    def test_too_many_charges(self):
        source = """
vertex a | GLSM: (1,0,1);
vertex b | GLSM: (0,1,1);
srideal [a*b];
ambientcohom O(0,0,0);
"""
        result = self.invoke(source, "--integrated")
        self.assertEqual(result.returncode, 1)
        self.assertIn("number of GLSM charges", result.stderr)
        self.assertTrue(result.stdout.startswith("{False,"))

    def syntax_error(self, source, command, excerpt, column):
        result = self.invoke(source, "--integrated", "--nomonomfile")
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(result.stdout, '{False,"Invalid input data"}')
        lines = result.stderr.splitlines()
        at = lines.index(f"ERROR: Syntax error in input file, command no. {command}:")
        self.assertEqual(lines[at + 1:at + 3], [excerpt, " " * column + "^"])
        return result.stderr

    def test_syntax_errors(self):
        vertices = "vertex a | GLSM: (1);\nvertex b | GLSM: (1);\n"
        request = "ambientcohom O(0);\n"
        # An unknown command is marked at its first word. Before v0.41 this
        # ended the program abnormally at the start of the input.
        stderr = self.syntax_error("foo;\n" + vertices + "srideal [a*b];\n" + request, 1, "foo;", 0)
        self.assertIn("Unrecognized command 'foo'", stderr)
        self.syntax_error(vertices + "foo;\n", 3, "foo;", 0)
        # Input that ends inside a command is marked at its end. The excerpt
        # stops there as well.
        self.syntax_error(vertices + "srideal [a*b,", 3, "srideal [a*b,", 13)
        self.syntax_error(vertices + "srideal [a*b];\nambientcohom O(0", 4, "ambientcohom O(0", 16)
        # A generator list needs '*' between names and a closing bracket.
        self.syntax_error(vertices + "srideal [a*b, a b];\n" + request, 3, "srideal [a*b, a b];", 16)
        self.syntax_error(vertices + "srideal [a*b, ;;\n" + request, 3, "srideal [a*b, ;;", 14)
        stderr = self.syntax_error(vertices + "vertex a | GLSM: (1);\n", 3, "vertex a | GLSM: (1);", 7)
        self.assertIn("Double vertex name 'a' used.", stderr)
        # A comma before the closing bracket remains valid.
        self.assertEqual(self.dimensions(vertices + "srideal [a*b,];\n" + request), [[1, 0]])

    def test_non_ascii_name(self):
        # The bytes of such a character are negative on most platforms.
        request = " | GLSM: (1);\nvertex b | GLSM: (1);\nsrideal [a*b];\nambientcohom O(0);\n"
        for name in ("\xe4", "a\xe4"):
            with self.subTest(name=name):
                result = self.invoke("vertex " + name + request, "--integrated", "--nomonomfile")
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertEqual(result.stdout, '{False,"Invalid input data"}')

    def test_long_names(self):
        # These names do not fit into the buffer for the input summary, which cuts them off.
        a, b = "a" * 2000, "b" * 2000
        source = f"vertex {a} | GLSM: (1);\nvertex {b} | GLSM: (1);\nsrideal [{a}*{b}];\nambientcohom O(-2);\n"
        self.assertRegex(self.compute(source, "--nomonomfile").stdout, r"dim H\^i.*= \(\s*0,\s*1\s*\)")

    def test_integer_range(self):
        # The musl release builds used to keep the lowest 64 bits, so that the
        # first value became 1. Other builds stopped without any message.
        vertices = "vertex a | GLSM: (1);\nvertex b | GLSM: (1);\nsrideal [a*b];\n"
        reason = "ERROR: Integer exceeds the 64-bit range."
        for value in (2**64 + 1, 2**63, -2**63 - 1, -2**64 - 3):
            with self.subTest(value=value):
                line = f"ambientcohom O({value});"
                self.assertIn(reason, self.syntax_error(vertices + line, 4, line[:30], 15))
        self.assertIn(reason, self.syntax_error(f"vertex a | GLSM: ({2**64 + 1});", 1,
                                                "vertex a | GLSM: (184467440737095", 18))
        # The skipped data of other programs has to consist of valid tokens as well.
        self.assertIn(reason, self.syntax_error(f"picardgen {2**64};", 1, "picardgen 184467440737095", 10))
        self.assertIn(reason, self.syntax_error(f"{2**64};", 1, "184467440737095", 0))
        # Smaller numbers are subject to the limit for charges.
        for value in (2**63 - 1, -2**63, 2**20 + 1):
            result = self.invoke(vertices + f"ambientcohom O({value});", "--integrated", "--nomonomfile")
            self.assertEqual(result.returncode, 1)
            self.assertIn(f"charge value {value} is out of allowed range", result.stderr)
        self.assertEqual(self.dimensions(vertices + f"ambientcohom O({2**20});ambientcohom O({-2**20});"),
                         [[2**20 + 1, 0], [0, 2**20 - 1]])

    def test_unterminated_string(self):
        stderr = self.syntax_error('vertex a | GLSM: (1);\nmonomialfile "x;\nvertex b | GLSM: (1);',
                                   2, 'monomialfile "x;', 13)
        self.assertIn("ERROR: String without closing quotation mark.", stderr)

    def test_multiline_syntax_errors(self):
        vertices = "vertex a | GLSM: (1);\nvertex b | GLSM: (1);\n"
        request = "\nambientcohom O(0);"
        self.syntax_error(vertices + "srideal [a*b,\n a*];" + request, 3, " a*];", 3)
        self.syntax_error(vertices + "srideal [a*b,\n\ta*];" + request, 3, " a*];", 3)
        self.syntax_error(vertices + "srideal\t[a*b,\ta b];" + request, 3, "srideal [a*b, a b];", 16)
        # A missing semicolon shows up at the next command.
        self.syntax_error(vertices + "srideal [a*b]" + request, 3, "ambientcohom O(", 0)
        # The position in the line decides about shortening the excerpt.
        ideal = "srideal [" + "a*b,\n" * 12
        self.syntax_error(vertices + ideal + "a b];" + request, 3, "a b];", 2)
        self.syntax_error(vertices + ideal + "a*b, " * 10 + "a b];" + request, 3,
                          "a*b, a*b, a*b, a  ...  b, a*b, a*b, a b];", 38)
        # Blank lines after the last character are not part of the command.
        self.syntax_error(vertices + "srideal [a*b,\n\n  \n", 3, "srideal [a*b,", 13)

    def test_truncated_input(self):
        # Each prefix and suffix of a valid input is either computed or
        # rejected with a message. None may end the program abnormally.
        source = "vertex a|GLSM:(1);vertex b|GLSM:(1);srideal [a*b];ambientcohom O(-2);"
        for cut in range(len(source) + 1):
            for part in (source[:cut], source[cut:]):
                result = self.invoke(part, "--integrated", "--nomonomfile")
                self.assertIn(result.returncode, (0, 1), part)
                self.assertNotIn("\0", result.stderr, part)
                expected = "{True,{{0,1}," if part == source else "{False,"
                self.assertTrue(result.stdout.startswith(expected), part)

    def test_request_limit_option(self):
        source = "vertex a | GLSM: (1);\nvertex b | GLSM: (1);\nsrideal [a*b];\n"
        source += "ambientcohom O(0);\nambientcohom O(1);\n"
        for limit in (2, 65, 1024):
            self.compute(source, "--nomonomfile", f"--maxcohoms={limit}")
        result = self.invoke(source, "--nomonomfile", "--maxcohoms=1")
        self.assertEqual(result.returncode, 1)
        self.assertIn("Maximum allowed number of 1 requested cohomologies exceeded.", result.stderr)

    def test_limit_values(self):
        source = "vertex a | GLSM: (1);\nvertex b | GLSM: (1);\nsrideal [a*b];\nambientcohom O(0);\n"
        for name, low, high in (("verts", 2, 64), ("srgens", 1, 63), ("cohoms", 1, 1024)):
            for limit in (low, high):
                self.compute(source, "--nomonomfile", f"--max{name}={limit}")
            # A prefix of most of these values or its lowest 32 bits would be a valid limit.
            for limit in (low - 1, high + 1, f"{low}.5", f"{low}x", f"{low} ", f" {low}", f"-{low}", "", "x",
                          2**32 + low, 2**64 + low, 10**30):
                with self.subTest(option=name, value=limit):
                    result = self.invoke(source, "--nomonomfile", f"--max{name}={limit}")
                    self.assertEqual(result.returncode, 1)
                    self.assertIn(f"Invalid value '{limit}' in --max{name} option, must be {low}..{high}",
                                  result.stderr)

    def test_integrated_reply_to_invalid_options(self):
        # The Koszul extension reads the reply without checking the exit code.
        source = "vertex a | GLSM: (1);\nvertex b | GLSM: (1);\nsrideal [a*b];\nambientcohom O(0);\n"
        for options in (["--integrated", "--unknown"], ["--unknown", "--integrated"],
                        ["--integrated", "--verbose3", "--maxcohoms=0"], ["--integrated", "missing"]):
            with self.subTest(options=options):
                result = self.invoke(source, *options)
                self.assertEqual(result.returncode, 1)
                self.assertEqual(result.stdout, '{False,"Invalid command line parameters"}')
        self.input.unlink()
        result = subprocess.run([str(EXE), "--integrated", self.input.name],
                                cwd=self.input.parent, capture_output=True, text=True)
        self.assertEqual(result.returncode, 1)
        self.assertIn("Could not open file 'case.in'", result.stderr)
        self.assertEqual(result.stdout, '{False,"Invalid command line parameters"}')


if __name__ == "__main__":
    unittest.main()
