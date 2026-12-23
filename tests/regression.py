"""End-to-end tests for secondary cohomology and lattice point counts."""

import json
import math
import os
import re
import shlex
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
        self.input.write_text(source, encoding="utf-8")
        env = dict(os.environ)
        if leaks:
            env["ASAN_OPTIONS"] = env.get("ASAN_OPTIONS", "") + ":detect_leaks=0"
        result = subprocess.run(
            [str(EXE), "--checkserre", *options, self.input.name],
            cwd=self.input.parent, capture_output=True, encoding="utf-8", env=env,
            timeout=300,  # an endless calculation should not look like a slow machine
        )
        # Crashes and sanitizer reports lead to other exit codes.
        self.assertIn(result.returncode, (0, 1), source + "\n" + result.stderr)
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
        # directly so the regression is independent of CPU speed. The ideal
        # splits, because v2*v3*v4 has no coordinate in common with the rest.
        source = (BIN / "P31SU8.in").read_text()
        result = self.compute(source, "--verbose2")
        self.assertIn("12 coordinates, 38 SR generators, 3734 unions in 45759 steps", result.stdout)
        self.assertIn("3 coordinates, 1 SR generators, 2 unions in 1 steps", result.stdout)
        self.assertIn("The 4472 contributing monomials to the 5-dimensional variety are:", result.stdout)
        # The list for the request does not go through all supports for these numbers.
        headings = re.findall(r"H\^\d\(X\) has (\d+) contributing", result.stdout)
        self.assertEqual(headings, ["1", "1159", "1160", "1160", "1159", "1"] * 2)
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
        # P^1 with two chains of coordinates that never vanish and are solved for
        # one after the other. Their exponents c = f reach 8.75 * 10**14, and
        # only a + b = 2 leaves a choice. The uncaught PolyLib exception used to
        # abort the program instead of giving an error or the answer (3, 0).
        source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in (
            ("a", "1,0,0,0,0,0,0"), ("b", "1,0,0,0,0,0,0"), ("c", "1048576,-1,0,0,0,0,0"),
            ("d", "0,488619,-1,0,0,0,0"), ("e", "0,0,688773,1,0,0,0"), ("f", "-1048576,0,0,0,-1,0,0"),
            ("g", "0,0,0,0,488619,-1,0"), ("h", "0,0,0,0,0,688773,1")))
        source += "srideal [a*b,c,d,e,f,g,h];\nambientcohom O(2,-169634,-93848,2600,-169634,-93848,2600);\n"
        # The jump out of PolyLib leaks its memory. No other test may leak.
        result = self.invoke(source, "--integrated", "--nomonomfile", leaks=True)
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(result.stdout, '{False,"Could not compute the cohomology"}')
        self.assertIn("ERROR: Arithmetic overflow while counting the rationals.", result.stderr)
        self.assertNotIn("exception", result.stderr)

    def simplex(self, *weights):
        names = [f"x{i:02d}" for i in range(len(weights))]
        return "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip(names, weights)) + f"srideal [{'*'.join(names)}];\n"

    def test_large_degrees(self):
        # The number of monomials ranges up to 10**16, so no method that visits
        # them or all but one of their exponents can finish.
        for n, degrees in ((3, (999, 100000)), (7, (50, 300)), (10, (30,)), (33, (3, 34))):
            source = self.simplex(*[1] * (n + 1)) + "".join(f"ambientcohom O({d});\n" for d in degrees)
            self.assertEqual(self.dimensions(source), [[math.comb(n + d, n)] + [0] * n for d in degrees])
        # Generating function for weights without a unit pivot in most subsets.
        weights = (2, 3, 5, 7)
        numbers = [1] + [0] * 5000
        for q in weights:
            for d in range(q, len(numbers)):
                numbers[d] += numbers[d - q]
        degrees = [*range(40), 997, 4999, 5000]
        source = self.simplex(*weights)
        source += "".join(f"ambientcohom O({d});\nambientcohom O({-sum(weights) - d});\n" for d in degrees)
        self.assertEqual(self.dimensions(source),
                         [row for d in degrees for row in ([numbers[d], 0, 0, 0], [0, 0, 0, numbers[d]])])

    def test_dimensions_beyond_64_bits(self):
        # The last degree that fits is part of the previous test.
        for n, d in ((34, 34), (62, 200), (9, 1000)):
            with self.subTest(n=n, degree=d):
                result = self.invoke(self.simplex(*[1] * (n + 1)) + f"ambientcohom O({d});\n",
                                     "--integrated", "--nomonomfile")
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn("ERROR: Cohomology dimension exceeds the 64-bit range.", result.stderr)
                self.assertTrue(result.stdout.startswith("{False,"), result.stdout)

    def projective_spaces(self, *dimensions):
        """The product of projective spaces with one charge for each."""
        source, gens = "", []
        for k, n in enumerate(dimensions):
            charges = ",".join(str(int(j == k)) for j in range(len(dimensions)))
            names = [f"v{k}x{i}" for i in range(n + 1)]
            source += "".join(f"vertex {v} | GLSM: ({charges});\n" for v in names)
            gens.append("*".join(names))
        return source + f"srideal [{','.join(gens)}];\n"

    def test_products_beyond_64_bits(self):
        # Each factor fits, but the product does not.
        source = self.projective_spaces(20, 20) + "ambientcohom O(40,40);\n"
        result = self.invoke(source, "--integrated", "--nomonomfile")
        self.assertEqual(result.returncode, 1, result.stdout)
        self.assertIn("exceeds the 64-bit range", result.stderr)
        # A factor without any solution decides, whatever the size of the other.
        source = self.projective_spaces(34, 1) + "ambientcohom O(34,-1);\n"
        self.assertEqual(self.dimensions(source), [[0] * 36])
        # Each contribution to H^1 fits, but the sum does not.
        surface = "vertex a | GLSM: (1,0);\nvertex b | GLSM: (1,0);\nvertex c | GLSM: (0,1);\nvertex d | GLSM: (5,1);\n"
        source = self.power(surface + "srideal [a*b,c*d];", 2) + "ambientcohom O(187500,75000,187500,75000);\n"
        result = self.invoke(source, "--integrated", "--nomonomfile")
        self.assertEqual(result.returncode, 1, result.stdout)
        self.assertIn("exceeds the 64-bit range", result.stderr)

    def power(self, source, copies):
        """The product of several copies of a geometry with one block of charges for each."""
        rows = re.findall(r"vertex (\w+).*GLSM:\s*\(([-0-9, ]+)\)", source)
        zero = ["0"] * len(rows[0][1].split(","))
        ideal = re.search(r"srideal \[(.*?)\]", source, re.S)[1]
        lines, gens = [], []
        for k in range(copies):
            for name, charges in rows:
                blocks = zero * k + charges.split(",") + zero * (copies - 1 - k)
                lines.append(f"vertex {name}k{k} | GLSM: ({','.join(blocks)});\n")
            gens.append(re.sub(r"\w+", lambda name: f"{name[0]}k{k}", ideal))
        return "".join(lines) + f"srideal [{','.join(gens)}];\n"

    def test_count_beyond_64_bits_in_polylib(self):
        # A tower of P^1 bundles with large charges. PolyLib used to return the
        # first dimension modulo 2^64.
        source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip("abcdef", (
            "0,0,1", "0,1,0", "1,0,0", "-1000000,0,1", "-1000000,1,0", "1,0,0"))) + "srideal [a*d,b*e,c*f];\n"

        def sections(x, y):
            # The sum of 10**6 * (i + j) + 1 for 0 <= i <= x and 0 <= j <= y
            return (x + 1) * (y + 1) * (10**6 * (x + y) // 2 + 1)

        self.assertGreater(sections(39, 10**6), 2**64)
        result = self.invoke(source + "ambientcohom O(0,39,1000000);\n", "--integrated", "--nomonomfile", leaks=True)
        self.assertEqual(result.returncode, 1, result.stdout)
        self.assertRegex(result.stderr, "ERROR: (Arithmetic overflow|Cohomology dimension exceeds)")
        # This twist also leads to an empty matrix in PolyLib, which used to add
        # an offset to its null pointer. Only a sanitizer reports that.
        result = self.compute(source + "ambientcohom O(0,3,200);\n", "--nomonomfile", "--verbose2")
        self.assertRegex(result.stdout, r"[1-9]\d* by PolyLib")
        self.assertRegex(result.stdout, rf"dim H\^i.*= \({sections(3, 200)},\s*0,\s*0,\s*0 \)")

    def test_products(self):
        # The four copies have 34**4 supports with nonzero multiplicities.
        surface = (BIN / "dP3.in").read_text().split("ambientcohom O(")[0]
        charges = [(0, 0, 0, 0), (-3, -1, -1, -1), (-5, -1, -1, -1), (2, 1, 0, 0), (-3, 1, 1, -2)]
        source = surface + "".join(f"ambientcohom O{q};\n" for q in charges)
        single = dict(zip(charges, self.dimensions(source)))
        source = self.power(surface, 4)
        expected = []
        for choice in ((0, 0, 0, 0), (1, 2, 1, 2), (2, 2, 2, 2), (3, 1, 0, 4), (4, 3, 2, 1)):
            source += f"ambientcohom O({','.join(str(x) for k in choice for x in charges[k])});\n"
            total = [1]
            for k in choice:
                row = single[charges[k]]
                total = [sum(total[i] * row[d - i] for i in range(len(total)) if 0 <= d - i < len(row))
                         for d in range(len(total) + len(row) - 1)]
            expected.append(total)
        self.assertEqual(self.dimensions(source), expected)
        self.assertIn([0, 0, 0, 0, 2 * 2 * 12 * 12, 0, 0, 0, 0], expected)

        # Listing or saving all combinations would take longer than the calculation.
        result = self.compute(source, "--verbose2")
        self.assertIn(f"The {34**4} contributing monomials are the products of one monomial", result.stdout)
        self.assertEqual(result.stdout.count(f"The {34**4} contributing monomials to the 8-dimensional"), len(expected))
        self.assertIn(f"No monomial file is written for the {34**4} combinations", result.stderr)
        self.assertFalse(self.input.with_suffix(".in.monoms").exists())

    def test_products_of_factors_in_two_degrees(self):
        # Two ways to reach degree three have to be added.
        blowups = (HERE / "blowups.in").read_text()
        charges = re.search(r"ambientcohom O\((.*?)\)", blowups)[1]
        single = self.dimensions(blowups)[0]
        self.assertEqual(single, [0, 1, 1, 0])
        source = self.power(blowups, 2) + f"ambientcohom O({charges},{charges});\n"
        self.assertEqual(self.dimensions(source), [[0, 0, 1, 2, 1, 0, 0]])

    def test_repeated_partial_counts(self):
        # Counts are only looked up if all remaining bounds agree. The names
        # determine the order of the coordinates, on which each case depends.
        for columns, ideal, twist, expected in (
            ("q0 1,4;V9 1,-1;y83 0,1;a1994 0,1;H 0,1;c1 0,1;M5a 1,-1", "q0*V9*M5a,y83*a1994*H*c1", "7,-10",
             [0, 0, 0, 37590, 0, 0]),
            ("a20 0,3,-1;b20 -1,6,-4;z 0,2,-1;z2 -1,13,-8;Y10 -3,30,-19;a11 -1,9,-6;z11 0,2,-1;b 0,2,-1;Y1 -1,9,-6;"
             "Y11 0,2,-1", "z*z11*b*Y11,z2*a11*Y1,a20*b20*Y10", "-15,165,-103", [269983, 0, 0, 12549, 0, 0, 0, 0]),
            ("a 1,0,0;b 1,0,0;c 1,0,0;d 1,0,0;e 0,1,0;f 0,1,0;g -1,1,1;h -2,0,1;i -2,-2,1", "a*b*c*d,e*f,g*h*i",
             "-1,7,6", [75488, 0, 0, 0, 0, 0, 0]),
        ):
            source = "".join("vertex {} | GLSM: ({});\n".format(*column.split()) for column in columns.split(";"))
            source += f"srideal [{ideal}];\nambientcohom O({twist});\n"
            with self.subTest(ideal=ideal):
                self.assertEqual(self.dimensions(source), [expected])

    def test_long_directions(self):
        # P^1 bundles over a surface. Going through the values of the two long
        # directions one by one takes about 10**10 steps.
        source = "".join(f"vertex x{i} | GLSM: ({q});\n" for i, q in enumerate((
            "0,1,0,0,1", "1,0,0,0,0", "0,1,0,1,0", "1,-1,1,0,0", "0,1,0,0,0", "1,-1,0,0,0", "0,0,1,0,0",
            "0,0,0,1,0", "0,0,0,0,1")))
        source += "srideal [x0*x8,x0*x4,x2*x4,x2*x7,x8*x7,x5*x1,x3*x6];\nambientcohom O(5,202460,2,125190,134910);\n"
        self.assertEqual(self.dimensions(source), [[228428976815, 0, 0, 0, 0]])

    def test_rounding_of_bounds(self):
        source = self.simplex(1, 2, 2) + "ambientcohom O(5);\nambientcohom O(-10);\n"
        self.assertEqual(self.dimensions(source), [[6, 0, 0], [0, 0, 6]])

    def test_product_cache(self):
        # Files contain all combinations, as in earlier versions.
        surface = (BIN / "dP3.in").read_text().split("ambientcohom O(")[0]
        source = self.power(surface, 2) + "ambientcohom O(-5,-1,-1,-1,2,1,0,0);\n"
        expected = self.compute(source, "--integrated")
        cache = self.input.with_suffix(".in.monoms")
        saved = cache.read_bytes()
        entries = saved.split()
        self.assertEqual(entries[5 + 18], b"%d" % 34**2)
        cached = self.compute(source, "--integrated")
        self.assertIn("Using monomial file", cached.stderr)
        self.assertEqual(cached.stdout, expected.stdout)
        # The last entry is the support with all coordinates in degree four. It
        # has to agree with the lists of the two factors.
        self.assertEqual(entries[-5:-1], [b"%d" % (2**12 - 1), b"1", b"4", b"1"])
        for position, value in ((-2, b"2"), (-3, b"3"), (-5, b"%d" % (2**12 - 2))):
            with self.subTest(position=position):
                changed = entries[:]
                changed[position] = value
                cache.write_bytes(b" ".join(changed))
                result = self.compute(source, "--integrated")
                self.assertNotIn("Using monomial file", result.stderr)
                self.assertEqual(result.stdout, expected.stdout)
                self.assertEqual(cache.read_bytes(), saved)
        # A missing combination
        changed = entries[:-5] + entries[-1:]
        changed[5 + 18] = b"%d" % (34**2 - 1)
        cache.write_bytes(b" ".join(changed))
        self.assertNotIn("Using monomial file", self.compute(source, "--integrated").stderr)
        self.assertEqual(cache.read_bytes(), saved)

    def test_blown_up_surfaces(self):
        # Blow up P^2 at a torus-fixed point after the other. Restricted to the
        # negative support, the polygon of the fan has one component for each
        # arc. More than 16 generators select the calculation with faces.
        cones, squares = [0, 1, 2], {0: 1, 1: 1, 2: 1}
        columns = [[1], [1], [1]]
        for step in (0, 2, 1, 4, 3, 0, 7, 5, 9):
            n = len(columns)
            i, j = cones[step], cones[(step + 1) % n]
            cones.insert(step + 1, n)
            squares[i], squares[j], squares[n] = squares[i] - 1, squares[j] - 1, -1
            for k in range(n):
                columns[k].append(int(k in (i, j)))
            columns.append([0] * len(columns[0]))
            columns[n][-1] = -1
        n = len(columns)
        position = {ray: k for k, ray in enumerate(cones)}
        source = "".join(f"vertex x{k:02d} | GLSM: ({','.join(map(str, q))});\n" for k, q in enumerate(columns))
        pairs = [(i, j) for i in range(n) for j in range(i) if (position[i] - position[j]) % n not in (1, n - 1)]
        source += "srideal [" + ",".join(f"x{i:02d}*x{j:02d}" for i, j in pairs) + "];\n"

        def product(a, b):
            return sum(a[i] * (squares[i] * b[i] + b[cones[position[i] - 1]] + b[cones[(position[i] + 1) % n]])
                       for i in range(n))

        divisors = [[(5 * i * i + 3 * i * k + k * k) % 9 - 4 for i in range(n)] for k in range(12)]
        for a in divisors:
            source += f"ambientcohom O({','.join(str(sum(x * q[j] for x, q in zip(a, columns))) for j in range(n - 2))});\n"
        result = self.compute(source, "--nomonomfile", "--verbose1")
        # All subsets except for the n*(n-1) arcs have a nonzero group.
        self.assertIn(f"{n} coordinates, {len(pairs)} SR generators, ", result.stdout)
        self.assertIn(f"The {2**n - n * (n - 1)} contributing monomials to the 2-dimensional", result.stdout)
        dimensions = self.dimensions(source)
        # Riemann-Roch gives the alternating sum, D(D-K)/2 + 1.
        for a, (h0, h1, h2) in zip(divisors, dimensions):
            self.assertEqual(h0 - h1 + h2, 1 + product(a, [x + 1 for x in a]) // 2)
        self.assertTrue(any(h1 > 1 for h0, h1, h2 in dimensions))

    def test_threads(self):
        source = (BIN / "P31SU7.in").read_text().split("ambientcohom O(")[0]
        for k in range(40):
            source += f"ambientcohom O({','.join(str((k * k + 5 * k * j + j * j * j) % 11 - 5) for j in range(9))});\n"
        for options in (["--integrated"], ["--verbose2"]):
            # Runs of more than a second also print their time.
            expected = self.compute(source, "--nomonomfile", *options).stdout.split("\n\nApplication run took")[0]
            for threads in (1, 2, 7, 256):
                with self.subTest(threads=threads, options=options):
                    result = self.compute(source, "--nomonomfile", *options, f"--threads={threads}")
                    self.assertEqual(result.stdout.split("\n\nApplication run took")[0], expected)

    def test_threads_with_polylib(self):
        # The coefficients require PolyLib, which only one thread can use.
        source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip("abcd", ["1,50000"] * 2 + ["50000,1"] * 2))
        source += "srideal [a*b,c*d];\n"
        degrees = [(a, b) for a in range(-3, 4) for b in range(-3, 4)]
        source += "".join(f"ambientcohom O({a + 50000 * b},{50000 * a + b});\n" for a, b in degrees)
        expected = []
        for a, b in degrees:
            row = [0, 0, 0]
            row[(a < 0) + (b < 0)] = abs((a + 1) * (b + 1))
            expected.append(row)
        result = self.compute(source, "--nomonomfile", "--verbose2", "--threads=8")
        self.assertRegex(result.stdout, r"[1-9]\d* by PolyLib")
        found = re.findall(r"dim H\^i.* = \(([0-9, ]+)\)", result.stdout)
        self.assertEqual([list(map(int, row.split(","))) for row in found], expected)

    def test_threads_after_an_error(self):
        # The product of P^1 and a plane without the point y=z=0 has groups of infinite
        # dimension, except for the first request. The next one decides about the message.
        source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip("xyzuv", ("1,0", "1,0", "1,0", "0,1", "0,1")))
        source += "srideal [y*z,u*v];\nambientcohom O(1,-1);\nambientcohom O(1,-3);\n"
        source += "".join(f"ambientcohom O({d},2);\n" for d in range(2, 40))
        listing = self.invoke(source, "--nomonomfile", "--verbose2").stdout
        for threads in (1, 8):
            result = self.invoke(source, "--nomonomfile", "--integrated", f"--threads={threads}")
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stdout, '{False,"Could not compute the cohomology"}')
            self.assertEqual(result.stderr.count("ERROR:"), 1, result.stderr)
            self.assertIn("ERROR: Infinitely many rational functions with denominator u*v*y*z", result.stderr)
            result = self.invoke(source, "--nomonomfile", "--verbose2", f"--threads={threads}")
            self.assertEqual(result.stdout, listing)

    def test_impossible_ideals(self):
        # These gave wrong numbers before v0.50. The third one is a surface in which the coordinate c does
        # not belong to an edge of the cone of a, b and c.
        for charges, ideal in (("1,0,0 1,0,1 0,1,0 0,1,1", "a*b,c*d"), ("1,0 1,0 0,1 0,1", "a*b"),
                               ("1,0 1,0 0,1 1,1", "a*b*d,c*d"), ("1 1", ""), ("1,0 1,0 1,1 0,1", "a*b")):
            with self.subTest(charges=charges, ideal=ideal):
                source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip("abcd", charges.split()))
                zero = ",".join("0" for _ in charges.split()[0].split(","))
                for request in (f"ambientcohom O({zero});", "cohom Tangent;"):
                    result = self.invoke(source + f"srideal [{ideal}];\n" + request, "--integrated", "--nomonomfile")
                    self.assertEqual((result.returncode, result.stdout), (1, '{False,"Invalid input data"}'))
                    self.assertRegex(result.stderr, "ERROR: The Stanley-Reisner ideal does not belong to a toric variety with these GLSM "
                                                    "charges. The ideal allows the coordinates .* to vanish together.")

    def test_fan_that_is_not_simplicial(self):
        # The rays (+-1,+-1,+-1) and the six faces of a cube. Line bundles are possible there.
        charges = "-1,0,0,1,1 1,0,0,0,0 0,1,0,0,0 -1,0,1,1,0 0,0,1,0,0 -1,1,0,1,0 0,0,0,1,0 0,0,0,0,1"
        source = "".join(f"vertex v{i} | GLSM: ({q});\n" for i, q in enumerate(charges.split()))
        source += "srideal [v0*v7,v1*v6,v2*v5,v3*v4,v0*v3*v5,v0*v3*v6,v0*v5*v6,v1*v2*v4,v1*v2*v7,v1*v4*v7,v2*v4*v7,v3*v5*v6];\n"
        self.assertTrue(self.compute(source + "ambientcohom O(0,0,0,0,0);", "--integrated", "--nomonomfile").stdout.startswith("{True,{{1,0,0,0},"))
        warnings = self.warnings(source + "cohom O(0,0,0,0,0);")
        self.assertRegex(warnings, "^WARNING: The charges and the Stanley-Reisner ideal do not describe a complete simplicial fan. The ideal "
                                   r"allows 4 coordinates to vanish together \(v., v., v., v.\), but the dimension is only 3. The results can be "
                                   "wrong if this is not intended.$")
        note = "This assumes that the ideal belongs to a complete fan, which was not completely checked"
        self.assertEqual(self.bundles(source, "O(0,0,0,0,0)")[0][1:], [["1", "0", "0", "0"], [], note])
        # The same kind of fan in a basis with large charges, for which the test of the ideal has too large numbers
        charges = "-381204,390239,-390662 -283901,289690,-289971 -111453,115015,-115172 -269751,275224,-275490 -14150,14466,-14481 -14150,14466,-14481"
        large = "".join(f"vertex x{i} | GLSM: ({q});\n" for i, q in enumerate(charges.split()))
        large += "srideal [x0*x2,x2*x4*x5,x1*x4*x5,x1*x3];\nambientcohom O(0,0,0);"
        result = subprocess.run([str(EXE), "--integrated", "--in=" + large], capture_output=True, encoding="utf-8", timeout=300)
        self.assertEqual(result.stdout, "{True,{{1,0,0,0},{{0,1*1}}}}")
        self.assertIn("do not describe a complete simplicial fan", result.stderr)
        # Serre duality does not hold for all classes on such a space, so that this is without --checkserre.
        result = subprocess.run([str(EXE), "--integrated", "--in=" + source + "cohom Tangent;"], capture_output=True, encoding="utf-8", timeout=300)
        self.assertIn('{False,"The charges and the Stanley-Reisner ideal do not describe a complete simplicial fan."}', result.stdout)

    def test_verbose_lists(self):
        source = (BIN / "dP3.in").read_text().split("ambientcohom O(")[0] + "ambientcohom O(-5,-1,-1,-1);\n"
        output = self.compute(source, "--nomonomfile", "--verbose3").stdout
        self.assertIn("There are 24 elements in the monomial map", output)
        self.assertRegex(output, r"\n +u1\*u2\*u3 +factor 2\n")
        self.assertRegex(output, r"u1\*u2\*u3 +factor 2 \* 6 rationals = contribution 12  \|  factor 2 \* 0 dual rationals")
        # The numbers in the headings of the short list refer to the full list.
        headings = re.findall(r"H\^\d\(X\) has (\d+) contributing", output)
        self.assertEqual(headings, ["1", "32", "1"] * 2)
        output = self.compute(self.projective_spaces(1, 1) + "ambientcohom O(0,0);\n", "--nomonomfile", "--verbose1").stdout
        self.assertEqual(re.findall(r"H\^\d\(X\) has (\d+) contributing", output), ["1", "2", "1"])

    def test_skewed_charge_basis(self):
        # P^1 x ... x P^1 in a basis whose inverse has entries up to 10**20.
        # Before v0.42 this overflowed in PolyLib.
        rows = [[int(i == j) + 100000 * int(i == j + 1) for i in range(5)] for j in range(5)]
        charges = [",".join(str(row[i]) for row in rows) for i in range(5)]
        source = "".join(f"vertex {v}{i} | GLSM: ({q});\n" for i, q in enumerate(charges) for v in "ab")
        source += "srideal [" + ",".join(f"a{i}*b{i}" for i in range(5)) + "];\n"
        for d in ((0, 0, 0, 0, 0), (3, -4, 0, 1, -2)):
            source += f"ambientcohom O({','.join(str(sum(x * y for x, y in zip(d, row))) for row in rows)});\n"
        self.assertEqual(self.dimensions(source), [[1, 0, 0, 0, 0, 0], [0, 0, 4 * 3 * 2 * 1, 0, 0, 0]])

        # P^2 x P^1 x P^1 x P^1 with the divisor (2,1,0,0) in the usual basis.
        # For the second one, sums in PolyLib wrapped around without a message.
        rows = {"a": "1,-231,587,0", "b": "0,1,0,309", "c": "-597,399,-350438,123291", "d": "-1155,266805,-677985,1"}
        names = ["a0", "a1", "a2", "b0", "b1", "c0", "c1", "d0", "d1"]
        source = "".join(f"vertex {v} | GLSM: ({rows[v[0]]});\n" for v in names)
        source += "srideal [a0*a1*a2,b0*b1,c0*c1,d0*d1];\n"
        source += "ambientcohom O(2,-461,1174,309);\nambientcohom O(-1154,266573,-677398,-308);\n"
        self.assertEqual(self.dimensions(source), [[6 * 2, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0]])

    def test_large_weights(self):
        # The choice of a short basis must not take millions of tiny steps.
        weights = (260095, 687593, 12379, 897703, 736162, 797279, 860473, 428532, 449018, 10412, 911110, 688855, 808433,
                   102987, 259736, 361033, 740626, 984592)
        source = self.simplex(*weights) + "ambientcohom O(-609402);\n" * 100
        self.assertEqual(self.dimensions(source), [[0] * 18] * 100)

    def test_no_integer_solution(self):
        # The first charges are multiples of 5, the class is not. Projection
        # gives up for these numbers, and PolyLib returned nothing.
        source = "".join(f"vertex x{i} | GLSM: ({q});\n" for i, q in enumerate((
            "81835,409175", "57330,286650", "48380,241900", "27950,145340", "-9455,-37208", "-31000,-142217")))
        source += "srideal [x0*x1*x2,x3*x4*x5];\nambientcohom O(-168522,-877698);\n"
        self.assertEqual(self.dimensions(source), [[0] * 5])

    def test_charges_without_unit_pivot(self):
        # Coordinates of charges 6, 10 and 15 have no common divisor, although
        # each pair does. Count the solutions directly.
        source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip("xyz", (6, 10, 15))) + "srideal [x*y*z];\n"

        def solutions(d):
            return sum((d - 15 * z - 10 * y) % 6 == 0 for z in range(d // 15 + 1) for y in range((d - 15 * z) // 10 + 1))

        degrees = range(-80, 61)
        source += "".join(f"ambientcohom O({d});\n" for d in degrees)
        self.assertEqual(self.dimensions(source), [[solutions(d), 0, solutions(-31 - d)] for d in degrees])
        # All charges are even, so that odd degrees have no solution at all.
        source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip("xyz", (4, 6, 10))) + "srideal [x*y*z];\n"
        source += "ambientcohom O(7);\nambientcohom O(-27);\nambientcohom O(24);\n"
        self.assertEqual(self.dimensions(source), [[0, 0, 0], [0, 0, 0], [5, 0, 0]])

    def test_bounds_after_rounding(self):
        # Rounding bounds of the exponents to integers makes the rule for
        # redundant inequalities drop one that is needed in this fivefold. The
        # supports then seemed to have infinitely many rational functions.
        columns = ("1,1,1,1,0,1", "1,0,0,0,0,1", "1,1,0,0,0,0", "1,0,1,0,0,0", "1,0,0,1,1,1", "1,0,0,0,0,0",
                   "0,-1,0,1,1,1", "0,0,-1,1,0,0", "0,0,0,-1,1,0", "0,0,0,0,-1,0", "0,0,0,0,0,-1")
        source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip("abcdefghijk", columns))
        source += "srideal [a*c,a*d,c*h,c*i,c*j,c*k,d*i,d*j,d*k,h*k,i*k,a*h*j,b*f*i,b*f*j,e*g*i,f*j*k,a*b*e*g,"
        source += "a*e*g*h,b*d*e*f*g,b*e*f*g*h];\nambientcohom O(-2,-1,2,1,5,6);\n"
        self.assertEqual(self.dimensions(source), [[0, 11, 779, 80, 0, 0]])

    def test_infinite_counts(self):
        # The ideal of a plane without its second coordinate.
        source = "vertex x | GLSM: (1);\nvertex y | GLSM: (1);\nvertex z | GLSM: (1);\nsrideal [x*z, y];\nambientcohom O(2);\n"
        result = self.invoke(source, "--integrated", "--nomonomfile")
        self.assertEqual(result.returncode, 1)
        self.assertIn("ERROR: Infinitely many rational functions with denominator ", result.stderr)
        self.assertIn("is your input geometry valid?", result.stderr)

    def test_projective_plane_large_counts(self):
        source = (BIN / "CP2.in").read_text().split("ambientcohom O(")[0]
        # The second number does not fit in 32 bits.
        for d in (65535, 100000):
            with self.subTest(degree=d):
                result = self.compute(source + f"ambientcohom O({d});\n", "--integrated")
                self.assertIn("{%d,0,0}" % ((d + 1) * (d + 2) // 2), result.stdout)

    def test_dependent_charges(self):
        # An assertion in PolyLib used to abort the program for the second case.
        for q in ("1, 1", "1, 0"):
            with self.subTest(charges=q):
                result = self.invoke(f"""
vertex a = (1, 0) | GLSM: ({q});
vertex b = (0, 1) | GLSM: ({q});
vertex c = (-1, 0) | GLSM: ({q});
vertex d = (0, -1) | GLSM: ({q});
srideal [a*c, b*d];
ambientcohom O(0,0);
""", "--integrated", "--nomonomfile")
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn("ERROR: The GLSM charges are linearly dependent.", result.stderr)
                self.assertEqual(result.stdout, '{False,"Invalid input data"}')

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

    def test_hints_for_syntax_errors(self):
        # Characters from a copied text can look like the right ones: a minus sign, a space and a semicolon.
        for line in (f"ambientcohom O({chr(0x2212)}2);", f"cohom{chr(0xa0)}Tangent;", f"ambientcohom O(1){chr(0x37e)}"):
            result = self.invoke(self.PLANE + line, "--integrated", "--nomonomfile")
            self.assertEqual(result.returncode, 1)
            self.assertIn("The marked character is not plain ASCII.", result.stderr)
        semicolon = "Probably the ; before this command is missing."
        for text in (self.PLANE + "subvariety [(3)]\ncohom Tangent;", self.PLANE.replace(";", "", 1) + "ambientcohom O(1);"):
            result = self.invoke(text, "--integrated", "--nomonomfile")
            self.assertEqual(result.returncode, 1)
            self.assertIn(semicolon, result.stderr)
        for text in (self.PLANE + "cohom Tangent Tangent;", self.PLANE + "cohoms Tangent;"):
            stderr = self.invoke(text, "--integrated", "--nomonomfile").stderr
            self.assertNotIn(semicolon, stderr)
            self.assertNotIn("ASCII", stderr)
        self.assertEqual(self.dimensions(self.PLANE + "ambientcohom O(+2);"), [[6, 0, 0]])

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
        for name, low, high in (("maxverts", 2, 64), ("maxsrgens", 1, 63), ("maxcohoms", 1, 1024),
                                ("threads", 1, 256)):
            for limit in (low, high):
                self.compute(source, "--nomonomfile", f"--{name}={limit}")
            # A prefix of most of these values or its lowest 32 bits would be a valid limit.
            for limit in (low - 1, high + 1, f"{low}.5", f"{low}x", f"{low} ", f" {low}", f"-{low}", "", "x",
                          2**32 + low, 2**64 + low, 10**30):
                with self.subTest(option=name, value=limit):
                    result = self.invoke(source, "--nomonomfile", f"--{name}={limit}")
                    self.assertEqual(result.returncode, 1)
                    self.assertIn(f"Invalid value '{limit}' in --{name} option, must be {low}..{high}",
                                  result.stderr)

    def test_help(self):
        for options, status in ((["--help"], 0), (["-?"], 0), (["--integrated", "--help"], 0), ([], 1)):
            result = subprocess.run([str(EXE), *options], capture_output=True, text=True)
            self.assertEqual(result.returncode, status, options)
            self.assertIn("--threads=N", result.stderr)

    PLANE = "vertex x | GLSM: (1); vertex y | GLSM: (1); vertex z | GLSM: (1); srideal [x*y*z];\n"

    def run_file(self, contents, *options):
        self.input.write_bytes(contents if isinstance(contents, bytes) else contents.encode())
        return subprocess.run([str(EXE), "--integrated", "--nomonomfile", *options], cwd=self.input.parent, capture_output=True,
                              encoding="utf-8", timeout=300)

    def test_kinds_of_input_files(self):
        first, second = "{{3,0,0},{{0,1*1}}}", "{{6,0,0},{{0,1*1}}}"
        text = self.PLANE + "ambientcohom O(1);\n"
        for contents, options, expected in (
            (b"\xef\xbb\xbf" + text.encode(), [], [first]),
            # Comments end at each kind of line break.
            (self.PLANE + "% one\rambientcohom O(1); % two\r\n% three\nambientcohom O(2);", [], [first, second]),
            (text, ["--in=% comment\nambientcohom O(2); % comment"], [first, second]),
            (text + "\n" * 9997, [], [first]),
        ):
            with self.subTest(contents=contents[:100], options=options):
                result = self.run_file(contents, *options, self.input.name)
                self.assertEqual(result.stdout, "{True," + ",".join(expected) + "}", result.stderr)
        for contents, options, message in (
            (text.encode("utf-16"), [], "is in the format UTF-16"),
            (text.encode() + b"\0\nambientcohom O(2);\n", [], "contains zero bytes"),
            (text + "\n" * 9998, [], "has 10000 lines or more"),
            # The appended text is not a part of the last word.
            (self.PLANE + "cohom Tangent", ["--in=ambientcohom O(1);"], "Syntax error in input file, command no. 5:\nambientcohom O("),
            (self.PLANE + "picardgen H\nambientcohom O(1);", [], "Syntax error in input file, command no. 5:"),
        ):
            with self.subTest(message=message):
                result = self.run_file(contents, *options, self.input.name)
                self.assertEqual((result.returncode, result.stdout), (1, '{False,"Invalid input data"}'))
                self.assertIn(message, result.stderr)

    @unittest.skipUnless(Path("/dev/stdin").exists(), "needs a file name for the standard input")
    def test_input_from_a_pipe(self):
        # The pipe can only be read once.
        for comment in ("", "% long comment\n" * 5000):
            result = subprocess.run([str(EXE), "--integrated", "--nomonomfile", "/dev/stdin"], capture_output=True, encoding="utf-8",
                                    input=self.PLANE + comment + "ambientcohom O(1);\n", timeout=300)
            self.assertEqual(result.stdout, "{True,{{3,0,0},{{0,1*1}}}}", result.stderr)

    def test_names_of_input_files(self):
        text = self.PLANE + "ambientcohom O(1);"
        # A missing file is an error even if the option --in contains everything.
        for arguments, message in ((["--in=" + text, "other"], "Could not open file 'other' or 'other.in'."),
                                   (["--in=" + text, "-integrated"], "Could not open file '-integrated'"),
                                   (["-checkserre", self.input.name], "Command line argument 3 ('-checkserre') could not be recognized."),
                                   ([self.input.name, "--checkserre"], "The input file 'case.in' has to be the last argument"),
                                   ([], "No input file specified.")):
            with self.subTest(arguments=arguments):
                result = self.run_file(text, *arguments)
                self.assertEqual((result.returncode, result.stdout), (1, '{False,"Invalid command line parameters"}'))
                self.assertIn(message, result.stderr)
        # A comment does not start inside of a string.
        result = self.run_file(text, '--in=monomialfile "a%20b.monoms"; % comment', self.input.name)
        self.assertEqual(result.stdout, "{True,{{3,0,0},{{0,1*1}}}}")
        # A directory has the name without '.in'.
        self.input.with_name("case").mkdir()
        self.assertEqual(self.run_file(text, "case").stdout, "{True,{{3,0,0},{{0,1*1}}}}")

    @unittest.skipUnless(Path("/dev/full").exists(), "needs a full device")
    def test_failed_output(self):
        with open("/dev/full", "wb") as full:
            result = subprocess.run([str(EXE), "--nomonomfile", str(BIN / "CP2.in")], stdout=full, stderr=subprocess.PIPE, encoding="utf-8",
                                    timeout=300)
        self.assertEqual(result.returncode, 1)
        self.assertIn("ERROR: Could not write the results to the standard output.", result.stderr)

    def test_messages(self):
        # Error messages that no other test needs. Each text follows a complete geometry.
        line = "vertex a | GLSM: (1); vertex b | GLSM: (1); srideal [a*b];"
        product = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abcd", ("1,0", "1,0", "0,1", "0,1"))) + "srideal [a*b,c*d];"
        points = "".join(f"vertex p{i} | GLSM: (1);" for i in range(64))
        for text, options, message in (
            ("vertex a | PIC: H | PIC: H | GLSM: (1);", [], "Double usage of the identifier PIC."),
            ("vertex a = (1,0);", [], "The coordinate 'a' has no GLSM charges."),
            ("vertex x_1 | GLSM: (1);", [], "The name 'x' is followed by '_'. The names of coordinates consist of letters and digits."),
            ("vertex a | GLSM: ();", [], "Syntax error in input file, command no. 1:"),
            ("vertex a | GLSM: (1); vertex b | GLSM: (1,1);", [], "Unequal number of GLSM charges: 2 instead of 1."),
            (line + "ambientcohom O(1,2);", [], "Unequal number of GLSM charges: 2 instead of 1."),
            ("vertex a | GLSM: (2000000);", [], "The charge value 2000000 is out of allowed range -1048576..1048576."),
            (self.PLANE + "monad [(1),(1),(-2000000)],[(2)],0;", [], "The charge value -2000000 is out of allowed range"),
            (line.replace("a*b", "*".join("a" * 64)), [], "Only a product of up to 63 coordinates is supported"),
            (self.PLANE + "monad [(1),(1),(1)],[(2)],2; cohom Monad;", [], "The rank 3-1-2 of the monad bundle is not positive."),
            (self.PLANE + "monad [(1),(1),(1)],[],-1; cohom Monad;", [], "The number of trivial line bundles in the monad is negative."),
            (self.PLANE + "action 0 (1,1,1);", [], "The order 0 of the action is out of the allowed range 1..10000."),
            (self.PLANE + "action 2 (0,0,1); action 3 (0,1); equivariantcohom O(1);", [],
             "The first list of action no. 2 has 2 numbers, but there are 3 coordinates."),
            (self.PLANE + "action 3 (0,1,2), (1); equivariantcohom O(1);", [],
             "The second list of action no. 1 has 1 numbers, but there are 0 equations."),
            (self.PLANE + "action 101 (0,1,2); action 100 (0,1,2); equivariantcohom O(1);", [], "At most 10000 characters"),
            (self.PLANE + "equivariantcohom O(1);", [], "The command 'equivariantcohom' needs an 'action' command"),
            (self.PLANE + "cohom EndMonad;", [], "The bundle 'EndMonad' needs a 'monad' command."),
            (self.PLANE + "subvariety [(1),(1),(1)]; cohom O(1);", [], "The subvariety has more equations than the dimension"),
            (self.PLANE + "cohom Lambda10Tangent;", [], "Unknown bundle 'Lambda10Tangent'."),
            (self.PLANE + "cohom tangent;", [], "Unknown bundle 'tangent'. The names are O, HodgeDiamond, "),
            (line + "monomialfile on; ambientcohom O(1);", [], "Could not recognize option 'on'."),
            (line + "srideal [a*b];", [], "Multiple 'srideal' commands are forbidden."),
            (line + "monomialfile off; monomialfile off;", [], "Multiple 'monomialfile' commands are forbidden."),
            (points, [], "only up to 63 vertices are supported"),
            (self.PLANE + "ambientcohom O(1);", ["--maxverts=2"], "Maximum allowed number of 2 coordinates exceeded."),
            (product + "ambientcohom O(1,1);", ["--maxsrgens=1"], "Maximum allowed number of 1 SR generators exceeded."),
        ):
            with self.subTest(text=text[-80:]):
                result = self.invoke(text, "--integrated", *options)
                self.assertEqual((result.returncode, result.stdout), (1, '{False,"Invalid input data"}'))
                self.assertIn("ERROR: ", result.stderr)
                self.assertIn(message, result.stderr)
        # The result does not depend on this file.
        result = self.compute(line + 'monomialfile "missing/x.monoms"; ambientcohom O(1);', "--integrated")
        self.assertEqual(result.stdout, "{True,{{2,0},{{0,1*1}}}}")
        self.assertIn("ERROR: Could not open the monomial file 'missing/x.monoms' for writing.", result.stderr)
        output = self.compute(line + "ambientcohom O(1);", "--showbits", "--verbose6", "--showtime").stdout
        self.assertRegex(output, r"coord  1:    a  \|    1     \|    01")
        self.assertIn("Application run took", output)

    def test_large_charges_of_a_product(self):
        # The projection does not work for these charges, and the actions need PolyLib then.
        source = "".join(f"vertex x{i} | GLSM: ({q});" for i, q in enumerate(("1,50000", "1,50000", "50000,1", "50000,1")))
        source += "srideal [x0*x1,x2*x3];"
        self.assertEqual(self.characters(source + "action 3 (0,1,0,2); equivariantcohom O(100003,150002);"), [[4, 0, 0]] * 3)
        self.assertRegex(self.warnings(source + "cohom O(0,0);"), "^$|because the numbers are too large")
        error = "Arithmetic overflow: the GLSM charges are too large to count the monomials for O(0,0) on the ambient space."
        output = self.invoke(source + "action 3 (0,1,0,2); action 2 (0,1,1,1); equivariantcohom O(0,0);", "--integrated", leaks=True).stdout
        self.assertEqual(output.count(error), 6, output)

    def test_failed_calculations_keep_the_range(self):
        # The numbers for the maps are too large, but those for the exact sequences are not.
        source = self.projective_spaces(10) + f"monad [(-300),{','.join(['(1)'] * 14)}],[(300)],0;\n"
        before, after = self.bundles(source, "Monad", "Monad generic")
        self.assertEqual(after[:3], before)
        self.assertRegex(after[3], "a line bundle with a cohomology group of dimension .* The limit is 50000.")
        for source, request, note in (
            (self.projective_spaces(4) + "subvariety [(40)];\n", "EndTangent", "a line bundle with a cohomology group of dimension 135751"),
            (self.projective_spaces(2) + f"monad [{','.join(['(1)'] * 230)}],[(5)],0;\n", "EndMonad", "The bundle has too many parts"),
        ):
            with self.subTest(request=request):
                self.assertIn(note, self.bundles(source, request + " generic")[0][3])

    def test_monad_with_too_many_entries_for_the_check(self):
        # The program does not know the numbers of polynomials for so many pairs of charges.
        source = self.projective_spaces(*[1] * 6) + "subvariety [(1,1,1,1,1,1),(2,1,1,1,1,1),(1,2,1,1,1,1),(1,1,2,1,1,1),(1,1,1,2,1,1)];\n"
        source += "monad [%s],[%s],0;\n" % (",".join(f"({i},0,0,0,0,0)" for i in range(60)), ",".join(f"(30,{j},1,1,1,1)" for j in range(56)))
        line, monad = self.bundles(source, "O(1,1,1,1,1,1)", "Monad")
        self.assertEqual(line[1], ["63", "1172"])
        self.assertEqual(monad[3], "This assumes that the bundle exists, which was not completely checked")

    def test_different_names_of_a_bundle(self):
        # Bott's formula, and three names of the same bundle on a hypersurface of dimension four
        for name in ("Cotangent", "Lambda1Cotangent"):
            results = self.bundles(self.projective_spaces(4), name + "(1)", name + "(5)")
            self.assertEqual([x[1] for x in results], [["0"] * 5, ["224", "0", "0", "0", "0"]])
        for name in ("Cotangent(-1)", "Lambda1Cotangent(-1)", "Lambda3Tangent"):
            result, = self.bundles(self.projective_spaces(5) + "subvariety [(7)];", name)
            self.assertEqual(result[1], ["0", "0", "0", "1666", "0"], name)
        for name in ("Tangent(0,1)", "Lambda1Tangent(0,1)"):
            result, = self.bundles(self.projective_spaces(2, 2) + "subvariety [(3,0),(0,4)];", name)
            self.assertEqual(result[1], ["4", "8", "4"], name)

    def test_twists_of_a_monad(self):
        # A twist shows that beta*alpha is not zero for any maps here, also if there is no request for it.
        for source in (self.projective_spaces(2) + "monad [(0),(0),(0),(2)],[(1)],1;\n",
                       self.projective_spaces(4) + "subvariety [(5)];\nmonad [(-1),(-1),(0),(1),(1)],[(0)],1;\n"):
            self.assertRegex(self.bundles(source, "Monad")[0][1][1], "The exact sequences have no solution.")
        # This one is the sum of a kernel and a cokernel.
        result, = self.bundles(self.projective_spaces(2) + "monad [(0),(0),(0),(1),(1),(1)],[(1)],1;\n", "Monad")
        self.assertEqual(result[3], "This assumes that the bundle exists, which was not completely checked")

    def test_results_do_not_depend_on_other_requests(self):
        source = self.projective_spaces(4) + f"subvariety [(5)];\nmonad [{','.join(['(0)'] * 28)}],[{','.join(['(4)'] * 25)}],0;\n"
        alone, together = self.bundles(source, "Monad"), self.bundles(source, "Monad", "O(40)")
        self.assertEqual(alone[0][1], ["0", "1722", "0", "28"])
        self.assertEqual(alone[0], together[0])

    def test_more_relations_keep_better_ranges(self):
        # The second calculation with more relations has larger numbers here, which are not useful.
        source = self.projective_spaces(3, 1) + "subvariety [(4,2)];\nmonad [%s,%s],[(2,-1),(2,-1)],2;\n" % (
            ",".join(["(2,0)"] * 12), ",".join(["(2,-1)"] * 16))
        result, = self.bundles(source, "DualMonad(-3,4)")
        self.assertEqual(result[1:3], [["0", "a1", "a2", "-4456-a1+a2"], [["a1", "0", "448"], ["a2", "4456", "5648"]]])

    def test_checks_of_a_monad_that_overflow(self):
        # With 400 and 1200 instead, the check finds that there is no such bundle.
        source = self.projective_spaces(1, 1, 1, 1, 1)
        source += "monad [" + ",".join(["(500,500,500,500,500)"] * 6) + "],[(1500,1500,1500,1500,1500)],1;\n"
        self.assertRegex(self.bundles(source, "Monad")[0][1][1], "The exact sequences have no solution.")
        self.assertRegex(self.warnings(source + "cohom Monad;"), "did not check the exterior powers of the monad, because the .* too large.")
        self.assertRegex(self.bundles(source.replace("1500", "1200").replace("500", "400"), "Monad")[0][1][1], "The Euler characteristic of its exterior power 4 would")

    def test_simple_bundles(self):
        # The tangent bundle of a product is not simple, which only the calculation notices.
        source = self.projective_spaces(1, 1)
        results = self.bundles(source, "EndTangent simple", "EndTangent simple generic", "EndTangent generic")
        self.assertEqual(results[0][1:], [["1", "5", "0"], [], "This assumes that the bundle is simple, which was not completely checked"])
        self.assertEqual(results[1][1], ["False", "The bundle is not simple."])
        self.assertEqual(results[2][1], ["2", "6", "0"])
        # The sequences exclude it for this bundle, but the calculation for general maps is not possible.
        source = self.projective_spaces(1, 3) + "subvariety [(2,4)];\n"
        results = self.bundles(source + "monad [(-1,1),(-1,1),(-1,1),(-1,1),(-1,1),(0,0),(3,6)],[(-1,4)],0;\n", "EndMonad simple", "EndMonad simple generic")
        self.assertEqual([x[1] for x in results], [["False", "The bundle is not simple."]] * 2)
        result, = self.bundles(source + "monad [(-1,1),(-1,1),(0,0),(0,0)],[(-1,4)],0;\n", "EndMonad simple generic")
        self.assertEqual(result[3].count("This assumes that the bundle exists"), 1)
        # Nothing is assumed for a line bundle.
        self.assertEqual(self.bundles(self.projective_spaces(2) + "subvariety [(3)];", "EndTangent simple")[0], ["EndTangent", ["1", "1"], []])
        source = self.projective_spaces(4) + "subvariety [(5)];\n"
        self.assertEqual(self.bundles(source, "EndTangent simple generic")[0], ["EndTangent", ["1", "224", "224", "1"], [], self.GENERAL])

    def test_orbifolds(self):
        def geometry(*charges):
            return "".join(f"vertex x{i} | GLSM: ({q});" for i, q in enumerate(charges)) + f"srideal [{'*'.join(f'x{i}' for i in range(len(charges)))}];"

        # A curve of genus two through the singular point has h^1(T) = 3 as a variety and 4 as an orbifold.
        curve = geometry(1, 1, 2) + "subvariety [(5)];"
        note = "This is an orbifold with a group that fixes a divisor"
        self.assertEqual(self.bundles(curve, "Tangent")[0][1:], [["0", "4"], [], note])
        self.assertIn("S contains a divisor of such points at x0=x1=0", self.warnings(curve + "cohom Tangent;"))
        # The whole surface S consists of singular points of the ambient space, but it is a usual plane.
        plane = geometry(1, 2, 2, 2) + "subvariety [(1)];"
        self.assertEqual(self.bundles(plane, "Tangent")[0][1:], [["8", "0", "0"], []])
        self.assertEqual(self.warnings(plane + "cohom Tangent;"), "")

    def test_integrated_reply_to_invalid_options(self):
        # Other programs may read the reply without checking the exit code.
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

    def characters(self, source):
        output = self.invoke(source, "--integrated")
        output = getattr(output, "stdout", output)
        return [[int(x) for x in row.split(",")] for row in re.findall(r'character [\d,]+",\{([\d,]+)\}', output)]

    def test_equivariant_line_bundles(self):
        dp3 = "".join("vertex u%d | GLSM: (%s);" % (i + 1, q) for i, q in enumerate(
            ("1,0,0,1", "1,0,1,0", "1,1,0,0", "0,0,0,1", "0,0,1,0", "0,1,0,0")))
        dp3 += "srideal [u1*u2,u1*u3,u1*u4,u2*u3,u2*u5,u3*u6,u4*u5,u4*u6,u5*u6];"
        self.assertEqual(self.characters(dp3 + "action 3 (0,1,0,0,0,1); equivariantcohom O(-5,-1,-1,-1);"),
                         [[0, 4, 0]] * 3)
        # The weights are in the order of the vertices, not of their names.
        plane = "vertex z | GLSM: (1); vertex x10 | GLSM: (1); vertex x2 | GLSM: (1); srideal [z*x10*x2];"
        self.assertEqual(self.characters(plane + "action 4 (1,0,0); equivariantcohom O(2);"),
                         [[3, 0, 0], [2, 0, 0], [1, 0, 0], [0, 0, 0]])
        # The second cubic is x^2*y + y^2*z + z^2*x and not invariant.
        plane += "subvariety [(3)]; action 3 (0,1,2)%s; equivariantcohom O(3);"
        self.assertEqual(self.characters(plane % ""), [[3, 0]] * 3)
        self.assertEqual(self.characters(plane % ", (1)"), [[4, 0], [2, 0], [3, 0]])

    def warnings(self, source):
        # Warnings must not change the output for other programs.
        result = self.compute(source, "--integrated", "--nomonomfile")
        self.assertRegex(result.stdout, r"^\{True,.*\}$")
        return " ".join(line for line in result.stderr.splitlines() if line.startswith("WARNING"))

    def test_geometry_warnings(self):
        surface = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abxy", ("1,0", "1,0", "0,1", "-1,1")))
        surface += "srideal [a*b,x*y];"
        product = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abxyz", ("1,0", "1,0", "0,1", "0,1", "0,1")))
        product += "srideal [a*b,x*y*z];"
        plane = self.simplex(1, 1, 1)
        threefold = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abxyz", ("1,0", "1,0", "-2,1", "-2,1", "0,1")))
        threefold += "srideal [a*b,x*y*z];"
        fibration = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("xyzstuv", (
            "0,0,2", "0,0,3", "-2,-14,1", "0,1,0", "0,1,0", "1,0,0", "1,12,0")))
        fibration += "srideal [x*y*z,s*t,u*v];subvariety [(0,0,6)];"
        su7 = (BIN / "P31SU7.in").read_text().split("ambientcohom O(")[0] + "subvariety [(0,6,0,2,1,1,1,1,1)];"
        for source, expected in (
                (self.simplex(1, 1, 1, 1, 1) + "subvariety [(5)]; cohom HodgeDiamond;", None),
                # All equations vanish at some curves, but S is smooth.
                (su7 + "cohom Tangent;", None),
                # All of these contain the curve y=0, which does not meet the rest.
                (surface + "subvariety [(-1,2)]; cohom Tangent;", None),
                (surface + "subvariety [(-2,2)]; cohom Tangent;", "S is singular at y=0 for all"),
                (surface + "subvariety [(-2,2)]; cohom O(0,0);", "S is singular at y=0 .* The results for line bundles and monads are"),
                (surface + "subvariety [(-1,1),(-1,2)]; cohom O(0,0);", "is not a complete intersection .* at y=0 "),
                (product + "subvariety [(1,0),(1,0)]; cohom O(0,0);", "S is empty"),
                (product + "subvariety [(1,1),(1,1)]; cohom Tangent;", None),
                (fibration + "cohom Tangent;", "S is singular at u=x=y=0"),
                (self.simplex(1, 1, 2, 2, 2) + "subvariety [(8)]; cohom Tangent;", "is singular at x00=x01=0, and S contains"),
                # Two equations contain the curve, and only combinations of them are singular there.
                (threefold + "subvariety [(-1,1)]; cohom Tangent;", None),
                (threefold + "subvariety [(-1,1),(-1,1)]; cohom Tangent;", "S is singular at x=y=0 for all"),
                (self.simplex(1, 1, 1, 1, 4) + "subvariety [(8)]; cohom Tangent;", None),
                (self.simplex(1, 1, 2) + "cohom Tangent;", r"The ambient space is singular at x00=x01=0\. "),
                (self.simplex(2, 2, 3) + "cohom O(0);", "orbifold with a group that fixes all points at x02=0"),
                # Only the monomials with the characters of an equation count.
                (plane + "subvariety [(3)]; action 2 (0,0,1); equivariantcohom Tangent;", None),
                (plane + "subvariety [(3)]; action 2 (0,0,1), (1); equivariantcohom Tangent;",
                 "S is singular at x02=0 for all equations with these charges and characters"),
        ):
            with self.subTest(source=source[-120:]):
                warnings = self.warnings(source)
                if expected:
                    self.assertRegex(warnings, expected)
                    self.assertEqual(warnings.count("WARNING"), 1, warnings)
                else:
                    self.assertEqual(warnings, "")

        # The surface y=0 satisfies both equations.
        result = self.compute(surface + "subvariety [(-1,1),(-1,2)]; cohom O(0,0);", "--integrated", "--nomonomfile")
        self.assertIn('{"O(0,0)",{False,"The equations do not define a complete intersection."}}', result.stdout)

        # There is no such polynomial. Only the requests that need it fail.
        error = "There is no polynomial with the charges and characters of an equation of the subvariety: O(3)."
        results = self.bundles(plane + "subvariety [(3)]; action 5 (0,0,0), (1); equivariantcohom O(1); cohom O(1);")
        self.assertEqual([x[1] for x in results], [["False", error]] * 5 + [["3", "0"]])
        output = self.compute(product + "subvariety [(1,-1)]; ambientcohom O(1,1); cohom Tangent;", "--integrated", "--nomonomfile").stdout
        error = "There is no polynomial with the charges of an equation of the subvariety: O(1,-1)."
        self.assertEqual(output, '{True,{{6,0,0,0},{{0,1*1}}},{"Tangent",{False,"%s"}}}' % error)

        # Both conics with this character contain the line x02=0, but general ones meet in four points.
        source = plane + "subvariety [(2),(2)]; action 2 (0,0,1), (1,1); monad [(1),(1)],[],0; equivariantcohom O(1);"
        error = "The equations do not define a complete intersection."
        self.assertEqual([x[1] for x in self.bundles(source, "O(1)", "Monad")], [["False", error]] * 2 + [["4"], ["8"]])
        # General equations have no common zero here, which needs a warning of its own.
        source = product + "subvariety [(1,0),(1,0)]; action 2 (0,1,0,0,0), (1,1); cohom O(0,0); equivariantcohom O(0,0);"
        self.assertRegex(self.warnings(source), "(?s)is not a complete intersection .* S is empty")

        # The general cubic is smooth, but the one with this character is not.
        source = plane + "subvariety [(3)]; action 2 (0,0,1), (1); cohom Tangent; equivariantcohom Tangent;"
        output = self.compute(source, "--integrated", "--nomonomfile").stdout
        error = '{False,"S is singular for all equations with these charges and characters."}'
        self.assertEqual(output, '{True,{"Tangent",{1,1},{}},{"Tangent, character 0",%s},{"Tangent, character 1",%s}}' % (error, error))

    def test_list_of_bundle_requests(self):
        source = self.simplex(1, 1, 1, 1, 1) + "subvariety [(2),(3)]; monad [(1),(1)], [(2)], 0; action 5 (0,1,2,3,4), (0,1);"
        source += "cohom Monad(1) generic; cohom EndTangent simple; equivariantcohom O(-1);"
        output = self.compute(source, "--verbose1", "--nomonomfile", "--maxcohoms=7").stdout
        self.assertNotIn("ambient space sheaf", output)
        self.assertIn("""
    Equations of the subvariety S:  (2), (3)
    Monad:  [(1), (1)], [(2)], 0
    Action of order 5:  (0,1,2,3,4), (0,1)
    Number of requests on S:  3
        cohom Monad x O(1) generic
        cohom EndTangent simple
        equivariantcohom O(-1)
""", output)
        result = self.invoke(source, "--maxcohoms=2")
        self.assertEqual(result.returncode, 1)
        self.assertIn("Maximum allowed number of 2 requested cohomologies exceeded.", result.stderr)

    def test_geometry_with_many_cones(self):
        # The first two spaces have 63 maximal cones, the third one has 2**31.
        self.assertEqual(self.warnings(self.simplex(*[1] * 63) + "subvariety [(5)]; cohom O(0);"), "")
        for equation in ("", "subvariety [(2)];"):
            warnings = self.warnings(self.simplex(1, 1, *[2] * 61) + equation + "cohom O(0);")
            self.assertIn("The ambient space is singular at x00=x01=0", warnings)
            self.assertNotIn("did not completely check", warnings)
        source = "".join(f"vertex x{i} | GLSM: ({','.join(str(int(j == i // 2)) for j in range(31))});" for i in range(62))
        source += "srideal [" + ",".join(f"x{2 * j}*x{2 * j + 1}" for j in range(31)) + "];"
        source += f"subvariety [({','.join('2' * 31)})]; cohom O({','.join('0' * 31)});"
        self.assertIn("did not completely check that S is a complete intersection, because there are too many cones",
                      self.warnings(source))

    def bundle_dimensions(self, source):
        output = self.compute(source, "--integrated", "--nomonomfile").stdout
        return [list(map(int, row.split(","))) for row in re.findall(r'",\{([\d,]+)\},\{\}\}', output)]

    def test_exterior_powers(self):
        # By Bott's formula on the projective space, where L^2 T = L^1 T* x O(4)
        source = self.simplex(1, 1, 1, 1) + "".join(f"cohom Lambda{p}Tangent;" for p in range(5))
        self.assertEqual(self.bundle_dimensions(source + "cohom Lambda2Tangent(-4);"),
                         [[1, 0, 0, 0], [15, 0, 0, 0], [45, 0, 0, 0], [35, 0, 0, 0], [0, 0, 0, 0], [0, 1, 0, 0]])
        # L^2 T = T* on a Calabi-Yau threefold
        source = self.simplex(1, 1, 1, 1, 1) + "subvariety [(5)]; cohom Lambda2Tangent;"
        self.assertEqual(self.bundle_dimensions(source), [[0, 1, 101, 0]])
        # The sequences for L^3 T* x O(1) fix an unknown of T x O(1).
        source = self.simplex(1, 1, 1, 1, 1, 1) + "subvariety [(6)]; cohom Lambda1Tangent(1); cohom Lambda3Cotangent(1);"
        self.assertEqual(self.bundle_dimensions(source), [[0, 666, 0, 0, 0]] * 2)
        # L^2 V = V* and L^3 V = O for a bundle of rank three with a trivial determinant
        source = "".join(f"vertex x{i} | GLSM: ({q});" for i, q in enumerate(("1,3", "0,1", "0,1", "0,1", "0,1", "1,0", "0,1")))
        source += "srideal [x0*x5,x1*x2*x3*x4*x6]; subvariety [(1,4),(1,4)];"
        source += "monad [(1,0),(0,1),(0,1),(0,1),(0,2)], [(1,5)], 1;"
        output = self.compute(source + "cohom Lambda2Monad; cohom DualMonad; cohom Lambda2Monad(1,0); cohom DualMonad(1,0);"
                              "cohom Lambda3Monad; cohom O(0,0);", "--integrated", "--nomonomfile").stdout
        output = output.replace(',"This assumes that the bundle exists, which was not completely checked"', "")
        values = re.findall(r'",(\{.*?\},\{.*?\})\}(?:,\{"|\}$)', output)
        self.assertEqual(len(values), 6, output)
        self.assertEqual(values[::2], values[1::2])

    def bundles(self, source, *requests):
        """The name, the dimensions, the ranges and the note, if there is one, for each request."""
        source += "".join(f"cohom {request};\n" for request in requests)
        output = self.compute(source, "--nomonomfile", "--integrated").stdout
        output = re.sub(r'"[^"]*"|[{}]|[^{},"]+', lambda x: {"{": "[", "}": "]"}.get(x[0], '"%s"' % x[0].strip('"')), output)
        return json.loads(output)[1:]

    GENERAL = "for general equations, computed with random coefficients modulo two primes"

    def test_general_equations(self):
        # The exact sequences leave these numbers open.
        quintic = self.projective_spaces(4) + "subvariety [(5)];\n"
        bicubic = self.projective_spaces(2, 2) + "subvariety [(3,3)];\n"
        schoen = self.projective_spaces(2, 2, 1) + "subvariety [(3,0,1),(0,3,1)];\n"
        for source, request, expected in (
            (quintic, "EndTangent", "1,224,224,1"),
            (self.projective_spaces(5) + "subvariety [(2),(4)];\n", "EndTangent", "1,190,190,1"),
            (bicubic, "EndTangent", "1,176,176,1"),
            (schoen, "HodgeDiamond", "1,0,0,1;0,19,19,0;0,19,19,0;1,0,0,1"),
            (schoen, "Lambda2Cotangent", "0,19,19,0"),
            # A product of an elliptic curve and a K3 surface with 90 deformations
            # of its tangent bundle T. The endomorphisms of O + T are O + 2 T + End T.
            (self.projective_spaces(2, 3) + "subvariety [(3,0),(0,4)];\n", "EndTangent",
             f"2,{1 + 2 * 20 + 90 + 1},{1 + 2 * 20 + 90 + 1},2"),
            # The Hodge numbers of the product of P1, P2 and an elliptic curve
            (self.projective_spaces(1, 2, 2) + "subvariety [(0,0,3)];\n", "Lambda2Cotangent", "0,2,4,2,0"),
            # The tangent bundle of an abelian surface is trivial.
            (self.projective_spaces(2, 2) + "subvariety [(3,0),(0,3)];\n", "EndTangent", "4,8,4"),
        ):
            with self.subTest(source=source, request=request):
                before, after = self.bundles(source, request, request + " generic")
                self.assertEqual(before[2][0][0], "a1")
                rows = [row.split(",") for row in expected.split(";")]
                self.assertEqual(after, [request, rows if len(rows) > 1 else rows[0], [], self.GENERAL])
        # Both words can follow in any order. The sequences are enough for the first bundle.
        self.assertEqual(self.bundles(quintic, "Tangent generic", "EndTangent simple generic", "EndTangent generic simple"),
                         [["Tangent", ["0", "101", "1", "0"], []]] +
                         [["EndTangent", ["1", "224", "224", "1"], [], self.GENERAL]] * 2)
        output = self.compute(quintic + "cohom EndTangent generic;", "--nomonomfile").stdout
        self.assertIn("dim H^i(S; EndTangent) = (1, 224, 224, 1)\n        for general equations, computed", output)

    def test_hodge_diamond_of_points(self):
        # The involution fixes two of the six points and exchanges the others.
        source = self.projective_spaces(2) + "subvariety [(2),(3)]; action 2 (0,0,1), (0,1);\n"
        results = self.bundles(source + "equivariantcohom HodgeDiamond;", "HodgeDiamond", "Tangent")
        self.assertEqual([x[1] for x in results], [[["4"]], [["2"]], [["6"]], ["0"]])
        output = self.compute(source + "cohom HodgeDiamond;", "--nomonomfile").stdout
        self.assertIn("    HodgeDiamond, h^{p,0}, h^{p,1}, ... for p = 0, 1, ...\n        6\n        Euler characteristic 6\n", output)

    def test_general_equations_on_a_fourfold(self):
        columns = ("3,3,3,3,0", "2,2,2,2,0", "1,0,0,0,0", "0,0,1,0,0", "0,0,0,1,0", "0,1,0,0,0", "0,1,1,0,0",
                   "0,0,1,0,1", "0,0,1,0,0", "0,-1,-1,1,-1", "0,0,0,0,1")
        source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip("abcdefghijk", columns))
        source += "srideal [c*j,e*j,h*k,a*b*c,d*g*i,d*h*i,d*i*j,e*f*g,e*f*k,a*b*f*g];\n"
        source += "subvariety [(6,6,6,6,0),(0,0,2,1,1)];\n"
        self.assertEqual(self.bundles(source, "EndTangent generic"),
                         [["EndTangent", ["1", "3139", "20", "3139", "1"], [], self.GENERAL]])

    def test_general_equations_without_smooth_solution(self):
        # The variable e divides all polynomials of degree (-1,3) in the first
        # space, and e^3 is the only one of degree (-3,3) in the second one.
        error = "S is singular for all equations with these charges."
        for columns, ideal, equations, request in (
            ("1,0;1,0;1,0;0,1;-3,1", "a*b*c,d*e", "(-1,3)", "Cotangent(0,1)"),
            ("1,0;1,0;0,1;0,1;-1,1", "a*b,c*d*e", "(-3,3),(0,1)", "EndTangent"),
            # The variable d divides the equation, but the numbers fit those of a K3 surface.
            ("1,0,0;1,0,0;0,1,0;-3,1,0;0,0,1;0,0,1", "a*b,c*d,e*f", "(-1,2,2)", "EndTangent"),
            # At a=c=0, the only derivative that is not zero is a linear form in b and d.
            ("2;4;1;4", "a*b*c*d", "(6)", "EndTangent"),
        ):
            source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip("abcdef", columns.split(";")))
            source += f"srideal [{ideal}];\nsubvariety [{equations}];\n"
            with self.subTest(equations=equations):
                for result in self.bundles(source, request, request + " generic"):
                    self.assertEqual(result[1], ["False", error])
                if equations == "(-1,3)":
                    # Line bundles only need a complete intersection. The equation is a multiple of e,
                    # and the product of e and the classes 1/(d^4*e) is zero.
                    self.assertEqual(self.bundles(source, "O(4,-2) generic")[0][1], ["6", "3", "18"])

    def test_general_maps(self):
        plane = self.projective_spaces(2)
        note = self.GENERAL.replace("equations", "equations and maps")
        # The cokernel of O -> 3 O(1) is the tangent bundle T. The kernel of the
        # map 3 O(1) -> O(2) is T x O(-1).
        for monad, twist in (("[(1),(1),(1)],[],1", 0), ("[(1),(1),(1)],[(2)],0", 1)):
            with self.subTest(monad=monad):
                self.assertEqual(self.bundles(plane + f"monad {monad};\n", f"Monad({twist}) generic", "EndMonad generic"),
                                 [["Monad x O(1)" if twist else "Monad", ["8", "0", "0"], []],
                                  ["EndMonad", ["1", "0", "0"], [], note]])
        # A sum of line bundles needs no maps, even if the equation has a base locus.
        source = "".join(f"vertex {v} | GLSM: ({q});\n" for v, q in zip("abcde", ("1,0", "1,0", "1,0", "0,1", "-3,1")))
        source += "srideal [a*b*c,d*e];\nsubvariety [(-1,1)];\nmonad [(-1,0),(2,-1),(1,-1),(0,-1)],[],0;\n"
        self.assertEqual(self.bundles(source, "EndMonad generic")[0][0], "EndMonad")
        self.assertEqual(self.bundles(plane, "EndTangent generic"),
                         [["EndTangent", ["1", "0", "0"], [], "computed modulo two primes"]])
        # The products of the two maps have to vanish.
        result = self.invoke(plane + "monad [(1),(1),(1),(1)],[(2)],1; cohom Monad generic;", "--nomonomfile")
        self.assertEqual(result.returncode, 1)
        self.assertIn("ERROR: The word 'generic' is only available for monads with r = 0 or an empty second list.", result.stderr)

    def test_general_maps_without_a_bundle(self):
        # The only entry of the map is a linear form in the coordinates of P1,
        # which vanishes somewhere on S.
        source = self.projective_spaces(1, 2) + "subvariety [(0,2)];\n"
        source += "monad [(2,1),(1,1),(0,2),(1,2),(2,0)],[(3,0)],0;\n"
        error = "There is no bundle for the charges of the monad. No map %s has the full rank everywhere on S."
        for result in self.bundles(source, "Lambda3DualMonad(2,2)", "Lambda3DualMonad(2,2) generic", "Monad"):
            self.assertEqual(result[1], ["False", error % "to the line bundles of the second list"])
        self.assertEqual(self.bundles(source, "O(0,0)")[0][1], ["1", "0", "0"])

        lines = self.projective_spaces(1, 1)
        plane = self.projective_spaces(2)
        blowup = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abcde", ("1,0", "1,0", "1,0", "0,1", "-3,1")))
        blowup += "srideal [a*b*c,d*e];"
        columns = ("1,0,0", "1,0,0", "0,1,0", "0,1,0", "0,0,1", "-3,0,1")
        threefold = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abcdef", columns)) + "srideal [a*b,c*d,e*f];"
        for source, request, expected in (
            # One map is enough to exclude a bundle, whatever the other one is.
            (plane + "monad [(1),(1),(5),(5)],[(3)],1;", "DualMonad", "to the line bundles of the second list"),
            # The two sections of O(1,0) and O(0,1) vanish at a point of P1 x P1.
            (lines + "monad [(1,0),(0,1)],[],1;", "Monad", "from O^1"),
            # Both forms in the same coordinates have no common zero.
            (lines + "monad [(1,0),(1,0)],[],1;", "Monad", None),
            # Two columns with different charges are linearly dependent at some points.
            (plane + "monad [(0),(0),(0)],[(1),(2)],0;", "DualMonad", "to the line bundles of the second list"),
            # The equation is e times a linear form. Only the surface e=0 contains points where both forms vanish.
            (blowup + "subvariety [(-2,1)]; monad [(1,0),(3,0)],[],1;", "Monad", "from O^1"),
            # Two rows vanish at f=0, and the others are linear forms in a and b, whose determinant has zeros.
            (threefold + "monad [(-2,0,1),(-6,0,2),(1,0,0),(1,0,0)],[],2;", "EndMonad generic", "from O^2"),
            # A line meets the point where both forms vanish, or not.
            (plane + "subvariety [(1)]; monad [(0),(0)],[(1)],0;", "Monad", None),
        ):
            with self.subTest(source=source[-60:]):
                result = self.bundles(source, request)[0]
                if expected:
                    self.assertEqual(result[1], ["False", error % expected])
                else:
                    self.assertNotEqual(result[1][0], "False")

    def test_sequences_without_a_bundle(self):
        # On the line, the kernel of O^2 + O(2) -> O(1) is O(-1) + O(2), and each of its sections vanishes
        # at some point. In the second case, S consists of two lines, and O + O(3) -> O(2) has zeros on both.
        # Only the sequences for the dual have no solution, but this concerns all requests.
        for source in (self.projective_spaces(1) + "monad [(0),(0),(2)],[(1)],1;\n",
                       self.projective_spaces(1, 1) + "subvariety [(0,2)]; monad [(0,1),(3,1)],[(2,1)],0;\n"):
            for request in ("Monad", "DualMonad", "EndMonad"):
                self.assertRegex(self.bundles(source, request)[0][1][1], "^The exact sequences have no solution")

    def test_general_maps_that_are_not_polynomials(self):
        # O(-1,3) has two sections on S, but there is no polynomial of this degree.
        # With them h^0 of the bundle is 0, without them it is 2.
        source = self.projective_spaces(1, 2) + "subvariety [(2,3)];\nmonad [(1,0),(0,1),(0,1),(0,1)],[(0,3)],0;\n"
        before, after = self.bundles(source, "Monad", "Monad generic")
        self.assertEqual(before, ["Monad", ["a1", "a1", "0"], [["a1", "0", "11"]]])
        self.assertEqual(after[:3], before)
        self.assertIn("not polynomials in the coordinates", after[3])
        self.assertEqual(self.warnings(source + "cohom Monad;"), "")
        # All polynomials vanish at the points of S with y=0, but other sections do not have to.
        source = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abxy", ("1,0", "1,0", "0,1", "-1,1")))
        source += "srideal [a*b,x*y]; subvariety [(2,1)]; monad [(0,0)],[],0;"
        source = source.replace("[(0,0)],[]", "[(0,0),(0,0)],[(-1,1)]")
        self.assertRegex(self.warnings(source + "cohom Monad;"),
                         "No map to the line bundles of the second list with polynomials as entries has the full rank everywhere on S")
        self.assertEqual(self.bundles(source, "Monad generic")[0][3],
                         "This assumes that the bundle exists, which was not completely checked")

    def test_powers_of_the_tangent_bundle_for_general_equations(self):
        # On P1 x P2 x E with an elliptic curve E, T is a sum A + B + O, where A has
        # 3 and B has 8 sections. L^2 B has 10, A x B has 24 and A x L^2 B has 30.
        source = self.projective_spaces(1, 2, 2) + "subvariety [(0,0,3)];\n"
        self.assertEqual([x[1] for x in self.bundles(source, *(f"Lambda{p}Tangent generic" for p in (1, 2, 3)))],
                         [[str(n), str(n), "0", "0", "0"] for n in (3 + 8 + 1, 24 + 3 + 10 + 8, 30 + 24 + 10)])

    def test_unchecked_geometry_for_general_equations(self):
        # The charges only have to be a basis of some lattice. This is a usual quartic.
        source = self.simplex(2, 2, 2, 2) + "subvariety [(8)];\n"
        self.assertEqual(self.bundles(source, "EndTangent generic")[0], ["EndTangent", ["1", "90", "1"], [], self.GENERAL])
        self.assertEqual(self.warnings(source + "cohom Cotangent;"), "")
        # The double curve e=0, with a factor of two in the charges
        source = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abce", ("2,0", "2,0", "0,2", "-4,2")))
        self.assertEqual(self.bundles(source + "srideal [a*b,c*e]; subvariety [(-8,4)];\n", "HodgeDiamond")[0][1],
                         ["False", "S is singular for all equations with these charges."])
        # There are too many monomials for the check. With fewer of them, S would also be singular.
        source = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abce", ("1,0", "1,0", "0,1", "-3,1")))
        note = "This assumes that S is a smooth complete intersection, which was not completely checked"
        results = self.bundles(source + "srideal [a*b,c*e]; subvariety [(-1,4000)];\n", "HodgeDiamond", "O(0,0)")
        self.assertEqual([x[3] for x in results], [note, note.replace("smooth ", "")])
        # The program does not check maps to so many different line bundles.
        source = self.projective_spaces(1, 1) + "monad [%s],[%s],0;\n" % (
            ",".join(f"(0,{i})" for i in range(36)), ",".join(f"(1,{i})" for i in range(40, 73)))
        note = "This assumes that the bundle exists, which was not completely checked"
        results = self.bundles(source, "DualMonad", "DualMonad generic")
        self.assertEqual(results, [["DualMonad", ["1", "595", "0"], [], note]] * 2)
        self.assertIn("did not check that the map to the line bundles of the second list can have the full rank everywhere on S, "
                      "because there are too many different charges.", self.warnings(source + "cohom DualMonad;"))
        # The invariant cubics are singular, but other cubics are not.
        source = self.projective_spaces(2) + "subvariety [(3)]; action 2 (0,0,1), (1);\nequivariantcohom Tangent generic;\n"
        results = self.bundles(source, "Tangent generic")
        self.assertEqual([x[1] for x in results],
                         [["False", "S is singular for all equations with these charges and characters."]] * 2 + [["1", "1"]])

    def test_ranges_do_not_exclude_each_other(self):
        # On this cubic surface, the dimension h^2 = a2 - a1 - 12 is not negative, so that a2 is at least 12.
        source = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abcde", ("1,0", "1,0", "1,0", "0,1", "1,1")))
        source += "srideal [a*b*c,d*e]; subvariety [(3,1)];\n"
        self.assertEqual(self.bundles(source, "Tangent(0,2)")[0][1:],
                         [["a1", "a2", "-12-a1+a2"], [["a1", "0", "23"], ["a2", "12", "36"]]])

    def test_numbers_beyond_64_bits_in_single_places(self):
        # Every Hodge number of this curve fits in 64 bits, but the Euler characteristic does not.
        source = "".join(f"vertex {v} | GLSM: ({q});" for v, q in zip("abxyz", ("1,0", "1,0", "0,1", "0,1", "-6,1")))
        source += "srideal [a*b,x*y*z]; subvariety [(0,971000),(0,971000)]; cohom HodgeDiamond; cohom O(0,2);"
        output = self.compute(source, "--nomonomfile", "--hideinput").stdout
        self.assertIn("        1  5492985066113000001\n        5492985066113000001  1\n        Euler characteristic exceeds the 64-bit range", output)
        self.assertIn("dim H^i(S; O(0,2)) = (30, 5492973752021000030)", output)
        # The determinant of this bundle is O(2147483647), whose dual with --checkserre does not fit in 32 bits.
        source = self.projective_spaces(1) + f"monad [{'(1048576),' * 2047}(1048575)],[],0;\n"
        sections = 2047 * 1023 * (2**21 + 1) + 2047 * 2**21
        self.assertEqual([x[1] for x in self.bundles(source, "O(1)", "Lambda2Monad")], [["2", "0"], [str(sections), "0"]])
        # Five polynomials have a common zero, although there are too many of them for 64 bits.
        source = self.projective_spaces(1, 1, 1, 1, 1)
        source += "monad [" + ",".join(["(-4000,-4000,-4000,-4000,-4000)"] * 5) + "],[(4000,4000,4000,4000,4000)],0;\n"
        self.assertRegex(self.bundles(source, "Monad")[0][1][1], "No map to the line bundles of the second list has the full rank")

    def test_ranges_after_an_overflow(self):
        # The numbers in the simplex method are too large here. The sequences alone give an upper bound.
        source = self.projective_spaces(3, 6) + "subvariety [(1,0),(1,0),(0,1),(0,1)];\n"
        before, after = self.bundles(source, "Lambda4Cotangent(-4,5)", "Lambda4Cotangent(-4,5) generic")
        self.assertEqual(before[1], ["a1", "a2", "a3", "a4", "-123-a1+a2-a3+a4", "0"])
        self.assertTrue(all(0 <= int(low) <= int(value) <= int(high) < 10**9 for value, (_, low, high) in zip("0 123 0 0".split(), before[2])))
        self.assertEqual(after[1], ["0", "123", "0", "0", "0", "0"])

    def test_overflow_only_stops_one_request(self):
        source = self.projective_spaces(4) + f"subvariety [(5)];\nmonad [{','.join(['(1)'] * 3000)}],[(2)],0;\n"
        results = self.bundles(source, "Monad", "Lambda9DualMonad", "Tangent")
        self.assertEqual(results[0][1:], [["a1", "-14985+a1", "0", "0"], [["a1", "14985", "15000"]]])
        self.assertRegex(results[1][1][1], "^Arithmetic overflow: ")
        self.assertEqual(results[2][1], ["0", "101", "1", "0"])
        # The first Chern number of the bundle does not fit in 32 bits.
        source = self.projective_spaces(4) + f"subvariety [(5)];\nmonad [{','.join(['(1000000)'] * 3000)}],[],0;\n"
        results = self.bundles(source, "Monad", "Tangent")
        self.assertEqual(results[0][1], ["False", "Arithmetic overflow: the charges are too large."])
        self.assertEqual(results[1][1], ["0", "101", "1", "0"])
        # The first bundle has more than 2^64 sections.
        results = self.bundles(self.projective_spaces(34), "O(34)", "O(1)", "Tangent(-1)")
        self.assertEqual([x[1] for x in results], [
            ["False", "Arithmetic overflow: the dimensions for O(34) on the ambient space are too large."],
            ["35"] + ["0"] * 34, ["35"] + ["0"] * 34])

    def test_relations_that_need_too_much(self):
        # Lambda^2 V* is dual to Lambda^(n-2) V*, whose numbers do not fit in 64 bits.
        source = self.projective_spaces(4) + f"subvariety [(5)];\nmonad [{','.join(['(1)'] * 60)}],[(5)],1;\n"
        self.assertEqual(self.bundles(source, "Lambda2DualMonad")[0][1], ["0", "a1", "a2", "14950-a1+a2"])
        source = self.projective_spaces(2) + f"monad [{','.join(['(0)'] * 100)}],[],0;\n"
        self.assertEqual(self.bundles(source, "Lambda2DualMonad")[0][1], ["4950", "0", "0"])

    def test_tangent_bundle_of_higher_rank(self):
        # T = Lambda^3 T* x det T fixes these dimensions. The Jacobian ring gives the same.
        source = self.projective_spaces(5) + "subvariety [(5)];\n"
        results = self.bundles(source, "Tangent", "Lambda1Tangent", "Tangent(1)", "Cotangent(-1)")
        self.assertEqual([x[1:] for x in results], [[["0", "216", "0", "0", "0"], []]] * 2 +
                         [[["0", "336", "0", "0", "0"], []], [["0", "0", "0", "216", "0"], []]])

    def test_monad_with_many_different_charges(self):
        # The test of the exterior power would need millions of line bundles and more than 6 GB of
        # memory. The request itself only needs a few hundred.
        first = [(i * i % 31, i ** 3 % 29, 7 * i % 23, i) for i in range(60)]
        second = [(31 + i ** 3 % 37, 30 + i * i % 41, 25 + 11 * i % 43, 61 + i) for i in range(56)]
        source = self.projective_spaces(1, 1, 1, 1) + f"monad {first},{second},0;\n"
        euler = sum(math.prod(x + 1 for x in charges) for charges in first) - sum(math.prod(x + 1 for x in charges) for charges in second)
        self.assertEqual(self.bundles(source, "Monad")[0][1], ["a1", f"{-euler}+a1", "0", "0", "0"])
        self.assertIn("did not check the exterior powers of the monad", self.warnings(source + "cohom Monad;"))

    def test_messages_for_bundle_statements(self):
        source = self.projective_spaces(1, 1)
        for text, message in (
            ("subvariety [(1,1)]; subvariety [(1,1)];", "Multiple 'subvariety' commands are forbidden."),
            ("monad [(1,1)],[],0; monad [(1,1)],[],0;", "Multiple 'monad' commands are forbidden."),
            ("subvariety [];", "The list of equations is empty."),
            ("monad [],[(1,1)],0;", "The first list of the monad is empty."),
            ("subvariety [(1,1),(1)];", "Unequal number of GLSM charges: 1 instead of 2."),
            ("monad [(1,1),(1,1,2)],[],0;", "Unequal number of GLSM charges: 3 instead of 2."),
            ("cohom Tangent(1);", "Unequal number of GLSM charges: 1 instead of 2."),
        ):
            with self.subTest(text=text):
                result = self.invoke(source + text + "cohom O(0,0);", "--nomonomfile")
                self.assertEqual(result.returncode, 1)
                self.assertIn("ERROR: " + message, result.stderr)

    def test_general_equations_with_action(self):
        # The numbers for the characters add up to those without the action.
        for source, action, request, total in (
            (self.projective_spaces(4) + "subvariety [(5)];", "5 (0,1,2,3,4)", "EndTangent", [1, 224, 224, 1]),
            (self.projective_spaces(2, 2, 1) + "subvariety [(3,0,1),(0,3,1)];", "3 (0,1,2,0,1,2,0,0)", "Cotangent", [0, 19, 19, 0]),
        ):
            rows = self.characters(source + f"action {action}; equivariantcohom {request} generic;")
            self.assertEqual(len(rows), int(action[0]))
            self.assertEqual([sum(column) for column in zip(*rows)], total)

    def test_limits_for_general_equations(self):
        # The ranges remain if the matrices are too large.
        source = self.projective_spaces(7) + "subvariety [(8)];\n"
        before, after = self.bundles(source, "Lambda3Cotangent(1)", "Lambda3Cotangent(1) generic")
        self.assertIn("a1", before[1])
        note = "The calculation for general equations needs matrices with more than 50000 rows."
        self.assertEqual(after, before + [note])

    def test_supplied_bundles(self):
        note = '"This assumes that the bundle exists, which was not completely checked"'
        for name, expected in (
            ("Quintic", '{{0,0,0,0,0},{}},{{15,0,0,0,0},{{0,1*1}}},{"O(2)",{15,0,0,0},{}},{"Tangent",{0,101,1,0},{}},'
                        '{"HodgeDiamond",{{1,0,0,1},{0,1,101,0},{0,101,1,0},{1,0,0,1}},{}}'),
            ("WCP111113", '{"O(2,8)",{487,0,0,0},{}},{"Tangent",{0,86,2,0},{}},{"Monad",{0,101,1,0},{},%s},'
                          '{"DualMonad",{0,1,101,0},{},%s},{"EndMonad",{a1,a2,a2,a1},{{a1,1,41},{a2,238,540}},%s}' % ((note,) * 3)),
            ("Fourfold", '{"HodgeDiamond",{{1,0,0,0,1},{0,5,0,1115,0},{0,0,4524,0,0},{0,1115,0,5,0},{1,0,0,0,1}},{}}'),
        ):
            with self.subTest(name=name):
                result = self.compute((BIN / f"{name}.in").read_text(), "--integrated")
                self.assertEqual(result.stdout, "{True," + expected + "}")
                self.assertNotIn("WARNING", result.stderr)

    def test_manual_commands(self):
        # In the source of the manual, a word marks complete inputs, parts of the supplied
        # inputs, commands and their output. The line breaks of the manual do not matter.
        def join(text):
            return "".join(text.split())

        commands = 0
        for chapter in ("native", "koszul", "mathematics"):
            text = (HERE.parent / "manual" / f"{chapter}.typ").read_text(encoding="utf-8")
            source = excerpt = output = ""
            for kind, block in re.findall(r"^```(input|excerpt|run|output)\n(.*?)^```$", text, re.M | re.S):
                with self.subTest(chapter=chapter, block=block):
                    if kind == "input":
                        source = block
                        output = ""
                    elif kind == "excerpt":
                        excerpt = block
                    elif kind == "run":
                        *options, name = shlex.split(block)[1:]
                        path = BIN / Path(name).name if name.startswith("examples/") else HERE / name
                        contents = path.read_text() if path.exists() else source
                        self.assertIn(join(excerpt), join(re.sub("%.*", "", contents)))
                        excerpt = ""
                        result = self.compute(contents, *options)
                        output = result.stdout + result.stderr
                        commands += 1
                    else:
                        if not output:
                            result = self.compute(source)
                            output = result.stdout + result.stderr
                        # A number at the end of the block has to be complete.
                        self.assertRegex(join(output), re.escape(join(block)) + r"(?!\d)")
        self.assertGreater(commands, 15)

    def test_visual_studio_project(self):
        root = HERE.parent
        project = root / "projects" / "msvc17" / "cohomCalg.vcxproj"
        sources = sorted(path.name for path in (root / "source").iterdir() if path.suffix in (".cpp", ".h") and path.name != "resource.h")
        for path in (project, project.with_name(project.name + ".filters")):
            listed = re.findall(r'<Cl(?:Compile|Include) Include="\.\.\\\.\.\\source\\([^"\\]+)"', path.read_text(encoding="utf-8-sig"))
            self.assertEqual(sorted(name for name in listed if name != "resource.h"), sources)

    def test_words_behind_a_bundle(self):
        source = self.projective_spaces(4) + "subvariety [(5)];\n"
        for request in ("Tangent simple", "Tangent generic generic", "EndTangent simple simple", "EndTangent general"):
            with self.subTest(request=request):
                result = self.invoke(source + f"cohom {request};\n", "--nomonomfile", "--integrated")
                self.assertEqual(result.stdout, '{False,"Invalid input data"}')
                self.assertIn("ERROR: Syntax error in input file, command no. 8", result.stderr)

        # This curve has two components, so that each line bundle has two independent endomorphisms.
        source = self.projective_spaces(1, 2) + "subvariety [(2,0),(0,3)];\n"
        results = self.bundles(source, "EndTangent", "EndTangent simple")
        self.assertEqual([x[1] for x in results], [["2", "2"], ["False", "The bundle is not simple."]])

    def test_input_without_request(self):
        result = self.invoke(self.projective_spaces(4) + "subvariety [(5)];", "--nomonomfile", "--integrated")
        self.assertEqual(result.stdout, '{False,"Invalid input data"}')
        self.assertIn("ERROR: No request (ambientcohom, cohom or equivariantcohom) is specified in the input file.", result.stderr)

    def test_monad_without_request(self):
        # The program used to stop because the monad was tested without its line bundles.
        source = self.projective_spaces(4) + "subvariety [(5)];\nmonad [(1),(1),(1),(4)],[(7)],0;\n"
        self.assertEqual(self.bundles(source, "Tangent"), [["Tangent", ["0", "101", "1", "0"], []]])


if __name__ == "__main__":
    unittest.main()
