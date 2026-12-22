# cohomCalg
[![Build and release](https://github.com/BenjaminJurke/cohomCalg/actions/workflows/build.yml/badge.svg?branch=master)](https://github.com/BenjaminJurke/cohomCalg/actions/workflows/build.yml)
[![GitHub release](https://img.shields.io/github/release/BenjaminJurke/cohomCalg.svg)](https://github.com/BenjaminJurke/cohomCalg/releases) [![GitHub issues](https://img.shields.io/github/issues/BenjaminJurke/cohomCalg.svg)](https://github.com/BenjaminJurke/cohomCalg/issues) [![GitHub license](https://img.shields.io/badge/license-GPL%203-lightgrey.svg)](https://raw.githubusercontent.com/BenjaminJurke/cohomCalg/master/LICENSE)

> ![cohomCalg logo with Koszul extension](https://raw.githubusercontent.com/BenjaminJurke/cohomCalg/master/cohomCalg_koszul_logo.png)  
> A software package for computation of sheaf cohomologies  
> for line bundles on toric varieties  
> and for bundles on complete intersections.

**Authors:** [Ralph Blumenhagen](http://wwwth.mpp.mpg.de/members/blumenha/), [Benjamin Jurke](https://benjaminjurke.com), Thorsten Rahn, Helmut Roschy

# Download and run

Starting with v0.33, you can download standalone executables and example inputs from [GitHub Releases](https://github.com/BenjaminJurke/cohomCalg/releases). Extract the archive for your system and open a terminal in the extracted `cohomcalg` directory.

| Platform | Latest release | Run the projective plane example |
| --- | --- | --- |
| Linux x64 (Intel or AMD) | [cohomcalg-linux-x64.tar.gz](https://github.com/BenjaminJurke/cohomCalg/releases/latest/download/cohomcalg-linux-x64.tar.gz) | `./cohomcalg examples/CP2.in` |
| Linux ARM64 (AArch64) | [cohomcalg-linux-arm64.tar.gz](https://github.com/BenjaminJurke/cohomCalg/releases/latest/download/cohomcalg-linux-arm64.tar.gz) | `./cohomcalg examples/CP2.in` |
| Linux RISC-V (RV64GC) | [cohomcalg-linux-riscv64.tar.gz](https://github.com/BenjaminJurke/cohomCalg/releases/latest/download/cohomcalg-linux-riscv64.tar.gz) | `./cohomcalg examples/CP2.in` |
| macOS 11 or later (Apple silicon) | [cohomcalg-macos-arm64.tar.gz](https://github.com/BenjaminJurke/cohomCalg/releases/latest/download/cohomcalg-macos-arm64.tar.gz) | `./cohomcalg examples/CP2.in` |
| macOS 11 or later (Intel) | [cohomcalg-macos-x64.tar.gz](https://github.com/BenjaminJurke/cohomCalg/releases/latest/download/cohomcalg-macos-x64.tar.gz) | `./cohomcalg examples/CP2.in` |
| Windows x64 | [cohomcalg-windows-x64.zip](https://github.com/BenjaminJurke/cohomCalg/releases/latest/download/cohomcalg-windows-x64.zip) | `.\cohomcalg.exe examples\CP2.in` |

The first result for the trivial line bundle `O(0)` should be `(1, 0, 0)`. To run a different calculation, pass the path to your own input file. You can move the executable on its own. The Linux builds link statically with musl. The Windows build uses only system DLLs included with Windows 10 and 11. The RISC-V and macOS builds are available starting with v0.42.

The macOS builds use only system libraries. They are not signed by a registered Apple developer, so macOS may block a copy downloaded with a browser. In this case, run `xattr -d com.apple.quarantine cohomcalg` once in the extracted directory.

To verify a download, save [SHA256SUMS](https://github.com/BenjaminJurke/cohomCalg/releases/latest/download/SHA256SUMS) alongside the archive. On Linux, run `sha256sum --check --ignore-missing SHA256SUMS`. On macOS, compare the output of `shasum -a 256` for the archive with its entry in `SHA256SUMS`. In PowerShell, compare the output of `Get-FileHash .\cohomcalg-windows-x64.zip -Algorithm SHA256` with the corresponding entry in `SHA256SUMS`.

# Bundles on complete intersections

Starting with v0.50, the program also computes the cohomology of line bundles, the tangent bundle, its exterior powers and endomorphisms, Hodge numbers and monad bundles on complete intersections in toric varieties. Mathematica is not required. These statements in [Quintic.in](bin/Quintic.in) describe the quintic threefold in the projective space of dimension four.

```text
subvariety [( 5 )];
cohom Tangent;           % (0, 101, 1, 0)
cohom HodgeDiamond;      % h^{1,1} = 1 and h^{2,1} = 101
```

The examples [WCP111113.in](bin/WCP111113.in) and [Fourfold.in](bin/Fourfold.in) contain a monad bundle and a Calabi–Yau fourfold. If the exact sequences do not determine a dimension, the program prints its range. With the word `generic`, as in `cohom EndTangent generic;`, it computes the dimension for general equations. The [manual](#documentation) describes all statements, the assumptions and the warnings about the geometry.

# How the solver works

The [SU(8) example](bin/P31SU8.in) has 39 Stanley–Reisner generators and 549,755,813,888 subsets of them. Versions before v0.40 visited all of these subsets. Version 0.40 adopted the algorithm developed for the WebAssembly version of cohomCalg. Version 0.42 extends it to larger fans, products and degrees.

1. **Split the ideal.** Generators that share no coordinates belong to independent parts, for instance the factors of a product. Each part is calculated on its own, and the Künneth formula combines the results only where a request needs them. The product of four dP₃ surfaces has 1,336,336 supports with nonzero multiplicities. The solver stores 34 for each factor.
2. **Tabulate the unions.** Each new generator is joined to every union of the previous ones. For SU(8), 45,760 steps give 3,734 and 2 supports in two parts, which combine to 7,468. The table keeps the alternating number of subsets with the same union.
3. **Compute every multiplicity.** For a negative support, the [secondary cohomology code](source/secondarycohom.cpp) restricts the fan to those vertices. Its reduced homology in degree `i-1` gives the multiplicity in degree `i`. The alternating sum from the table checks the result. The solver uses the equivalent generator complex from v0.33 for every support where it is smaller.
4. **Skip empty supports.** If a support admits no monomial of the requested degree, the [lattice counter](source/lattice.cpp) finds out which of its signs are responsible. Every other support with the same signs in these places is skipped. For the trivial bundle on the SU(8) fan, the solver looks at 38 of 4,472 supports.
5. **Count the monomials.** The counter solves the charge equations over the integers once per divisor. It projects inequalities and counts integer solutions as it restores the variables. The last two coordinates have a closed formula, and repeated partial counts are looked up. PolyLib handles cases that exceed the counter's arithmetic or size limits.

On an x64 workstation, 300 requests on the SU(8) fan took 8.3 seconds with v0.41 and 0.08 seconds with v0.42. For large batches, `--threads=N` computes up to `N` requests at the same time. The default is one.

To time the full calculation in an extracted Linux release, run `./cohomcalg --nomonomfile --showtime examples/P31SU8.in`. The expected dimensions are `(1, 0, 0, 0, 0, 0)`. Use `--verbose1` to see the numbers for each part or `--verbose2` for the supports counted by each method. Existing `.monoms` files from v0.33 and later remain compatible.

The SU(8) fan also illustrates the v0.33 correction. Of its 4,472 supports with nonzero multiplicities, 168 contribute in two degrees. Append these two line bundle requests to `P31SU8.in` to see equal and unequal multiplicities in the [regression suite](tests/regression.py).

```text
ambientcohom O(-1,0,2,-1,0,1,-1,0,1,0);       % (0, 1, 1, 0, 0, 0)
ambientcohom O(4,0,-2,1,1,-2,1,0,0,-1);       % (15, 2, 1, 0, 0, 0)
```

The program accepts divisor classes without checking the Cartier condition. On the ordinary SU(8) toric variety with the supplied grading, the second charge, the sum of charges 3–6 and the sum of charges 3–10 must all be even for a line bundle. The manual derives this test and also covers the two earlier examples with odd second charge as divisorial sheaves.

# Project history

The algorithm for the computation of sheaf cohomologies for line bundles on toric varieties presented in [arXiv:1003.5217 [hep-th]](http://arxiv.org/abs/1003.5217) *"Cohomology of Line Bundles: A Computational Algorithm"* has been implemented in a convenient and high-performance C/C++ application called **cohomCalg**. The **cohomCalg Koszul** extension by Thorsten Rahn, a [notebook for Mathematica](old/cohomCalg%20Koszul%20extension%20v0.3.nb), added hypersurfaces and complete intersections, following the material presented in [arXiv:1010.3717 [hep-th]](http://arxiv.org/abs/1010.3717). Since v0.50 the program computes these itself. The notebook is kept in `old/`, needs Mathematica and is no longer developed. The manual of v0.42 on [GitHub Releases](https://github.com/BenjaminJurke/cohomCalg/releases) documents it.

About three months after the initial conjecture's preprint release, a proof of the algorithm was presented in [arXiv:1006.2392 [hep-th]](http://arxiv.org/abs/1006.2392), which also clarifies much of the underlying mathematical structures. At the same time an independent proof was developed in [arXiv:1006.0780 [math.AG]](http://arxiv.org/abs/1006.0780) - published in fact a few days earlier - which utilized alternative methods. 

The [full background story](https://benjaminjurke.com/academia-and-research/cohomcalg/) can be found here along with some simple examples.

# Documentation

Look for **`cohomcalg-manual.pdf`** alongside the platform archives on [GitHub Releases](https://github.com/BenjaminJurke/cohomCalg/releases), or get the `cohomcalg-manual` artifact from a successful [workflow run](https://github.com/BenjaminJurke/cohomCalg/actions/workflows/build.yml). The illustrated manual covers input and output, bundles on complete intersections, the mathematics and changes since v0.32. The test suite runs its commands for bundles together with the [example inputs](bin/).

The [Typst manual](manual/manual.typ) is the maintained edition. The [2017 PDF](manual.pdf) and [LaTeX source](manual/latex_source/) document v0.32.

For technical support or related questions, [email us](mailto:mail@benjaminjurke.com?subject=cohomCalg).

# Building from source

The repository includes [PolyLib](source/polylib_mod/README.md). On Linux, install GNU Make, GCC and G++. The regression tests use Python 3. On macOS, `xcode-select --install` provides all of these tools with Clang as the compiler. Run these commands from the repository root.

```sh
make -j4
make test
./bin/cohomcalg bin/CP2.in
```

On Windows, open an [MSYS2](https://www.msys2.org/) UCRT64 terminal in the repository root.

```sh
pacman -S --needed make mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-python
make -j4 CC=gcc CXX=g++ EXEEXT=.exe LDFLAGS="-static -s" PYTHON=python test
./bin/cohomcalg.exe bin/CP2.in
```

Visual Studio 2022 or newer with the *Desktop development with C++* workload can also build the program from [projects/msvc17/cohomCalg.sln](projects/msvc17/cohomCalg.sln). The project only supports x64. Debug and Release both write `bin\cohomcalg.exe`, so rebuild the solution after switching between them, and then run `python tests\regression.py -v`. GitHub Actions tests the Release configuration as well, but the published Windows archive contains the MinGW-w64 build.

Run `make clean` before changing compilers or build flags. `make sanitize` runs the tests with AddressSanitizer and UndefinedBehaviorSanitizer, or with ThreadSanitizer if `SANITIZE=thread` is set, and leaves the normal build in place. The [GitHub Actions workflow](.github/workflows/build.yml) shows how to reproduce the standalone builds.

## Building the manual

Run `make manual` from the repository root with [Typst 0.15.1](https://github.com/typst/typst/releases/tag/v0.15.1). This produces `dist/cohomcalg-manual.pdf` in [PDF/A-2u](https://typst.app/docs/reference/pdf/#pdf-a) format. All figures are drawn in Typst. The build reads the version from [source/main.cpp](source/main.cpp) and the [four-blowup example](tests/blowups.in) directly.

The manual builds offline and embeds all fonts. Typst supplies Libertinus Serif and New Computer Modern Math. The repository includes [Libertinus Mono 7.051](https://github.com/alerque/libertinus/releases/tag/v7.051) for code under the [SIL Open Font License](manual/fonts/OFL.txt).

Run `make check-manual` to compile and validate the PDF with the [veraPDF CLI](https://docs.verapdf.org/cli/validation/). CI uses veraPDF 1.30.4. Set `TYPST` or `VERAPDF` to select executables outside your path. To reproduce the CI timestamp, use `SOURCE_DATE_EPOCH=$(git log -1 --format=%ct) make manual`. The native build and tests require neither tool.

## Publishing a release

Pull requests, pushes to `master` and manual runs build and test all six targets, repeat the tests with sanitizers and validate the manual. GitHub provides native runners except for RISC-V, which uses QEMU. The archives and the PDF are saved as separate workflow artifacts. To publish, check that `APP_VERSION` in [source/main.cpp](source/main.cpp) and the changelog are current. Once the branch build passes, push a matching version tag (for example, `v0.40` for `0.40`). The tag build checks each executable's version and dependencies, runs the test suite and tries the packaged example. Publication requires all six builds, the sanitizer runs and the PDF/A check to pass. The release includes the six archives, the validated `cohomcalg-manual.pdf` and `SHA256SUMS` covering all seven files.

# Changelog

* **v0.50** (in development)
  * The program computes bundles on complete intersections itself and no longer needs Mathematica for this. New statements: `subvariety`, `monad`, `action`, `cohom` and `equivariantcohom`.
  * It warns if the subvariety is empty, singular or not a complete intersection for general equations, and if the charges of a monad do not belong to a bundle.
  * With the word `generic` behind the bundle, as in `cohom EndTangent generic;`, the program computes the dimensions that the exact sequences leave open. It chooses random coefficients modulo two primes, so that the result holds for general equations and maps, as far as they are polynomials in the coordinates.
  * The manual describes the new statements. `Quintic.in` now contains the quintic itself, and `WCP111113.in` and `Fourfold.in` are new examples. The [Mathematica Koszul extension](old/cohomCalg%20Koszul%20extension%20v0.3.nb) moved from `bin/` to `old/`.
* **v0.42** (December 2026)
  * Large fans, products, batches and degrees are much faster. The solver splits the Stanley–Reisner ideal into independent parts, skips supports for a known reason and counts the last two coordinates with a closed formula. Results of a batch no longer store data of supports that do not contribute.
  * The new option `--threads=N` computes up to `N` requests at the same time. Timings now show the elapsed time instead of the processor time.
  * Fixed the Linux release builds silently reducing integers beyond 64 bits, so that `O(18446744073709551617)` computed `O(1)`. Such integers and unterminated strings are now syntax errors on every platform.
  * A `monomialfile` statement no longer overwrites a file that is not a monomial file. A file whose entries do not fit the independent parts of the ideal is recomputed. No file is written for more than 100,000 combinations of independent parts if the calculation takes fewer steps, because reading the file would take longer.
  * Skewed bases of the GLSM charges and charges without a coefficient of ±1 rarely lead to overflow now. For classes without any monomial, even with negative exponents, large charges now rarely lead to an error instead of zeros. An ideal that does not belong to a complete fan gives a clear error.
  * Counts beyond 64 bits in PolyLib could be returned modulo 2^64 without a message. Arithmetic overflow in PolyLib now ends with an error message instead of aborting, and so does running out of memory in the solver itself. With `--integrated`, invalid options and missing input files also produce a `{False,...}` reply.
  * The `--maxverts`, `--maxsrgens` and `--maxcohoms` options reject values such as `12.5`. Syntax errors in commands of several lines show the line with the error. `--help` returns the exit code 0.
  * The [Mathematica Koszul extension](old/cohomCalg%20Koszul%20extension%20v0.3.nb) gives correct results for equivariant line bundles, for several monad bundles, for endomorphism bundles on spaces with a nontrivial canonical class and for line bundles that it confused with earlier results. It ignores `"Calabi-Yau"` for spaces with holomorphic forms in between, such as an abelian surface, and rejects actions that permute coordinates. The monad example now uses charges for which the bundle exists. Requests with four options or with `"Terminal"` now return their result. An invalid geometry, complete intersection or number of line bundle charges stops the calculation, and other error replies of the program are shown.
  * Added standalone builds for Linux on RISC-V and for macOS on Apple silicon and Intel. The Visual Studio project supports current versions. The tests also run with sanitizers.
* **v0.41** (December 2026) Fixed two aborts on malformed input, which is now reported as a syntax error: an unknown command at the start of the input, and input ending inside an `srideal` list. Fixed the syntax error excerpt reading past the end of the input. The `srideal` list now requires a closing bracket and `*` between coordinate names. Fixed `--maxcohoms` rejecting values above 64 instead of 1,024, and the duplicate coordinate error not showing the name. Added the illustrated Typst manual to the release files.
* **v0.40** (December 2026) Replaced exhaustive subset traversal with sparse union counts, added induced fan homology and accelerated integer point counting. Preserved v0.33 cache and output formats.
* **v0.33** (December 15, 2026) Fixed missing cohomology groups when contributions from the same denominator cancel in the alternating sum. Fixed truncation of counts above 32 bits, including on Windows x64. Updated PolyLib to 6.01 with an upstream pivot selection fix. Added standalone Linux x64, Linux ARM64 and Windows x64 builds.
* **v0.32** (December 26, 2017): Replaced TinyThread++ by C++11 std::thread, Intel C++ 18.0 Windows binaries.
* **v0.31d** (January 16, 2017): Several minor updates and corrections.
* **v0.31c** (January 14, 2017): Minor update due to GCC 6.2 compatibility issues, recompiled Windows binaries.
* **v0.31b** (April 18, 2012): Minor bugfix due to GCC 4.6 compatibility issues.
* **v0.31** (May 25, 2011): Multi-core support, new vector bundle routines, overall improvements.
* **v0.21** (October 18, 2010): cohomCalg Koszul extension added!
* **v0.13** (July 23, 2010): Integration mode added, see command line option `--integrated` in manual.
* **v0.12** (June 25, 2010): Several minor bugfixes and improvements.
* **v0.11** (May 4, 2010): Original public release of the cohomCalg implementation.
* **v0.04** (March 29, 2010): Original public release of the Mathematica 7 script, which is still available [here](https://github.com/BenjaminJurke/cohomCalg/tree/master/old/cohomcalg-script-v004).


# Known bugs & Shortcomings

The native program accepts up to 63 coordinates and 63 Stanley–Reisner generators. The number of distinct unions can still grow exponentially within one independent part of the ideal. If the program asks `is your input geometry valid?`, check that the ideal belongs to a complete fan and that the GLSM charges are independent. The computation uses fixed-width 64-bit integers, so very large charges, counts or intermediate values can exceed its range and end the calculation with an error.


# License & Proper Citation

cohomCalg is distributed under the [GNU GPL v3](LICENSE). The bundled [PolyLib](https://icps.u-strasbg.fr/polylib/) 6.01 is distributed under the [MIT license](source/polylib_mod/COPYING).

If you use cohomCalg in your work, please cite the algorithm and program using [Proper Citation.txt](Proper%20Citation.txt) or the following BibTeX entries.


```tex
@Article{Blumenhagen:2010pv,
   author    = "Blumenhagen, Ralph and Jurke, Benjamin 
                and Rahn, Thorsten and Roschy, Helmut",
   title     = "{Cohomology of Line Bundles: A Computational Algorithm}",
   journal   = "J. Math. Phys.",
   volume    = "51",
   pages     = "103525",
   issue     = "10",
   year      = "2010",
   doi       = "10.1063/1.3501132",
   eprint    = "1003.5217",
   archivePrefix = "arXiv",
   primaryClass  = "hep-th"}

@Misc{cohomCalg:Implementation,
   title     = "{cohomCalg package}",
   howpublished  = "Download link",
   url       = "https://github.com/BenjaminJurke/cohomCalg",
   note      = "High-performance line bundle cohomology computation based on \cite{Blumenhagen:2010pv}",
   year      = "2010"}
````


# Related Links

In order to derive the Stanley-Reisner ideal, which is a required input for the program, you may want to take a look at [TOPCOM](http://www.rambau.wm.uni-bayreuth.de/TOPCOM/), which can also enumerate all possible fans for a given set of vertices. The Maple script package [SCHUBERT](http://stromme.uib.no/schubert/) can be used to compute intersection numbers and further geometrical quantities of toric varieties. Furthermore, there is the package [PALP](http://hep.itp.tuwien.ac.at/~kreuzer/CY/CYpalp.html) which is useful for computing invariants of hypersurfaces, Mori cone vectors etc. You may also want to take a look at the [SAGE Library](http://www.sagemath.org/) of freely available mathematical software. The [Macaulay2](http://www.math.uiuc.edu/Macaulay2/) software, which allows similar computations, was heavily used during the development process.
