#import "style.typ": *
#part("Reference")

= Install or build from source <build>
#lead[The executable is self-contained. The example inputs and this manual can be used independently of the compiler toolchain.]

== Choose a release
#link(repo + "/releases")[GitHub Releases] provides the platform archives. The Linux executables are statically linked with musl. The Windows and macOS executables use system libraries. To verify a download on Linux, put `SHA256SUMS` beside the downloaded files and run `sha256sum --check --ignore-missing SHA256SUMS`. In PowerShell, compare the output of `Get-FileHash -Algorithm SHA256` on each file with its entry.

#tab((1.42fr,1.3fr), ([Archive], [Platform]),
  [`cohomcalg-linux-x64.tar.gz`], [Linux on Intel or AMD x86-64],
  [`cohomcalg-linux-arm64.tar.gz`], [Linux on AArch64],
  [`cohomcalg-linux-riscv64.tar.gz`], [Linux on RISC-V (RV64GC)],
  [`cohomcalg-macos-arm64.tar.gz`], [macOS 11 or later on Apple silicon],
  [`cohomcalg-macos-x64.tar.gz`], [macOS 11 or later on Intel],
  [`cohomcalg-windows-x64.zip`], [Windows x64],
)
The macOS builds are not signed by a registered Apple developer. If macOS blocks a copy downloaded with a browser, run `xattr -d com.apple.quarantine cohomcalg` once.

In an extracted archive, inputs are in `examples/`. In a source checkout, inputs are in `bin/`. From the repository root, replace `./cohomcalg examples/CP2.in` with `./bin/cohomcalg bin/CP2.in`.

== Linux and macOS
On Linux, install GNU Make, GCC and G++. The test suite also needs Python 3. On macOS, `xcode-select --install` provides all required tools.
```
make -j4 test
./bin/cohomcalg bin/CP2.in
```

== Windows
Use an MSYS2 UCRT64 terminal at the repository root.
```
pacman -S --needed make mingw-w64-ucrt-x86_64-gcc \
  mingw-w64-ucrt-x86_64-python
make -j4 CC=gcc CXX=g++ EXEEXT=.exe LDFLAGS="-static -s" \
  PYTHON=python test
./bin/cohomcalg.exe bin/CP2.in
```

Run `make clean` before changing compilers or build flags.

#note[Build this manual.][From the same source tree use `make manual` with Typst 0.15.1. The output is `dist/cohomcalg-manual.pdf`. With the veraPDF command line program installed, `make check-manual` builds and validates the PDF/A-2u file.]

#pagebreak()
= Changelog <changelog>
#lead[cohomCalg, pronounced “cohom-calc”, began as a Mathematica script in 2010. The C++ program and the Koszul extension followed in the same year.]

== v0.50 · 23 December 2026
- The program computes bundles on complete intersections itself, see #see(<bundles>). The new statements are `subvariety`, `monad`, `action`, `cohom` and `equivariantcohom`.
- The word `generic` asks for the dimensions for general equations, where the exact sequences leave them open. The word `simple` states that a bundle is simple.
- The geometry is checked. There are warnings or errors if $S$ is empty, singular or not a complete intersection, and if no bundle belongs to the charges of a monad. Results name the assumptions that were not checked.
- An ideal that is impossible for the charges is an error, and so are dependent charges. If a generator is missing, earlier versions often print wrong numbers without a message.
- If a single bundle request fails, the results of the others are still printed.
- An input file that cannot be opened is an error even with `--in`, and so is output that cannot be written. Files with a byte order mark or CR line breaks work. Error messages name the wrong value or the coordinates concerned.
- `Quintic.in` contains the quintic itself. `WCP111113.in` and `Fourfold.in` are new examples.
- The Koszul extension for Mathematica is no longer needed. It still works with this version, see #see(<notebook>).

== v0.42 · 22 December 2026
- Large fans, products, batches and degrees are much faster. The solver splits the ideal into independent parts, skips supports for a known reason and counts the last two coordinates with a closed formula.
- The option `--threads=N` computes up to `N` requests at the same time. Timings show the elapsed time instead of the processor time.
- The Linux builds no longer reduce integers beyond 64 bits without a message. Such integers and unterminated strings are syntax errors on every platform.
- A `monomialfile` statement no longer overwrites a file of another kind. A file that does not fit the ideal is recomputed. No file is written if reading it would take longer than the calculation.
- Skewed bases of the charges, charges without a coefficient of ±1 and classes without any monomial rarely lead to an overflow.
- Counts beyond 64 bits and any other overflow in PolyLib end with an error message, and so does running out of memory. With `--integrated`, invalid options and missing files also produce a `{False,...}` reply.
- `--maxverts`, `--maxsrgens` and `--maxcohoms` reject values such as `12.5`. Errors in statements of several lines show the right line. `--help` returns the exit code 0.
- The Koszul extension gives correct results for equivariant line bundles, for several monad bundles, for endomorphisms on spaces with a nontrivial canonical class and for line bundles that it confused with earlier results. It rejects actions that permute coordinates and stops on invalid input.
- There are builds for Linux on RISC-V and for macOS. The Visual Studio project supports current versions. The tests also run with sanitizers.

== v0.41 · 17 December 2026
- An unknown command at the start of the input and an input that ends inside an `srideal` list are syntax errors. They used to abort the program.
- An `srideal` list needs its closing bracket and `*` between the names. Error excerpts end with the input. The error for a coordinate that occurs twice shows its name.
- `--maxcohoms` accepts values up to 1,024. The illustrated manual is part of the release.

== v0.40 · 16 December 2026
- Tables of the unions of generators replace the enumeration of all subsets. The homology of the induced fan gives the multiplicities. Integer points are counted by projection.
- The output and the intermediate files of v0.33 remain usable.

== v0.33 · 15 December 2026
- Contributions of one denominator to several degrees no longer cancel, see #see(<history>). Such cohomology groups were missing.
- Counts above 32 bits are no longer cut off, also on Windows.
- PolyLib 6.01 with a corrected choice of the pivot. Standalone builds for Linux and Windows.

== Earlier versions
#tab((0.93fr, 2.85fr), ([Version], [Change]),
  [v0.32 · Dec 2017], [Standard C++ threads. The LaTeX manual describes this version.],
  [v0.31 · May 2011], [Parallel calculation and additional bundles in the Koszul extension. The updates v0.31b to v0.31d are for newer compilers.],
  [v0.21 · Oct 2010], [Koszul extension for Mathematica.],
  [v0.12–0.13 · 2010], [Maintenance updates and the option `--integrated`.],
  [v0.11 · May 2010], [First public C++ program.],
  [v0.04 · Mar 2010], [First public Mathematica script, now in `old/`.],
)

== What has been checked
The regression tests also run the commands of this manual for bundles. The following independent checks were carried out in addition. They cannot rule out errors on other inputs.

- *v0.40.* For seven distributed inputs and two blowup examples, direct augmented simplicial homology agreed with the solver for all 50,584 coordinate subsets. Of 6,990 supports with a nonzero group, 200 contributed in two degrees. Their alternating sums vanished in 182 cases.
- *v0.42.* A separate Python program computed the homology and counted the exponents of 300,507 requests on random products, blowups, bundles, weighted and other geometries. None was wrong. Of those with extreme numbers, 207 ended with an error and 28 took too long. Both complexes and v0.41 gave the same factors on random blowups.
- *v0.50.* Separate programs computed about 28,000 Euler characteristics of bundles and 39,000 for single characters of an action. Linear algebra with explicit random equations gave about 1,600 single dimensions. The few deviations were all bundles that need other maps than polynomials. The program prints a warning for them.

#pagebreak()
= Citation and further reading <cite>
Please cite both the algorithm paper and the software, including the version used. The file `Proper Citation.txt` contains BibTeX entries. For calculations on subvarieties, also cite the applications paper and describe assumptions on any undetermined maps.

== Algorithm and software
Ralph Blumenhagen, Benjamin Jurke, Thorsten Rahn and Helmut Roschy. _Cohomology of Line Bundles: A Computational Algorithm._ Journal of Mathematical Physics *51*, 103525 (2010). #link("https://doi.org/10.1063/1.3501132")[doi:10.1063/1.3501132] · #arxiv("1003.5217").

*cohomCalg package* (#version). High-performance line bundle cohomology computation. #link(repo)[github.com/BenjaminJurke/cohomCalg]

== Proofs, applications and geometry
+ Thorsten Rahn and Helmut Roschy. _Cohomology of Line Bundles: Proof of the Algorithm._ Journal of Mathematical Physics *51*, 103520 (2010). #arxiv("1006.2392").
+ Shin-Yao Jow. _Cohomology of toric line bundles via simplicial Alexander duality._ #arxiv("1006.0780").
+ Ralph Blumenhagen, Benjamin Jurke, Thorsten Rahn and Helmut Roschy. _Cohomology of Line Bundles: Applications._ #arxiv("1010.3717").
+ Ralph Blumenhagen, Benjamin Jurke and Thorsten Rahn. _Computational Tools for Cohomology of Toric Varieties._ #arxiv("1104.1187").
+ Thomas W. Grimm, Sven Krause and Timo Weigand. _F-Theory GUT Vacua on Compact Calabi-Yau Fourfolds._ #arxiv("0912.3524").
+ Michele Rossi and Lea Terracini. _Embedding the Picard group inside the class group: the case of $QQ$-factorial complete toric varieties._ #arxiv("1803.01612").

== Credits and contact
Benjamin Jurke developed the C++ core and Thorsten Rahn the Koszul extension for Mathematica, in collaboration with Ralph Blumenhagen and Helmut Roschy. The calculation for bundles in v0.50 uses the method of this extension. The original authors thank Jim Halverson for bug reports, Fabian Rühle for Mathematica compatibility feedback, Alois Kabelschacht for distribution support and Doug Torrance for improvements and Debian packaging.

#tab((1fr, 1.65fr), ([Contact], [Address]),
  [Native program], [#link("mailto:mail@benjaminjurke.com")[mail\@benjaminjurke.com]],
  [Mathematica notebook], [#link("mailto:thorsten.rahn@gmail.com")[thorsten.rahn\@gmail.com]],
)
#caption[cohomCalg is distributed under the GNU GPL v3. The bundled PolyLib 6.01 is distributed under the MIT license. See `LICENSE` and the license notices supplied with the software. Mathematica and Windows are trademarks of their respective owners.]
