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
= Versions and verification <versions>
#lead[cohomCalg, pronounced “cohom-calc”, began as a Mathematica script. The C++ program and the Koszul extension followed in the same year.]

#tab((0.93fr, 2.85fr), ([Milestone], [Change]),
  [v0.04 · Mar 2010], [First public Mathematica script, now in `old/`.],
  [v0.11 · May 2010], [First public C++ implementation.],
  [v0.12–0.13 · 2010], [Maintenance updates and the compact integration interface.],
  [v0.21 · Oct 2010], [Mathematica Koszul extension.],
  [v0.31 · May 2011], [Multicore traversal and additional bundle routines.],
  [v0.32 · Dec 2017], [Standard C++ threads. The LaTeX manual describes this version.],
  [v0.33 · Dec 2026], [Signed boundaries recover all surviving degrees. Counts above 32 bits are preserved. Updated PolyLib and standalone release builds.],
  [v0.40 · Dec 2026], [Sparse union tables, induced homology and projection with integer lifting. The v0.33 cache format remains usable.],
  [v0.41 · Dec 2026], [Syntax errors replace two aborts on malformed input. An `srideal` list requires its closing bracket and `*` between names. `--maxcohoms` accepts values up to 1,024.],
  [v0.42 · Dec 2026], [Much faster for large fans, products, batches and degrees. Parallel requests. Integers beyond 64 bits and PolyLib overflow are errors. `monomialfile` keeps unrelated files. Fixes in the Koszul notebook. Builds for RISC-V and macOS.],
  [v0.50], [In development. Bundles on complete intersections with new statements in the input file, warnings about the geometry and dimensions for general equations. The Koszul notebook moves to `old/`.],
)

== What has been checked
The source regression suite examines cancellation, duality, intermediate files, wide counts, limits and failure cases. Since v0.50 it also runs the commands of this manual for bundles. The following independent checks were carried out. They cannot rule out errors on other inputs.

- *v0.40, revision `c8469a6`.* Across the seven distributed inputs and two blowup examples, direct augmented simplicial homology agreed with the solver for all 50,584 coordinate subsets, counted separately for each input. Of 6,990 supports with a nonzero group, 200 contributed in two degrees. Their alternating sums vanished in 182 cases.
- *v0.42.* A separate Python program computed the homology and counted the exponents of 300,507 requests on random products, blowups, bundles, weighted and other geometries. None was wrong. Of those with extreme numbers, 207 ended with an error and 28 took too long. Both complexes and v0.41 gave the same factors on random blowups.
- *v0.50.* Separate programs computed about 5,400 Euler characteristics of bundles and 8,200 for single characters of an action. Linear algebra with explicit random equations gave about 470 single dimensions. The only five deviations were bundles that need other maps than polynomials. The program prints a warning for them.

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
