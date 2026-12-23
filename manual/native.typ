#import "style.typ": *
#import "figures.typ": lattice, surface
#part("The command line program")

= Your first calculation <start>
#lead[Given a toric variety $X$ and a divisor class $D$, cohomCalg computes the dimensions of the sheaf cohomology groups of $cal(O)_X (D)$. Each request returns a vector in order from $h^0$ to $h^(dim X)$.]

== Run a packaged example
Choose an archive from #link(repo + "/releases")[GitHub Releases], extract it and open a terminal in the resulting `cohomcalg` directory. Keep the `examples` directory beside the executable for the commands in this manual.

#tab((1.1fr, 2fr), ([Platform], [Command]),
  [Linux and macOS], [`./cohomcalg examples/CP2.in`],
  [Windows x64, PowerShell], [`.\cohomcalg.exe examples\CP2.in`],
)

The projective plane has three coordinates, each of charge 1. Its one forbidden set consists of all three coordinates. The file asks for eleven twists, beginning with the trivial line bundle. Here are the first five results.

#tab((0.9fr, 1fr, 2.4fr), ([Twist $k$], [$(h^0,h^1,h^2)$], [How to read it]),
  [$0$], [$(1,0,0)$], [The constants give one global section.],
  [$-1$ and $-2$], [$(0,0,0)$], [All three groups vanish.],
  [$-3$], [$(0,0,1)$], [The canonical bundle is dual to the first case under Serre duality.],
  [$-4$], [$(0,0,3)$], [The dual twist $+1$ has three linear forms.],
)

== Add a request without editing the file
```run
./cohomcalg --in="ambientcohom O(2);" examples/CP2.in
```
The new result comes last. Its six global sections are the six quadratic monomials in three variables. The final vector is $(6,0,0)$. Quote the whole argument so that the shell passes the parentheses and the final semicolon to the program.

#lattice

#note[Scope.][This part of the manual is about line bundles on the toric variety itself. For a hypersurface, a complete intersection or a vector bundle, continue with #see(<bundles>). On singular spaces check that a class defines a line bundle as explained on #see(<cartier>).]

#pagebreak()
= Write a complete input file <firstfile>
#lead[The first del Pezzo surface $"dP"_1$ is the blowup of $PP^2$ at a point. It gives a small example with two independent charges and three different kinds of cohomology.]

Save the following as `surface.in`. Each `vertex` gives the name of a homogeneous coordinate and one column of the charge matrix. Each product in the Stanley–Reisner ideal names coordinates that may not vanish simultaneously.

```input
% Four coordinates, two independent charges
vertex u1 | GLSM: (1,0);
vertex u2 | GLSM: (1,0);
vertex u3 | GLSM: (1,1);
vertex u4 | GLSM: (0,1);
srideal [u1*u2, u3*u4];

monomialfile off;
ambientcohom O(0,0);
ambientcohom O(-2,0);
ambientcohom O(-3,-2);
```

```run
./cohomcalg --checkserre surface.in
```

#surface

== Read the answer
Four coordinates minus two charge rows give dimension two. Every output vector therefore has three entries. With `--checkserre` the program also computes the dual twists and checks their dimensions in reverse order.

#tab((0.95fr, 1fr, 2.3fr), ([Class $D$], [Result], [A representative]),
  [$(0,0)$], [$(1,0,0)$], [The constant $1$],
  [$(-2,0)$], [$(0,1,0)$], [$1/(u_1 u_2)$ in $H^1$],
  [$(-3,-2)$], [$(0,0,1)$], [$1/(u_1 u_2 u_3 u_4)$ in $H^2$],
)

The canonical class is minus the sum of the four columns, $K_X=(-3,-2)$. The first and last requests are a Serre pair. The middle request has dual class $(-1,-2)$, the first request in the distributed `dP1.in`.

#caption[The distributed file also records ray vectors and Picard labels. The shortened syntax above supplies all the data used in the computation.]

#pagebreak()
= Input language <syntax>
Input consists of case-sensitive statements terminated by `;`. Spaces, tabs and line breaks may separate tokens. Outside of a quoted path, a `%` starts a comment that extends to the end of the line. Save the file as plain text or UTF-8.

== Coordinates and charges
```
vertex u1 | GLSM: (1,0);
vertex u1 = (1,1) | PIC: H | GLSM: (1,0);
```
These are alternative declarations of the same coordinate. Use one of them. A name starts with a letter and continues with letters or digits. Names must be unique. Each `GLSM` tuple must have the same length $r$. The optional ray vector and `PIC` label are parsed and discarded. Changing them does not change the calculation.

== The Stanley–Reisner ideal
```
srideal [u1*u2, u3*u4];
```
Declare the coordinates first. Supply exactly one `srideal` statement. List each minimal set of rays lying in no common cone as a square-free product, separating generators with commas. For instance `u1*u2` forbids the pair, while `u1*u2*u3` alone still permits each of its pairs.

== Divisors and intermediate files
```
ambientcohom O(-2,0);
monomialfile "surface.monoms";
```
Write an uppercase letter `O` and $r$ signed integer charges for each divisor. Include at least one request. The statements for subvarieties and bundles are on #see(<statements>). The optional `monomialfile` statement takes a quoted path or the word `off`. Use it at most once. An existing file with other contents is left unchanged. See #see(<cache>) for reuse across requests.

== Limits in the native parser
#tab((1.2fr, 1.9fr), ([Quantity], [Allowed values]),
  [Coordinates and SR generators], [At most 63 of each],
  [Charges per coordinate], [From 1 to $n-1$ for $n$ coordinates],
  [Each charge or twist component], [From $-1,048,576$ to $+1,048,576$ inclusive],
  [Requests and file length], [Up to 1,024 requests and fewer than 10,000 lines],
)
#caption[Dependent charges are an error, and so is an ideal that is impossible for them, for example because a generator is missing. For other ideals that do not belong to a complete simplicial fan there usually is a warning. The program does not check the Cartier property.]

#pagebreak()
= Command line reference <options>
```
cohomcalg [options] [inputfile] [> outputfile]
```
Put the filename last. If opening it fails, the program tries appending `.in`. A name that cannot be opened is an error, also together with `--in`. The shell handles output redirection. On Linux, use `./cohomcalg` to run the executable in the current directory. With no arguments or `--help` the program prints a usage summary.

#tab((1.05fr, 2.75fr), ([Option], [Effect]),
  [`--in="..."`], [Append statements after the file or supply all input directly. Combine additions into one argument. Only the last `--in` is retained.],
  [`--nomonomfile`], [Disable both reading and writing the intermediate file.],
  [`--checkserre`], [Count the Serre dual and check the reversed vector.],
  [`--noreduction`], [Accepted for compatibility. It has no effect since v0.33.],
  [`--hideinput`], [Suppress the echo of the geometry and requests.],
  [`--showtime`], [Report timing for the two stages even for short runs.],
  [`--showbits`], [Include internal coordinate masks in diagnostic listings.],
  [`--integrated`], [Emit compact results for external programs. See #see(<output>).],
  [`--mathematica`], [Print additional assignments with the `ambientcohom` results for the historical script.],
  [`--maxverts=N`], [Set a coordinate limit. Accepts 2–64, with a separate hard limit of 63 coordinates.],
  [`--maxsrgens=N`], [Set a generator limit from 1 to 63.],
  [`--maxcohoms=N`], [Set a request limit from 1 to 1,024. Versions before v0.41 reject values above 64.],
  [`--threads=N`], [Count the monomials of up to N line bundles at the same time, from 1 to 256. The default is 1.],
)
#caption[These values are plain decimal numbers. Versions before v0.42 ignore anything after the leading digits.]

== Diagnostic levels
The last of `--hideinput` and the `--verbose` settings wins. Higher levels include lower ones. For a fresh trace, add `--nomonomfile`.

#tab((1.05fr, 2.75fr), ([Option], [Additional output]),
  [`--verbose1`], [Statistics for each part of the ideal on a fresh run, factors and rationom counts.],
  [`--verbose2`], [Full factor list and numbers of supports counted by each method or skipped.],
  [`--verbose3`], [Secondary sequences left after the single-degree cases.],
  [`--verbose4`], [All secondary sequences before that simplification.],
  [`--verbose5`], [Same listings as level 4.],
  [`--verbose6`], [Progress messages for the secondary computation.],
)

#pagebreak()
= Read results from another program <output>
#lead[Normal output reports one dimension vector per request. With `--integrated` the native program writes a single Wolfram-style expression to standard output. Progress and diagnostics go to standard error.]

== Decode one result
For the geometry and single request on #see(<blowups>), the complete response is
```
{True,{{0,1,1,0},{{1,1*a*b*c*g},{2,1*a*b*c*g}}}}
```
+ The first item, `True`, indicates success. Each remaining item is one request, in input order. For a batch, read one item per request. Results for bundles follow at the end, see #see(<bundleoutput>).
+ The first list inside a request is the vector of final dimensions. Here $h^1=h^2=1$.
+ Its second list contains pairs of the form `{degree,factor*support}`. The product records each denominator variable once. The empty support appears as `1`. The same product may occur in multiple degrees. Keep both records.

The factor is a multiplicity *per matching Laurent monomial*. The number of such monomials is absent from the compact format. For example, on $PP^1$ with twist 2 the program returns
```
{True,{{3,0},{{0,1*1}}}}
```
The factor is one. All three global sections have empty denominator. Use `--verbose1` in a separate run to see individual counts.

== A robust calling convention
Pass arguments as separate strings. This Python example checks the process status and the success prefix before handing the result to a parser.

```
import subprocess

run = subprocess.run(
    ["./cohomcalg", "--integrated", "--checkserre", "surface.in"],
    capture_output=True, text=True, check=True,
)
if not run.stdout.startswith("{True,"):
    raise ValueError(run.stderr or run.stdout)
```
#note("Check both streams.", warn: true)[An invalid option, input or calculation produces `{False,"..."}` with the reason on stderr. Versions before v0.42 leave stdout empty in some of these cases, and so does a run that is killed. Treat a nonzero exit as a failure. This includes output that could not be written, for example to a full disk. Integrated mode suppresses verbose listings and timings. Combining it with `--mathematica` adds text before the result.]
