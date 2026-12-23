#import "style.typ": *
#import "figures.typ": blowups
#part("The mathematics")

= What a denominator tells you <formula>
#lead[One part of the calculation depends on the fan. The other depends on the requested degree. Separating them explains both the intermediate file and the factors in the output.]

Take a complete simplicial toric variety $X$ in characteristic zero. Write $Q$ for the matrix of $r$ independent charges on $n$ homogeneous coordinates. Column $q_j$ is the class of the toric divisor associated with $x_j$. Assume these charges describe the full grading, with no omitted torsion. Then $d = n-r$ is the dimension.

== A Laurent monomial and its support
A *rationom* is a Laurent monomial $x^p = product_j x_j^(p_j)$ of degree $Q p = D$, where $p in ZZ^n$. Its negative support $U(p)= {j : p_j < 0}$ records exactly which coordinates occur in its denominator. Write $N_D (U)$ for the number of such monomials with support $U$.

To count them, set $p_j = -1-t_j$ on $U$ and $p_j = t_j$ elsewhere. This leaves an integer equation in nonnegative $t_j$,
$ sum_(j in.not U) q_j t_j - sum_(j in U) q_j t_j = D + sum_(j in U) q_j. $
In particular, $D = -sum_(j in U) q_j$ always admits the monomial with each denominator exponent equal to one.

== Which cohomology groups receive it?
Let $Delta$ consist of the coordinate subsets containing no SR generator. Its faces correspond to the cones of the fan. Restrict to faces contained in $U$ to obtain $Delta_U$. For each exponent vector with this support, the multiplicity in degree $i$ is the dimension of reduced homology in degree $i-1$.

#block(width: 100%, fill: mist, inset: 9pt)[
  $ m_i (U) = dim tilde(H)_(i-1)(Delta_U; QQ), quad
    h^i (X, cal(O)_X (D)) = sum_(U: m_i (U)>0) m_i (U) N_D (U). $
]

For empty support the augmented complex gives $m_0(emptyset)=1$. For a nonempty support, $m_1$ is the number of connected components minus one and $m_2$ counts independent one-dimensional cycles modulo boundaries. A triangle with its interior filled has no hole.

== A consistency check
The canonical class is $K_X=-sum_j q_j$. For a line bundle, Serre duality yields
$ h^i (X,cal(O)_X (D)) = h^(d-i) (X,cal(O)_X (K_X-D)). $
Use this relation to compare the two ends of the vector. The example on #see(<history>) explains why it cannot determine all the intermediate entries by itself.

#note[Geometry first.][Choose a fan or a triangulation, extract its minimal nonfaces and express every divisor in the same charge basis. Different triangulations can have the same charges. TOPCOM, PALP, SageMath and Macaulay2 are useful companions for constructing and checking the data.]

#pagebreak()
= Three isolated vertices on dP₃ <delpezzo>
#lead[The fan on the cover shows why counting monomials alone would give the wrong answer. One Laurent monomial gives two independent classes.]

Here is the geometry of `examples/dP3.in` with a single request from the original algorithm paper. Save it as `three.in` or append just the last statement to the distributed file.

```input
vertex u1 | GLSM: (1,0,0,1);
vertex u2 | GLSM: (1,0,1,0);
vertex u3 | GLSM: (1,1,0,0);
vertex u4 | GLSM: (0,0,0,1);
vertex u5 | GLSM: (0,0,1,0);
vertex u6 | GLSM: (0,1,0,0);
srideal [u1*u2, u1*u3, u1*u4, u2*u3, u2*u5,
         u3*u6, u4*u5, u4*u6, u5*u6];
ambientcohom O(-3,-1,-1,-1);
```

== Work out the factor
The first three columns sum to $(3,1,1,1)$. Their reciprocal product $1/(u_1 u_2 u_3)$ has the requested class. All three pairwise products `u1*u2`, `u1*u3` and `u2*u3` are forbidden. On the cover these rays alternate with the other three. Restricting to them leaves three vertices and no edges.

A function constant on each of the three components has three free values. Quotienting by the common constant leaves two. Equivalently, the augmented boundary sends all three vertices to the same generator, so its kernel has dimension two. Thus $m_1 = 2$.

== Read the native calculation
```run
./cohomcalg --nomonomfile --integrated three.in
```
```output
{True,{{0,2,0},{{1,2*u1*u2*u3}}}}
```
The support contributes in just one degree. Change the first charge to $-5$ and the same support now has six rationoms. The factor stays at two and $h^1$ grows to twelve. The six representatives appear on #see(<charactercheck>).

#note[Coordinate conventions.][The labels $u_4$ and $u_6$ in the distributed file are exchanged relative to Table II of #arxiv("1003.5217"). Transfer the charges, SR ideal and any coordinate action together.]

#pagebreak()
= One denominator in two degrees <blowups>
#lead[Blow up four torus fixed points of $PP^3$ in succession. A single exponent vector now contributes to both $H^1$ and $H^2$. The alternating sum of its contributions vanishes.]

Save this complete example as `blowups.in`. The optional rays show the successive star subdivisions. The file is also supplied in `tests/` in the source tree.

// Use the actual regression fixture. Break the long ideal across two lines.
#raw(read("/tests/blowups.in").split("\n").filter(l => not l.starts-with("%")).join("\n").trim()
  .replace("z*d, z*e", "z*d,\n         z*e"), block: true)

== Restrict to the negative coordinates
The divisor is $-D_a-D_b-D_c-D_g$. On $U={a,b,c,g}$, the forbidden subsets are $a g,b g,c g,a b c$. The triangle has three edges and no interior. Vertex $g$ lies in its own component.

#blowups

For the left complex, $1/(a b c g)$ gives $m_1=1$ and $m_2=1$. Run the command below to obtain $(0,1,1,0)$. The compact response is decoded on #see(<output>).
```run
./cohomcalg --integrated --checkserre blowups.in
```

In `tests/unequal.in` two further blowups add another isolated vertex $i$ to this support. The right complex gives $(0,2,1,0)$. Its Euler characteristic is $-1$. Knowing even this nonzero index leaves the individual dimensions undetermined.

#pagebreak()
= Revisit an older calculation <history>
#lead[The 2010 algorithm allows contributions in several degrees. The v0.32 implementation discarded a support when its alternating sum was zero. In v0.33 the program began computing the ranks of the signed boundary maps.]

== Why two checks can both pass
Append these two requests to a copy of `examples/P31SU7.in` and run it with `--nomonomfile --checkserre`. The original zero divisor still comes first.
```
ambientcohom O(-9,0,5,1,-3,2,-2,3,-2);
ambientcohom O(9,-6,-5,-3,2,-3,1,-4,1);
```

#tab((0.93fr, 1.53fr, 1.53fr, 0.52fr), ([Version], [$D$], [$K_X-D$], [$chi(D)$]),
  [v0.32], [$(0,0,15,3,41,0)$], [$(0,41,3,15,0,0)$], [53],
  [v0.33 and later], [$(0,1,16,3,41,0)$], [$(0,41,3,16,1,0)$], [53],
)

The support `s2*s6*s7*v1*y` consists of a cycle of four edges and a separate point. There is one matching exponent vector for $D$. Losing one dimension in each of $H^1$ and $H^2$ leaves $chi(D)=sum_i (-1)^i h^i$ unchanged.

Serre duality pairs $p$ with $-bold(1)-p$, so its negative support becomes the complement. The old computation also lost the corresponding pair in degrees three and four for $K_X-D$. Both rows therefore pass the reversal test. The answer in the second row agrees with direct enumeration and reduced homology.

== How small can the fan be?
For a complete simplicial fan of dimension $d$, suppose a support contributes in degrees $i<j$. The empty and full supports contribute only at the endpoints. Nonzero reduced homology in degree $j-1$ needs at least $j+1$ vertices. With exactly that many the complex must be the simplex boundary and cannot have lower reduced homology. Thus $|U| >= j+2$.

Complementary support duality gives degrees $d-j$ and $d-i$ on $U^c$, so $|U^c| >= d-i+2$. Adding yields
$ r = n-d >= j-i+4 >= 5. $
The four-blowup example attains this bound. It concerns this particular loss of contributions. Other issues such as integer overflow have different causes.

#note[Checking old data.][Rerun the original twists in the current version. Compare the full vectors and inspect `--integrated` for a repeated support in different degrees of the same request. A possible support affects a twist only when its exponent count is positive.]

#pagebreak()
= Which classes give line bundles? <cartier>
#lead[On a smooth toric variety every integral invariant divisor is Cartier. On a singular variety the grading may describe a wider set of divisorial sheaves. The notation `O(...)` alone makes no local freeness check.]

== A test on each maximal cone
Assume that $Q$ gives the full torsion-free class group. On the ordinary toric variety, a class $D$ is Cartier exactly when it has a representative that vanishes on the rays of each maximal cone $sigma$, choosing the representative separately for each cone. Solve
$ Q_(sigma^c) z = D quad "over the integers" $
using only columns outside $sigma$. Every cone must pass. Rational solutions alone are insufficient. For the lattice formulation see #link("https://arxiv.org/pdf/1803.01612#page=16")[Rossi and Terracini, equation 6].

== The SU(8) fan
In `examples/P31SU8.in` there are 15 coordinates, 10 charges and 60 maximal cones. Of the 60 complementary matrices, 42 have absolute determinant one and 18 have absolute determinant two. The latter impose three independent checks, six cones per check. Number the charge entries starting at one. *All three sums must be even.*

#block(width: 100%, inset: 9pt, fill: mist)[
  $ D_2 quad quad D_3+D_4+D_5+D_6 quad quad D_3+D_4+…+D_10 $
]

For instance, on the cone $sigma={v_1,v_2,v_3,y,z}$ only $x$ outside the cone has a nonzero second charge, namely 2. Hence an odd $D_2$ already fails this chart. The first two regression cases below are useful tests of multiplicities for divisorial sheaves. The last two pass all 60 charts.

#tab((2.3fr, 0.85fr, 1.35fr), ([Class in file order], [Failed charts], [Dimensions]),
  [`(4,-1,-2,1,0,-1,0,0,0,1)`], [12], [$(0,1,1,0,0,0)$],
  [`(4,-3,-2,0,0,-2,0,0,-1,-1)`], [6], [$(0,2,1,0,0,0)$],
  [`(-1,0,2,-1,0,1,-1,0,1,0)`], [*0*], [$(0,1,1,0,0,0)$],
  [`(4,0,-2,1,1,-2,1,0,0,-1)`], [*0*], [$(15,2,1,0,0,0)$],
)

== Try the two line bundles
Append these requests to the file. The supplied zero divisor is also Cartier.
```
ambientcohom O(-1,0,2,-1,0,1,-1,0,1,0);
ambientcohom O(4,0,-2,1,1,-2,1,0,0,-1);
```
The first request adds a class in each of $H^1$ and $H^2$ from `s1*s4*s7*s8*v1`. The second has unequal factors 2 and 1 on `s2*s3*s6*x*z` and 15 global sections.

#part("Inside the solver")
= Compute the multiplicities <solver>
#lead[For 39 generators there are $2^39$ possible selections. Many of them cover the same coordinates, and many ideals split into smaller ones. The solver never visits individual selections.]

== Split the ideal into independent parts
Two generators belong to the same part if they share a coordinate, directly or through a chain of other generators. The complex $Delta$ is the join of the complexes of these parts. A support is a union $U_1 union U_2$ of one support from each part, and by the Künneth formula
$ m_i (U_1 union U_2) = sum_(j+k=i) m_j (U_1) m_k (U_2). $
This covers products and projective bundles over them. The solver only stores the lists of the parts.

== Tabulate the unions of generators
Coordinates are sorted by name and assigned distinct bits of a 64-bit mask. A bitwise inclusive OR computes the union of two supports. Let $T_k (U)$ count the ways to choose $k$ generators whose union is exactly $U$. They have secondary degree $|U|-k$. The table holds the alternating sums $e(U)=sum_k (-1)^k T_k (U)$ and starts with $e(emptyset)=1$. For each generator $G$, set $e(U)=0$ if $G subset.eq U$, because the selections with and without $G$ cancel. Then update from all other unions
$ e(U union G) arrow.l e(U union G) - e(U). $

#tab((1.03fr, 1.57fr, 1fr, 1fr, 1.2fr), ([Geometry], [Selections], [Steps], [Unions], [With classes]),
  [dP₃], [512], [115], [46], [34],
  [Four blowups], [16,384], [681], [163], [98],
  [SU(7)], [536,870,912], [13,680], [3,412], [1,840],
  [SU(8)], [549,755,813,888], [45,760], [7,468], [4,472],
)
#caption[Use `--nomonomfile --verbose1` to see these statistics. The ideals for SU(7) and SU(8) have two parts, whose unions multiply. Within one part, the number of unions can grow exponentially.]

== Recover every surviving degree
For each union $U$ the solver uses the smaller one of two equivalent complexes.

- *Induced complex.* List up to 65,536 faces of the fan and restrict them to $U$. Quotient by the closed star of a vertex in $U$. This star is contractible, so the smaller relative complex preserves reduced homology.
- *Generator complex.* A Lyubeznik resolution provides a selection of generator covers. Up to 16 generators or more than 65,536 faces always lead to this complex.

Both routes use signed boundaries. In each degree, subtract the incoming and outgoing ranks from the chain dimension. Modular ranks give lower bounds over $QQ$. A matching upper bound or enough primes to bound all larger minors certifies the answer. The solver then checks the alternating sum against $e(U)$.

#pagebreak()
= Count exponents and reuse work <cache>
#lead[Once the supports are known, each divisor requires its own lattice counts. The same count multiplies every secondary factor for a given support.]

== Count integer points
First shorten the rows of $Q$ against each other and solve $Q p=D$ using pivots of $+1$ or $-1$. If there is none, steps of the Euclidean algorithm on the variables create one. These substitutions preserve integrality. The solver then imposes the sign of each original exponent. For integer $p_j$, a negative sign means $p_j <= -1$.

Fourier–Motzkin projection eliminates variables one at a time. Lifting restores them in reverse order, checking that a partial point admits an integer continuation. For example, $2x+3y=1$ has nonnegative real solutions but no nonnegative integer solution. The last two variables contribute the lattice points of a polygon through sums of $floor((a x+b)\/m)$, which the Euclidean algorithm evaluates. Equal partial problems are counted once. If a count takes many steps, the solver also tries a sequence that begins with the longest variables, and the variables without the Euclidean steps.

A contradiction between the inequalities comes from the signs of a few exponents. No support with the same signs in these places has a solution, whatever its other signs are. The solver collects these reasons and skips all supports they apply to. For the zero divisor on the SU(8) fan it examines 38 of 4,472 supports.

For large coefficients or many inequalities, the solver hands the support to the bundled PolyLib 6.01. Run `--verbose2` to see how many supports each method handled.

== Cache the part that depends on the fan
Copy `examples/P31SU8.in` to `su8.in` in the release directory. Then run
```
./cohomcalg --showtime su8.in
./cohomcalg --in="ambientcohom O(-1,0,2,-1,0,1,-1,0,1,0);" su8.in
```

By default the first run writes `su8.in.monoms`. The next run can reuse its multiplicities and count points for both requested divisors. When using only `--in`, give an explicit `monomialfile` path if you want a cache.

- Format 10002 records the dimension, counts of coordinates and generators, ordered generator masks and the support factors in each degree. It omits charges and divisors. Reordering the SR generators can cause a cache miss.
- Files from v0.33 and later versions are compatible. Files from v0.32 are rejected and recomputed. Other nonempty files are never overwritten. Use `--nomonomfile` for an independent fresh run.
- The file lists all combinations of independent parts. It is not written if there are more than 100,000 and the calculation takes fewer steps, because reading would take longer.

#note[What to expect on SU(8).][There are 4,472 supports with nonzero multiplicities. Of these, 152 have complete cancellation in the alternating sum and 16 have partial cancellation. For the trivial bundle only the empty support contributes a point.]

#pagebreak()
= Solve the exact sequences <sequences>
#lead[For a bundle on a subvariety $S$, the program replaces everything by line bundles on $X$. The long exact sequences then relate the dimensions by linear equations and inequalities.]

== Why numbers stay open
An exact sequence $0 arrow.r A arrow.r B arrow.r C arrow.r E arrow.r 0$ with the middle map $f colon B arrow.r C$ gives
$ dim A = dim B - op("rank") f, quad dim E = dim C - op("rank") f. $
Even if $dim B$ and $dim C$ are known, the rank of $f$ can remain open. It can depend on the equations of $S$ and on the maps that define the bundle.

== One system for all sequences
The Koszul resolution and those of exterior powers have more than three terms. The program splits them into short exact sequences and introduces an unknown for each cohomology group of the new sheaves. The long exact sequence of $0 arrow.r A arrow.r B arrow.r C arrow.r 0$ contains the dimensions
$ d_1 = h^0 (A), quad d_2 = h^0 (B), quad d_3 = h^0 (C), quad d_4 = h^1 (A), quad ... $
Exactness means that the maps have the ranks $d_k - d_(k-1) + d_(k-2) - ...$. None of them is negative, and the last one is zero. This last equation relates the Euler characteristics.

The program solves the equations of all sequences together, with exact fractions. Linear programming then finds the smallest and the largest value of each dimension that is still open.

== Additional relations
- Serre duality on $S$, $h^i (S,W) = h^(d-i) (S, W^* times.o K_S)$ for $d = dim S$ and $K_S = (K_X + sum_j F_j)|_S$. The dual bundle has different sequences, which often fix the remaining numbers.
- $Lambda^k V = Lambda^(n-k) V^* times.o det V$ for a bundle $V$ of rank $n$.
- The Hodge symmetries $h^(p,q)=h^(q,p)=h^(d-p,d-q)$ of a smooth $S$.
- $h^i (V times.o V^*) >= h^i (cal(O)_S)$, because the multiples of the identity are a direct summand.

== The tangent bundle of the quintic
The Euler sequence gives $h^0 (T_X|_S) = 5 dot 5 - 1 = 24$ and $h^1 (T_X|_S) = 0$. The normal bundle $cal(O)_S (5)$ has $126-1=125$ sections. Hence $h^1 (T_S) = 125 - 24 + h^0 (T_S)$, and the sequences alone do not fix $h^0 (T_S)$. The Hodge symmetry $h^0 (T_S) = h^(2,0) = h^(0,2) = h^2 (cal(O)_S) = 0$ does, so that $h^1 (T_S)=101$.

#pagebreak()
= Compute maps for general equations <maps>
#lead[Exact sequences only know dimensions. With the word `generic` the program works with the maps themselves and chooses random coefficients for the equations.]

== A complex of line bundles
The program replaces a bundle on $S$ by a complex of sums of line bundles on $X$ with the same cohomology. The equations $f_j$ are the maps in the Koszul resolution of $cal(O)_S$. The Euler sequence contains the coordinates $x_i$, and the normal bundle sequence the derivatives $partial_i f_j$. For a monad the entries of $alpha$ or $beta$ are random polynomials as well. Duals, exterior powers and tensor products of these complexes describe the other bundles.

== Laurent monomials as a basis
The cohomology of a line bundle on $X$ has a basis of Laurent monomials, each with the classes of $Delta_U$ from #see(<formula>). A polynomial maps each monomial to a sum of monomials. If a coordinate disappears from the denominator, the class is restricted to a smaller $Delta_U$. Let $partial$ be the differential of the complex of line bundles on cochains. Between the classes on $X$ it becomes
$ delta = pi partial iota - pi partial h partial iota + pi partial h partial h partial iota - ... $
Here $iota$ chooses a cocycle for each class, $pi$ takes the class of a cocycle and $h$ inverts the coboundary of $Delta_U$ where this is possible. The first term maps between groups of the same degree on $X$. Each $h$ lowers this degree by one, so that the sum is finite. This is the homological perturbation lemma. With $C^i$ for the sum of all groups on $X$ that contribute to degree $i$,
$ h^i (S,W) = dim C^i - op("rank") delta_i - op("rank") delta_(i-1). $

== Ranks modulo two primes
The program finds the ranks by elimination modulo 2147483647 and 2147483629. For general coefficients, each rank has its largest possible value. A random choice modulo a prime can only lead to a smaller one, and this is very improbable. Several tests would notice most errors.
- Both primes have to give the same dimensions.
- The lower half of the dimensions comes from the bundle and the upper half from its Serre dual. If $dim S$ is odd, the Euler characteristic tests them. Otherwise it gives the middle dimension.
- The result has to satisfy the linear system on #see(<sequences>).

All this needs a complete intersection $S$, for the tangent bundle also a smooth one, and maps of the full rank. The test on #see(<warnings>) decides this before the calculation. If the test is not complete, the result says so with a note.

#pagebreak()
= Troubleshoot a calculation <limits>
#lead[Start with one request, a fresh support table and small charges. Record the version in the banner and save both the result and the diagnostic stream.]

```
./cohomcalg --nomonomfile --checkserre --verbose2 x.in >out 2>log
```

== Unexpected dimensions
Check the order of the charge entries against each `vertex`, including the signs. Confirm the dimension $n-r$ and the minimal nonfaces for this phase of the fan. Changing a `PIC` label or the displayed ray vectors has no effect. If a batch is longer than expected, check for requests already in the file before `--in` was appended.

Use the zero divisor as a first check on a complete toric variety. It should give one section and zero higher cohomology. For another independent check, compare $h^0$ of a positive twist with a direct count of homogeneous polynomials of that degree in the Cox ring. A successful duality check alone cannot detect every error.

== Large numbers or failed counting
The dimension accumulator checks the unsigned 64-bit limit before adding a weighted count. Intermediate arithmetic also has finite range. Infinitely many rational functions indicate that the ideal does not belong to a complete fan. If the ideal is impossible for the charges, the error names coordinates that it allows to vanish together. Look for the generator that should forbid this.

#note("A small answer can still overflow.", warn: true)[Take eight coordinates $a,…,h$ with the generators $a b$, $c$, …, $h$, so that $c$ to $h$ never vanish, and the charge rows $a+b+2^20 (c-f)$, $488619 d-c$, $688773 e-d$, $e$, $488619 g-f$, $688773 h-g$ and $h$. For the class $(2,-169634,-93848,2600,-169634,-93848,2600)$, all exponents but $a$ and $b$ are fixed, and $c=f$ reaches $8.75 dot 10^14$. The answer is $(3,0)$, but the program stops with an overflow error. Versions before v0.42 abort.]

For a unimodular matrix $A$, the charges $A Q$ and the class $A D$ describe the same exponents. Since v0.42 the solver looks for a short basis itself, so that a large $A$ rarely does any harm. Dividing a charge by an arbitrary integer can change the grading.

== Slow runs and large files
Compare the two times reported by `--showtime`. If computing the support table dominates, reuse a cache for subsequent twists. If counting dominates in a batch, set `--threads` to the number of processor cores you want to use. The exact sequences and the calculation for general equations use one core. Under a limit on the address space such as `ulimit -v`, each thread also needs room for its stack. Degrees in the thousands take longer in dimension four and above, and with an `action` even degrees in the hundreds can. Inspect the projection and PolyLib totals with `--verbose2`. Avoid the full sequence listing on large inputs.

#caption[For a reproducible report, include the smallest complete input, exact command, platform, program version, exit status, stdout and stderr. Contact details are on #see(<cite>).]
