#import "style.typ": *
#import "figures.typ": restriction, hodge-diamond
#part("Subvarieties and bundles")

// tests/regression.py runs the commands of this chapter and compares the output.
// The words input, excerpt, run and output behind the quotes select the blocks.
= Bundles on a quintic <bundles>
#lead[Let $S$ be the common zero locus of general polynomials on a toric variety $X$. Starting with v0.50 the program also computes the cohomology of line bundles, the tangent bundle and other bundles on $S$.]

The quintic threefold in $PP^4$ is the zero locus of a polynomial of degree 5. The file `examples/Quintic.in` describes $PP^4$ as usual. The next statements add the quintic and three requests.
```excerpt
subvariety [( 5 )];
cohom O( 2 );
cohom Tangent;
cohom HodgeDiamond;
```
```run
./cohomcalg examples/Quintic.in
```
After the results for $PP^4$ itself, the program prints
```output
Cohomology on the complete intersection S:
==========================================
    dim H^i(S; O(2)) = (15, 0, 0, 0)

    dim H^i(S; Tangent) = (0, 101, 1, 0)

    HodgeDiamond, h^{p,0}, h^{p,1}, ... for p = 0, 1, ...
        1  0  0  1
        0  1  101  0
        0  101  1  0
        1  0  0  1
        Euler characteristic -200
```

== Read the answer
The quintic has dimension three. Each vector therefore has the four entries $h^0,...,h^3$, one less than for $PP^4$.

- The line bundle $cal(O)_S (2)$ has 15 sections, the quadrics in five variables.
- The tangent bundle $T_S$ has $h^1=101$. This is the number of deformations of the complex structure of $S$. The number $h^2 (T_S)=1$ is $h^(2,2)=h^(1,1)$, because $T_S = Lambda^2 T_S^*$ on a Calabi–Yau threefold.
- The Hodge diamond is printed as a table. Row $p$ and column $q$ contain $h^(p,q)=h^q (S, Lambda^p T_S^*)$, both starting with zero.

Only the degrees of the equations are needed. The results hold for all equations of these degrees that define a smooth complete intersection, unless the program says otherwise.

#pagebreak()
= Statements for subvarieties <statements>
#lead[Three statements describe $S$, a bundle and a group action. Two more ask for results. All of them can be combined with `ambientcohom` requests.]

```
subvariety [(1,4),(1,4)];
monad [(1,0),(0,1),(0,1),(0,1),(0,2)], [(1,5)], 1;
action 2 (0,0,0,0,0,0,1), (0,0);
cohom Tangent(1,0) generic;
equivariantcohom O(5,3);
```

- `subvariety` lists the charges of the equations. There can be as many equations as $X$ has dimensions. Without this statement $S$ is the ambient space $X$.
- `monad` defines a bundle $V$ by two lists of charges and the number $r$ of trivial summands, see #see(<monads>).
- `action` defines a cyclic group that multiplies the coordinates by roots of unity, see #see(<characters>). Several `action` statements define a product of such groups.
- `cohom` asks for the cohomology of a bundle on $S$, and `equivariantcohom` for the dimension of each character.

Use `subvariety` and `monad` at most once.

== Names of the bundles
The charges of a line bundle behind the name give a twist. For example `Tangent(1,0)` is $T_S times.o cal(O)_S (1,0)$.
#tab((2.1fr, 1.6fr, 0.7fr), ([Name], [Bundle], [Twist]),
  [`O(2,8)`], [Line bundle $cal(O)_S (2,8)$], [required],
  [`Tangent`, `Cotangent`], [$T_S$ and $T_S^*$], [optional],
  [`Lambda2Tangent`, `Lambda2Cotangent`], [$Lambda^2 T_S$ and $Lambda^2 T_S^*$], [optional],
  [`Monad`, `DualMonad`], [$V$ and $V^*$], [optional],
  [`Lambda2Monad`, `Lambda2DualMonad`], [$Lambda^2 V$ and $Lambda^2 V^*$], [optional],
  [`EndTangent`, `EndMonad`], [$T_S times.o T_S^*$ and $V times.o V^*$], [none],
  [`HodgeDiamond`], [$Lambda^p T_S^*$ for all $p$], [none],
)
Any digit from 0 to 9 can replace the 2 of the exterior powers.

== Words behind a bundle
The word `generic` asks for the dimensions that the exact sequences leave open, see #see(<generic>). The word `simple` is available for `EndTangent` and `EndMonad`. It states that all global endomorphisms are multiples of the identity, see #see(<unknowns>).

#pagebreak()
= Restrict a line bundle <koszul>
#lead[Let $S$ be the zero locus of a nonzero section of $cal(O)_X (F)$. Twisting its ideal sequence by $cal(O)_X (E)$ relates two line bundles on $X$ to the one on $S$.]

$ 0 arrow.r cal(O)_X (E-F) arrow.r cal(O)_X (E) arrow.r cal(O)_S (E) arrow.r 0 $

== The quintic again
For $X=PP^4$, $F=5$ and $E=2$ the sequence contains the twists $-3$ and $2$. These are the two `ambientcohom` requests in `examples/Quintic.in`. All groups of the first bundle vanish. The second one has fifteen sections and no higher cohomology. Hence the restriction of sections to $S$ is an isomorphism.

#restriction

== Two equations of degree (1,4)
For two equations with the classes $F_1$ and $F_2$, the Koszul resolution has three terms on $X$,
$ 0 arrow.r cal(O)_X (E-F_1-F_2) arrow.r cal(O)_X (E-F_1) plus.o cal(O)_X (E-F_2) arrow.r cal(O)_X (E) arrow.r cal(O)_S (E) arrow.r 0. $
The file `examples/WCP111113.in` describes a resolution of the weighted projective space $PP^5_(1,1,1,1,1,3)$. There $S$ is a Calabi–Yau threefold with two equations of the class $(1,4)$. The file asks for $E=(2,8)$. The next command adds the terms on $X$.
```run
./cohomcalg --in="ambientcohom O(0,0); ambientcohom O(1,4);
  ambientcohom O(2,8);" examples/WCP111113.in
```
```output
    dim H^i(A; O(   0,   0 )) = (   1,   0,   0,   0,   0,   0 )

    dim H^i(A; O(   1,   4 )) = (  75,   0,   0,   0,   0,   0 )

    dim H^i(A; O(   2,   8 )) = ( 636,   0,   0,   0,   0,   0 )
```
```output
    dim H^i(S; O(2,8)) = (487, 0, 0, 0)
```
The higher groups on $X$ vanish, so that $h^0 = 636 - 2 dot 75 + 1 = 487$. With nonzero higher groups the program splits the resolution into short exact sequences and solves all of them together, see #see(<sequences>).

#pagebreak()
= Tangent bundle and Hodge numbers <hodge>
#lead[The charges of the coordinates and of the equations determine the tangent bundle. Its exterior powers lead to all Hodge numbers of $S$.]

Let $D_i$ be the classes of the $n$ coordinates, $F_j$ those of the equations and $r$ the number of charges. The Euler sequence and the normal bundle sequence are
$ 0 arrow.r cal(O)_S^r arrow.r ⨁_i cal(O)_S (D_i) arrow.r T_X|_S arrow.r 0, quad
  0 arrow.r T_S arrow.r T_X|_S arrow.r ⨁_j cal(O)_S (F_j) arrow.r 0. $
The second one needs a smooth $S$. The program uses similar sequences for the exterior powers.

== A fourfold
The file `examples/Fourfold.in` contains a Calabi–Yau fourfold from #arxiv("0912.3524"). Two equations define it in a toric variety of dimension six.
```excerpt
subvariety [( 6, 6, 6, 6, 0 ), ( 0, 0, 2, 1, 1 )];
cohom HodgeDiamond;
```
```run
./cohomcalg examples/Fourfold.in
```
```output
        1  0  0  0  1
        0  5  0  1115  0
        0  0  4524  0  0
        0  1115  0  5  0
        1  0  0  0  1
        Euler characteristic 6768
```
The figure shows the same numbers as a diamond. Its row $k$ contains all $h^(p,q)$ with $p+q=k$, and their sum is the Betti number $b_k$.

#hodge-diamond
$ chi(S) = sum_(k=0)^8 (-1)^k b_k = 1+5+6756+5+1 = 6768 $

#pagebreak()
= Bundles from monads <monads>
#lead[A monad describes a bundle by two maps between sums of line bundles. Many bundles in compactifications of the heterotic string are of this kind.]

Consider two maps $alpha$ and $beta$ with $beta alpha = 0$. At each point of $S$, let $alpha$ be injective and $beta$ surjective. They define the bundle $V = ker beta \/ op("im") alpha$ on $S$,
$ cal(O)_S^r limits(arrow.r.long)^alpha
  ⨁_k cal(O)_S (N_k) limits(arrow.r.long)^beta
  ⨁_i cal(O)_S (M_i). $
The statement `monad` contains the list of the $N_k$, the list of the $M_i$ and the number $r$. For $r=0$ the bundle is the kernel of $beta$. With an empty second list `[]` it is the cokernel of $alpha$.

== A bundle of rank three
In `examples/WCP111113.in` the bundle has rank $5-1-1=3$ and a trivial determinant.
```excerpt
monad [( 1, 0 ), ( 0, 1 ), ( 0, 1 ), ( 0, 1 ), ( 0, 2 )],
      [( 1, 5 )], 1;
```
```run
./cohomcalg examples/WCP111113.in
```
```output
    dim H^i(S; Monad) = (0, 101, 1, 0)
        This assumes that the bundle exists, which was not
        completely checked
```
Here the charges alone fix all dimensions, and $V^*$ has $(0,1,101,0)$. With two maps the program cannot tell whether $beta alpha = 0$ is possible, and the results say so.

== Does the bundle exist?
Not every list of charges belongs to a bundle. Save the geometry without the other statements as `wcp.in` and try $r=2$.
```input
vertex x1 | GLSM: (1,3);   vertex x2 | GLSM: (0,1);
vertex x3 | GLSM: (0,1);   vertex x4 | GLSM: (0,1);
vertex x5 | GLSM: (0,1);   vertex x6 | GLSM: (1,0);
vertex x7 | GLSM: (0,1);   srideal [x1*x6, x2*x3*x4*x5*x7];
```
```run
./cohomcalg --in="subvariety [(1,4),(1,4)]; cohom Monad;
  monad [(1,0),(0,1),(0,1),(0,1),(0,2)], [(1,5)], 2;" wcp.in
```
```output
    Monad: There is no bundle for the charges of the monad. The
    Euler characteristic of its exterior power 2 would be wrong.
```
A bundle of rank two with a trivial determinant satisfies $V tilde.equiv V^*$. Serre duality on the Calabi–Yau threefold then gives the Euler characteristic 0, but the charges give $-100$. For each $p$ from the rank of $V$ to the dimension of $S$, the program compares the Euler characteristic of $Lambda^p V^*$ with that of $det V^*$ or zero. It also tests whether general maps have the full rank at each point of $S$, see #see(<warnings>).

#pagebreak()
= Read open dimensions <unknowns>
#lead[An exact sequence determines the dimensions of its groups only up to the ranks of some maps. The program prints what is certain, and a range for the rest.]

== Parameters and ranges
Ask for the endomorphisms $T_S times.o T_S^*$ of the tangent bundle of the quintic.
```run
./cohomcalg --in="cohom EndTangent;" examples/Quintic.in
```
```output
    dim H^i(S; EndTangent) = (a1, a2, a2, a1)
        1 <= a1 <= 25
        224 <= a2 <= 498
```
The letters `a1` and `a2` stand for unknown dimensions. The same letter means the same number everywhere in one result. Other results use the letters again for different numbers. The actual value lies in the range, but not every number of the range has to occur for some choice of the equations. An entry such as `100+a1` follows from the parameter. For very large numbers the printed range can be wider than the sequences require.

== Simple bundles
A bundle is simple if all its global endomorphisms are multiples of the identity. This holds for stable bundles, such as the tangent bundle of the quintic. State this with the word `simple`.
```run
./cohomcalg --in="cohom EndTangent simple;" examples/Quintic.in
```
```output
    dim H^i(S; EndTangent) = (1, a1, a1, 1)
        224 <= a1 <= 474
        This assumes that the bundle is simple, which was not
        completely checked
```
The exact sequences cannot confirm this assumption. If they exclude it, the answer is `The bundle is not simple.` Together with `generic`, the program finds it out itself.

== What to do with a range
- Compare the range with a condition from geometry or physics. The bounds hold for every smooth $S$ with these charges and for all maps that define the bundle.
- Ask for the dimensions for general equations with the word `generic` on #see(<generic>).

#pagebreak()
= Dimensions for general equations <generic>
#lead[With the word `generic` the program chooses the equations and maps at random and computes the ranks that the exact sequences leave open.]

```run
./cohomcalg --in="cohom EndTangent generic;" examples/Quintic.in
```
```output
    dim H^i(S; EndTangent) = (1, 224, 224, 1)
        for general equations, computed with random coefficients
        modulo two primes
```
Here the word `simple` is not needed, because the calculation finds $h^0=1$. If the sequences already fix all dimensions, the result has no such line and holds for all equations.

== What the result means
General equations are all except those that satisfy certain additional algebraic conditions. For special equations or maps the dimensions can be larger. The next bundle $V$ on the quintic is the kernel of a map $cal(O)_S (1)^5 arrow.r cal(O)_S (5)$. Five polynomials of degree 4 define this map.
```run
./cohomcalg --in="monad [(1),(1),(1),(1),(1)], [(5)], 0;
  cohom Monad; cohom Monad generic;" examples/Quintic.in
```
```output
    dim H^i(S; Monad) = (a1, 100+a1, 0, 0)
        0 <= a1 <= 25

    dim H^i(S; Monad) = (0, 100, 0, 0)
        for general equations and maps, computed with random
        coefficients modulo two primes
```
If the five polynomials are the derivatives of the equation $P$ of the quintic, then $sum_i x_i partial_i P = 5 P$ vanishes on $S$. The coordinates $(x_1,...,x_5)$ are a section of $V$, and $h^0 (V) >= 1$ for this special map.

== Conditions and limits
- For a monad, $r$ has to be zero or the second list empty. Otherwise the pairs of maps with $beta alpha=0$ can form several families.
- All entries of the maps have to be polynomials in the coordinates. The program keeps the range and prints the reason if there are other maps on $S$.
- The range also remains if a matrix has more than 50,000 rows or if the calculation needs too much time or memory.
- The numbers are ranks modulo the primes 2147483647 and 2147483629. An unlucky choice of the coefficients is very improbable but not excluded. The calculation on #see(<maps>) explains this.

#pagebreak()
= Group actions and characters <characters>
#lead[A finite abelian group can multiply the coordinates by roots of unity. The program then splits each cohomology group into the parts that belong to the characters of the group.]

The statement `action` contains the order $m$ of a cyclic group and a power for each coordinate, in the order of the `vertex` statements. The generator multiplies $x_i$ by $omega^(w_i)$ with $omega = e^(2 pi i\/m)$. In a result, `character k` stands for the part that the generator multiplies by $omega^k$.

== A free quotient of the quintic
Let the generator of $ZZ_5$ multiply $x_i$ by $omega^(i-1)$.
```run
./cohomcalg --in="action 5 (0,1,2,3,4);
  equivariantcohom Tangent;" examples/Quintic.in
```
```output
    dim H^i(S; Tangent, character 0) = (0, 21, 1, 0)

    dim H^i(S; Tangent, character 1) = (0, 20, 0, 0)
```
The characters 2, 3 and 4 give the same numbers as 1. The action has no fixed points on a general invariant quintic, so that the invariant part belongs to the smooth quotient $S\/ZZ_5$ with $h^(2,1)=21$ and $h^(1,1)=1$.

== Equations with a character
The equations are invariant unless a second list contains their characters. For example, `action 3 (0,1,2), (1);` belongs to an equation that the generator multiplies by $omega$. On $S$ the results of `equivariantcohom` hold for equations with these characters, and those of `cohom` for equations with the given charges. The lift of the action to $cal(O)(E)$ is the one on the polynomials of degree $E$. The coordinates themselves have the characters $w_i$.

== The ambient fivefold
Without `subvariety` the bundle lives on $X$. With `wcp.in` from #see(<monads>) and the involution $x_7 mapsto -x_7$, even powers of $x_7$ are invariant, also in a denominator.
```run
./cohomcalg --in="action 2 (0,0,0,0,0,0,1);
  equivariantcohom O(5,3);" wcp.in
```
```output
    dim H^i(S; O(5,3), character 0) = (25, 0, 0, 0, 155, 0)

    dim H^i(S; O(5,3), character 1) = (11, 0, 0, 0, 250, 0)
```

== Limits
All characters together can number up to 10,000. Charges in the hundreds can take much longer with an action than without it. Permutations of the coordinates are not available, and neither are actions on a monad bundle.

#pagebreak()
= A character check on dP₃ <charactercheck>
#lead[A denominator can contribute more than one class. This example from the literature tests whether the split into characters counts all of them.]

On $"dP"_3$ take $D=(-5,-1,-1,-1)$ and multiply $u_2$ and $u_6$ by the same primitive cube root of unity $omega$. This is the action of equation 128 in #arxiv("1010.3717") after translating its coordinate labels.
```run
./cohomcalg --in="action 3 (0,1,0,0,0,1);
  equivariantcohom O(-5,-1,-1,-1);" examples/dP3.in
```
```output
    dim H^i(S; O(-5,-1,-1,-1), character 0) = (0, 4, 0)

    dim H^i(S; O(-5,-1,-1,-1), character 1) = (0, 4, 0)

    dim H^i(S; O(-5,-1,-1,-1), character 2) = (0, 4, 0)
```

== Count by hand
Write the exponent vector as
$ p=(-a,-b,-c,a-1,b-1,c-1), quad a,b,c >= 1, quad a+b+c=5. $
The character is $omega^(p_2+p_6)$. All six terms have the denominator variables $u_1 u_2 u_3$ and the factor two, see #see(<delpezzo>).

#tab((0.9fr, 1.8fr, 0.9fr, 1.15fr), ([Character], [Triples $(a,b,c)$], [Rationoms], [Classes in $H^1$]),
  [$1$], [$(1,3,1)$, $(2,1,2)$], [2], [4],
  [$omega$], [$(1,1,3)$, $(2,2,1)$], [2], [4],
  [$omega^2$], [$(1,2,2)$, $(3,1,1)$], [2], [4],
)
Each character occurs four times, as in equation 134 of the paper.

#pagebreak()
= Example: an SO(10) model <heterotic>
#lead[In the heterotic string, a bundle $V$ of rank four with trivial determinant on a Calabi–Yau threefold breaks one $E_8$ to $"SO"(10)$. The cohomology of $V$ and its powers counts the matter fields.]

Let $V$ be the kernel of a map $cal(O)_S (1)^8 arrow.r cal(O)_S (2)^4$ on the quintic. Its rank is $8-4=4$ and its first Chern class $8-2 dot 4=0$.
```run
./cohomcalg --in="monad [(1),(1),(1),(1),(1),(1),(1),(1)],
  [(2),(2),(2),(2)], 0;
  cohom Monad generic; cohom Lambda2Monad generic;
  cohom EndMonad generic;" examples/Quintic.in
```
```output
    dim H^i(S; Monad) = (0, 20, 0, 0)
```
```output
    dim H^i(S; Lambda2Monad) = (0, 0, 0, 0)
```
```output
    dim H^i(S; EndMonad) = (1, 81, 81, 1)
```
Each result has the additional line that it holds for general equations and maps.

== Read the spectrum
#tab((1.25fr, 1.6fr, 0.8fr), ([Field], [Cohomology], [Number]),
  [Families $bold(16)$], [$H^1 (V)$], [20],
  [Antifamilies $overline(bold(16))$], [$H^1 (V^*)$, dual to $H^2 (V)$], [0],
  [Higgs fields $bold(10)$], [$H^1 (Lambda^2 V)$], [0],
  [Bundle moduli], [$H^1 (op("End") V)$], [81],
)
The difference of the first two numbers is the index, which the charges alone determine. The other numbers can depend on the maps.

== What general maps hide
Without `generic` the same request for $Lambda^2 V$ gives a range.
```run
./cohomcalg --in="monad [(1),(1),(1),(1),(1),(1),(1),(1)],
  [(2),(2),(2),(2)], 0; cohom Lambda2Monad;" examples/Quintic.in
```
```output
    dim H^i(S; Lambda2Monad) = (0, a1, a1, 0)
        0 <= a1 <= 700
```
Hence a model with Higgs fields in the $bold(10)$ is not excluded, but it needs special maps. The number $h^0 (op("End") V)=1$ says that $V$ is simple. This is necessary for a stable bundle but does not prove the stability.

#pagebreak()
= Example: divisors of a threefold <divisors>
#lead[A divisor $D$ of a Calabi–Yau threefold is a complete intersection with one more equation. The numbers $h^i (cal(O)_D)$ decide which effects a brane on $D$ can cause.]

The resolved space $PP^4_(1,1,1,6,9)$ contains an elliptic Calabi–Yau threefold over $PP^2$ with an equation of the class $(6,0)$. Save it with the divisor $z=0$ as `section.in`.
```input
vertex x  | GLSM: (2,0);    vertex y  | GLSM: (3,0);
vertex z  | GLSM: (1,-3);   vertex u1 | GLSM: (0,1);
vertex u2 | GLSM: (0,1);    vertex u3 | GLSM: (0,1);
srideal [x*y*z, u1*u2*u3];
subvariety [(6,0), (1,-3)];
cohom HodgeDiamond;
```
```output
        1  0  0
        0  1  0
        0  0  1
        Euler characteristic 3
```
These are the Hodge numbers of $PP^2$. The first row contains $h^i (cal(O)_D) = (1,0,0)$. Such a divisor has no deformations, and an instanton on it can contribute to the superpotential.

== A divisor that moves
Replace the second equation by the class $(0,1)$ of $u_1=0$.
```input
vertex x  | GLSM: (2,0);    vertex y  | GLSM: (3,0);
vertex z  | GLSM: (1,-3);   vertex u1 | GLSM: (0,1);
vertex u2 | GLSM: (0,1);    vertex u3 | GLSM: (0,1);
srideal [x*y*z, u1*u2*u3];
subvariety [(6,0), (0,1)];
cohom HodgeDiamond;
```
```output
        1  0  2
        0  30  0
        2  0  1
        Euler characteristic 36
```
Now $h^2 (cal(O)_D)=2$. By Serre duality this is the number of deformations of $D$ in the threefold, here the lines in $PP^2$ over which $D$ lies. For the threefold itself, `subvariety [(6,0)];` gives $h^(1,1)=2$ and $h^(2,1)=272$.

#pagebreak()
= Check the geometry <geometry>
#lead[The sequences assume that $S$ is a complete intersection, and the tangent bundle also needs a smooth $S$. The program tests both for general equations with the given charges and prints a warning if they fail.]

== A singular ambient space
A polynomial of degree 8 on $PP^4_(1,1,2,2,2)$ defines a Calabi–Yau threefold. It meets the singular points $x_1=x_2=0$ in a curve. Save this as `octic.in`.
```input
vertex x1 | GLSM: (1);   vertex x2 | GLSM: (1);
vertex x3 | GLSM: (2);   vertex x4 | GLSM: (2);
vertex x5 | GLSM: (2);   srideal [x1*x2*x3*x4*x5];
subvariety [(8)];
cohom Tangent;
```
```run
./cohomcalg octic.in
```
```output
WARNING: The ambient space is singular at x1=x2=0, and S contains
such points. The results are those of the singular space without
a resolution.
```
```output
    dim H^i(S; Tangent) = (0, 83, 1, 0)
        This is a singular space without a resolution
```
Resolve the singularities by a new coordinate $x_6$, and the program finds $(0,86,2,0)$.
```input
vertex x1 | GLSM: (0,1);   vertex x2 | GLSM: (0,1);
vertex x3 | GLSM: (1,0);   vertex x4 | GLSM: (1,0);
vertex x5 | GLSM: (1,0);   vertex x6 | GLSM: (1,-2);
srideal [x1*x2, x3*x4*x5*x6];
subvariety [(4,0)];
cohom Tangent;
```
```output
    dim H^i(S; Tangent) = (0, 86, 2, 0)
```

#pagebreak()
= Warnings and assumptions <warnings>
#lead[Warnings go to standard error. Read them before you use the numbers. The results themselves contain a short remark if $S$ is empty, an orbifold or singular, or if they rest on something that the program could not check.]

#tab((1.25fr, 2.2fr), ([The warning says that], [Consequence]),
  [$S$ is empty], [General equations have no common solution. All dimensions vanish.],
  [$S$ is not a complete intersection], [Its dimension is too large. There is an error in place of a result.],
  [$S$ is singular], [Line bundles and monads are still correct. For the tangent bundle, its powers and endomorphisms and the Hodge numbers there is an error in place of a result.],
  [the ambient space is singular], [$S$ contains singular points of $X$. The results belong to the singular space.],
  [$S$ contains a divisor of singular points], [A group fixes this divisor of $S$. The tangent bundle is that of the orbifold, not of the variety $S$.],
  [the charges of the other coordinates only generate a sublattice], [The results belong to an orbifold with a group that fixes a divisor.],
  [the fan is not complete and simplicial], [Line bundles are correct if the fan is at least complete. For the tangent bundle and the Hodge numbers there is an error in place of a result.],
  [the check is not complete], [The fan, the polynomials or the numbers are too large.],
)

== How the test works
$X$ splits into the orbits of a torus, one for each cone of the fan. On each orbit, a general equation is a general polynomial with the monomials that do not vanish there. The program decides from the exponents of these monomials whether such polynomials have a common solution and whether their derivatives are independent at all solutions. This uses random numbers modulo a large prime, so that an error is very improbable. By Bertini's theorem, only orbits in the base locus of an equation or in the singular set of $X$ need a closer look.

== What remains your task
- The test is about general equations. Special equations of the same degrees can define a singular $S$.
- The charges and the ideal have to describe the intended fan, see #see(<formula>). The program only notices if this fan is impossible or not complete and simplicial.
- The maps of a monad need the full rank at each point of $S$. The program tests this in the same way for general polynomials as entries, and it prints an error if no maps have the full rank. For $r>0$ with a second list it tests $alpha$ and $beta$ separately and does not know whether there are such maps with $beta alpha = 0$. The exact sequences for some twists of $V$ exclude many of these cases. Otherwise the results contain a remark.
- If the sequences have no solution at all, one of the assumptions fails. The program prints this in place of a result.

#pagebreak()
= Results for other programs <bundleoutput>
#lead[With `--integrated` the results for bundles follow those for the `ambientcohom` requests in the same list.]

```run
./cohomcalg --integrated examples/Quintic.in
```
```output
{True,{{0,0,0,0,0},{}},{{15,0,0,0,0},{{0,1*1}}},
{"O(2)",{15,0,0,0},{}},{"Tangent",{0,101,1,0},{}},
{"HodgeDiamond",{{1,0,0,1},{0,1,101,0},{0,101,1,0},{1,0,0,1}},{}}}
```
Each `cohom` request gives a list of the name, the dimensions and the ranges of the parameters. The Hodge diamond is a list of rows. The name contains the twist and the characters, such as `"Tangent x O(1,0)"` for `Tangent(1,0)`, `"Tangent, character 1"`, or `"Tangent, character 1,0"` with two actions.
```run
./cohomcalg --integrated examples/WCP111113.in
```
```output
{"EndMonad",{a1,a2,a2,a1},{{a1,1,41},{a2,238,540}},
"This assumes that the bundle exists, which was not completely
checked"}
```
A range contains the parameter, the smallest and the largest value. If the numbers are too large for the calculation, the largest value can be `Infinity`. A fourth entry contains the remarks from the usual output if there are any. If a single request fails, the others are still there, and the list contains the reason in place of the dimensions. The exit code is 0 then.
```
{"Monad",{False,"There is no bundle for the charges ..."}}
```
Errors in the input or in an `ambientcohom` request still produce the single reply on #see(<output>).

#pagebreak()
= The Mathematica notebook <notebook>
#lead[Thorsten Rahn wrote the cohomCalg Koszul extension for Mathematica in 2010 and 2011. It introduced the calculation with exact sequences that the program now contains.]

The notebook is no longer needed, because `cohom` and `equivariantcohom` compute all its bundles. It remains in the source tree as `bin/cohomCalg Koszul extension v0.3.nb` and still works with this version of the program. Use it if you have older calculations, or to display the single exact sequences.

== From the notebook to the statements
The equations are not a part of these requests. The statement `subvariety` contains them.
#tab((1.45fr, 1.6fr), ([Type in the notebook], [Statement]),
  [`"LineBundle"`], [`cohom O(2,8);`],
  [`"TangentBundle"`, `"CotangentBundle"`], [`cohom Tangent;` `cohom Cotangent;`],
  [`"Lambda2CotangentBundle"`], [`cohom Lambda2Cotangent;`],
  [`"HodgeDiamond"`], [`cohom HodgeDiamond;`],
  [`"EndTangentBundle"`], [`cohom EndTangent simple;`],
  [`"MonadBundle"`], [`monad` and `cohom Monad;`],
  [`"Lambda1DualMonadBundle"`], [`cohom DualMonad;`],
  [`"Lambda2DualMonadBundle"`], [`cohom Lambda2DualMonad;`],
  [`"EndMonadBundle"`], [`cohom EndMonad simple;`],
  [`"ExactMonadBundle"`], [`cohom Monad;` for a `monad` with $r=0$],
  [`"Lambda2ExactMonadBundle"`], [`cohom Lambda2Monad;` with $r=0$],
  [`"EquivariantLineBundle"`], [`action` and `equivariantcohom O(5,3);`],
)
The program finds the consequences of a trivial canonical class itself, so that there is no option `"Calabi-Yau"`. Instead of `"Stable"` there is only the word `simple` for endomorphisms.

== Run the notebook
Copy the notebook beside the executable. In its first cell, set the name of the executable to `"./cohomcalg"`, or to `"cohomcalg.exe"` on Windows. Evaluate this cell and then a calculation, here the line bundle $cal(O)_S (2)$ on the quintic.
```
p4 = {{a,b,c,d,e}, {{a,b,c,d,e}}, {{1},{1},{1},{1},{1}}};
CohomologyOf["LineBundle", p4, {{{5}},{2}}, "Verbose-1"]
```
The result is `{15,0,0,0}`. The manual of v0.42 on #link(repo + "/releases")[GitHub Releases] describes all arguments and options.
