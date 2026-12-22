#import "style.typ": *
#import "figures.typ": restriction, hodge-diamond
#part("The Koszul extension")

= Set up the Mathematica notebook <notebook>
#lead[The optional notebook uses the native executable to compute ambient line bundle cohomology. It assembles exact sequences for subvarieties and bundles. Some dimensions can depend on maps the notebook cannot evaluate.]

== Connect the two programs
The source tree contains `bin/cohomCalg Koszul extension v0.3.nb`, originally written for Mathematica 7 and 8. Copy the notebook beside the executable or set `cohomCalgPath` to the directory containing it. Save the notebook before using `NotebookDirectory[]`.

```
cohomCalgPath = NotebookDirectory[];
cohomCalgExecutable = "./cohomcalg";
```

On Windows set `cohomCalgExecutable = "cohomcalg.exe";` instead. Edit these assignments in the initialization cell itself. Evaluate that cell with Shift+Enter after starting a kernel, then evaluate the ambient geometry definitions and your calls. The notebook sets the working directory and passes requests through `--in` and `--integrated`.

== Supply the ambient geometry
The three entries are a list of symbols, a list of forbidden sets and the charge tuple for each symbol in the same order. Keep the coordinate symbols unassigned. This is the original five-dimensional example, a resolution of $PP^5_(1,1,1,1,1,3)$.

```
P111113 = {
  {x1,x2,x3,x4,x5,x6,x7},
  {{x1,x6},{x2,x3,x4,x5,x7}},
  {{1,3},{0,1},{0,1},{0,1},{0,1},{1,0},{0,1}}
};
ci = {{1,4},{1,4}};
```

== Start with the ambient space
```
CohomologyOf["LineBundle", P111113, {{},{2,8}}, "Verbose-1"]
```

An empty list of defining equations asks for the ambient space. The expected dimensions are `{636,0,0,0,0,0}`. Replace the empty list by `ci` to restrict to the common zero locus of two divisors of class $(1,4)$.

#note[Scope of the examples.][The notebook is a historical companion. The examples below use its definitions and saved results, with independent checks of selected ambient counts. The corrections in v0.42 were tested with the free program Mathics. Compatibility with a particular Wolfram installation needs a local run.]

#pagebreak()
= Restrict a line bundle <koszul>
#lead[Let $S$ be the zero locus of a regular section of $cal(O)_X (F)$. Twisting its ideal sequence by $cal(O)_X (E)$ relates two ambient twists to the bundle of interest.]

$ 0 arrow.r cal(O)_X (E-F) arrow.r cal(O)_X (E) arrow.r cal(O)_S (E) arrow.r 0 $

== A quintic in projective four-space
Take $X=PP^4$, $F=5$ and $E=2$. The file `examples/Quintic.in` requests twists $-3$ and $2$ on the ambient space. All groups of the first bundle vanish. The second has fifteen sections and no higher cohomology. In the long exact sequence the zero groups on both sides force the restriction map to be an isomorphism.

#restriction

The restricted bundle has dimensions $(15,0,0,0)$ on the threefold. Compare this with the five entries for each ambient request. In the notebook the same computation is

```
p4 = {{a,b,c,d,e}, {{a,b,c,d,e}}, {{1},{1},{1},{1},{1}}};
CohomologyOf["LineBundle", p4, {{{5}},{2}}]
```

== Two equations of degree (1,4)
For a regular complete intersection of two divisors $F_1,F_2$, the Koszul resolution uses the ambient twists $E-F_1-F_2$, $E-F_1$, $E-F_2$ and $E$. Use the definitions on #see(<notebook>).

```
CohomologyOf["LineBundle", P111113, {ci,{2,8}}, "Verbose3"]
```

#tab((1.5fr, 1fr, 1fr, 1fr), ([Term], [Class], [Copies], [Sections per copy]),
  [$E-F_1-F_2$], [$(0,0)$], [1], [1],
  [$E-F_1$ and $E-F_2$], [$(1,4)$], [2], [75],
  [$E$], [$(2,8)$], [1], [636],
)
The higher ambient groups vanish. Consequently $636-2 dot 75+1=487$ and the restricted dimensions are $(487,0,0,0)$.

#note("Check the geometry.", warn: true)[The notebook does not test transversality. Tangent bundles and Hodge numbers also need a smooth $S$. If $S$ meets singularities of a weighted space, the numbers do not include a resolution. When several adjacent groups in a long exact sequence are nonzero, exactness alone may leave undetermined map ranks. Preserve symbolic parameters until there is geometric information to fix them.]

#pagebreak()
= Equivariant line bundles <characters>
#lead[For a compatible finite group action and a chosen lift to the line bundle, split the cohomology into invariant classes and the remaining classes. The action multiplies each coordinate by a root of unity.]

== A sign change on the ambient fivefold
With the ambient data on #see(<notebook>), use the involution $x_7 mapsto -x_7$ and leave the other six coordinates fixed. Supply one image per coordinate.

```
CohomologyOf["EquivariantLineBundle", P111113,
  {{},{5,3},{x1,x2,x3,x4,x5,x6,-x7}}, "Verbose6"]
```

#tab((1fr, 1.65fr, 1.15fr, 1fr), ([Group], [Invariant], [Remaining], [Total]),
  [$H^0$], [25], [11], [36],
  [$H^4$], [155], [250], [405],
)
All other groups vanish. The notebook stores the two parts in that order. The totals agree with the ambient calculation. Even exponents of $x_7$ give the invariant terms, including when the exponent is negative. The notebook rejects actions that permute coordinates. On a complete intersection it assumes that every equation is invariant.

== A character check with multiplicity two
On $"dP"_3$ from #see(<delpezzo>), take $D=(-5,-1,-1,-1)$. Multiply $u_2$ and $u_6$ by the same primitive cube root of unity $omega$. This is the action of equation 128 in #arxiv("1010.3717") after translating its coordinate labels. Write the exponent vector as
$ p=(-a,-b,-c,a-1,b-1,c-1), quad a,b,c >= 1, quad a+b+c=5. $
The character is $omega^(p_2+p_6)$. All six terms have negative support `u1*u2*u3`.

#tab((0.9fr, 1.8fr, 0.9fr, 1.15fr), ([Character], [Triples $(a,b,c)$], [Rationoms], [Classes in $H^1$]),
  [$1$], [$(1,3,1)$, $(2,1,2)$], [2], [4],
  [$omega$], [$(1,1,3)$, $(2,2,1)$], [2], [4],
  [$omega^2$], [$(1,2,2)$, $(3,1,1)$], [2], [4],
)

Each character occurs four times, as in equation 134 of the paper. The invariant part has dimension four and the remaining part eight.

#note("Verify the split.", warn: true)[Fixed in v0.42. Earlier copies of the notebook count a contribution with a factor of two only once and give 2 and 10 here. For actions of order three or more they can also be wrong when the coordinate names are not in alphabetical order. The total still agrees. Use the character table to test your copy.]

#pagebreak()
= Tangent bundles and monads <monads>
#lead[Use the same ambient data and complete intersection `ci` from #see(<notebook>). The first argument to `CohomologyOf` selects the bundle. The third argument changes with the bundle type.]

== Tangent and cotangent bundles
```
CohomologyOf["TangentBundle", P111113, ci, "Calabi-Yau"]
CohomologyOf["Lambda0CotangentBundle", P111113, ci, "Calabi-Yau"]
```
The examples in the original manual give $(0,86,2,0)$ for $T_S$ and $(1,0,0,1)$ for $Lambda^0 T_S^* = cal(O)_S$. Use `"Lambda1CotangentBundle"` and `"Lambda2CotangentBundle"` for the first two positive powers. Pass `"EndTangentBundle"` to study $op("End")(T_S)$, which the notebook expects to have one section. Use an empty list in place of `ci` for the ambient variety.

With `"Calabi-Yau"` or `"Stable"` the first and the last group vanish. For the bundles above this needs a trivial canonical class and $h^i (cal(O)_S)=0$ for $0<i<dim S$. Otherwise the notebook ignores the string. The default is `"Unknown"`.

== A monad and its dual
Write a monad on $S$ with maps $alpha$ and $beta$ whose composition vanishes,
$ 0 arrow.r cal(O)_S^r limits(arrow.r.long)^alpha
  ⨁_k cal(O)_S (N_k) limits(arrow.r.long)^beta
  ⨁_i cal(O)_S (M_i) arrow.r 0. $
The bundle in the middle is $V = ker beta \/ op("im") alpha$ when the maps have the required ranks. Supply the two lists of charges and the number $r$ of trivial summands.

```
charges = {{1,0},{0,1},{0,1},{0,1},{0,2}};
constraints = {{1,5}};
data = {ci,charges,constraints,1};
CohomologyOf["Lambda1DualMonadBundle", P111113, data,
             "Unknown", "Verbose1"]
```
The result is $(0,1,101+a,a)$. Here `"Stable"` states that $V$ is stable and gives $a=0$. The notebook does not test if the bundle exists, see #see(<verbose>).

#tab((1.45fr, 1.65fr), ([Type in the v0.3 notebook], [Bundle or calculation]),
  [`"MonadBundle"`], [Middle cohomology $V$],
  [`"Lambda1DualMonadBundle"`], [Dual bundle $V^*$],
  [`"Lambda2DualMonadBundle"`], [Exterior square $Lambda^2 V^*$],
  [`"EndMonadBundle"`], [Endomorphisms of $V$],
  [`"ExactMonadBundle"`], [Kernel of $beta$ with $r=0$],
  [`"Lambda2ExactMonadBundle"`], [Exterior square of this kernel],
)
#caption[For the exact case pass `{ci,charges,constraints}`. The historical manual used different names for exterior powers.]
#pagebreak()
= A fourfold and its Hodge diamond <hodge>
#lead[The following complete intersection from #arxiv("0912.3524") recovers the fourfold example of the original manual. Two equations in a six-dimensional toric variety define the fourfold.]

```
fourfold = {
  {v1,v2,v3,v4,v5,v6,v1s,v7,v8,v9,v10},
  {{v3,v9},{v5,v9},{v7,v10},{v1,v2,v3},{v4,v1s,v8},
   {v4,v7,v8},{v4,v8,v9},{v5,v6,v1s},{v5,v6,v10},{v1,v2,v6,v1s}},
  {{3,3,3,3,0},{2,2,2,2,0},{1,0,0,0,0},{0,0,1,0,0},
   {0,0,0,1,0},{0,1,0,0,0},{0,1,1,0,0},{0,0,1,0,1},
   {0,0,1,0,0},{0,-1,-1,1,-1},{0,0,0,0,1}}
};
equations = {{6,6,6,6,0},{0,0,2,1,1}};
CohomologyOf["HodgeDiamond", fourfold, equations, "Calabi-Yau"]
```

== Read the rows
On row $k$, the entries are $h^(p,q)$ with $p+q=k$. Their sum is the Betti number $b_k$. The historical example gives the diamond below. The middle row alone contributes 6,756 to the Euler characteristic.

#hodge-diamond
$ chi(S) = sum_(k=0)^8 (-1)^k b_k = 1+5+6756+5+1 = 6768. $

#note[Consistency check.][Hodge symmetry exchanges $p$ and $q$. Duality on a smooth compact fourfold pairs $(p,q)$ with $(4-p,4-q)$. If a parameter survives, apply these relations and inspect the underlying exact sequences before assigning it a value.]

#pagebreak()
= Inspect the long exact sequences <verbose>
#lead[The notebook can display the sequences behind a result. This is especially helpful for endomorphism bundles, where the ranks of individual maps often matter.]

== Choose a diagnostic level
Pass a quoted string after the required arguments. These settings belong to Mathematica and are separate from the native `--verboseN` options.

#tab((1fr,2.4fr), ([Setting], [What to examine]),
  [`"Verbose-1"`], [Return the result with minimal printed output.],
  [`"Verbose0"`], [Print the result and timing. This is the default.],
  [`"Verbose1"`], [Long exact sequences from the Euler sequence.],
  [`"Verbose2"`], [The same sequences with additional headings.],
  [`"Verbose3"`], [Long exact sequences from the Koszul resolution.],
  [`"Verbose4"`], [Both Euler and Koszul sequences.],
  [`"Verbose5"`], [Both sets with additional detail.],
  [`"Verbose6"`], [Representatives and their transformation for an equivariant calculation.],
)
The default display mode is `"NbInterface"`. Add `"Terminal"` for a text interface. The v0.3 source also has levels 8–10 for inspecting critical endomorphism sequences. Use the ordinary settings above for the first pass.

```
CohomologyOf["EndTangentBundle", P111113, ci, "Verbose4"]
CohomologyOf["EndMonadBundle", P111113, data, "Verbose5"]
```

== Interpret unresolved parameters
An exact fragment $0 arrow.r A arrow.r B arrow.r C arrow.r E arrow.r 0$ with middle map $f colon B arrow.r C$ determines
$ dim A = dim B - op("rank") f, quad dim E = dim C - op("rank") f. $
Even if $dim B$ and $dim C$ are known, the rank of $f$ can remain undetermined. The ambiguity may depend on the chosen defining sections or bundle maps.

The monad on #see(<monads>) illustrates this with $(0,1,101+a,a)$. The index is 100 for every $a$. Exactness and nonnegative dimensions give constraints, while an explicit map or an independent argument may be needed to fix $a$. Here $a=h^3(V^*)=h^0(V)$ vanishes because $V=Lambda^2 V^*$ for rank three and trivial determinant, and $h^0(Lambda^2 V^*)=0$. This is distinct from the native secondary multiplicities on #see(<solver>), whose boundary ranks are computed.

#note("Does the bundle exist?", warn: true)[The original manual uses this monad with $r=2$ and finds $(0,2,102+a,a)$. A bundle $V$ of rank two with trivial determinant satisfies $V=V^*$, and duality on the Calabi–Yau threefold then gives index 0 instead of 100. Hence there is no such bundle. The notebook does not detect this.]
