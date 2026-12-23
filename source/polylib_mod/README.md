# Bundled PolyLib

cohomCalg builds the integer counting library directly from source. This copy
comes from [PolyLib 6.01](https://icps.u-strasbg.fr/PolyLib/polylib_src/polylib-6.01.tar.gz)
([upstream tag](https://github.com/vincentloechner/polylib/tree/v6.01)).
The archive's SHA-256 is
`ba2f42aa2b342a565c346e717c4a4bdc08c16ca4d113eda6a7d4e95d978343d3`.
See [COPYING](COPYING) for PolyLib's MIT license and [AUTHORS](AUTHORS)
for the contributors.

To refresh this copy, use the library sources listed in `CFILES` in
upstream's `Makefile.am`. Flatten the C files from `source/arith`,
`source/kernel` and `source/ehrhart` into this directory. Keep the public
headers and the configuration template from `include/polylib` under
`polylib/`. Trailing whitespace has been removed.

## Changes to check on the next update

- `matrix_addon.c` includes the upstream [pivot selection fix](https://github.com/vincentloechner/polylib/commit/1aaf1c194ec49ac62829f244284f348949241703).
  The released 6.01 code skips nonzero pivots when eliminating variables.
- `ehrhart.c` omits an unused Unix header, handles a failed dimension
  reduction, rejects nonpositive node sizes before allocation and skips a
  matrix dump that corrupts `--integrated` output. `Enumerate_NoParameters`
  passes an overflow on to the caller instead of failing an assertion.
- `compress_parms.c` and `matrix_permutations.c` handle missing permutations
  and release temporary matrices and permutations on success and failure. An
  equation `0 = 0` is such a failure instead of a failed assertion.
  The message about this failure only appears in the debug mode.
- `polyhedron.c` avoids passing a null buffer to `memset` for an empty
  saturation matrix and pointer arithmetic on the null rows of an empty ray
  matrix or without equalities.
- `polylib/arithmetique.h` also checks sums and differences of 64-bit integers
  for overflow. Upstream only checks products.
- `polylib/polylib.h` selects the same 64-bit configuration as upstream's
  `configure.ac` at compile time. The header in the release archive assumes
  a 64-bit `long`. Windows needs the `long long` configuration.

Run `make test` from the repository root after changing the library.
