# MATLAB-to-IML Conversion Progress

## Scope and Conventions

- Translate the ten routines in `HandbookMC_Matlab/quasimc` into
  IML. The implementations now live directly in `QMC`, with tests in
  `QMC/tests`; older entries below use the former `HandbookMC_IML/quasimc`
  location. Preserve source algorithms and ordering in reference translations;
  document intentional changes in replacement routines.
  Initial translations followed the source loops; subsequent vectorization
  replaced several loops with equivalent matrix operations.
- Each source file defines its IML module and stores it with `store module=(...)`.
- The public generators `faure`, `halton`, `hammersley`, `sobol`, and
  `korobov` all use `(numPts, dim)` and return exactly `numPts` rows and
  `dim` columns for valid, supported inputs. Korobov requires `numPts >= 2`.
  `faure` chooses `nextPrime(dim)`; `halton` chooses `FirstPrimes(dim)`.
  Only `faure_KTB` and `halton_KTB` retain the MATLAB argument order.
- `hammersley(numPts, dim)` preserves the source point ordering and calls
  `halton(numPts-1, dim-1)` for its trailing coordinates when both arguments
  exceed one. There is no `hammersley_KTB` function.
- Individual tests live in `QMC/tests` and share `check_test`.
  Successful checks are silent; failures print the test name and both results.
- Run tests from `QMC/tests` so their relative `%include`
  paths resolve. Include local test files directly and implementation files
  through `../`.
- PROBMVN provides the eventual package model: separate implementation files,
  a definition/include file, an installation script, and a `tests` directory.
  This first pass adds draft modules and tests, not a released package installer.

## At a Glance (2026-12-18)

- [x] Translate all ten MATLAB routines and add corresponding tests.
- [x] Refactor the shared digit-expansion pipeline and vectorize the principal
  digital-sequence routines; user-confirmed SAS validation dates to 2026-11-25.
- [x] Replace the original KTB lattice implementations and fixtures.
  The temporary `_KTB` comparison files are not included in this commit.
- [x] Implement the replacement lattice family in `korobov.sas`: classical
  Korobov points, prime-table multiplier lookup, extensible CBC points,
  a dispatching driver, and Cranley-Patterson shifts.
- [x] Add replacement lattice fixtures and integration benchmarks in
  `tests/test_korobov.sas`.
- [x] Repair legacy test includes and ordering expectations; integrate the
  replacement lattice tests into the aggregate. The user reports all active
  suite tests pass on 2026-12-14.
- [x] Confirm clean-session SAS runs of the aggregate, replacement lattice
  test, and then-retained legacy lattice test. User-confirmed on 2026-12-14;
  only the aggregate and replacement test remain available for rechecks.
- [x] Reconcile lattice routing and supported sizes; complete the lattice
  argument/numeric-limit review under the caller-supplied integer-input
  contract below. No generator-search fallback is required.
- [x] Add separate Kuo/Genz integration comparisons, stable Corner Peak
  reference quadrature, and independent-shift Corner Peak accuracy checks.
  The complete integration test passed an assistant-run SAS batch check on
  2026-12-14.
- [x] Standardize the five public generators on `(numPts, dim)` and exact
  row counts; update callers, tests, and public API documentation.
  Aggregate tests passed an assistant-run `sdssas` check on 2026-12-18;
  integration tests also passed after the Sobol and Korobov API changes.
- [ ] Resolve the remaining sequence conventions and discrepancy-diagnostic
  decisions listed under REVIEW.
- [ ] Add package definition/include and installation scripts when ready to
  turn the draft modules into a package.

The original translation milestone is complete. Remaining work concerns
validation, supported behavior, optional optimization, and packaging, rather
than untranslated MATLAB functions.

### Lattice Input Contract and Numeric Policy

- The public `korobov(numPts, dim)` validates positive scalar integer inputs
  with `ValidQMCArgs`, then enforces `numPts >= 2` and `dim <= 100`.
  The lower-level lattice helpers still assume scalar integer arguments
  where documented; they do not comprehensively validate shape, integrality,
  or argument type. Numeric types are also assumed by `ValidQMCArgs`.
  The planned C implementation will use integer types for these arguments.
- This does not remove existing supported-range, multiplier-coprimality, or
  exact-integer product guards. Valid integer inputs must still satisfy each
  routine's documented mathematical and numeric requirements.
- The driver uses Genz/L'Ecuyer table multipliers for dimensions 2 through 31
  at supported table primes. In one dimension it uses a uniform `1/N` grid,
  including off-table sizes, subject to the classical core's numeric guards.
- Other requests use Kuo's CBC sequence for dimensions up to 100 and
  `2 <= N <= 2^20`. The intentional limit is per replicate. Independent
  random shifts provide replicate integral estimates to average; their sample
  standard deviation divided by the square root of the replicate count
  estimates the standard error. This does not guarantee a target accuracy.
- Within the CBC bounds, VDC indices are below the digit helper's `1E9`
  cutoff and integer products are below `2^39`, safely inside the double
  precision exact-integer range `2^53`. The classical core retains its own
  conservative exact-integer product guards.

### IML Indexing Rule

In IML, a linear subscript such as `x[Idx]` **always returns a column vector**,
even when `x` is a row vector. To select columns of a row vector while keeping
the result a row vector, use `x[ , Idx]`.

This resolved the difficult coefficient-shape bug in `sobmat`:

```sas
coeffs = coeffs[, 2:ncol(coeffs)];
```

The former linear selection changed the orientation, making the following
`degree = ncol(coeffs)` incorrect. Preserve explicit two-dimensional subscripts
where later calculations depend on row or column shape.

## Running the Tests

Set the SAS working directory to `QMC/tests`. The tests
include `check_test.sas` locally and implementation files from the parent
directory, for example `../convertbase.sas`. Run the aggregate test file with:

```sas
%include "test_all.sas";
```

No package installation is required. Tests that depend on digit expansion now
include `../convertbase.sas` and then `../cbe.sas` before their dependent module
definitions. Halton and Hammersley tests also include their dependencies
directly; they no longer rely on a preceding test to store them. The source files and
`check_test.sas` store their modules in the current IML storage library.

Successful `check_test` assertions are silent; failures print
`--- test name --- FAILS ---`, the maximum difference, and the computed and
expected results. The current helper accepts matching shapes whose computed
and expected values are all ordinary missing (`.`); the replacement lattice
tests use both direct missing expectations and missing-value masks.

The aggregate includes `test_korobov.sas`. The temporary KTB implementation
and test files are not shipped; there is no separate legacy test to run.

**Clean-session verification complete (2026-12-14):** The user confirmed
that the aggregate, replacement lattice test, and then-retained legacy test
worked in separate fresh SAS sessions. For future
rechecks, start a new SAS session with default WORK-based IML storage and no
preloaded QMC modules for each run. Set the working directory to `QMC/tests`
each time, then submit only the indicated include:

1. `%include "test_all.sas";`
2. `%include "test_korobov.sas";`

Check the entire SAS log for errors, warnings, unresolved modules, and
`--- FAILS ---` messages, as well as assertion output in the results. A silent
assertion helper does not establish a pass if SAS stopped before the checks.
For future rechecks, confirm both runs complete without those problems.
Do not run these sequentially in one session as a substitute for this check.

Run `%include "test_integrals.sas";` separately from `QMC/tests` for the
integration benchmarks; this file is not included by `test_all.sas`.
Its deterministic Halton/Sobol and Kuo/Genz tables remain separate. The
Corner Peak reference uses positive, scaled log-domain `CALL QUAD`
integration rather than a cancellation-prone alternating vertex sum.
Reference checks cover dimensions 1 through 100 and a high-precision
nonuniform 20-dimensional fixture.

Corner Peak accuracy assertions use averages of 32 independent random shifts
for Sobol and Kuo (4096 points each) and Genz (5003 points). The 10% relative
error threshold is unchanged; unshifted estimates remain in the deterministic
tables as diagnostics. Replicate standard errors are included in a separate
optional table. These finite benchmark checks are not general accuracy guarantees.

## Progress

Implementation status was reconciled on **2026-11-24** from all eleven SAS
files and the commit history, then updated for the lattice work on
**2026-12-14**. The user reported successful refactored-suite validation on
**2026-11-25**, then confirmed on **2026-12-14** that all active tests pass
after updating the aggregate and correcting the lattice benchmark. The user
also confirmed fresh-session runs of the aggregate, replacement lattice test,
and repaired deprecated KTB test. The assistant subsequently ran the replacement
lattice test through `sdssas` on the build bubble and verified normal completion
with no SAS errors, warnings, or failed assertions.

| Order | MATLAB Source | IML Module | Current State | SAS Validation |
| --- | --- | --- | --- | --- |
| 0 | utilities | `convertbase.sas` | helper functions; bounded integer policy retained | complete |
| 1 | `nbe.m` | `nbe.sas` | NOT USED by the active sequence implementations; retained utility | complete |
| 2 | `vdc.m` | `vdc.sas` | DONE; vectorized over all point indices | complete |
| 3 | `halton.m` | `halton.sas` | DONE; vectorized VDC per base | complete |
| 4 | `hammersley.m` | `hammersley.sas` | DONE; vector assignments and Halton coordinates | complete |
| 5 | `faure.m` | `faure.sas` | DONE; vectorized Pascal construction, digits, and weighted evaluation | complete |
| 6 | `cbe.m` | `cbe.sas` | DONE; vectorized scalar/vector digit conversion | complete |
| 7 | `sobmat.m` | `sobol.sas` (`sobmat` helper) | DONE; packed generating matrices and coefficient-shape fix; tests merged into `tests/test_sobol.sas` | complete |
| 8 | `sobol.m` | `sobol.sas` | DONE; vectorized binary digits and weighted evaluation | complete |
| 9 | `korobov.m` | `korobov.sas` | Replacement core, prime lookup, driver, and shift implemented; temporary KTB files not shipped | clean-session aggregate and replacement runs user-confirmed 2026-12-14; replacement batch run also verified |
| 10 | `extkorobov.m` | `korobov.sas` (CBC replacement) | Uses Kuo's fixed CBC vector, not powers of a scalar multiplier; separate implementation file removed | clean-session aggregate and replacement runs user-confirmed 2026-12-14; replacement batch run also verified |

## Lattice Update (2026-12-14)

- The original KTB routines and fixtures were temporarily retained in `_KTB`
  comparison files during development. Those files are not shipped. The separate
  `extkorobov.sas` and `tests/test_extkorobov.sas` files have been removed.
  Both replacement module names are defined in `korobov.sas`.
- The replacement core `korobovLat(dim, numPts, multiplier, putZeroRowLast=0)`
  returns an `N` by `d` classical rank-1 lattice. It defaults to zero-first
  ordering; the optional flag restores Handbook zero-last ordering. It uses
  an outer product, checks multiplier range and coprimality, and guards
  integer products against `constant('exactint')`.
  The legacy signature is multiplier-first, not dimension-first.
- `korobovPrimeGenerator(dim, numPts)` supplies the Genz/Bretz /
  L'Ecuyer-Lemieux table multipliers for dimensions 1 through 31 and
  `N = 157, 313, 619, 1249, 2503, 5003, 10007, 20011`.
  Its dimension-one shortcut returns 1 for any `N >= 2`, even off-table.
- The replacement `extkorobov(dim, numPts)` uses the first 100 components
  of Kuo's CBC generating vector. It accepts dimensions 1 through 100 and
  integer sizes `1 <= N <= 2^20`. Base-2 VDC ordering puts zero first and
  preserves prefixes whenever `N` increases. Powers of two give complete
  rank-1 lattices; other sizes give sequence prefixes. Unlike the legacy
  routine, it takes no multiplier.
- `korobov(numPts, dim)` requires dimensions 1 through 100 and `N >= 2`.
  It first tries the prime-table helper for dimensions up to 31, including
  the dimension-one uniform-grid shortcut, and otherwise uses CBC subject
  to its `2^20` limit. No on-the-fly generator search is intended or required;
  obsolete search-fallback comments have been removed.
- `korobovShift(points, u)` adds a supplied row-vector shift modulo 1;
  callers generate the random shift. All five modules are stored together.
- The replacement tests cover table lookups/misses, exact classical points
  and both row orders, non-coprime rejection, exact CBC points, nested
  prefixes at dimension 25, coordinate stratification at dimension 100,
  driver routing, and selected unsupported inputs. They also add deterministic
  integration benchmarks through dimension 100 and a ten-shift randomized
  estimate with a three-standard-error check.
- The user moved `exact_osc` initialization before both error calculations,
  removed unnecessary PRINT statements, and updated the aggregate to call
  the replacement tests. All active tests, including the greater-than-fivefold
  error-reduction check, pass according to the user's 2026-12-14 SAS run.
  The randomized check remains a statistical diagnostic, not a deterministic
  integration-error guarantee.
- During development, the preserved KTB test included the reference implementation in both
  IML steps, no longer includes the removed `extkorobov.sas`, and explicitly
  requests Handbook zero-last order where required by its classical fixtures.
  The reference header's zero-first description was corrected. The user
  confirmed the repaired test worked in a fresh SAS session on 2026-12-14.
  This is historical validation; the temporary KTB files are not shipped.

## Refactoring Update (2026-11-25)

- On branch `refactor`, `cbe` is now the single active implementation of
  nonnegative-integer base-b expansion. Its most-significant-first output and
  leading-zero padding are unchanged; commented `_orig` functions are untouched.
- `convertFromBase10` delegates to `cbe` after its existing raw-input cutoff
  check and rounding. VDC calls `cbe` directly, checks the scalar missing return,
  and obtains the width from `ncol(digits)` instead of recalculating it.
- Faure and Sobol also call `cbe` and derive their widths from the digit matrix.
  Faure reverses the rows and columns of its small Pascal transform and reverses
  its weight order. Sobol reverses the input columns of each direction block,
  leaving the output weights unchanged. Neither reverses the large digit matrix;
  point ordering and coordinate recurrences are preserved.
- Added `../cbe.sas` to the six test entry points that newly require it.
  Existing test cases and the tests-directory working convention are unchanged.
- Independent exact-arithmetic checks matched VDC fixtures and converter
  rounding cases, Faure old/new outputs and ternary fixtures, and Sobol old/new
  outputs through 20 dimensions and nine digits, including the recurrence
  fixture. Static checks confirmed one active expansion implementation and
  resolved all 58 test include paths. These reference/static checks did not
  execute SAS.
- The user subsequently ran the test suite against the refactored SAS files
  on 2026-11-25 and reported that all tests pass. Post-refactor SAS validation
  is complete for the suite; the remaining REVIEW items are separate from
  that successful run.

## Recent Updates (2026-11-24)

- Reviewed the current sources against the previous documentation commit
  `53ad794` (2026-11-06) and implementation commit `b0f880d` (2026-11-24).
  The earlier VDC, Halton, and Hammersley work is recorded in commits
  `02c4da7` and `4610bbe`. The lattice algorithms remain draft work; argument
  renaming and formatting changes are not treated as algorithm revisions.
- `cbe` now accepts a scalar or vector, normalizes it with `colvec`, and uses
  positional powers, broadcast division, `floor`, and `mod` to extract all
  digits together. Results have one row per value, padded on the left with
  zeros. It obtains digit counts from `numDigBase` and returns missing if that
  result is missing. Tests now include binary and ternary batches.
- `faure` constructs the lower-triangular Pascal transform with row/column
  index matrices and a mask. Base-b digits are extracted in bulk, and a column
  weight vector replaces repeated weights and weighted temporary matrices.
  The genuine recurrence across coordinates remains.
- `sobol` similarly constructs its binary digit matrix with broadcast division
  and evaluates each direction block using a weight column vector. The short
  coordinate loop remains; the per-digit construction loop is gone.
- `sobmat` retains the XOR recurrence and flattened block layout. The crucial
  row-preserving coefficient selection is documented under the IML indexing
  rule above. Tests cover identity and single-digit blocks, recurrences beyond
  eight digits, and the twentieth coordinate.
- Sobol tests cover source-ordered points, prefixes across digit lengths,
  one-dimensional balance, a recurrence point beyond eight digits, and a
  16-point dyadic grid balance check.
- The old `vdc_orig`, `faure_orig`, `sobol_orig`, and `cbe_orig` versions are
  commented reference code, not active definitions or stored comparison
  modules. `nbe` is no longer a dependency of the active sequence pipeline.
- `tests/test_discrepancy.sas` provides an L2-star discrepancy diagnostic for
  Halton and Sobol, including comparisons with a Monte Carlo baseline. It is
  not included by `test_all.sas`; its integration and execution status are
  marked REVIEW below.

## Earlier Updates (2026-10-30)

- Added leading comments to all ten translated SAS files describing each
  function's purpose, input requirements, and output dimensions and ordering.
- Added `HandbookMC_IML/quasimc/convertbase.sas` with five support modules:
  `logbase`, `numDigBase`, `convertFromBase10`, `convertToBase10`, and
  `FirstPrimes`.
- Corrected `logbase`'s positive-input test to `all(x>0)`, made zero require
  one digit in `numDigBase`, and corrected the conversion example's function
  name to `convertFromBase10`.
- Added `HandbookMC_IML/quasimc/tests/test_convertbase.sas`, reusing
  `check_test`, and registered it as the final test in `test_all.sas`.
  Coverage includes the documented examples, default bases, vector and matrix
  shapes, rounding, input preservation, digit validity, and round trips.
- Vectorized `vdc` by converting the full index column to a digit matrix,
  applying reversed-power weights, and summing weighted rows. The former
  point-by-point implementation remains as commented `vdc_orig` reference code.
- Added `FirstPrimes(n)`, which returns an `n` by 1 column vector containing
  the first `n` primes from a fixed lookup table, for integer `1 <= n <= 1000`.
  Inputs outside that range return scalar missing (`.`). The helper is included
  in the utility file's `store module=(...)` statement.
- Extended `test_halton.sas` to use `bases = FirstPrimes(10)` and generate
  1,000 points in ten dimensions. Checks compare the first nonzero point with
  the reciprocals of the bases and the 100th point with explicit expected
  coordinates. This supplies distinct prime bases without hand-written lists;
  availability of 1,000 bases does not set a package-wide dimensionality limit.

### Bounded Integer Policy

The goal is fast support for quasi-Monte Carlo integration, not a
general-purpose number-theory library or arbitrary-precision arithmetic.
Dimensionality limits are a separate policy from the numeric range below;
the existing Sobol tables still support only 20 dimensions.

- `numDigBase`, `convertFromBase10`, and `convertToBase10` each declare
  `safe_cutoff = 1E9;`. Keep these three local settings synchronized if the
  limit changes. The cutoff itself is accepted.
- If any input exceeds `safe_cutoff`, `numDigBase` and `convertFromBase10`
  reject the whole call by returning scalar missing (`.`).
  `convertToBase10` does the same if any reconstructed result exceeds the
  cutoff. Callers must check for missing before continuing.
- `numDigBase` retains the fast, vectorized logarithmic formula for positive
  rounded inputs and returns one digit for zero. `logbase` remains unrestricted
  by the cutoff because digit counting evaluates it at `n+1`.
- SAS/IML uses double precision. `constant('exactint')` is the consecutive
  exact-integer limit, not the largest representable integer; it is `2##53`
  on this platform. Near that limit, logarithmic digit counts can round
  incorrectly even when the input integer is exactly representable.
  The `1E9` cutoff is a conservative practical choice for the logarithmic
  approach, not a claim about the largest theoretically safe cutoff.
- Tests now cover the inclusive cutoff and its predecessor, rejection just
  above the cutoff and in mixed valid/over-limit inputs, and powers of each
  base from 2 through 16 with their neighboring integers. The `EXACTINT` and
  `EXACTINT-1` examples now assert rejection rather than successful conversion.

## Vectorization Status

The shared approach is now implemented in several routines: build digits for
all points together, align positional powers or transform indexing, and use
matrix operations rather than per-point or per-digit loops. Completion here
describes the code, not a measured performance guarantee.

| Functions | Implemented | Remaining Opportunity |
| --- | --- | --- |
| `cbe` | Single source for batch digit extraction with broadcast positional powers | No duplicate active expansion remains |
| `vdc` | CBE digit matrix and reversed-power weights; no point loop or digit-column reversal | Optional matrix-vector weighted sum instead of the weighted temporary matrix |
| `faure_KTB`, `sobol` | CBE digit matrices and aligned transforms with weight-column matrix products | Coordinate loops remain intentionally; consider blocks only if profiling justifies them |
| `sobmat` | Uses vectorized `cbe`; coefficient orientation corrected | The final packing loop could batch conversions and align bits per column; keep the dependent XOR recurrence |
| `halton_KTB`, `hammersley` | Inherit vectorized VDC; Hammersley already uses vector assignments | Halton retains a small loop over bases; no local Hammersley point loop remains |
| `convertFromBase10` | Rounding and cutoff compatibility wrapper around `cbe` | No separate digit-expansion loop remains |
| `logbase`, `numDigBase`, `convertToBase10` | Array operations, indexed assignments, and row reductions | A matrix-vector product could avoid the weighted temporary in `convertToBase10` |
| `FirstPrimes`, `nbe` | Prime lookup is already vectorized; `nbe` is unused by active sequences | No current optimization priority for the legacy carry loop |
| `korobovLat`, `extkorobov` | Both classical and CBC point evaluation use outer products | Retain the classical modular generator recurrence; no replicated CBC matrices remain |

Future changes should preserve single-point behavior, base-power boundaries,
digit orientation, output shape, and source-specific ordering. Benchmark time
and memory: the numeric cutoff is not a memory budget, and complete digit or
multi-coordinate temporary matrices can be large. Block points where needed.

## Validation and Attention Items

- SAS batch checks were performed in the development build-bubble environment.
  The environment-specific running instructions are not shipped with this
  commit. Use a configured SAS/IML environment and the relative-include working
  directory described above. The progress table distinguishes user-confirmed
  clean-session runs from assistant-verified batch checks.
- `vdc` uses `cbe` for all indices at once and weights
  `base##(-(numDigits:1))` for a row-wise weighted sum. This removes its
  point loop and avoids reversing digit columns. The active implementation
  returns zero immediately for a single point.
- The MATLAB `hammersley` source shifts the Halton coordinates down one row and
  does not use the last supplied base. The public IML function now accepts
  a dimension instead of bases and uses the first `dim-1` primes through
  `halton`, retaining the shifted coordinate ordering. Decide later whether
  to use the usual unshifted Hammersley construction.
- `faure_KTB` returns `numPts+1` points, indexed from zero through `numPts`.
  Its digit matrix is most-significant-first from `cbe`, matched to a Pascal
  transform with reversed row/column order and reversed positional weights.
  Public callers use `faure(numPts, dim)`, which passes `numPts-1`
  to the core and returns exactly `numPts` rows. The base is always
  `nextPrime(dim)`; the current utility supports inputs through
  1000. The wrapper returns missing if the default base is unavailable and
  validates all arguments before returning a single all-zero point.
- `sobol(N, dim)` returns exactly `N` points in ordinary binary-index order, not Gray-code
  order. Its CBE digit columns are aligned with reversed input columns of each
  direction block. Request `N=2^m` to obtain a complete block of `2^m` points.
- IML has no three-dimensional matrices. `sobmat(d,r)` therefore returns an
  `r` by `r*d` matrix of adjacent blocks. Dimension `k` occupies columns
  `(k-1)*r + (1:r)`; `sobol` reads that layout. This is the draft's one output
  layout change from MATLAB, also called a flattened matrix format.
- The source Sobol table has 53 polynomials but only 20 rows of initial values;
  use dimensions 1 through 20. The tables are retained without replacement.
- `sobmat` uses SAS `bxor` for MATLAB `bitxor` and allocates space for recurrence
  beyond the eight supplied initial values. Its header records unsigned
  32-bit operands (`0..2^32-1`); the supported digit-count limit still needs
  review in conjunction with `cbe`'s cutoff.
- `cbe` converts scalar or vector inputs to a most-significant-first matrix
  without modifying the caller. Zero requires one digit, and shorter values
  are padded on the left. It depends on `numDigBase`, unlike the older scalar
  remainder-based implementation.
- The replacement core `korobovLat` defaults to indices `0:(N-1)` (origin first);
  `putZeroRowLast=1` selects source order `1:N`. The replacement `extkorobov`
  uses base-2 VDC order and a fixed CBC vector, not the source's
  multiplier-power generator. The original MATLAB files remain the source
  reference for that older construction.
- The active dependency chains include `halton -> halton_KTB -> vdc -> cbe`,
  `hammersley -> halton`, `faure -> faure_KTB -> cbe`, and both `sobol -> cbe` and
  `sobol -> sobmat -> cbe`. The compatibility path is
  `convertFromBase10 -> cbe -> numDigBase -> logbase`.
  `faure` also uses `nextPrime`, and `halton` uses `FirstPrimes`, from the utility modules.
  Both public functions and `hammersley` use `ValidQMCArgs(numPts, dim)` from `convertbase.sas`
  for shared positive scalar integer validation; generator-specific limits
  remain in the callers.
  `extkorobov` uses `vdc`. `korobov` calls the
  replacement lattice modules and prime helper; `korobovShift` is standalone.
  Load the utility modules and `cbe` before executing
  dependent routines; `cbe` does not call the compatibility converter.
- The public Faure and Halton functions choose valid prime bases automatically;
  callers of their `_KTB` helpers must supply valid bases. All five public
  generators use `ValidQMCArgs` to validate positive scalar integer point
  counts and dimensions, but do not explicitly check numeric types.
  Sobol also rejects dimensions above its direction-table limit of 20.
  Hammersley rejects unsupported Halton dimensions
  before allocation and propagates a missing Halton result instead of assigning
  it into its output. Its single-point case does not require Halton bases.
  `cbe` accepts nonnegative integers. For the lower-level lattice helpers, scalar integer
  inputs are an intentional contract, not an outstanding validation task. Existing
  range, coprimality, and exact-integer guards remain; CBC no longer requires
  power-of-two sizes.
- All MATLAB function calls used here have IML translations.

### REVIEW Items

- **REVIEW: Supported numeric limits and missing propagation.** The helper
  cutoff does not by itself validate every generator argument or intermediate
  direction number. Confirm the maximum Sobol/Sobmat digit count with the
  32-bit `bxor` range and `cbe`'s `1E9` bound. Confirm that generators stop
  safely when a bounded helper returns missing, before allocation or subscripting.
- **REVIEW: Discrepancy diagnostic status.** Confirm which cases in
  `tests/test_discrepancy.sas` were run and whether it should remain a manual
  diagnostic or join the suite. It assumes an existing IML session and loaded
  modules and is not registered in `test_all.sas`. Empirical discrepancy
  comparisons are diagnostics, not general integration-error guarantees.
- **REVIEW: Sequence conventions and packaging.** Decide whether to retain
  the source-specific Hammersley row shift described above. Package
  definition/include and installation scripts remain future work; the current
  deliverable is still modules and tests, not an installed QMC package.

## Checks Completed Here

- The 2026-11-24 documentation review read all eleven implementation files,
  compared the relevant commits, and inspected the affected test setup and
  newer fixtures. It did not rerun SAS or reproduce performance measurements.
- Earlier static checks covered module definitions, `store` statements, and
  `DO`/`END` structure for the ten translations. Earlier independent arithmetic
  checked sequence points, digit expansions, packed Sobol matrix examples and
  recurrences, and lattice ordering and dyadic extension fixtures. Those checks
  do not replace the user's later SAS runs or validate every revised code path.
- The bounded logarithmic digit-count reference check covered 42,080 small,
  cutoff, and base-power cases across bases 2 through 541. It modeled SAS
  `CEIL`'s `1E-12` near-integer tolerance; this was not SAS execution or a proof
  for every supported input. Cutoff digit fixtures and `EXACTINT` rejection
  expectations were also checked independently.
- At the November review, all ten translated sources had corresponding test files. The aggregate
  retains the original include order and appends the support-utility test;
  the user reported that the suite passed. Clean-session dependency loading
  was still REVIEW at that time; it was confirmed on 2026-12-14.
- The copied Sobol tables match all 53 polynomial values and all 160 initial
  values in the MATLAB source.
- The user reports that all suite tests pass against the 2026-11-25 refactored
  SAS files. Post-refactor manual SAS validation is complete; only the separate
  unresolved REVIEW items remained open at that point.
- The 2026-12-14 documentation update read both lattice implementation files,
  both lattice test files, the aggregate, and the current assertion helper.
  It records implemented behavior and test-wiring/benchmark gaps; it did not
  execute SAS, verify table provenance independently, or measure performance.
- Later on 2026-12-14, the user confirmed all active tests pass after fixing
  the benchmark and aggregate. Static inspection confirmed those edits and
  explicit dependency includes in the active suite; the deprecated KTB test
  includes and ordering flags were repaired. The user subsequently confirmed
  the aggregate, replacement lattice test, and repaired KTB test work in
  separate fresh SAS sessions.
- The assistant then ran `sdssas test_korobov.sas` through a remote login
  shell on the build bubble. The new log showed the final assertion and normal
  IML/SAS completion, with no SAS errors, warnings, or failed assertions.
  No listing file was produced. Shell-startup and X11 warnings were separate
  from SAS diagnostics. The environment-specific running instructions are
  not part of this commit.
- The later lattice review confirmed table-first routing with arbitrary-size
  CBC prefixes as the fallback, the intentional `2^20` CBC limit, and the
  documented dimension-one exception. Duplicate test initialization was
  removed, exact prime-table fixtures restored, and comment numbering fixed.
  The updated replacement test passed another assistant-run `sdssas` check.
  The user explicitly excluded integer-argument type/integrality validation
  from this IML prototype's scope; the lattice policy review is complete.
