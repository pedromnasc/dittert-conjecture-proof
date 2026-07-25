# `n=6` proof search: exact reduction and current status

## Status

There is **not yet an `n=6` proof certificate** in this directory.  The files
here record a reproducible search, including several certificate cones that
were tested and found numerically insufficient.  Floating-point solver output
is never treated as a proof.

The exact verifier scaffold, `verify_primary.py`, accepts only a rounded
integer certificate whose reconstructed residual coefficients are all
strictly positive.  No search result produced so far passes it.

There are now four further rigorous ingredients. The complete seven-parameter
family associated with the zero pattern `{(0,0),(1,1)}` is closed by an exact
SOS certificate in `verify_seven_parameter.py`; exact certificates in
`verify_three_zero_equalized.py` and `verify_three_zero_independent.py`
exclude all three possible complete three-zero pattern types; the earlier
fully face-symmetric slice is closed independently by
`verify_symmetric_subcase.py`; and
`SPECTRAL_STATIONARITY.md` proves that every non-doubly-stochastic stationary
counterexample has normalized second singular value at least `319/324`.
Consequently, a hypothetical maximizer must have at least four zeroes. These
results do not yet close those remaining supports.

Two working fronts exist.  (1) The global 34-variable SOS/coefficient-domination
line (`verify_primary.py` and the `search_*` cone programs) is **numerically
hard at the tested degrees**: the face minimizer is an interior, irrational,
near-degenerate point `x*` with `G6(x*) ~ 1.2e-8`, so a strictly-positive
residual forces the SOS part to reproduce `G6` at `x*` to within `~1e-8`.  The
optimal Gram is then extremely close to the boundary of the PSD cone (nearly
rank-deficient), which makes the *search* hard: the degree-six and degree-seven
cones both plateaued at negative numerical margins.  This is **not** an
impossibility result.  A `~1e-8` gap only needs correspondingly accurate
rational rounding (the dyadic exponent may reach `2^-61`), a near-boundary Gram
can still be written exactly as `factor^T factor` (automatically PSD), and
higher-degree multipliers change the cone entirely, so no tested cone has been
*proved* insufficient (cf. the degree-seven note below).  The claim here is only
that this line has not produced a certificate and is numerically delicate, not
that one cannot exist.  (2) The **boundary-cut recursion** (the exact Li-scaling
architecture that proves `n=8`) is the more promising line;
`diagnose_cut_scoreboard_n6.py` maps exactly which cuts remain open (see the
scoreboard section below).

## Exact face reduction

The same published structural reduction used in the `n=5` proof reduces a
boundary maximizer to the face

```text
x[0,0] = x[1,1] = 0.
```

After writing `X=A/6`, let the 34 remaining entries be `x_v`, and put
`S=sum_v x_v`.  On this face,

```text
F(x) = product(row sums) + product(column sums) - permanent(X)
```

is the square-free hypergraph polynomial whose edges meet every row or every
column.  It has 64,296 edges.  Since

```text
2 - 6!/6^6 = 643/324,
```

the required strict face inequality is

```text
G6(x) = (643/15116544) S^6 - F(x) > 0       (x >= 0, S=1).
```

The automorphism group of the two-zero face has order 2,304.  Its action has
the following exact orbit counts:

| Objects | Total | Orbits |
| --- | ---: | ---: |
| degree-2 monomials | 595 | 16 |
| degree-3 monomials | 7,140 | 65 |
| degree-4 monomials | 66,045 | 302 |
| degree-6 monomials | 3,262,623 | 5,605 |
| degree-7 monomials | 18,643,560 | 23,287 |

All coefficient maps in the search programs are constructed from these exact
integer orbit tables.

## Exact fully face-symmetric subcase

On the full-stabilizer fixed slice, write

```text
s = h - 4q,                 g = (3-h-4q)/8,
q >= 0,                     s >= 0, g >= 0.
```

The exact objective is

```text
Phi(h,q) = 2 h^2 ((3-h)/2)^4
           - 24 g^2 (s^2 g^2 + 8 s q^2 g + 12 q^4).
```

`verify_symmetric_subcase.py` proves `Phi(h,q) < 643/324` throughout this
triangle. It verifies the permanent by a direct 720-term expansion, closes all
three boundary edges with exact Bernstein coefficients, and excludes every
interior critical point using an exact resultant, Sturm counts, and rational
interval evaluation of a linear subresultant. See `SYMMETRIC_SUBCASE.md`.

## Exact seven-parameter two-zero family

For a global maximizer with complete zero pattern `{(0,0),(1,1)}`, Hwang's
fixed-pattern averaging reduces another global maximizer to

```text
[0 a b b b b
 c 0 d d d d
 e f g g g g
 e f g g g g
 e f g g g g
 e f g g g g],

a+c+4(b+d+e+f)+16g=6.
```

In barycentric coordinates `(a,4b,c,4d,4e,4f,16g)/6`,
`verify_seven_parameter.py` checks an exact complete degree-six
parity-matched orthant SOS. Its 64 PSD blocks are stored as 811 explicit
dyadic square factors with denominator `2^16`; all 924 reconstructed residual
coefficients are strictly positive. The minimum residual divided by the
corresponding multinomial coefficient is exactly

```text
309898655/695784701952 > 0.
```

Thus the full seven-parameter family, including its parameter-boundary, is
strictly below `643/324`. This rules out a global maximizer whose **complete**
zero set is the prescribed independent pair. It does not identify arbitrary
additional-zero patterns with parameter-boundary points: Hwang's equalization
is tied to the complete zero pattern. See `SEVEN_PARAMETER_SUBCASE.md` for the
proof statement and scope.

## Exact three-zero subcases

Once `(0,0)` and `(1,1)` are fixed, the stabilizer of that pair has three
orbits on a possible third zero: the exceptional cross cell `(0,1)`, an
exceptional-to-ordinary cell `(0,2)`, and an ordinary-to-ordinary cell
`(2,2)`. Hwang's same-pattern equalization reduces the first two complete
zero patterns to respectively six- and seven-parameter families.

`verify_three_zero_equalized.py` checks complete degree-six parity-matched
orthant SOS certificates for both families. The L-shape certificate has 32
PSD blocks, 397 explicit dyadic square columns, and 462 strictly positive
residual coefficients; its smallest normalized residual is

```text
214413419/173946175488 > 0.
```

The exceptional-to-ordinary certificate has 64 PSD blocks, 831 square
columns, and 924 strictly positive residual coefficients; its smallest
normalized residual is

```text
343157647/347892350976 > 0.
```

Both use explicit factors with denominator `2^16`, and the verifier
independently reconstructs each objective with a literal 720-term permanent.

The third orbit has independent-diagonal pattern
`{(0,0),(1,1),(2,2)}`. Same-pattern equalization leaves 13 parameters. The
gap is invariant under simultaneous `S3` permutations of the exceptional
labels and transpose. Averaging **SOS terms**, not matrices, over this
order-12 group reduces the complete invariant degree-six cone to 86 PSD
blocks. `verify_three_zero_independent.py` checks 2,010 explicit dyadic square
columns and all 18,564 residual coefficients. Its smallest normalized
residual is

```text
31741313/43486543872 > 0.
```

It reconstructs the family objective and literal 720-term permanent without
importing the search program, and checks the archive against a locally stated
order-12 permutation action. The group formula mirrors the discovery code;
soundness comes from exact coefficient reconstruction and the nonnegativity of
every permuted square, not from an independent derivation of that formula.
Thus all complete three-zero patterns are ruled out, and a hypothetical global
maximizer must have at least four zeroes. See `THREE_ZERO_SUBCASES.md` for the
exact matrices, archive hashes, and scope.

## Spectral stationarity and degree-eight Jacobian modes

At a support-stationary candidate, let `r,c` be the line sums and put

```text
Q = D_r^(-1/2) A D_c^(-1/2).
```

The exact identities in `SPECTRAL_STATIONARITY.md` imply that every
non-doubly-stochastic counterexample satisfies

```text
sigma_2(Q) >= 319/324,
Corr((r_i-1)/r_i, (c_j-1)/c_j) <= -319/324.
```

Thus the line deviations must occupy an almost perfectly anticorrelated,
almost-decomposable mode. Constant full-group KKT sums discard this mode.

The same calculation yields degree-seven row and column covariants. Pairing
them with matching linear line deviations gives five transpose-even invariant
degree-eight equality columns: diagonal and row-column cross pairings for the
exceptional-difference and exceptional-versus-ordinary components, plus the
diagonal pairing for the ordinary-standard component. The tempting ordinary
row-column cross term is not invariant because ordinary rows and columns are
permuted by independent `S4` factors; it must not be used in an orbit-reduced
coefficient table.

There is a larger, representation-independent formulation. Put

```text
K_v = x_v (S partial_v F - 6F).
```

Every `K_v` vanishes at a support-stationary point. The ordered pairs
`x_w K_v` form 21 face-group orbits. For each of the three cell orbits,
`x_w sum_v K_v=0` is an exact polynomial identity, so deleting one column
from each relation leaves a full-rank 18-column basis for the complete
invariant linear-multiplier KKT equality space. The five line-covariant
Jacobians above lie in this span.

Stationarity also gives

```text
D_v = 6F - S partial_v F >= 0.
```

Multiplying by every invariant orbit sum of a degree-two monomial gives 141
nonnegative degree-eight columns `x_l x_w D_v`. There is also a second-order
condition. For every constant vector `h`, set

```text
H = sum_v x_v h_v,
Z_v = x_v (S h_v - H).
```

Then `sum_v Z_v=0`, and `Z_v=0` on zero coordinates. Both signs of `Z` are
therefore feasible infinitesimal directions within the support, so every local
maximizer satisfies

```text
-Z^T Hess(F) Z >= 0.
```

This is homogeneous of degree eight and quadratic in `h`. Its invariant Gram
has 16 symmetric-pair coordinates and is priced as one 34-dimensional PSD
block. The generator produces all of these columns together with the complete
degree-eight table:

```text
total degree-eight monomials = 95,548,245
monomial orbits             = 94,414
orbits containing an F edge = 13,259
```

Reproduce it without writing generated data into the repository:

```bash
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic \
  n6/generate_degree8_jacobian_constraints.cpp \
  -o /tmp/generate_degree8_jacobian_constraints
/tmp/generate_degree8_jacobian_constraints \
  /tmp/degree8_jacobian_constraints.csv
python n6/audit_degree8_jacobian_n6.py \
  /tmp/degree8_jacobian_constraints.csv
python n6/search_degree8_jacobian_n6.py \
  /tmp/degree8_jacobian_constraints.csv \
  --report /tmp/degree8_jacobian_report.txt
```

The independent Python audit reconstructs the `64,296` hyperedges of `F` and
spot-checks the target, all five line-covariant Jacobians, all 21 ordered-pair
KKT equalities, and all 141 derivative-inequality columns directly from the
cellwise KKT polynomials. It also verifies orbit invariance using independent
group generators. The 21 equality columns have rank 18; the 141 inequality
columns have rank 138 because of the same complementarity identities. The
audit independently reconstructs all 16 support-tangent Hessian coordinates;
`search_hessian_sos_n6.py` checks their compressed rank-one Gram map.

The equality-only LP is decisively negative: in the integer scaling used by
the generator its optimal numerical normalized margin is approximately
`-5141.39183673469`, or `-0.000340116883643159` after dividing by the target
denominator. This is expected and is not a failure of the proposal.

`search_degree8_jacobian_sos_n6.py` now performs the previously missing
combined experiment. It lifts the 302-block degree-four-multiplier/linear-SOS
cone by `S^2`, adds the five Jacobian columns with unrestricted weights, and
uses persistent spectral column generation. The exact sparse lift has
`1,472,561` nonzero entries. Before solving, the program checks on all `94,414`
rows that it reproduces both the integer target and the `S^8` multinomial
coefficients exactly.

A bounded diagnostic reached master iteration 4. The best solved normalized
margin was

```text
-30.7216290399724                         (integer target scaling)
-2.03231830238264e-6                      (after division by 15116544)
```

This is much stronger than the equality-only value and the margin was still
improving, but it is negative and therefore not a certificate. The last master
still had 249 blocks with accepted negative-priced directions and minimum
normalized reduced cost about `-5.62e-5`. IPM plus crossover, a cap on each ray
batch, cached exact lifting, and pruning of old zero-weight rays make restarts
practical. The remaining bottleneck is degeneracy in the `94,414`-row master;
blindly adding hundreds of rays makes later solves disproportionately slow.

`search_complete_degree6_n6.py` and
`search_complete_degree8_jacobian_n6.py` implement the stronger continuation.
The first jointly prices all three parity-matched degree-six tiers. A seeded
run through iteration 35 improved its normalized margin from
`-0.000108622914676` to `-0.000101755544284`; all three pricing slacks remained
indefinite. The second lifts the retained rays by `S^2`. With the original
five equality modes it improved from `-2.0121e-6` to
`-1.16069363458e-6` through iteration 17. Replacing those five modes by the
complete 18-dimensional KKT equality basis improved the next solved masters
to

```text
iteration 18   -1.12861941171e-6
iteration 19   -1.10891896880e-6
iteration 20   -1.09255837762e-6.
```

These values remain negative. Adding all 141 nonnegative monomial KKT
derivative columns moved the next two solved masters only to

```text
iteration 21   -1.06497100308e-6
iteration 22   -1.04440344563e-6.
```

The stronger current continuation adds three PSD blocks generated by
`ell(x)^2 D_v`: one for each cell orbit. Their compressed coefficient map is
independently checked against literal 2,304-term group averages by
`search_kkt_quadratic_sos_n6.py`. It also prices the support-tangent Hessian
PSD block above. With five reserved rays in each quadratic-KKT block, the
next solved master reached

```text
iteration 26   -1.00179584472e-6.
```

The quotient Hessian slack was positive (`1.07e-7`) in that pricing step, so
it contributed no ray; the three KKT-SOS slacks remained weakly negative.
The master margin is still negative. As always, a floating-point positive
margin would still require dyadic factor rounding and exact reconstruction of
all 94,414 coefficient orbits before it became a proof.

## Certificate families tested

### Degree-four multipliers times linear squares

The first full cone was

```text
sum_mu sum_gamma x^(gamma mu) (ell(gamma x)^T Q_mu ell(gamma x)),
Q_mu >= 0,
```

with one block for each of the 302 degree-four multiplier orbits.  The raw
model has 179,690 Gram coordinates.  Stabilizer averaging reduces this to
50,818 coordinates without changing the represented polynomial.

A coarse SCS run appeared to have positive margin, but exact PSD projection
destroyed it.  Tighter direct and indirect runs both converged near margin
`-9.34e-5`.  Thus the coarse positive value was a feasibility artifact, not a
certificate.  `search_degree4_invariant_sos_n6.py` is the preferred search
implementation for this cone.

### Adding degree-two multipliers times quadratic squares

There are 16 such 595-by-595 Gram blocks.  Full matrices are too large for a
naive SDP, so two reductions were tested:

- spectral column generation in
  `search_degree2_quadratic_column_n6.py`;
- obstruction-generated quadratic subspaces in
  `search_degree2_subspace_sos_n6.py`.

The subspace model had 27,178 coefficient coordinates, 13 PSD blocks of sizes
at most 107, and 864,057 nonzero coefficient-map entries.  Its reduced map was
cross-checked against the unreduced map on random symmetric matrices.  It
again converged to a negative margin close to `-9.4e-5`; this addition did not
remove the degree-six obstruction.

### Cubic sums of squares

Three increasingly strong cubic experiments were tried:

- transversal binomials `(x^A-x^B)^2`;
- negative-hyperedge obstruction eigenvectors;
- dual-priced eigenvectors of the full 7,140-by-7,140 cubic slack matrix.

The first two did not materially change the margin.  Full cubic pricing did
improve it, but successive master margins remained negative (approximately
`-1.20e-4`, `-1.15e-4`, `-1.11e-4`, `-1.10e-4`, `-1.09e-4`).  The relevant
programs are `search_cubic_binomial_n6.py`,
`search_cubic_obstruction_rays_n6.py`, and `search_cubic_column_n6.py`.

These are numerical search results, not impossibility theorems for the exact
cones.

The previous attempt suggested a more structured way to expose nontrivial
representation components: for one anchor in each of the three cell orbits,
form cubic orbit sums under its stabilizer and average their Gram squares over
the full group.  The exact feature counts are

| anchor cell orbit | cubic features | symmetric Gram coordinates |
| --- | ---: | ---: |
| exceptional off-diagonal | 117 | 6,903 |
| exceptional-to-ordinary | 440 | 97,020 |
| ordinary-to-ordinary | 272 | 37,128 |

`search_anchored_cubic_n6.py` implements these three blocks by PSD column
generation.  It compresses each full cubic dual slack matrix to dense blocks
of sizes 117, 440, and 272, then adds the most-negative rank-one rays.  This
avoids materializing the full 141,051-coordinate coefficient map and writes a
restartable checkpoint after every iteration.

This anchored cone is not larger than the full group-averaged cubic SOS cone
priced by `search_cubic_column_n6.py`: every anchored square is already a
group average of an ordinary cubic square.  Its advantage is computational,
because it adds directions from three targeted stabilizer-fixed subspaces in
parallel.  A seven-master diagnostic run improved the margin from
`-0.000120205628876` to `-0.000109996046095`; its checkpoint contains 48
priced rays.  The reduced slacks were still indefinite, so the run had not
exhausted the anchored cones, but the rate of improvement was already
slowing.  This is useful search progress, not evidence of a positive
certificate.

## Persistent degree-seven continuation

The degree-six searches share a pure-vertex cost obstruction: after PSD
projection, almost every residual orbit is negative and even the coefficients
of `x_v^6` are about `-9e-5`.  Multiplying that particular residual by a power
of `S` cannot repair its pure coefficients.

The next hierarchy level is therefore to search for a new identity for
`S*G6` rather than merely lift the old residual.  A natural cone is

```text
sum_mu sum_gamma x^(gamma mu)
    m2(gamma x)^T Q_mu m2(gamma x),
Q_mu >= 0,
```

where `mu` runs over the 65 degree-three multiplier orbits.  The lifted target
has 23,287 coefficient orbits.

`search_degree7_column_n6.py` now keeps one HiGHS master model alive through
SciPy's bundled HiGHS interface.  It scales columns, reuses simplex bases or
uses IPM with crossover, prunes only old zero-weight rays, rejects duplicate
eigendirections, reconstructs full columns before accepting a result, and
writes restartable checkpoints.

The persistent search was run through master iteration 8.  The latest solved
model had 1,580 active quadratic rays and margin

```text
-0.000654998425835
```

before adding the next 220 priced rays.  The checkpoint contains 1,691 rays.
This improves on the initial margin `-0.000660763278985`, but is far too small
to indicate a path to zero.  Spectral violations also remain substantial.
Thus this degree-seven cone has not been proved insufficient, but merely
extending the same bundle is not the best next use of computation.

## Li-scaling diagnostic

The proof architecture used for dimensions 8--10 was specialized to `n=6`
in `explore_li_scaling_n6.py`.  One part is especially promising and exact.
On the doubly stochastic face with two independent zeroes, the permanent is
the univariate polynomial

```text
18 x^2 - 336 x^3 + 2520 x^4 - 8832 x^5 + 12288 x^6,
1/8 <= x <= 1/4.
```

An exact Sturm calculation proves that this polynomial is greater than
`2/125`, while

```text
2/125 - gamma_6 = 23/40500 > 0.
```

The later dimension-8 inequalities do not survive unchanged:

- the scalar marginal inequality has a risk interval roughly from `0.006`
  to `0.056`;
- the large-column support bounds fail for distinguished columns with one or
  two zero entries;
- every crude proper-cut `eta` comparison is negative.

This rules out a direct substitution of `n=6` into the dimension-8 proof,
but the exact two-zero permanent gap remains useful input for a stronger
maximality argument.

### First-variation refinement of Li scaling

There is a valid strengthening that keeps the first variation of the
permanent.  Write

```text
A = lambda B + E,       E >= 0.
```

For a tight Li cut of denominator `k`, tightness forces `E` to vanish on the
tight block.  Hence `p(t)=per(lambda B+tE)` has degree at most `n-k`, and its
nonnegative coefficients give

```text
P - lambda^n per(B) >= p'(1)/(n-k).
```

Support stationarity and `sum(E)=n(1-lambda)` then give

```text
(n lambda-k) P >= (n-k) lambda^n per(B) - lambda(E_r+E_c),

E_r = R (sum_i 1/r_i-n),       E_c = C (sum_j 1/c_j-n).
```

Since `lambda` is no larger than any line sum,

```text
lambda E_r <= -2R log R <= 2(1-R),
lambda E_c <= -2C log C <= 2(1-C).
```

Together with the shared deficit this proves

```text
(n lambda-k) P >= (n-k) lambda^n per(B) - 2 delta.
```

For the `n=6` marginal cut (`lambda=1-a`, `k=1`), combining this with
`delta>=D(a)` and `per(B)>=2/125` yields a new exact safe interval
`0<=a<=1/125`.  A Sturm check in `explore_li_scaling_n6.py` proves positivity
there; the first numerical root is approximately `0.008138350996`.  Used
together with the basic Li estimate, this narrows the current rational risk
enclosure from `[1/200,3/50]` to `[1/125,3/50]`.  It does not improve the
right endpoint, so it is useful but not by itself decisive.

The first-variation inequality contains more information than the basic Li
estimate, but after replacing its error by `2 delta` neither resulting scalar
upper bound dominates the other for every `lambda`.  Both bounds must be
retained.

## Exact boundary-cut scoreboard (`diagnose_cut_scoreboard_n6.py`)

The audited `n=8` proof excludes every boundary maximizer by classifying the
maximal Li scaling into whole, marginal, and proper tight cuts and killing each
with an exact univariate inequality.  `diagnose_cut_scoreboard_n6.py` runs that
same classification for `n=6` in exact rational arithmetic and reports the
margin of every cut.  Current state:

| Cut | Status | Exact margin |
| --- | --- | --- |
| two-zero permanent gap (symmetric face) | closed | `L-gamma = 23/40500` |
| marginal cut outside risk `[1/125, 3/50]` | closed | Sturm, 0 roots; exact denominator `>0` and `D(11/100)>gamma` |
| subset-deficit constants `c_d` | closed | Bernstein `> 0` |
| support-cut validity band `q>1` | **open** | valid on `[153/10000, 3/50]`; `[1/125, 153/10000)` UNCOVERED (`q<1` through `19/1250`, then an untested crossing bracket) |
| support cut `z=1` on `[a_q, 3/50]` | **open** | exact witness `gap(153/10000) < 0` |
| support cut `z=2` on `[a_q, 3/50]` | **open** | exact witness `gap(a*) < 0` |
| support cuts `z=3,4` on `[a_q, 3/50]` | closed | Bernstein `> 0` |
| proper cut `(1,1,4)` | **closed** | via `per(B)>=2/125`; sharp-`K`-min `+1.17e-5` |
| proper cuts `(u,v,k)`, other 9 | **open** | sharp-`K`-min `-3.7e-4` .. `-3.8e-3` |

The support-cut caveat is a correctness fix flagged in review: the
large-column derivation requires `q(a) > 1` (that is what caps every
non-distinguished row sum below one and makes `U_z` a valid product upper
bound).  For `n=6`, `q(1/125)-1 = -0.00745 < 0`; the `q=1` crossing is at
`a* ~ 0.0152930`, bracketed exactly by `q<1` on `[1/125, 19/1250]` and `q>1` on
`[153/10000, 3/50]`.  So the support argument is certified only on
`[153/10000, 3/50]`.  The full band `[1/125, 153/10000)` is **uncovered by the
current exact checks**: `q<1` makes the support argument invalid through
`19/1250`, while the small rounding bracket `(19/1250, 153/10000)` contains the
algebraic crossing but is simply untested.  This is a real gap in the marginal
case beyond the `z=1,2` failures.  (`z=1,2` fail on the certified valid domain
too, shown by exact negative witnesses; `z=3,4` pass there.)

Two `n=8` bounds were tested on the proper cuts and both fail at `n=6`:

- the crude `eta = nu - gamma - n^3 nu^2 / (4 k^2 (1-gamma))` (which `verify_n8`
  only needs for `k>=2`); and
- the sharp `K(s) = nu (1 - s/k)^n - gamma + c_{u,v} s^2`, generalized from the
  `n=8` `k=1` special cut using the cut identity `lambda >= 1 - s/k` (so
  `P >= nu (1 - s/k)^n`, which is *stronger* for `k>=2`).

The sharp bound is a two-sided squeeze `c_{u,v} s^2 <= delta <= gamma - nu
(1-s/k)^n` that stays consistent by a small margin near small-to-moderate `s`.
The marginal-style first-variation refinement (upper bound `delta` via
`(n lambda - k) P >= (n-k) lambda^n nu - 2 delta`) gives **no** improvement: a
numeric `(s, lambda)` scan shows the worst point sits at `lambda` near `1`
(for `k>=2`) or `lambda = 1 - s` (for `k=1`), where that refinement is vacuous.
Even the theoretically optimal near-zero subset constants
`c_d = (1/d + 1/(n-d))/2` cannot cover the worst `k=1` cuts (they would need
`c_{u,v}` roughly doubled).

### The shared improvement lever (measured)

Both open families under-use one fact: the dominated doubly stochastic `B`
always inherits the two independent zeros of `A`, yet the open permanent bounds
`M_z` (support) and `nu` (proper) are computed from the cut's own zero block
alone.  A **combined minimum-permanent bound** — cut zero block *plus* the
inherited zeros — could raise the open margins.  But it must respect
**absorption** (correctness fix flagged in review): a `u x v` block can already
contain one of the inherited zeros (both, when `u>=2` and `v>=2`), and a single
zero column can contain at most one (the two need distinct columns).  So only
the zeros that cannot be absorbed are *guaranteed* to add new constraints;
adding two free zeros unconditionally minimizes over a strictly smaller face and
overstates the bound.  A support case also fixes the **exact** number `z` of
zeros in the distinguished column, so an inherited zero in that column is
admissible only when it coincides with one of the fixed `z` zeros; otherwise it
belongs to a different support case.  `combined_permanent_derisk_n6.py` now
includes every admissible inherited-zero placement in each candidate set; each
negative verdict has a single numerical witness placement whose computed
permanent falls below the sampled threshold (it is a witness, not the minimum
over all placements).
This is de-risking evidence, not an exact proof; the exact floor prevents the
search from pretending to improve a bound below an already known rigorous
value.  Result:

The columns below are: the sampled threshold, evaluated **only on the certified
support domain** for support cuts (`[a_q, 3/50]`, see above); the rigorous floor
`max(exact nu or M_z, 2/125)`; and the numerical verdict.  The candidate set
contains every inherited-zero placement compatible with the selected cut case,
but the search exits as soon as it finds one sub-threshold placement, so the
reported value is not a minimum over all placements.

| Open cut | `per(B)` needed | floor (exact) | verdict |
| --- | ---: | ---: | --- |
| proper `(1,2,3)`, `(2,1,3)` | `0.01662` | `nu = 0.01620` | no |
| proper `(1,3,2)`, `(3,1,2)` | `0.01836` | `nu = 0.01707` | no |
| proper `(1,4,1)`, `(4,1,1)` | `0.02901` | `nu = 0.01920` | no |
| proper `(2,2,2)` | `0.01872` | `nu = 0.01758` | no |
| proper `(2,3,1)`, `(3,2,1)` | `0.03337` | `nu = 0.02083` | no |
| support `z=1` | `0.01651` | `2/125 = 0.01600` | no |
| support `z=2` | `0.01660` | `M_2 = 81/5000 = 0.01620` | no |

**After correct absorption handling, the numerical diagnostic finds no open
cut that the combined bound closes.**  The earlier reported "closures" of
`(1,2,3),(2,1,3)` and support `z=2` were
artifacts of adding two guaranteed-outside zeros; with only the one
non-absorbed zero a witness placement drops below threshold.  (The
floor must be the *exact* staircase value, not a numeric permanent minimum: a
numeric `M_2 ~ 0.0167` from too-few SLSQP starts would falsely close `z=2`.)
The `(1,2,3),(2,1,3)` corner cuts are the closest, short by only `~4e-4`.

**The one rigorous closure** stands independently: `B` lies on the two-zero
face, so `per(B) >= max(nu, 2/125)`, and for `(1,1,4)` the block barycenter
`nu = 0.01573` is *below* `2/125 = 0.016`.  With `per(B) >= 2/125` the sharp
bound `K(s)` has exact Bernstein-min `+1.17e-5 > 0` on `[0, s_max]` (checked in
`diagnose_cut_scoreboard_n6.py`, which now applies `max(nu, 2/125)`).  This uses
only the two inherited zeros, so absorption does not affect it.  It drops the
open proper cuts from ten to nine.  A 3-independent-zero reduction is
**unnecessary** — `(1,1,4)` is the only single-cell-block cut and it is already
closed by the two-zero bound; every other open cut has `nu > 2/125` and gains
nothing from it.

### Remaining frontier

Nine proper cuts remain open — `(1,2,3),(2,1,3)` (`k=3`); `(1,3,2),(3,1,2),
(2,2,2)` (`k=2`); `(1,4,1),(4,1,1),(2,3,1),(3,2,1)` (`k=1`) — plus the marginal
risk band, which now has both the failing support cuts `z=1,2` and the full
uncovered exact-check interval `[1/125, 153/10000)` (the initial portion has
`q<1`; the crossing bracket is untested).  None of these is closed by the
combined-bound diagnostic; each needs a sharper argument:

- **The two `k=3` corner cuts `(1,2,3),(2,1,3)` are the closest** (short by
  `~4e-4`).  The combined-permanent lever looks unpromising here — the
  diagnostic produces an *approximately* feasible `1x2`-block-plus-one-zero
  SLSQP matrix with permanent `~0.01654`, below the *sampled* closing threshold
  `~0.01662`.  This is **numerical evidence** only, not a proof: the point is
  not exactly doubly stochastic and the threshold is sampled at finitely many
  `s`, so it does not establish that the true face infimum lies below the true
  threshold or that no exact reduction of that face can work.  Ruling the route
  out rigorously would require an exact rational witness matrix and an exact
  continuous threshold.  The evidence still suggests the more promising line is
  to *add constraints the maximizer satisfies beyond its zero pattern* — a
  deficit bound stronger than `c_{u,v} s^2`, or support-stationarity conditions.
  Worth trying first since the gap is smallest.
- **Fold the `k=1` cuts into the marginal large-line argument.**  A `k=1`
  proper cut has `u+v = n-1`, the maximal proper zero block, so `B` is one step
  from decomposable and `A` carries a distinguished large line.  The marginal
  large-column bound (`U_z`, `R_{0,z}`, `G_z`) is far sharper than the crude
  `K(s)`; route the `k=1` cuts through it.
- **Strengthen the deficit lower bound** beyond `delta >= c_{u,v} s^2` for the
  `k=2` cuts (a linear-in-`s` term, or a cut-specific Pinsker bound keeping more
  than the quadratic).
- **Cover `[1/125, 153/10000]`** in the marginal case.  The large-column
  argument is invalid where `q<1`, and its present exact certificate starts only
  at `153/10000`; this needs either a stronger first-variation marginal bound
  pushing the safe interval past the `q=1` crossing `~0.0153`, tighter exact
  localization around that crossing, or a dedicated small-`a` argument.

Each closing step still needs an *exact* reduction (Sturm/Bernstein, in the
style of `two_zero_permanent_polynomial`) before it counts; the de-risk tool
only says which are worth deriving.  Even so this route is far more tractable
than the 34-variable global SOS: each cut is one low-dimensional permanent
minimization plus an exact univariate check.

## Numerical geometry of the hard face

`optimize_face_n6.py` evaluates the permanent and its gradient directly and
uses a scaled constrained objective.  Twenty random starts, plus symmetric
starts, all converged to the same relative-interior stationary point.  It is
doubly stochastic after scaling by 6 and has the three cell-orbit values

```text
special cross entries       0.038267539249...
top/lower cross entries     0.032099781855...
lower 4-by-4 entries        0.025616775739...
```

At this point

```text
F = 0.0000425238864527176...
target = 0.0000425361775813308...
gap = 0.0000000122911286131...
```

The Hessian restricted to the simplex tangent space is numerically negative
definite; its largest eigenvalue is about `-1.42495e-5`.  Imposing one
additional zero of each of the three variable-orbit types again led
numerically to doubly stochastic stationary points, with target gaps between
`1.78e-8` and `2.69e-8`.

These calculations strongly suggest that the global face maximizer is the
doubly stochastic permanent minimizer, but they do not prove it.
`test_symmetrization_n6.py` also records an important negative result: full
group averaging does not always increase `F`, even in a fairly high-value
region.  Any valid reduction to the symmetric point must therefore use the
first- or second-order conditions of a maximizer, not averaging alone.

## Best next proof search

The comparison with the exact `n=4` and `n=5` certificates changes the
priority of the next search.  Those proofs use parity-matched orthant SOS
hierarchies directly on the whole two-zero face:

- for `n=4`, a pure quadratic SOS together with degree-two monomial
  multipliers times linear SOS blocks;
- for `n=5`, degree-one monomial multipliers times quadratic SOS blocks.

The closest complete degree-six analogue is therefore

```text
G6 = m3^T Q0 m3
     + sum_mu x^mu m2^T Q_mu m2
     + sum_nu x^nu x^T R_nu x
     + coefficient-positive residual,
```

after averaging each term over the face group.  Here `mu` runs over the 16
degree-two multiplier orbits and `nu` over the 302 degree-four multiplier
orbits. Diagonal degree-two multipliers are redundant with the pure cubic
block, but retaining them is harmless. `search_complete_degree6_n6.py` now
keeps all three tiers in one persistent master, so every pricing oracle sees
the same dual functional.

A first combined column diagnostic used one projected degree-four seed ray per
block, valid aggregate rays from the saved degree-two/quadratic search, and a
valid aggregate cubic ray from the anchored search.  It then jointly priced
the complete degree-four/linear, degree-two/quadratic, and pure-cubic cones.
The numerical margins were

```text
columns     margin
319         -0.000109113578689
359         -0.000109068190888
399         -0.000108804710638
439         -0.000108082999257
479         -0.000106703307010
```

All three dual slacks remained indefinite. The persistent implementation has
since reached iteration 35 and margin `-0.000101755544284`, still with
negative-priced directions in all tiers. This proves neither feasibility nor
infeasibility. The main engineering bottleneck remains reconstruction of the
sparse 7,140-by-7,140 cubic slack once the dual spreads over hundreds of
coefficient orbits.

The higher KKT/Jacobian relaxation uses the necessary conditions

```text
x_v * (S * partial_v F - 6 F) = 0
```

for every allowed coordinate.  Also

```text
6 F - S * partial_v F >= 0
```

at a maximizer, with equality on its positive support.
`search_kkt_seed_n6.py` tested the two independent constant symmetry sums of
the complementarity equations at degree seven; they changed the projected
seed margin only from `-0.0006607633` to `-0.0006606883`.
`search_kkt_inequality_n6.py` tested the three degree-six orbit sums of the
derivative inequalities; the optimizer assigned all three zero weight.  The
coefficient map in the latter program was independently checked against a
direct gradient evaluation to `2.8e-19`.

Thus useful KKT information requires polynomial multipliers rather than
constant orbit sums. `search_complete_degree8_jacobian_n6.py` now performs the
full continuation: it lifts generated rays from every degree-six tier by
`S^2`, adds the complete 18-dimensional invariant equality space, and adds
all 141 degree-two-monomial derivative inequalities. It also prices the three
quadratic-SOS multiplier blocks `ell(x)^2 D_v` and the support-tangent Hessian
PSD block. This targets all support-stationary local maximizers, including
additional-zero supports. Its latest solved continuations are recorded above.

If either route produces a positive numerical margin, the exact-certificate
steps are already scaffolded:

1. round explicit factors on a dyadic grid;
2. reconstruct every coefficient with Python integers;
3. require a strictly positive exact residual;
4. add an independent verifier and only then write the proof note.

## Reproduction environment

The exact seven-parameter certificate is independent of the discovery solver:

```bash
python3 -I n6/verify_seven_parameter.py
python3 -I n6/verify_three_zero_equalized.py
python3 -I n6/verify_three_zero_independent.py
```

Create a disposable environment and install the pinned discovery packages:

```bash
python3 -m venv /tmp/dittert-n6-venv
/tmp/dittert-n6-venv/bin/pip install -r n6/requirements-search.txt
```

For example, the stabilizer-reduced degree-six search is

```bash
/tmp/dittert-n6-venv/bin/python n6/search_degree4_invariant_sos_n6.py \
  --eps 1e-6 --max-iters 3000 --output /tmp/n6_degree4.npz
```

After generating and auditing the degree-eight CSV as above, run the combined
stationary search with that degree-six archive as its seed:

```bash
/tmp/dittert-n6-venv/bin/python n6/search_degree8_jacobian_sos_n6.py \
  /tmp/degree8_jacobian_constraints.csv /tmp/n6_degree4.npz \
  --lift-cache /tmp/n6_s2_lift.npz \
  --checkpoint /tmp/n6_degree8_jacobian_sos.checkpoint.npz \
  --output /tmp/n6_degree8_jacobian_sos.npz
```

Resume a bounded run with

```bash
/tmp/dittert-n6-venv/bin/python n6/search_degree8_jacobian_sos_n6.py \
  /tmp/degree8_jacobian_constraints.csv /tmp/n6_degree4.npz \
  --lift-cache /tmp/n6_s2_lift.npz \
  --resume /tmp/n6_degree8_jacobian_sos.checkpoint.npz \
  --checkpoint /tmp/n6_degree8_jacobian_sos.checkpoint.npz \
  --output /tmp/n6_degree8_jacobian_sos.npz
```

and the degree-seven continuation is

```bash
/tmp/dittert-n6-venv/bin/python n6/search_degree7_column_n6.py \
  /tmp/n6_degree4.npz --solver ipm \
  --checkpoint /tmp/n6_degree7.checkpoint.npz \
  --output /tmp/n6_degree7.npz
```

Restart it with

```bash
/tmp/dittert-n6-venv/bin/python n6/search_degree7_column_n6.py \
  /tmp/n6_degree4.npz --solver ipm \
  --resume /tmp/n6_degree7.checkpoint.npz \
  --checkpoint /tmp/n6_degree7.checkpoint.npz \
  --output /tmp/n6_degree7.npz
```

Run or resume the anchored-cubic search from a degree-four archive with

```bash
/tmp/dittert-n6-venv/bin/python n6/search_anchored_cubic_n6.py \
  /tmp/n6_degree4.npz --iterations 10 --rays-per-block 3 \
  --output /tmp/n6_anchored_cubic.npz

/tmp/dittert-n6-venv/bin/python n6/search_anchored_cubic_n6.py \
  /tmp/n6_degree4.npz --resume /tmp/n6_anchored_cubic.npz \
  --iterations 10 --rays-per-block 3 \
  --output /tmp/n6_anchored_cubic.npz
```

Run the structural diagnostics with

```bash
/tmp/dittert-n6-venv/bin/python n6/explore_li_scaling_n6.py
/tmp/dittert-n6-venv/bin/python n6/optimize_face_n6.py --random-starts 20
/tmp/dittert-n6-venv/bin/python n6/optimize_subfaces_n6.py --starts 20
/tmp/dittert-n6-venv/bin/python n6/search_kkt_seed_n6.py /tmp/n6_degree4.npz
/tmp/dittert-n6-venv/bin/python n6/search_kkt_inequality_n6.py /tmp/n6_degree4.npz
/tmp/dittert-n6-venv/bin/python n6/search_kkt_quadratic_sos_n6.py \
  /tmp/degree8_jacobian_constraints.csv
/tmp/dittert-n6-venv/bin/python n6/search_hessian_sos_n6.py \
  /tmp/degree8_jacobian_constraints.csv
```

These discovery commands are not proof checks. A full-face proof exists only
when an exact archive passes `verify_primary.py` and prints `CERTIFIED`.
