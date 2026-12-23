# How many mixed rows can use one inverse?

## Protocol · 2026-12-19

Continue the [mixed permutation](prime_norm_fan_permutation.md)
at minimum spacing. For a fixed slot and passing cohort,
write the label index on a clipped row as
\(f(t)=a t^2+b t+c\), \(4\mid a\), \(b\) odd.
Use the least power of two \(q\ge n\) for the full
cohort of \(n\) labels. The physical scale has \(q>n\).
Keep the zero part on \([n,q)\) when representing the
full vector. Price count and parity separately.

Test these competing ways to reuse a solve.

1. Allow translation and reversal of the integer row
   parameter modulo \(q\). Translate the unique zero to
   the origin and orient by the odd derivative. Canonicalize
   the top coefficient modulo \(q/2\) by also changing the
   linear term. Sweep the transformed cyclic endpoints.
   Accumulate full turns and signed changes for counts
   and toggle pairs for parity. Compare with the original
   polynomial at every output. Charge one solve per
   nonempty group, the residual endpoints, and the work
   of forming the groups. Check whether equivalence at
   physical precision forces exact geometric symmetries.
2. Allow every odd affine multiplier, and then a
   nonlinear change to the inverse order of another row.
   Check both independent discriminant classifications
   against enumeration of functions. Test run counts for
   transported clips in cyclic order, including complements,
   even differences and common factors in the curvature.
   Distinguish separate fragment counts from the runs
   surviving joint cancellation.
3. Bound the longest run left **after** combining rows.
   Try a triangular test supported entirely in the unused
   high indices. Compare quadratic sums over a second
   triangular window to their complete Gauss sums.
   Account for every possible valuation of the leading
   coefficient, including very long directions. Test
   ordinary runs, odd steps and arbitrary strides in the
   inverse parameter. Count a progression by its distinct
   residues. Convert any run bound to a storage and
   discovery bound on the original six accepted reads.
   A method which only answers one index without building
   a complete representation needs a separate analysis.

### Second-moment extension before arithmetic

Try a uniform lower bound on how many distinct labels a
count vector must cover. For the split prime occurrences
of a label use a random subset of size one third rounded
down. Compare its product with the cohort length using
the expected logarithm. Account for coincident products
when a prime repeats. Test the local binomial inequality
for exponents 0 through 96 and the global constants by
rational inequalities. On every full toy cohort check
the count, squared count, distinct support, odd support
and marked prime count before and after grouping. Use
deterministic FLINT for these small labels. Count only
the original accepted anchors in the discovery comparison.

### Arithmetic controls before inspecting results

* For \(q=8,16,32\) enumerate every quadratic permutation
  with \(4\mid a\) and odd \(b\), up to independent
  variation of the constant. Use all constants through
  \(q=16\), and \(c=0,1,3,q-1\) at 32. Check every
  coefficient tuple by direct lists of function values,
  all translations and both orientations. Compare against
  all odd input scalings. Include the half-modulus
  ambiguity and both a false merge and a missed merge
  from discarding information. For the nonlinear test
  use all pairs of normalized zero-constant maps through
  32. Include all cyclic clip starts and lengths.
  Include a separate deterministic sample at \(q=64,128\).
* Test whole mixed batches using the [original toy wheel](prime_norm_wheel.py)
  at \(G\le110\), both slopes and all slots. Use the
  first passing index in two joined blocks. Take minimum
  \(h=\lceil w/2\rceil\) and one higher. To expose long
  clips, take \(F=24,48,96,120\), \(Z_0=31,127\)
  and lengths 31, 91, 191, 401. Include starts increased
  by \(192F^2\) at length 91. Compare against direct
  coordinate substitution and the independent progression
  character formula. Check both circle endpoints, reflected
  and wrapping clips, equal and opposite changes, constant
  parity groups and potential cancellation. Use a floor
  modulus of eight for the smallest controls. Include
  deliberate omission of the first or last endpoint and a
  reflection with the wrong inclusive boundary.
* Check the triangular window identity and the bound
  without floating-point rounding in the final constants.
  Compare with direct weighted sums on powers of two
  from \(2^5\) through \(2^{12}\), leading coefficients
  4, 12, 16 and 48, linear coefficients 1 and 5,
  starts 0 and 7, and steps 1, 3, 4 and 8. Match the
  discrete Fourier expansion within \(10^{-9}\).
  Measure longest cyclic runs at the high cutoff
  \(\lfloor15q/16\rfloor\). Verify a nonvacuous
  run cap at a larger modulus by scanning one or two
  examples only. Include a linear counterexample.
  Compare the physical wheel gap to the bound from
  the last guard and old product width.

Reject an identity on one mismatch. Give no discovery
credit for compression factors on toy inputs. Record
which projections apply to any output plan and which
require a full vector, a common order, or the original
accepted law. Do not construct physical-size integers.

### Follow-up refinements before the window replay

Use the half-period of the quadratic exponential at
every active frequency and the fact that both window
lengths are dyadic. Test the stronger normalized
coefficient bound \(\max(\sqrt{2/Q},\sqrt{Q/2}/H)\)
at effective modulus \(Q\ge4\). For \(q=2^{22}\)
scan the two functions with \((a,b,c)=(4,1,0)\)
and \((12,5,7)\) and the identity. Check small
effective denominators separately by extracting
a genuine arithmetic subprogression. Use an inert
prime outside the wheel to bound a run of represented
labels there. For the support proof remove the
small Euler factors by the harmonic estimate for
the split-prime sieve. Check the proposed bound
\(n\,2^{-146}\) on the number of occupied labels.

### Extension to arbitrary values outside the cohort

The first triangle uses the unused high indices. Give
an algorithm free choice of their values. Instead force
a missing arithmetic progression inside the cohort by
a new inert prime \(p\) above the last guard. Multiply
the index by \(p^{-2}\bmod q\) to turn that forbidden
progression into an interval. Use the first inert prime
above 74,183,633, verify it by deterministic trial to
the square root and FLINT, and require \(p<2^{27}\).
For short effective quadratic periods test whether a
small step in the transformed coordinates forces any
long progression with actual hits to contain a long
unwrapped segment in the original coordinates.
Preserve partial runs at both ends.

On \(q=2^8,2^{10},2^{12}\), with \(n=11q/16\),
take a toy \(p=5,11\), start label 31 and step \(24^2\).
Check the translated forbidden interval against direct
valuation and direct coordinates. On all odd and even
nonzero linear strides at those sizes, for starts
0, 1 and 7, check the extraction using one full circle
or its least period. For a nonvacuous small-step
example also use \(q=2^{18},p=5\) with strides
1, 5, 7, 13, 25 and 127. Compare the longest padded
and unpadded runs. Prove a coverage bound before
extrapolating.

Also test the signed difference of two such triangles.
Use a wider positive triangle in the coordinate scaled
by \(p^{-1}\), where all represented points in it must
have a second factor of \(p\). Subtract twice a second
triangle majorizing that exception in the coordinate
scaled by \(p^{-2}\). For the physical selection test
widths \(q/2^{29},q/2^{34}\), quadratic period cutoff
\(2^{100}\) and window exponent 55,535,495. For the
small examples choose the positive width as the largest
power of two at most half the number of multiples,
and the second width as the smallest power of two at
least the number of double multiples. Check the
pointwise implication on every actual index and in
the entire padding. In the small-period proof choose
the stride in the original index by pigeonhole with
\(2^{38}\) steps, using 128 steps for the small controls.

### Signed combinations before the next replay

For an exact integer count allow overlapping intervals,
negative weights, arbitrary starting points and nonzero
strides. Give the construction arbitrary padding. Test a
zero-mean function obtained by subtracting a multiple
of a central triangle from the single forbidden triangle
for \(Z_j=p\bmod p^2\). The signed function must vanish
outside the cohort. Bound the correlation with one
interval by completing the quadratic sum in the time
variable. Allow even strides by using their actual
period, and include every physical row valuation.
Price the total absolute interval weight as well as
unit coefficients. Keep modular answers separate.

On the earlier padded panels check exact support and
mean cancellation. For \(q=256,1024,4096\) take
leading terms 4, 12, 32 and 48, linear terms 1 and 5,
constants 0 and 7 and steps \(2^s\) and \(3\cdot2^s\)
for every \(0\le s<\log_2 q\). Check all partial sums
in those cycles. Test the actual Fourier coefficient
magnitudes against the complete-sum bound for each
active valuation, including a constant phase. For
\(q=2^{18},p=5\) check the same moment with the direct
progression table and one nontrivial decomposition of
the result into signed cyclic intervals in several
orders. Retain a constant baseline, full cycles and
one control that ignores stride valuation. Require an
exact final integer vector on the requested positions.

## Results and reproduction

The [row compiler](prime_norm_merge.py) matched direct
coordinates and the independent character count on 76
cohorts and 6,514 labels. There were 6,187 points,
14,309 for the sum of squared counts, 3,590 occupied
labels, 1,893 odd counts and 1,678 FLINT primes.
The scan visited 14,750 rows and emitted 4,968 clips.
Omitting either endpoint lost a valid hit in all
4,968 clips. The incorrect reflection failed 2,499
times. Each schedule answered 258 individual queries
exactly.

| Schedule | References | Orders | Pieces | Endpoint changes | Odd changes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Translation and reflection | 872 | 872 | 4,968 | 6,720 | 6,550 |
| Two retained bits | 66 | 105 | 6,187 | 6,219 | 4,260 |
| Intermediate precision | 82 | 196 | 6,187 | 8,499 | 7,154 |
| Odd affine | 134 | 872 | 4,968 | 6,720 | 6,550 |

All columns sum per-cohort counts. The decrease in
inversions trades against preprocessing, distinct
strides and the cost of accessing endpoint arrays.
The [geometric proof](prime_norm_merge_geometry.md)
and [transport proof](prime_norm_merge_transport.md)
give the full-scale restrictions.

* The [map tests](prime_norm_merge_maps.py) checked
  1,088 tuples, 50,176 translated functions, 12,544
  scalings and 4,432 changes of order including 3,258
  nonlinear ones. Omitting the top-bit correction made
  544 false and 544 missed merges. All 4,774,784 cyclic
  arcs, 1,697,280 step comparisons and 10,752 whole-turn
  checks agreed.
* The [support tests](prime_norm_merge_support.py)
  passed 512 windows, 415,488 frequency checks, 415,448
  unwrapped differences and 4,753 local multiplicity
  inequalities. At \(2^{22}\) the two quadratic run
  maxima were 1,983 and 1,145, against 3,932,160 in
  linear order. The [padding test](prime_norm_merge_padding.py)
  verified 74,183,663 by trial and FLINT and checked
  272,896 signed positions and 9,405 orders. Padding
  improved 7,910 runs. The [signed replay](prime_norm_merge_signed.py)
  passed 14,848 complete sums, 687,744 prefixes and
  a reconstruction on 180,224 labels. Ignoring stride
  valuation failed 10,096 times.
  [Bounds after cancellation](prime_norm_merge_support.md)
* The [parity checks](prime_norm_merge_xor.py)
  passed 7,680 pieces, 114,688 fiber comparisons,
  288 mixtures and 840 simultaneous approximations.
  Of 1,678 prime starts, 885 had just one prime in
  the four corners. Other odd marks interfered in 65
  and cancelled 63. The [deterministic replay](prime_norm_merge_corners.py)
  forced every competing corner empty, with both
  residue maps matching all 444 parity hits on the
  interior panel. [Complete-table limits](prime_norm_merge_xor.md)
* The [mixed scan](prime_norm_fan_mixed.py) now
  exposes row clips before point expansion.
  The original replay matched 1,557 points and
  all 60,648 suffix checks.

On an Apple M4 replace SCRIPT by the filename.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B SCRIPT
~~~

| Invocation | CPU seconds | Wall seconds |
| --- | ---: | ---: |
| prime_norm_merge.py | 1.20 | 1.26 |
| prime_norm_merge_maps.py | .73 | .79 |
| prime_norm_merge_support.py | .37 | .44 |
| prime_norm_fan_mixed.py | 1.74 | 1.75 |
| prime_norm_merge_padding.py | .69 | .71 |
| prime_norm_merge_signed.py | .61 | .63 |
| prime_norm_merge_xor.py | .61 | .74 |
| prime_norm_merge_corners.py, initial map only | .43 | .50 |
| prime_norm_merge_corners.py, both maps | .51 | .60 |

The final script includes the initial controls.
All nine invocations used 6.89 CPU seconds, 7.42
summed wall seconds and 112,967,680 bytes peak RSS.
All were single-threaded, offline and low priority.
No physical label was tested.

