# Bounding all confirmation work in high GFN bands

## Protocol · December 21, 2026

The [position experiment](gfn_position_gate.md)
charged direct confirmation inside an assumed
overhead. Bound how many direct powers can
actually be necessary, without assuming uniform
residues of the candidate family. Include
composite positions and all pairs, even the
repeated and out-of-window products.

* Work on 73 through 82-bit positions with the
  same mask of all odd primes below 8,192.
  Give deterministic lower and upper bounds
  for the number of kept positions in every
  band. Apply the same interval argument to
  positions divisible by any eligible prime
  p up to the square root of the band ceiling.
  Bound prime hits by the number of prime
  divisors that fit in N. Compare with a
  simple unmasked cofactor count. Test interval
  bounds on exact small instances, including
  perturbed residue choices.
* Avoid the unmeasured assumption of uniform
  low bits. For the same 1,024 buckets and 30-bit
  total tag width, use a random affine function
  on three canonical limbs modulo \(P=2^{31}-1\).
  Generate its four coefficients for k as four
  independent random affine functions on the
  two base-P digits of k. Prove pairwise
  independence across distinct positions using
  only twelve uniform parameters for the full
  experiment. Verify equality and uniformity on
  tiny complete models. Require simultaneous
  95% upper bounds on false-tag confirmations
  and chain visits per kept position across all
  ten bands, allowing arbitrary dependence of
  pairs within a position. Keep true matches
  separate and make no fixed queue-size claim.
* Run all six [bounded host controls](gfn_bounded_join.md)
  with the new tags and the same exact powers.
  Use Random(20261221463 + 1000000) for the
  reproducible twelve test parameters. Require
  full agreement on exact keys, bucket visits,
  tag matches and direct confirmations. Include
  known positive, negative, duplicate and forced
  collision cases. Recheck earlier raw-tag paths.
  Count index arithmetic, read-only and shared
  storage, setup, and output handling separately.
* Require the direct confirmations to add at
  most 100 modular products per kept position on
  average in every band at the stated coverage.
  Compute an added-cost sensitivity even if these
  calls were already allowed in the 5% provision.
  Keep the 78-bit fixed quota and all original
  proof and replay costs. Count mixing work as
  a separate threshold. No device claim, new
  target prime label, or high-compute trial.

### Risk-budget refinement after the first replay

The 95% cost sensitivity leaves too much tail
probability to subtract directly from the prior
discovery score. Also test simultaneous failure
probability \(10^{-8}\) on the same twenty bounds,
using the analytic second moments and no parameter
selection. Deduct that probability explicitly
from both scores, check the neighboring integer
quotas at 78 bits and charge all confirmations
again on top of the central screen. Keep the 100
product target and include the overhead margin
for a 5% saving against 128,882.35.

## A deterministic bound on genuine matches

Use every one of \(M=3700\cdot2926=10826200\)
pairs before clipping. Every \(B=2^{48}xy<2^{80}\),
so \(B^L+1<2^{80L}\). In band b each pair has
at most \(\lfloor80L/(b-1)\rfloor\) distinct
prime divisors in the band. Charge all of them.
A composite hit q must have a prime divisor
\(p\le\sqrt{2^b-1}\) in the same progression
\(p=1+2Lj\), by the order of B. For each such
p charge all M pairs at every allowed multiple
of p. This counts powers, repetitions and
multiple representations conservatively.

For \(K=2^{b-24}\) raw positions the simple
composite bound uses \(\sum_p\lceil K/p\rceil\).
Improve it using the original small mask. Let
\(l_t,u_t\) bound the surviving fraction relative
to real length x for **every** half-open interval
of length \(x\ge2^t\), deleting one arbitrary
residue for each prime already processed. Start
at \(1\pm2^{-t}\) from integer rounding. For
a new odd prime d, its deleted progression is
a new interval of length \(x/d\) which inherits
one residue per earlier prime since d is a unit
there. Put \(v=t-\operatorname{bitlength}(d)\).
Simultaneously replace
\[
 l_t\gets\max(0,l_t-u_v/d),\qquad
 u_t\gets u_t-l_v/d .
\]
For negative v use \(l_v=0,\ u_v=2^{-v}\),
valid since lengths below one contain at most
one integer and longer intervals have density
at most two. The [driver](gfn_confirm_bound.py)
rounds outwards at scale \(2^{80}\). All 480
small perturbed interval controls passed.

At least \(\lceil K l_{b-24}\rceil\) positions
survive. For multiples of p write \(k=j+p i\).
Since p exceeds every mask prime, this i interval
inherits the mask too. Charge
\(\lfloor(K/p)u_{\lfloor\log_2(K/p)\rfloor}\rfloor\)
instead of the simple ceiling. An independent
progression sieve matched all 19,125 eligible p
through 41 bits and the ceiling sums. At 78 bits
the tightened count is 346,522,047 instead of
1,391,682,676. The retained denominator is at
least 2,219,512,529,385,850. True matches per
kept position average at most 1.71150 there,
versus 6.80952 before the cofactor improvement.
No pseudoprime rate is needed for this argument.

## Lookup uncertainty with twelve parameters

For \(P=2^{31}-1\) and \(k=k_0+Pk_1<P^2\)
sample twelve independent uniform elements of
the field once, in four triples. Each triple
defines \(c_i=a_i+b_i k_0+d_i k_1\bmod P\).
Two distinct positions give independent uniform
coefficient vectors because their augmented
two-digit vectors have rank two. At a fixed
position use the index
\[
 H(x)=c_0x_0+c_1x_1+c_2x_2+c_3\bmod P
\]
on the three canonical 29-bit limbs. Two
distinct keys again have independent uniform
images by rank two. Taking the low w bits
has collision probability
\(\theta_w=2^{-w}+(1-2^{-w})/P^2\) since one
bucket has one fewer preimage. The small-field
exhaustion checked all 387 pairs of points
in the two projections over the field of three
elements. Fixed physical keys may have arbitrary
dependencies.

For unequal pairs in one position the total
number X sharing w bits lies in [0,M], with
\(E X\le M\theta_w\), so
\(\operatorname{Var}X\le M^2\theta_w\).
Counts at distinct positions are pairwise
independent over the parameters. Charge the
complete predetermined superset of positions
passing the small mask. Take X zero wherever
no join is reached. With at least T kept
positions, Chebyshev and a union bound for
two widths and ten bands give simultaneously
\[
 \overline X\le M\theta_w+
 \sqrt{20M^2\theta_w/(T\epsilon)}
\]
except with probability at most \(\epsilon\)
over a fresh uniform parameter draw. The
reproducible test seed exercises the arithmetic.
A fixed selected seed alone supplies no such
probabilistic guarantee. Charge w = 10 for
link visits and w = 30 for direct confirmations.
The table rounds upper bounds up. Each direct
power costs 23 Montgomery products.

| Bits | True pairs | False tags at 95% | All calls at 95% | All calls at tail \(10^{-8}\) |
| ---: | ---: | ---: | ---: | ---: |
| 73 | 2.34344 | .01089 | 54.150 | 95.252 |
| 74 | 1.98349 | .01065 | 45.866 | 74.867 |
| 75 | 1.82161 | .01049 | 42.139 | 62.609 |
| 76 | 1.74793 | .01037 | 40.441 | 54.895 |
| 77 | 1.71978 | .01029 | 39.792 | 49.999 |
| 78 | 1.71150 | .01023 | 39.600 | 46.810 |
| 79 | 1.71101 | .01019 | 39.588 | 44.682 |
| 80 | 1.71337 | .01016 | 39.641 | 43.241 |
| 81 | 1.72082 | .01014 | 39.812 | 42.356 |
| 82 | 1.72697 | .01012 | 39.953 | 41.751 |

The largest 95% upper bound on average link
visits is 10,575.624. At the tighter tail it
is 12,405.588. These are band averages. A
single chain can contain every right entry.
The [same table](gfn_bounded_join.cpp) visits
them all, checking every tag alias directly.
Overflow must invalidate the provisional result
until a wider output replay completes.

## Replay and price sensitivity

All 39,756 keys on six controls matched the
integer reference. At the 77-bit endpoint the
new tags generated 10,606 visits, longest
chain 11, no matches. Independent arithmetic
matched both counts. All four positive controls
and 2,926 forced aliases passed with the test
coefficients and again with all coefficients
zero. The degenerate test demonstrates that
the tags affect work while exact confirmation
protects the decision.

Per full position the new indexing requires
eight ordinary products for coefficients and
three per key, 19,886 total, with reductions
modulo P. The accumulators stay below
\(2^{63}\) for setup and \(2^{62}\) per key.
The coefficients use 16 bytes of the previous
scalar reserve. Twelve parameters take 48
read-only bytes. Shared workspace stays at
29,856 bytes. The table retains the same
bounds and exact fallback requirement. Mixing,
synchronization, output traffic, retry handling
and any accelerator spills must be timed.

At the tighter tail subtract \(10^{-8}\) from
the [78-bit scores](gfn_position_gate.md) as
an additional failure event. The quota remains
1,682,284, with adjusted .5000876812263 versus
.5000874745147 at one fewer. Charge the above
confirmation work a second time in the pricing
sensitivity by adding its band-weighted fraction
of the 80% scalable portion of four units.
This adds 1.753 T4-years, giving **121,671.59
projected T4-years** including the previous
proof and replay reserves. The margin for
a 5% saving against [128,882.35](gfn_length_price.md)
is 766.64 years, or .10134 ns of extra expense
per raw axis-position. No conversion of ordinary
integer products to measured time is assumed.
The separate 95% sensitivity adds 1.379 years.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_confirm_bound.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_bounded_join.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_position_gate.py
~~~

Two bound runs and two regressions took 4.88
CPU and 5.18 wall seconds on one low-priority
M4 thread, peak RSS 75,055,104 bytes. The
independent interval and index checks used
.120 and .029 CPU seconds. No accelerator,
cloud work or new target labels. The current
arithmetic savings concern a small share of the
total bill. Next bound whether the dominant
Euler powers admit meaningful sharing across
distinct D in the actual clipped cohort.
