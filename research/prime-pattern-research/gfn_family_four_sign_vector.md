# Signed high-half transforms and an interval with both checks

## Protocol · December 23, 2026

Can the same resident arithmetic carry the search and both
verification rows through a long interval? Its representation
has a potentially useful cancellation. If both inputs are
stored at scale D, a product reduced by the same weighted
carry as a square returns their true product at scale D.
Try to remove every explicit scale correction and test an
exact signed four-lane transform for the dominant squares.

* Compare against the [existing field walk](gfn_family_four_sign_restart.md)
  on all three signed weights and their three matched scalar
  controls. Keep identical input digits, midpoint draws,
  mixed bits, integer lift and checkpoint. In each visit
  take two squares, a general product with a saved operand,
  then two more squares. Force a save and restore between
  the product and the last two squares. Compare every final
  residue and parity bit. Charge the same boundaries,
  including a fresh input projection and final decode.
  Measure setup separately. Test six alternating pairs
  at 32,768 words and one per case at 2,097,152. Reverse
  the full run for confirmation. Require lower pooled
  core and total CPU and wall costs per family and length
  and at least 10% lower pooled square CPU at target
  length in both orders. Check the price of the new
  product and the change in the signed family premium.
* Use direct integer convolution on small rings, every
  transform field, and independent scalar-transform
  comparisons. Check the rounding margins, input ranges,
  parity after a general product, and the next square.
  Run optimized and undefined-behavior sanitizer builds.
  Cross-check the shortened segment against ordinary
  integer powers. Inject bad samples, endpoints and
  single and paired checkpoint damage.
* Run a full $2^{20}$-step mixed interval at 64 words
  on the signed k = 1 example. Use the [two direct rows](gfn_family_four_sign_rows.md)
  with first width 1,552 and subsequent width 1,584,
  and the [cached exponent scan](gfn_joint_rows.py).
  Require both rows, trusted nonzero and equality checks,
  an in-memory restart and an independent integer endpoint.
  Use the deterministic synthetic bit stream and seed 3.
  Keep the draw table fixed on this arithmetic replay.
  Time generation, verification and the reference separately.
  All inputs in this test have known artificial trajectories.
  Use one low-priority M4 thread, no GPU time, no new
  primality outcomes. Keep full length and full interval
  measurements distinct. A host result has no direct
  effect on the T4-year projection.

## Extra comparison before the long run

A [correction split](gfn_family_four_sign_schedule.md)
reduces the predicted operation count without changing
either check equation. Compile both the original scan
and the split with decorated cache into sequences of
resident operations. Retune each integer cache length
for the same archived arithmetic prices. Check the same
primary samples with both schedules. On the million-step
interval run one warm-up and six alternating paired
visits to both sets of checks. Require identical mathematical
endpoints, fewer operations and lower aggregate CPU and wall
time to retain the schedule. Charge extraction of the
synthetic stream and schedule generation separately.
Exercise short segments with all three weights, corrupt
an interior and the endpoint, and supply an all-zero
endpoint. Check the long interval at reduced length
against a GMP power starting with the leading one bit
for the seed three. A fixed benchmark table exercises
the arithmetic. It supplies no empirical randomness
or incident guarantee.

## Repeated arithmetic

At 2,097,152 words the first comparison over all six
inputs saved **29.85% of square CPU** and **27.22%**
including the general product, projection, checkpoint,
restart and final decode. These operations are common
to prime and composite inputs. They also apply to the
old scalar family. On this first run the new signed
family's target CPU premium rose to 1.77% all-in for
this visit and 2.34% on the squares. This misses the
[1.17645% modeled allowance](gfn_family_four_sign_match.md#step-prices)
for changing families. The M4 timing and that separate
candidate-supply projection cannot be multiplied into
a search speedup.

### An exact four-lane butterfly on this field set

The [new operations](gfn_family_four_sign_vector.h)
use AArch64 NEON. All eleven moduli satisfy
$1050000000\le q\le1104000000$. Work with signed
representatives $|x|\le1.5q$ inside a transform.
Write $\rho$ for rounding to the nearest integer,
breaking ties upward. Use
$$
C(x)=x-q\rho(x/2^{30}),\qquad
T_w(x)=wx-q\rho(xh/2^{31}),\qquad
h=\rho(2^{31}w/q).
$$
The existing unsigned twiddle stores
$b=\lfloor 2^{32}w/q\rfloor$. Thus $h=(b+1)$ shifted
right once. The shift fits since $0\le w<q<2^{31}$.
A rounded shift computes the first quotient, and a
signed rounding doubling multiply-high computes the
second in four lanes. The endpoints never saturate.

By the triangle inequality
$$
|C(x)|/q\le1/2+1.5|q/2^{30}-1|<.545,\qquad
|T_w(x)|/q\le1/2+1.5q/2^{32}<.887 .
$$
A forward butterfly outputs $C(a)\pm T_w(b)$, bounded
by $1.432q$. The inverse forms the sum and difference
of $C(a),C(b)$, bounded by $1.09q$, and rotates the
difference. The [deferred weight](gfn_family_four_sign_fold.md)
can also rotate the sum at the quarter boundary.
Consequently the same invariant covers every layer,
and $1.5q<2^{31}$. The low multiply and multiply-subtract
are modulo $2^{32}$. Their final signed result is
unambiguous by these bounds. Restore canonical words
before the terminal and after inverse normalization.

The degree-eight square now folds its unsigned
coefficient sums using the existing reciprocal reducer.
Each sum is below $8q^2<2^{64}$, so multiplying by
$\lfloor 2^{64}/q\rfloor$ and taking the high half of
the product misses the quotient by at most one.
The comparison measures the combined butterfly and
terminal change. The two general-product arms both
use that reciprocal terminal for mixed terms.

### Multiplication and protected restart

Use the [two-operand range proof](gfn_family_four_sign_product_bound.md).
Keep $Z=Dx$ with $D=UJ^{-1}(1+S)^k$. The mixed
terminal computes an ordinary polynomial product
of two evaluated octets with the appropriate wrap.
The resident filter and carry return $Dxy$ from
$Dx,Dy$ since $J(S-1)^k/U=D^{-1}$ in the quotient.
This cancels the extra scale powers and two products
from [ordinary multiplication of the scaled samples](gfn_family_four_sign_rows.md).
All arithmetic for both check schedules uses this convention.

For parity, multiply both vectors of low bits once
in the first field without the carry filter or weight.
The signed negacyclic coefficients lie in $[-n,n]$
and $2n<q$. Center before extracting parity. Rotate by
J and let the existing carry apply the low bit of the
weight. The following square resets every even position
of this vector to zero. The term for an ordinary square
can use just its diagonal. The timed general product
also pays for a copy of the dense right operand.

Protect the [seven-plane checkpoint](gfn_family_four_sign_restart.md)
with the two [block sums](gfn_family_four_sign_integrity.md#when-a-whole-block-can-be-checked-together)
over all seven planes. The longest block has
14,680,064 words, below $2^{32}-5$. Recompute both
sums before the original checked restore. Even a
noncanonical 32-bit input that aliases a sum residue
must pass the field ranges or equality with a canonical
check word. Accumulate 4,096 words between reductions.
Even if every word is $2^{32}-1$, the running second
sum stays below $2^{64}$. The guarantee assumes a valid
initial record and trusted dimensions, metadata, checking
and release logic. The example is an in-memory restart.

### Measurements at the target word count

The [C++ comparison](gfn_family_four_sign_vector.cpp)
and [driver](gfn_family_four_sign_vector.py) use four
squares with bits 1,0,0,1 and a product after the first
two with the state following the first square. An input
fraction makes the initial digit array dense. All final
residue planes and parity agreed. The arithmetic visit
includes filling one midpoint table, entering the fields,
saving the operand, arithmetic, saving and restoring
the checkpoint, and decoding. Input construction, plan
setup, outer allocations for decoded output and checking
the result are outside these totals.

| First run, CPU seconds | Signed old | Signed vector | Scalar old | Scalar vector |
| --- | ---: | ---: | ---: | ---: |
| 12 squares | 4.233711 | 2.998115 | 4.204606 | 2.921107 |
| 3 products with copies | 1.427966 | .951717 | 1.408963 | .939932 |
| Save and load | .117689 | .115357 | .123527 | .114436 |
| Entry and exit | .636758 | .624383 | .607958 | .622564 |
| Total | 6.416124 | 4.689572 | 6.345054 | 4.598039 |
| Setup, separate | .057437 | .052257 | .049519 | .049564 |

Pooled wall time was 12.791361 versus 9.293742 seconds.
At 32,768 words the analogous pooled CPU totals were
1.007815 versus .780729 seconds, saving 22.53%.
At each length the core and total costs decreased in
each family on both clocks.

Each build checked 440 transform and terminal cases,
72 short operations against direct integer convolutions
and 810 one- and two-word alterations, including the
two check words. The direct mixed controls use integer
polarization and inspect all raw and emitted digits
at 64, 128 and 256 words. The two full-size arms
share the carry, general terminal and product parity
algorithm. Their agreement tests implementation
equivalence at that size.

## One million consecutive steps and two verification rows

The [interval driver](gfn_family_four_sign_interval.py)
compiles the [two correction schedules](gfn_family_four_sign_schedule.md)
into squares, optional tripling, and general products.
It reuses temporary storage after each operand's last
use. Each [C++ row](gfn_family_four_sign_interval.cpp)
has a separate machine and consumes immutable samples in
order as the primary walk produces them. The first
unweighted product loads its left operand before waiting
for the second arrival. This corrected a failed cursor
assertion in the initial streaming test. Arithmetic is
in the same process with common code and trusted setup.

The live verifier consumes only the current interior,
the seed, constant three and local temporaries. The
benchmark separately retains the reduced samples for
the paired timing replays. Keeping a comparable archive
of all 663 inputs at target size would cost 58.27 GiB
for the 45-byte payload per position alone. Each equality
uses the [ideal witness](gfn_family_four_sign_restart.md#endpoint-identity-for-arbitrary-chain-lengths)
at multiplier one after rotating one operand back by J.
The same test checks the endpoint against zero.

The three 4,144-step short runs use seed five to distinguish
the seed from the fixed multiplier three. Each build
rejected 18 altered cases across the two schedules.
These include a zero endpoint, an endpoint incremented
in one coordinate, and an interior replaced by zero.
The latter changes the two adjacent transitions.
The protected midpoint restart restores the primary
state with both checkers still live.

For $(916592,57287)$ at **64 words**, 1,048,576
primary steps with the revised online verifier and
restart took **5.201036 CPU / 5.208142 wall seconds**.
The two live checks took .028372 CPU seconds inside
this time. The independent endpoint uses GMP to compute
$3^{2^{1048576}+e}$ modulo the quadratic norm for the
synthetic bit string e. Evaluating the final digits
at the radix, undoing the weight, and testing the two
divisibility equations after multiplying by J gave
the required multiple of U. The extra integer control
including all short cases took 9.826315 CPU seconds.
Python preparation for both schedules and all inputs
took .012767 CPU seconds, excluding C++ plan setup.

| Same 661 interiors | Squares | Products | CPU seconds over six pairs | Wall seconds |
| --- | ---: | ---: | ---: | ---: |
| Original cached run | 4,593 | 1,402 | .188647 | .188655 |
| Correction folded into cache | 3,850 | 1,382 | .165856 | .165863 |

The revised checks saved 12.08% on both clocks and
won six pairs on each. This timing covers the row
arithmetic, temporary handling, comparisons and zero
test on a reduced ring. Actual operation counts exclude
the price model's spare product. The archived T4
sensitivity gives .07136% saving on a full interval
including its primary power.

For 64 words the leading raw coefficient is at most
$64\sqrt3 D_k$ after a valid redraw by the absolute
weight bound. A sparse input $aD$ with $a=3,5$
multiplies another bounded state at raw magnitude
at most $5U(R+2)$ since the unit weights cancel.
At target length the 1,600-wise draw model allows
6,712 further slots beyond the primary power. The
1,584 spacing needs at most 5,248 for the revised
schedule including its spare, or 5,998 for the old
schedule. This covers **one** chosen check schedule
under the stated assumptions. The deterministic
MT19937 test tables exercise arithmetic only.
Independent device faults, recovery policy, protected
schedule delivery and complete target-length intervals
still require validation.

### Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
on Apple Silicon with the [host build dependencies](gfn_family_four_sign_host.md#reproduction).

~~~sh
probe gfn_family_four_sign_vector.py
probe gfn_family_four_sign_vector.py --reverse
probe gfn_family_four_sign_interval.py
~~~

The first matched visit suite took 31.96 CPU / 32.76
wall seconds, peak RSS 700,579,840 bytes. The completed
streaming test took 19.53 CPU / 19.93 wall seconds,
peak RSS 233,766,912 bytes. Earlier offline-sample
and short development runs are additional. No GPU,
cloud job or target primality outcome entered.

## Reversed visits and publication checks

All 440 transform cases, 72 raw checks and 810 damaged
snapshots passed in both builds again. The vector path
again cut core and total time for both families and
lengths on both clocks. Full-size square CPU savings
were 28.02% for signed inputs and 28.76% for scalar
controls on reversal. The price ratio of the two
families moved to .98903 for the visit and 1.00439
for the squares on the new path. The first run had
ratios 1.01772 and 1.02335. The relative family
advantage is unresolved.

| Pooled across orders, 2,097,152 words | Reference CPU s | Vector CPU s | Saved | Speedup |
| --- | ---: | ---: | ---: | ---: |
| 48 squares | 17.044205 | 12.081791 | 29.115% | 1.411× |
| 12 general products including copies | 5.734110 | 3.902575 | 31.941% | 1.469× |
| Full measured visits | 25.770743 | 18.938373 | 26.512% | 1.361× |
| Setup, separate | .214923 | .203717 | 5.214% | 1.055× |

Total elapsed time was 25.822104 versus 18.995541
seconds, saving 26.437%. At 32,768 words total CPU
fell from 2.047430 to 1.583475 seconds. The comparison
is against the previous resident implementation.
The six inputs, replay data and hardware are shared
across orders.

The complete reduced interval again passed both
online equations and the independent integer endpoint.
It took 5.324295 CPU / 5.348126 wall seconds with
.028815 CPU seconds in the two online checks. Over
six new check pairs, .191052 CPU seconds fell to
.169868. The revised schedule won all twelve paired
CPU comparisons over both streaming runs, saving
11.58% in their pooled check time.

The reversed vector suite took 32.42 CPU / 32.82
wall seconds with 699,121,664 bytes peak RSS. The
repeated streaming suite took 20.17 CPU / 20.49
wall seconds with 233,160,704 bytes peak RSS.
The [filter preweight](gfn_family_four_sign_preweight.md)
is an additional unpriced option for the five filtered
fields. A timing comparison needs the cost of loading
its extra constants on top of the measured vector path.
