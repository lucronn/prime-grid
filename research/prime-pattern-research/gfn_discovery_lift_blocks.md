# Checking many prime-search blocks with overlapping random weights

## Protocol · December 23, 2026

The [per-step detector](gfn_discovery_lift_probe.md) exceeds
the 9.03125 spare operations per coefficient even at the
optimistic arithmetic cost. Try one additional comparison over
many accepted spans. Keep the two ordinary checks, the same
checkpoint grid and independent primality verification.

* Use one independent color per position and one 37-bit integer
  per shift and nonzero color. Test whether the product bins
  for one side can also serve the other side. Require a miss
  bound below $10^{-11}$ per group for any fixed errors with
  a prime-power order component above $2^{37}$. Combine with
  the [terminal power](gfn_discovery_lift_cushion.md) for
  smaller components. Handle the trusted record, zero and
  nonunit requirements explicitly.
* Exhaust small color and coefficient spaces, include order
  two, odd factors, a product of smaller orders, coordinated
  mistakes and a counterexample to reusing shifted binary
  digits as weights. Test both shifted products and the
  combined scan against independent modular powers on primes
  and composites. Include a zero input, a nonunit component
  and a fault passing both older local checks.
* Sample a subset of the 1,584-step boundaries in a span of
  $2^{20}$ steps. Include a shorter first block. Use the new
  padded exponent on the existing 484 plan, independently
  verify the prefix, and exercise at least one entire grouped
  schedule on small moduli. Use reproducible seed 20261223041
  for controls. The probability bound uses ideal draws.
* Price every multiple of the spacing and group lengths
  8, 16, 24, 32, 48, 64, 74, 149 and 298. Compare ordinary
  independent weights, shared bins and a small subset table
  at the same coverage. Require the observed inputs to fit
  in a bounded staging area until their span commits. Count
  tables, reduction work, every terminal copy, authorization
  of a fresh attempt and the maximum recovery rate that can
  fit before the saving vanishes. Compare with and without
  the sparse folded check. Credit no device gain without
  measured sustained operation. One low-priority M4 thread,
  public arithmetic fixtures only, no new labels or GPU.

### Streaming design before measurement

Use a positive-power equality so that a unit output forces
unit samples. Let the reference color have coefficient
$2^{37}-1$ on even shifts and zero on odd shifts. This
allows omitting a bin when both its direct coefficient and
its shifted complement vanish. Try 3 through 8 colors and
the least shift count reaching the miss budget. Cap the
additional workspace at 120 wide images including the
staged span. Use no credit for random sparsity or overlap
with the existing 18-image verifier. Select the least cost
at 32 spans for the full arithmetic test. Compare pricing
at the higher of the booked and measured link costs.
Count the cost of replaying an entire rejected group with
ordinary arithmetic, leaving all existing recoveries
charged. Require explicit conditions on the rate of
detected errors and failures of the additional check.

### Full-length control after the first grouped replay

The 32-span comparison caught the coordinated three-error
case on all three moduli. The cheapest modeled comparison
covered the first 298 spans at once. Rebuild that run with
the exact integer odd exponent at 484, the 37-bit tail,
all 312,475,648 grouped steps, the rest of the witness,
and every side comparison. Use a small composite product
of known primes with both an order-eleven subgroup and a
large order component. Verify the old and new endpoints
by independent reduction before exact division. Make
paired low-order errors pass the weighted equality and
change its endpoint. Require Z to restore every side.
Also construct a deliberate large error chosen after
seeing the weights to establish why blindness is needed.
Check actual prices and recovery ceilings at the
12-image scratch allowance, including all retries.

## Result

One check covered **312,475,648** scheduled squarings in the
small-modulus control. It used 3,278 transitions and a
single 96,624-step main verification power with extra
short powers. A deliberate error of order eleven passed
the check but disappeared in the terminal power. The
corrected value matched all seven original proof outputs.
With foreknowledge of the weights an error of order
5,594,472,617,641 passed too and changed all seven. The
error sequence must be independent of the random choices.

At 298 spans the modeled charge is 6.784 seconds per
span. This fits if the [quarter arithmetic](gfn_discovery_lift_quarters.md#price-and-decision)
can reach the proposed 109 operations. The original 119
already exceeds the saving before checking. The projection
below gives a measurable target for a faster implementation.

## A positive-power check

Index the transitions from $i=0$ to $T-1$. The observed
states are $X_0,\ldots,X_T$. Block i has width $w_i$ and
intended binary chunk $b_i$. It should emit
$X_i^{2^{w_i}}3^{b_i}$. Each of g full spans starts with
a block of width a, then has n blocks of width B. Choose
$B$ a multiple of 1,584 and set

$$
 n=\lfloor(2^{20}-1)/B\rfloor,\qquad a=2^{20}-nB .
$$

Every sample is an [existing checkpoint](gfn_family_intervals.md).
In particular $a\equiv1552\bmod1584$. Keep the initial
seed immutable and use one copy of each common boundary.

Take $K=2^{37}$ and $D=K-1$. Use the
[color law](gfn_discovery_lift_colors.md) on **every**
transition. With m colors, k shifts and an independent
color tape c, the reference coefficient $v_{j,0}$ is D
on even j and zero on odd j. All other entries are
independent uniform integers in $[0,D]$. Write

$$
 u_i=\sum_{j=0}^{k-1} v_{j,c_{i+j}},\quad r_i=1+u_i,\quad
 h=37+\lceil\log_2 k\rceil,\quad R=2^h .
$$

Put $r_{-1}=0$. Test the following equality modulo the
candidate, rejecting zero samples separately.

$$
 X_T^{r_{T-1}}=3^{\sum b_i r_i}
 \prod_{i=0}^{T-1}X_i^{\,2^{w_i}r_i-r_{i-1}} .
$$

All exponents on the inputs are positive because
$1\le r_i\le R$ and $w_i>h$. A unit terminal state forces
every input to be a unit. A true sign hit therefore forces
units backwards through intact checks and exact suffixes.
This matters on composite candidates where two sides of
an unrearranged product equality can both be zero.

On units put $e_i=X_{i+1}/(X_i^{2^{w_i}}3^{b_i})$. The
comparison tests $\prod e_i^{r_i}=1$. Suppose the fixed
errors include a prime-power order component above K.
The probability of accepting is at most
$m^{-k}+(1-m^{-k})/K$. The proof takes the last nonzero
coordinate in a maximum-order projection. At each shift
only one of m fresh colors can cancel all random
coefficients. If any survives, at most one value of an
independent 37-bit entry works. The argument applies to
arbitrary clusters, including biased and correlated errors.

Otherwise every error has order dividing
$\operatorname{lcm}(1,\ldots,K)$, even when its order is
greater than K. This is exactly the subgroup in the
[terminal proof](gfn_discovery_lift_cushion.md). On a prime
the reliable Z power removes all these errors including
their later squares. On a composite an apparent sign and
side pass yields the same order certificate for the
witness $3^{\operatorname{lcm}(1,\ldots,K)/Z}$. The search
still sends apparent hits to independent verification.

The 32-span design uses $(m,k)=(5,17)$ and the 298-span
design uses $(6,15)$. The respective per-group bounds are
$8.587\cdot10^{-12}$ and $9.403\cdot10^{-12}$. Even adding
the prior $7.462\cdot10^{-12}$ per span for one clean
midpoint tape stays inside the earlier $2\cdot10^{-11}$
per-span arithmetic target by a union bound. This is a
mathematical comparison under the specified draws.
Faulty hardware, damaged control, repeated attempts,
unreliable output conversion and additional triggers still
need coverage in a complete delivery calculation.

## Reusing the input products

Use the decomposition

$$
2^{w_i}r_i-r_{i-1}=
 (2^{w_i}-R)+2^{w_i}u_i+(R-r_{i-1}).
$$

For inputs to blocks of width B, group by shift
$j=-1,\ldots,k-1$ and color t. Accumulate one product
$A_{j,t}$ of all $X_i$ with $c_{i+j}=t$ in that class.
The two required factors are

$$
 P_B=\prod_{j=0}^{k-1}\prod_t A_{j,t}^{v_{j,t}},\qquad
 Q_B=U_B^{R-1-kD}
 \prod_{j=-1}^{k-2}\prod_t A_{j,t}^{D-v_{j+1,t}},
 \qquad U_B=\prod_t A_{0,t}.
$$

The coefficient in $Q_B$ sums to $R-r_{i-1}$ for each
input. For odd j the reference bin has zero contribution
to both powers, including at the two ends where only
one coefficient exists. This leaves
$(k+1)m-\lfloor k/2\rfloor-1$ products in storage.
The tape extends across span boundaries. An interior
input can use its predecessor's coefficient even when
that predecessor is a short block.

Build $U_a$ and $P_a$ directly from the first input of
each span and $Q_a$ directly from their low exponents,
omitting $X_0$ in the latter. Scan the correction
$\sum b_i r_i$ by squares with optional factor three.
Inject $P_a,P_B,X_0,Q_aQ_B$ at bits $a,B,h,0$.
Include $(U_a U_B)^{2^a-R}$ and $U_B^{2^B-2^a}$ by
[reusing runs of ones](gfn_joint_rows.py). The two
intervals of ones are disjoint. Both the arithmetic and
the scan work without a modular inverse.

### Staging and independence

Keep the proposed samples of a span in a buffer until
its ordinary checks, export and any retry have committed.
Discard rejected versions. Merge only the final contiguous
sequence with the previous accepted endpoint as its seed.
A group can be committed after a successful check. On
failure, abandon the accelerated job and run the ordinary
independent computation from its original seed. Require
the same response on an invalid encoding or lost history.
A stale prefix cannot be spliced into an accumulated group.

The check needs isolated, reliable arithmetic and a path
that is blind to every color and coefficient, including
through timing, scheduling and retry decisions. Condition
on all non-check randomness and on the path obtained with
all group decisions forced to pass. Use fresh randomness
per group. The first group with a large error component
on that path has a fixed input to the check. Missing it
costs at most its bound. Stopping earlier sends the job
for ordinary recovery. An adaptive retry using exposed
coefficients would invalidate this argument. Detection
bounds alone give no upper bound on the number of alarms.

## Arithmetic checks

The [group replay](gfn_discovery_lift_blocks.py) uses the
484 control. With $C=484S$ and $N=2^{21}$ the odd
exponent becomes $(121S)^{N-3}/11^{15}$. Give it the
old width with 184 leading zero bits. Directed integer
squarings enclosed the first 33,554,432 steps. Separate
directed MPFR powers reproduced the first span. The
32-span group took 864 chunks with $a=18,976$, $B=39,600$.
The scan used 42,644 squares and 17,134 products.
Each direct positive-power comparison matched, including
nonunit controls. All 74 controls passed across six
color choices, zero and saturated chunks and both extreme
weight sums.

| Control modulus | Clean endpoint | After three coordinated faults |
| ---: | ---: | ---: |
| 1,000,000,007 | 740,370,487 | 248,702,181 |
| 1,022,117 | 86,954 | 895,656 |
| 18,446,744,073,709,551,557 | 16,212,869,911,269,128,001 | 16,703,476,172,915,195,992 |

All three planted sequences used error ratios $2,1/8,4$
on the last three 1,584-step transitions. The unweighted
product and the product with powers 4, 2 and 1 both
equal one. The new check rejected all three and another
12 sequences with errors at strides 1, 7, 29 and 71. The
last modulus has a component of order 5,594,472,617,641
in the final ratio, checked by modular powering.

The [full exponent audit](gfn_discovery_lift_blocks_audit.py)
built the integer odd exponent separately, including
the unaccelerated suffix. It computed sampled states by
tracking exponents modulo the common period of 23 and the
last prime in the table. The control modulus is their
product. It used $a=82,336$, $B=96,624$ across 298 spans.
The actual comparison used 120,822 squares and 58,608
products. An independent recount gave the upper charges
of 121,155 squares and 75,303 products. The first recount
was one square short because it skipped the leading bit
that the price includes. The original targets came from exact division
after reducing $C^N$ modulo each denominator times the
control period.

To test independence, choose the last two ratios as
$g^{r_{T-1}},g^{-r_{T-2}}$ **after** observing their
weights. Both pass by construction. At order eleven the
changed endpoint became the original value after Z. At
the large prime order all seven outputs were wrong.
A separate fresh set of weights rejected this fixed
large error. The small-modulus tests cover schedule
length and congruences. They provide no full-size GPU
timing.

## Price and recovery

The [pricing script](gfn_discovery_lift_blocks_price.py)
scans all 661 positive multiples of 1,584 below a full
span, for each listed group size. It prices ordinary
squares and unequal products at 6.885231 and 11.020750 ms.
Conversion and comparison use the [higher link prices](gfn_family_link.md#measured-device-costs-and-the-full-ranking-replay--december-23-2026)
of 1.734849 and 2.342257 ms. Each sampled value pays
one extra product for a protected copy, one conversion
and a nonzero comparison. The group pays one equality,
ten seconds plus one second per span for control.
The steady checker uses up to k+1 products per long
input. Evaluate the two bin powers by four-bit windows,
charging all inputs and thirty products per window,
and H squares for H exponent bits. Both short powers
use binary scans on every short input. Count the
last powered output, the two merges and four insertions.
For each common run choose a cache length within 16 of
the square-root estimate and price the exact remainder.

The independent alternatives fix the last weight at
one. Randomize earlier weights uniformly from 1 to K.
An isolated last large component cannot cancel smaller
ones. The binary method uses 74 bit products in storage.
Adjacent high and low masks are complementary, costing
37 updates per matched pair plus unmatched ends. The
subset method builds up to 31 products per five inputs,
including 26 new multiplications, and scans two 37-bit
masks. It charges 72 squares and 103 products per table,
including three merges. These are specified schedules,
with room for further optimization.

| Spans | Colors | B | Extra images | Shared s/span | Binary s/span | Subsets s/span |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 5 | 39,600 | 120 | 17.9265 | 22.7024 | 19.2545 |
| 74 | 6 | 55,440 | 119 | 11.6890 | 15.6674 | 12.7728 |
| 298 | 6 | 96,624 | 115 | 6.7838 | 8.8844 | 6.8344 |

Each 96 MiB image is a [wide verifier value](gfn_family_shared_backend.md#what-the-implementation-changes).
The 298-span layout needs 88 bins, the larger of 11
staging or 15 window locations, and 12 working locations.
Allow the latter for the group seed, endpoint, three short
products, two long powers, partial powers, both masks and
scan temporaries. Reuse released locations on phase changes.
With 18 separate verifier images the total is 12,768 MiB
before the primary, driver and protection buffers. Actual
allocation, protection, random tape isolation and sustained
throughput need a device check. The five-state schedule
takes just 51 extra images at 298 spans, costing another
0.051 second per span in the model.

### When the arithmetic could win

The main sensitivity uses 1,047,024 eligible updates per
span at the [conditional primary rate](gfn_family_distinct.md).
Pricing 591,872 released visits out of 137,338,550
proportionally gives 23.775456 seconds per span. Charging
113,580 for the [folded check](gfn_discovery_lift_folded.md)
leaves 19.212955 seconds. The group detector permits
arbitrary errors in the proposed outputs under the stated
conditions. Use the folded correction as a proposal only
when a two-error cap is unavailable. Its actual effect on
trigger frequency needs measurement.

Keep 1,582,313 primaries and all existing fees. Charge
restaging at the new width plus one second on all 3,152,037
paid attempts. Include all three terminal copies on each
primary, 41 recoveries, 164 confirmations at 1.10 and
12,000 retries at 1.05. The additional terminal allowance
is 12.592310 seconds per primary. Apply each change only
to complete groups within the first 298 spans.

| Spans | Groups/job | Room in T4-years | With 20% check premium | Whole replays funded | Conditional alarm rate per group |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 37 | −330.90 | −454.11 | 0 | — |
| 16 | 18 | −103.80 | −180.05 | 0 | — |
| 24 | 12 | −29.44 | −90.82 | 0 | — |
| 32 | 9 | 17.80 | −34.13 | 175 | 0.00000709 |
| 48 | 6 | 65.26 | 22.82 | 641 | 0.00005129 |
| 64 | 4 | 84.26 | 51.79 | 828 | 0.00010301 |
| 74 | 4 | 110.91 | 76.06 | 1,090 | 0.00013998 |
| 149 | 2 | 156.36 | 130.22 | 1,537 | 0.00040826 |
| 298 | 1 | 184.96 | 164.54 | 1,818 | 0.00097957 |

The room and the replay reserve spend the same money.
Reserve 3,210,000 seconds per additional independent
ordinary replay, above 1.10 times the 2,915,382.957011
seconds in the [parity model](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold).
For first denied count j choose the largest integer mean
m below j satisfying $3(j-m)^2\ge44(2m+j)$. A conditional
per-group rate at most m divided by the number of groups
in the campaign gives a Bernstein upper tail at most
$\exp(-22)$. Charge additional local prediction alarms,
damaged checks or lost records against the same allowance
if they trigger a fresh ordinary run. No independence
across jobs is needed under that conditional cap.

The largest folded margin is **0.198%** before spending
it on extra failures or integration. Without the folded
check the nominal margin rises to 253.14 T4-years, with
an unknown alarm rate. With folding, a core cost above
113.70 operations eliminates the 298-span saving in this
model. Test the core next, including the cost of real
conversions and exchanges. The 109-operation estimate,
the conditional alarm rate and the existing incident
assumptions have yet to be demonstrated together. Keep
the prior 93,490.705158 conditional T4-years and the
independent proof path.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_blocks_price.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_blocks.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_blocks_audit.py
~~~

The low-priority M4 runs used 0.95 CPU / 0.98 elapsed
seconds for the pricing search, 7.87 / 7.94 seconds
for the 32-span control and 3.62 / 3.66 seconds for
the 298-span audit. Peak resident bytes were 79,544,320,
191,594,496 and 363,151,360 respectively. Pilot runs,
independent checks and public reruns were additional.
