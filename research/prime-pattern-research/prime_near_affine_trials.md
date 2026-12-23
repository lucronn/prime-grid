# Direct trials with arbitrary placement of the near-square primes

## Protocol · 2026-12-20

Replace the [direct calendar](prime_near_stream_order.md)'s
independent final flags by one explicit hypothesis on
the actual global density of prime labels. Use the
same 100-million-digit family, \(R=2^{2040}\) possible
raw indices, and assume only that at least
\(\rho=3.6999/(332192808\log 2)\) of these indices
are prime. Test a 10% lower density separately. Allow
arbitrary positions, arbitrary clustering within sieve
survivors, overlap across blocks and zero prior exclusions.
Use independent uniform starts and independent uniform
odd slopes modulo \(R\). The [earlier odd-stride
inclusion lemma](quadratic_line_stride.md) supplies
a second-moment bound on any fixed set. The objective
is a direct calendar with a modeled 50% floor within
25% of the revised direct pilot at both linear prices.
A robust conditional comparison still needs physical
throughput evidence and a one-year clock to qualify.

* Bound the probability of a nonempty block by two
  inclusion moments. Randomly truncate its sieve
  survivors to a fixed number of full tests. Debit
  expected lost probability rather than all overflows.
  Compare with a whole-overflow bound. Allocate padded
  launch slots and charge all draws and overlapping
  blocks, primary tests, reserve, retries, handoffs and
  one independent signed replay.
* For \(x_i=(A+iB)\bmod R,\ 0\le i<n\), try replacing
  every wrap count by \(\lfloor(a+ib)/q\rfloor\) with
  one Farey denominator \(n\le q<2n\). Check the
  exact modular interval at every supplied public prime
  including singular slopes. Compare an independent
  64-bit dispatch and exact postcheck suggested by a
  prime-researcher. Require no missed strike, count
  any extra proposals and price their total risk.
  Reject the uncorrected floor intercept and an
  unpadded dispatch if they miss a true strike.
* Verify wrap counts and congruences exhaustively
  at \(R=4,8,16\), all lengths from two, all starts
  and odd slopes and every root at 3, 5 and 7.
  Use a three-bit dispatch where the interval fits,
  otherwise enumerate all ranks for this control.
  At \(R=2^{2040}\) use seed 204, lengths 257, 1024,
  \(2^{20}+37\) and \(2^{24}\), and public primes
  near 16, 32, 50, 58 and 62 bits. Include planted
  hits and compare with the original full rotation
  and direct substitution. Independently enumerate
  all subsets of eight to check survivor caps, prime
  subsets and pair moments. Test the fixed stride
  and identical block seeds as failure controls.
* Price equal lengths from 3 through 16 independent
  blocks, each at most \(2^{24}\), rounded to 1,000
  raw indices. Use depths 58 through 62, with a first
  block at any equal or smaller registered depth.
  Test survivor margins .5, 1, 2 and 4 times the
  upper standard deviation. For a reproducible grid
  use the first length clearing .50 with continuous
  cap-loss bounds. Charge 3, 6, 12 and 40 µs per
  active prime for the roots and wrapped setup, plus
  all generation, candidate inspections and filtering.
  Use 6 µs as the design point, labeling all rates as
  scenarios. Check the special-case single block and
  the effect of weaker density at the design point.
  Measure tiny correctness and schedule calculations
  only, with no production-rate inference from Python.

### Extra costs and grid conventions before replay

Use 10 ns per odd for generation and a total price per
emitted active prime including both dispatch setups.
Inspect proposals at .25 µs apiece, including direct
verification and a possible strike. Cap proposals per
block at \(2^{16}\) times the upper mean from the
top-word rotation, paying \(2^{-16}\) risk per block
by Markov. Use \(2.999/j+3\cdot10^{-18}\) for the
upper survivor density at depth \(j\). Prepay all
launch CPU handoffs in the first block and include
T4 handoff on each primary. For each block budget
1,060 seconds of setup and publication, .001 second
per raw position, six 50 ns range visits per position,
and 80 seconds per started 41,524,201 random bytes.
Supply two 2,040-bit words and a 128-bit random key
for every raw slot, rejecting key collisions. The
global execution debit remains .002002. Test whole
overflow at the design point by replacing expected
truncation loss with Cantelli on each block at the
same margins. Include an equal-depth control. A
smaller ceiling in an unmeasured timing scenario
earns no direct-pilot speed credit.

Use the tighter proposed dispatch before testing.
Set \(M=2^{64}\), or eight in the toy. For the top
words \(z,h_0\) of the original start and step, set
\(h=h_0\mathbin{\rm OR}1\). Add \(n-1\) to the start
if \(h_0\) is odd, and zero otherwise. The threshold
is \(n-1+\lceil M/p\rceil\). The zero-padding control
uses the same odd step with no shift or extra width.
For \(R<M\) use \(M=R\). Compare to the cost floor
for any strategy given just a fixed number of hidden
prime flags among the entire TF62 population.

### Follow-up timing protocol after the arithmetic replay

The grid winner at 6 µs uses \(n=3966000\), eleven
blocks and TF58 followed by TF62. Before changing any
price, measure a new single-thread C implementation
of both public roots, the three 2,040-bit divisions
modulo a power of two, the dispatch offsets, the two
gap minima and the first two root minima. Time all
four minima even on empty dispatch. Charge input
generation, hit visits and exact fallback separately.
Keep 6 µs as a sensitivity if any test median exceeds it.
Use direct independent root substitution, top-word
arithmetic and the original full rotation to verify
every result. Deliberately dropping the final eight
bits of the penultimate limb must fail.

For the design length use 512 consecutive active
primes above \(3\cdot2^{j-2}\) at each \(j=50,58,60,62\),
seed 2041. Use a fresh line with seed 2042 and 512
active primes immediately below \(2^j\) at the same
depths for transfer. Measure seven passes per panel.
Force small actual hits separately through 16-bit
primes with a shorter line in the verifier. Reject
on any disagreement. These are setup microbenchmarks
on public sieve primes. Keep the fixed assumptions
about sustained memory and T4 operation explicit.

## Result

The direct search can reach a modeled 50% floor
in **150,971.44–173,426.58 years** with arbitrary
clustering of the prime labels, assuming the stated
global density, sustained prices and execution loss.
This costs about 8.9% more than the [independent
final-list model](prime_near_stream_order.md).
The density lower bound itself is an unproved
hypothesis on these quadratics. The comparison
does not establish an affordable search.

### Population and thinning

Use \(x\in[0,R)\) in the [same near-square labels](prime_near_supply.md)
\[
       N_x=\left(1+2^{166094356}
             (7\cdot2^{2045}+3+6x)\right)^2-2.
\]
They are distinct and have exactly 100 million digits.
There are zero prior exclusions. At depth \(j=58,\dots,62\)
the deterministic survivor fraction of the entire
\(R\)-element population lies between
\(2.995/j-3\cdot10^{-18}\) and \(2.999/j+3\cdot10^{-18}\)
by the finite-start sieve, so there are over
\(2^{2035}\) distinct survivors even at 62. The density
assumption supplies at least \(2^{2014}\) distinct
prime labels. For the proof fix any subset of exactly
\(\lceil\rho R\rceil\) of them before the block draws.

For independent blocks draw \(A\) uniformly modulo
\(R\) and \(B\) uniformly odd, independently, and
visit \(x_i=(A+iB)\bmod R,\ 0\le i<n\).
Each block is a permutation prefix. For any fixed
pair of distinct global indices the [pair inclusion
lemma](quadratic_line_stride.md) gives probability
at most \((n/R)^2\), even for non-power-of-two
lengths. Thus every fixed subset has sampled count
with variance at most its mean. With \(z=n\rho\),
the probability of a prime in the block is at least
\(z-z^2/2\) by the two Bonferroni terms. Rounding
the fixed subset size up helps because the actual
subset mean is below one throughout the grid.

Let \(X\) count survivors through depth \(j\).
Set \(\mu=n(2.999/j+3\cdot10^{-18})\) and
\(m=\lceil\mu+c\sqrt\mu\rceil\). Test the first
\(\min(X,m)\) in an independent random ordering.
When at least one prime exists, losing a specified
one to the cap costs at most \((X-m)_+/X\), zero
for \(X=0\). Using \(X\ge m\) on positive losses,
\(2y_+=|y|+y\) and Cauchy gives
\[
 E\frac{(X-m)_+}{\max(1,X)}
 \le\frac{\sqrt{\operatorname{Var}X+(m-EX)^2}-(m-EX)}{2m}
 \le\frac{\sqrt{1+c^2}-c}{2(\sqrt\mu+c)}.
\]
No assumption on which survivors contain primes
enters this inequality. Ordering random 128-bit
keys gives a uniform selection conditional on no ties.
Tie risk is at most \(n(n-1)/2^{129}<2^{-70}\).

### Compressing the wraps exactly

For \(n\ge2\) take the two consecutive fractions
\(l/u< B/R<r/v\) of Farey order \(n-1\).
The strict inequalities hold since the reduced
denominator is \(R\ge n\). They satisfy
\(ur-vl=1,\ u+v\ge n\). Equivalently the two
[rotation gap indices](quadratic_line_stride.md)
minimize \(iB\) and \(-iB\) modulo \(R\) for
\(1\le i<n\). To see this directly write any point
\((i,k)\) as an integer linear combination of
\((u,l),(v,r)\). On the lower side of \(B/R\)
the point must have slope at most \(l/u\), so
the coefficient of \((v,r)\) is nonpositive and
that of \((u,l)\) at least one. Its error \(iB-kR\)
is at least \(uB-lR\). The other side is symmetric.

Put \(b=l+r,\ q=u+v\). Then \(n\le q<2n\).
Every signed \(k\) of magnitude below \(n\) has
\(\lfloor kB/R\rfloor=\lfloor kb/q\rfloor\), since
no denominator that small separates the two slopes.
Take \(j_*\) minimizing \(x_i\). Because
\(0\le x_i-x_{j_*}<R\), the difference between the
wrap counts at \(i\) and \(j_*\) is exactly
\(\lfloor(i-j_*)B/R\rfloor\). Subtract the value
at zero. With \(a=(-j_*b)\bmod q\) this proves
\[
       \left\lfloor\frac{A+iB}{R}\right\rfloor
            =\left\lfloor\frac{a+ib}{q}\right\rfloor
                     \quad(0\le i<n).
\]
A singleton uses direct substitution.

For a forbidden root \(r_0\bmod p\) on \(x_i\)
use \(c_0=(A-r_0)/R,\ d=B/R\bmod p\), taking
division in the prime field. A strike occurs exactly
when the small wrap count equals \(c_0+id\bmod p\).
Equivalently
\[
            (a-qc_0+i(b-qd))\bmod pq<q .
\]
The step is coprime to \(q\), so even when \(p\)
divides it the period is at least \(q\ge n\).
The three-gap reader therefore applies. This is an
exact reduction from 2,040-bit rotations to at most
87-bit rotations through TF62, with all ranks times
a reduced step fitting an unsigned 128-bit word.

### One 64-bit rotation with exact verification

The full [earlier rotation](quadratic_line_stride.md)
uses \(Y=(A-r_0)p^{-1}\bmod R,\ H=Bp^{-1}\bmod R\).
A hit requires \(((Y+iH)\bmod R)p+r_0<R\).
Take \(M=2^{64}\), \(z=\lfloor MY/R\rfloor\),
\(h_0=\lfloor MH/R\rfloor\), \(h=h_0\mathbin{\rm OR}1\).
The offset \(s\) is \(n-1\) if \(h_0\) is odd,
zero otherwise. Retain ranks satisfying
\[
             (z+ih+s)\bmod M<n-1+\lceil M/p\rceil .
\]
Indeed at a hit subtract the same multiple of \(M\)
as in the full rotation. If \(h_0\) was odd the two
downward rounding errors total less than \(1+i\),
compensated by \(n-1\). If it was even the rounding
of the step is upward by at most one. In either
case the resulting integer is strictly above minus
one and below \(M/p+n-1\). Thus the filter has no
missed strike. Check each proposal with the exact
small wrap count above. The odd step has full period.
The two gap minima are common to both roots.

At a fixed slope the word \(z\) is uniform by
bijectivity in \(A\). For any rank the probability of
a proposal is at most \(1/p+n/M\). With \(C_j\)
the [upper active prime count](prime_near_depth.py),
the expected number per block is bounded by
\(3n+2C_j n^2/M\) since \(\sum 2/p<3\).
Cap visits at the ceiling of \(2^{16}\) times this
bound. The debit is at most \(2^{-16}\) without
independence across roots. A capped-out block may
use its reserved span as idle time. All other block
outcomes depend on disjoint random inputs, even when
the same deterministic label occurs in two blocks.

### Calendar and prices

For each block subtract the truncation, dispatch
and tie debits from \(z-z^2/2\), flooring at zero.
Multiply the block miss bounds, subtract from one
and debit .002002 globally. The [grid calculation](prime_near_affine_trials.py)
uses a monotone length score, then verifies each
winning score and the next smaller length with
Decimal arithmetic. The base grid has 840 feasible
policies. The single-block two-moment lower bound
only reaches .23325 even before debits.

At 6 µs the same policy wins at both linear prices.
Use **eleven independent blocks of 3,966,000 slots**,
the first at TF58 with 205,976 attempts and ten
at TF62 with 192,716 attempts each. Set \(c=2\).
The respective block floors are .0614221584 and
.0614133992. The combined floor at 3,965,000 is
.4999278199 and at 3,966,000 it is **.5000158266**.
The total allocation is 2,133,136 primaries for
43,626,000 sampled raw positions. Repeated positions
are charged again. The computation assumes no new
prior exclusions during the calendar.

Write \(C_i'\) for the full CPU charge on block \(i\)
and \(P_0\) for one primary with its T4 handoff.
The CPU loads blocks in sequence. Allow buffers for
published positions and let the T4 consume the blocks
in that order, padding unused slots. The makespan
before reserve and replay is
\[
       \max_i\left(\sum_{j\le i} C'_j+
                      P_0\sum_{j\ge i}m_j\right).
\]
The later blocks are equal, so the first, second and
last starts suffice. Prepay one CPU second for every
launch in the first release. A single class generator
at a time through TF62 fits the [earlier one-stream
budget](prime_near_enumerate.md) below 1.4 GiB. Retain
at most \(16\cdot2^{24}\) 32-bit positions in 1 GiB.
Two buffers of 24 bytes per raw index for fixed-width
key ordering use at most 768 MiB, plus a 2 MiB
bitmap and the original coordination state. This
fits 4 GiB using bounded in-place or radix selection.
The GPU has separate storage. At the design point
CPU service costs 748.905 years for the first block
before handoffs and 11,238.252 per later block,
rounded up. CPU completion including handoffs is
by 113,131.49 years. The T4 uses the [same 332,198,947
square equivalents per path](prime_near_stream_order.md),
.0066899224 seconds per square, 332,200,996 primary
and 332,211,232 replay linear actions, one second
each for T4 handoff, 75 reserve days and 365.25-day
long years. An independent forward recurrence agrees
with the two design-point clocks and total probability.

| µs per active prime | 0 ms years | 1 ms years | Best equal depth, 0 ms | Best equal depth, 1 ms |
|---:|---:|---:|---:|---:|
| 3 | 150,621.46 | 173,076.59 | 154,489.04 | 177,117.45 |
| 6 | 150,971.44 | 173,426.58 | 156,831.76 | 179,776.12 |
| 12 | 152,109.41 | 174,403.51 | 159,373.29 | 182,541.11 |
| 40 | 158,315.62 | 181,272.44 | 163,906.58 | 187,701.20 |

At 10% lower global density the 6 µs scenario gives
167,599.12–192,539.64 years. Discarding whole blocks
on any overflow and debiting Cantelli instead of
expected truncation gives 217,289.15–249,535.34 years
on the same margin grid at the original density.

### A comparison floor with no further information

For a strategy told the full TF62 survivor set, with
no other label information except proof outcomes,
place exactly \(\lceil\rho R\rceil\) flags uniformly
among all these survivors. On any all-miss path with
at most three million distinct guesses the chance
on the next untested slot is at most
\[
       \frac{\rho+1/R}{2.995/62-3\cdot10^{-18}-3000000/R}.
\]
Repeated guesses cannot improve this. Some fixed
placement is at least as hard as the average. A
.502002 success target before the execution debit
therefore needs at least 2,095,863 attempts, or
147,597.59–169,660.36 years with free screening
and the same T4 proof and replay. The grid winner
is within 1.8% of that trial count. The bound covers
the hidden-flag information model only. Additional
predictive arithmetic is an open route outside it.

## Checks and reproducibility

The [C pilot](prime_near_affine_setup.c) uses
[the existing prime-field routines](prime_two_roots.h).
At each radix \(L=2^{64}\), or \(2^{56}\) for the
last digit, start carry \(t=r_0\) and compute
\[
 y_j=(A_j-t)p^{-1}\bmod L,\qquad
 t'=(p y_j+t-A_j)/L.
\]
The numerator is a multiple of \(L\) strictly above
\(-L\), and \(0\le t'\le p\). Thus unsigned double
words suffice, including at TF62. The final equality
is \(pY=A-r_0+Rt\), giving \(c_0=-t\bmod p\).
Use the same procedure with \(B,0\) for the shared
slope. Retain the high eight bits of the penultimate
limb and the final 56 bits. The [Python verifier](prime_near_affine_setup.py)
checks against full integers, both substituted roots
and all four independently computed minima.

| Sieve depth | First 512 primes, median µs | Fresh 512 primes, median µs |
|---:|---:|---:|
| 50 | 2.6543 | 2.1543 |
| 58 | 2.5527 | 2.2070 |
| 60 | 2.3965 | 2.2168 |
| 62 | 2.3262 | 2.2402 |

All seven-pass medians are below the 6 µs design
price. The verification covered 10,240 roots including
two small-prime panels with 147 true hits. Dropping
the extra byte broke 10,189 words. The timing covers
setup only. The 10 ns per odd input generation and
.25 µs per inspected rank are sustained-price
assumptions. No full scan or prize-size proof ran.

* The arithmetic replay checked 18,472 toy wraps and
  32,520 root panels including 11,208 singular cases.
  All 55,416 true hits survived. Dropping the intercept
  broke 8,152 wraps and unpadded dispatch lost 34,816
  hits. At full start width the 80 extra test panels
  recovered 1,146 hits with 20 misses in the unpadded
  control. All 6,561 eight-slot populations passed.
  Reusing one seed gave \(5/8\) against \(55/64\)
  for two independent draws on a single mark.
* Two prime-researchers independently checked the
  Farey and dispatch arguments, including 4,324,440
  short strike comparisons, 17,424 full-width decisions
  and 26 extra dispatches on a panel with planted
  boundaries. The use of arbitrary flag placement
  follows from the inclusion bounds, independently
  of whether these small examples generalize.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_affine_trials.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_affine_setup.py
~~~

Two low-priority M4 runs took **2.15 CPU seconds**,
2.41 summed wall seconds and peak RSS 64,176,128
bytes. Auxiliary checks untimed. No GPU or cloud use.
