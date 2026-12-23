# Using ordinary suffixes when the number of occupied ranks is unknown

## Protocol · 2026-12-20

Keep the fixed [ordinary panel law](prime_norm_window_wheel_twobands.md)
and the [certified two-site interface](prime_norm_window_wheel_caps.md).
Use all previous per-slot and proof charges and the same
16 equal prefixes. Optimize before-candidate analytic
inequalities without any fitted or production inputs.
Compare the earlier 5,306 ordinary calls and 4,502
priority calls at the .50 net floor. Give the reader
ordinary contiguous suffixes only. Seek a hard budget
below 4,700 such calls, including all missed probes and
calls certifying a second site or exhaustion. Compare
costs at the same stated unit prices. Keep underlying
certified search and probe cost separate.

1. Enumerate every occupied rank by index only with
   a running cutoff. After paying for them, spend the
   balance on a random subset of the resulting list.
   Predict an exact conditional failure bound using
   just **one random cyclic start**, without a random
   key per position. Check the odd and even budgets,
   zero sites, all sites, a last singleton, multiple
   primes, address zero and exhaustion. Optimize the
   positive-part quadratic majorant for the loss.
   Try varying the panel length by one rank. Compare
   one less call, the .50 crossing and proof slack.
2. Try choosing a starting rank before listing all
   indices. Draw uniform rank positions and accept
   the first following occupied rank only within a
   bounded distance. Walk the occupied cyclic order.
   Charge every extra attempt and all endpoints.
   For a specified prime bound the fraction of bad
   starts by the count of skipped occupied ranks and
   the sum of truncated preceding gaps. Test a
   second-moment lower bound for this sum, including
   all within-panel and cross-panel pairs. Compare
   the worst-case fallback when no start succeeds.
   A bound above the inventory cost retires this
   particular price argument. Check any uncharged
   bias on nonuniform patterns.
3. Challenge the inventory result with a lower bound
   for arbitrary adaptive scheduling when the only
   index query is the next position in one fixed
   stream. Separate this restricted access from the
   available multiple suffixes. Test all small subsets,
   random starts and short schedules by exact arithmetic.
   Use symbolic physical exponents and one low-priority
   M4 thread. No GPU, cloud, production primality tests,
   training or holdouts.

### Price details before the first replay

Use 16 equal ordinary prefixes. For each length
from 320,000 to 380,000 in steps of 1,000 and at
335,872 and 352,256, obtain the original prime
lower tangent and the strict caps for inventory and
priority. Refine the best inventory length by 50
through a neighborhood of 1,000 on both sides,
then by one through 50. Check neighboring lengths
and budgets. Use one independent 96-bit word to
start the local pass. Test both a fixed call budget
and a fixed price ratio of a local probe to a suffix
probe, .25, 1, 4 and 10. Use ordinary ascending
subintervals only, charging one index-only result
per occupied position and at most one final miss
per panel. Charge the cost of holding every index.

For the early starting proposal, allow a distance
\(d\) window to start at positions \(-(d-1)\) through
\(l-1\) within each panel, clipping at either end.
Every rank is covered exactly \(d\) times. Bound
the probability of accepting a nonempty window
by Cauchy on the number of occupied positions
and overlapping pairs. Use up to \(J\) independent
trials followed by an ordinary cyclic scan with
a deterministic fallback. Compare \(d=4,8,\ldots,512\),
\(J=16,32,\ldots,512\) on the two earlier reference
lengths and the inventory winner. Include one
extra endpoint for starting in a panel. Audit
the worst-case loss against all small subsets.

For a one-stream lower bound, at a given \(K\)
give the scheduler the count for free and sum the
marginal success probabilities required on all \(K\)
possible singleton locations. Reaching the last
location to test it requires at least \(K\) index
calls. On other paths bound the maximum number
of local calls by half the budget. Compare that
minimax bound with the inventory policy analytically
and exhaust small budget splits. It concerns an
abstract stream with index-only access in order.

### A tighter prime floor after the first grid

The 16-panel inventory cleared .50 in 4,576 ordinary
calls with prefix length 337,726. The first-window
bound needed at least 4,861 on the three test lengths.
The earlier prime tangent extrapolates the first
Bonferroni line to zero. Replace it with the first
three integer count inequalities
\[
        \lambda\ge(2kM-U)/(k(k+1)),\qquad k=1,2,3 ,
\]
for conditional nonempty probability \(\lambda\),
mean \(M\) and second factorial moment \(U\).
Check \(U/M=0,1,2,3\) and interpolate by concavity.
Use the earlier quadratic at zero and a tangent with
global curvature remainder at \(M/(k+1)\) for
\(k=1,2\). At 3 require the quadratic alone to be
nonpositive. Compute the smallest allowed penalty
on \(U\) for each tested curvature. Test an
independent direct grid, including conditional laws
putting all nonzero mass at a single count.
Compare the earlier and new prices on identical laws,
testing both the inventory and the arbitrary priority
interface. Keep the 61-bit denominator and the
same 16-panel cost before changing anything else.

Screen integral curvature ratios from one to six
times the full Taylor curvature in steps of .05,
then refine with integral values near the best.
Check 12 through 32 equal panels at the same total
positions to within rounding, varying the total
from 5,180,000 to 5,540,000 in increments of 2,000.
Refine the winning prefix lengths by a single rank
around the coarse minimizers, with all constants
recomputed in decimal arithmetic. Use the original
uniform rejection bits, adjusting for the number
of offsets. Extend the test only if a boundary
appears competitive. Recheck any fixed-price
saving against the same candidate law, including
one less call and all proof and position charges.
Use explicit minimum memory and seed comparisons
on the new winners.

## Result

At a conditional 50% discovery and proof target, **4,548
ordinary calls** suffice with a compact inventory and
one random cyclic start. The annual allowance is
**4,414.68 seconds per call** including the entire cost
of acquiring the index, certifying empty ranges and
checking local multiplicity. The best tested priority
schedule uses 4,474 calls but requires a search in an
arbitrary order. An efficient implementation of the
ordinary suffix query is still missing.

The bounds below assume Dirichlet GRH, the
[ordinary sampler and hardware prices](prime_norm_window_wheel_twobands.md)
and the [occupancy estimates](prime_norm_window_wheel_caps.md).
They allow dependence between the number of occupied
positions and the presence of a prime. Every returned
singleton still needs a deterministic proof.

### List the occupied positions before choosing a start

Use \(g\) panels of length \(l\), with independent
offsets conditional on the uniform long intercept,
common random prime denominator and common odd slope.
A suffix call returns just the first occupied index
in a contiguous remainder, or certifies none. A local
call at one occupied position supplies two distinct
signed sites or establishes a singleton. Keep one
guarded proof and independent replay even on a wrong
nomination. Charge every composite singleton as a
possible failure. Empty and multiple-site positions
cannot contain primes.

Let \(K\) be the number of occupied positions. Reserve
\(g\) calls for panel ends, even through a last-rank hit.
With total budget \(g+2C\), allowing half-integral
\(C\), proceed as follows.

1. Collect just the \(K\) indices in order. Stop without
   a nomination on reaching \(2C\) occupied indices.
   There is no need to complete this inventory if it
   would leave zero local calls.
2. For \(0<K<2C\) take a fresh uniform 96-bit word \(U\).
   Starting at \(\lfloor KU/2^{96}\rfloor\), inspect
   \(\min(K,2C-K)\) consecutive indices cyclically until
   finding a singleton. No priority permutation or
   random-access suffix by arbitrary subset is needed.

If there is any prime, designate one in the proof of the
bound. At ideal uniform start the probability of missing
that prime is at most
\[
                 \min\{1,\ 2(1-C/K)_+\}.
\]
This is immediate from the number of unchecked indices.
The starts testing it form a single circular interval,
so rounding the start adds at most \(2^{-96}\), also
at the wrap. With \(K=0\) define loss zero. Under the
[positive-part majorant](prime_norm_window_wheel_caps.md),
if \(\mathbb E K\le\mu\), \(\operatorname{Var}K\le V_K\),
take \(t>0\) and
\[
 C_*(t)=\frac{2(\mu+t)^2}{2\mu+3t+V_K/t},\qquad
 R(t)=\frac{V_K}{3t^2+2\mu t+V_K}.
\]
For \(C\ge C_*(t)\) the debit is at most
\(2R(t)+2^{-96}\). This applies without conditioning
\(K\) on success. To price the smallest integer number
of calls under this certificate, solve for \(t\) at
the allowed loss, round \(2C_*\) up and re-evaluate
the majorant on both neighboring budgets.

If a local call costs \(a\) suffix units, use integer
\(C\) and budget \(g+(1+a)C+\max(0,a-1)\) for
\(a=1/4,4,10\). The last term covers integral rounding
for the integer prices. At \(1/4\) every free unit
buys exactly four checks. The loss coefficient becomes
\(1+1/a\) in place of 2. With the earlier tangent on
the 16-panel grid the three tested budgets were
2,949.75, 11,289 and 24,742 suffix units, respectively.
This sensitivity varies only the relative call prices.

### Stronger joint probability of a prime

With the common randomness fixed, let \(N\) be the
prime count of one panel, \(M=\mathbb E[N\mid\cdot]\),
\(U=\mathbb E[N(N-1)\mid\cdot]\) and
\(\lambda=\Pr(N>0\mid\cdot)\).
The chance of a prime somewhere is
\(F(\lambda)=1-(1-\lambda)^g\). For integer \(k\ge1\),
\[
        \lambda\ge(2k M-U)/(k(k+1)).
\]
At each positive integer \(N\) the slack times
\(k(k+1)\) is \((N-k)(N-k-1)\ge0\). At zero it
vanishes. The first three lines join at \(U=M,2M\).
On \(0\le M\le1\) each segment gives a concave lower
bound after applying \(F\).

Take \(x=lp_-\), \(y=F(x)\), \(z=F'(x)\) and
\(c=\binom g2\). Seek a global lower
\[
        Q=y+z(M-x)-\alpha(M-x)^2-\beta U.
\]
At \(U=0\) it suffices that \(\alpha\ge c\).
At \(U=kM\) for \(k=1,2\), use the value
\(F(M/(k+1))\). Its Taylor lower about \(x\), in
the variable \(M\), has coefficients \(y_k,z_k\)
and quadratic subtraction \(c_k=c/(k+1)^2\), where
\(y_k=F(x/(k+1)),\ z_k=F'(x/(k+1))/(k+1)\).
At \(k=3\) use \(y_3=z_3=c_3=0\), a conservative
lower than the available \(F(M/4)\). Put
\(A=\alpha-c_k,\ L=z-z_k,\ E=y-y_k\).
The required inequality reduces to
\[
 -A M^2+(L+2Ax-k\beta) M+E-Lx-Ax^2\le0 .
\]
Choose each constant term strictly negative and take
\(\beta\) greater than or equal to the maximum of
\[
       \frac{L+2Ax-2\sqrt{A(Ax^2+Lx-E)}}{k}
\]
over the three constraints. Concavity between adjacent
endpoints proves the claim. Beyond \(3M\) the bound
is nonpositive. Beyond \(M=1\) the replay verifies
that \(Q(M,0)\) is negative and decreasing.

The [actual rounding law](prime_norm_window_wheel_twobands.md)
gives \(\mathbb E M\ge x,\ \|M-x\|_2\le l d_p\)
and \(\mathbb E U\le l(l-1)e_p\) using its prime
deviation and pair constants. Thus the gross floor is
\(y-\alpha(l d_p)^2-\beta l(l-1)e_p\).
The script screens parameters in binary floats and
rechecks accepted choices with 65-digit decimal
arithmetic, \(10^{-35}\) upward slack on \(\beta\)
and \(10^{-32}\) downward on the floor. Independent
review checked the integer, interpolation, curvature
and endpoint arguments.

### Matched prices

Preserve all \(2^{23}\) original slot charges and
the earlier .002002 execution loss, \(2^{23}p_1 2^{-23}\)
false-mark debit, \(2^{-59}\) guard and draw debit
and \(2^{-259}\) proof-digit debit. Here
\(p_1=13404080092/10^{17}\). For \(g\le32\) the
\(3(g+1)\) short uniforms still fit the draw allowance
using 166 bits each. The proof displacement and
prime-supply estimates apply separately to every
slot, with at most \(2^{23}\) used. The wheel through
\(2^{25}\), fixed passing class, no upper strikes and
more than \(2^{166096620}\) prime lifts per slot
under GRH persist. The original independent-per-slot
128-bit priority comparison pays a collision debit
\(\binom{gl}2/2^{128}\).

| Panels × length | Order and bound | Calls | Net lower probability |
|---|---|---:|---:|
| 16 × 352,256 | Original ordinary | 5,306 | .50003131 |
| Same | Inventory, earlier tangent | 4,663 | .50011836 |
| Same | Inventory, three lines | 4,654 | .50014134 |
| 16 × 335,872 | Original priority | 4,502 | .50000965 |
| Same | Priority, three lines | 4,476 | .50000206 |
| 16 × 336,733 | Inventory, three lines | 4,550 | .50006740 |
| 22 × 244,475 | Inventory, three lines | **4,548** | **.50007011** |
| 22 × 243,233 | Priority, three lines | **4,474** | **.50005050** |

The inventory winner uses \(\alpha=320\),
\(\beta=6.981647424345\) rounded upward. Before
inventory overflow the net floor is .50931261,
with \(\mu=2221.9147681885,\ V_K<2226.624\).
The preceding 4,547 calls give .49999251 under the
same bound. Use \(C=2263\), 20,794,245 seed bytes
including the cyclic start and room for 4,526 packed
23-bit indices at three bytes each, **13,578 bytes**
of list storage. The priority winner uses 106,412,249
seed bytes, \(\alpha=320,\ \beta=6.999330594489\)
rounded upward and \(C=2226\). Its preceding cap
gives .49989261. These are grid results, with no
optimality claim over other schedules.

In the identical 16 × 352,256 comparison the variable
allowance drops by **12.29%** at fixed unit cost,
or 1.1401×. Changing the panel allocation as well
gives 14.29% or 1.1667×. Include 75 reserve days,
9,400 assumed setup seconds, .0010003 per slot, one
CPU second and 4,981,829.14 projected T4 seconds for
the deterministic proof and independent replay.
This leaves 20,077,978.73 seconds to pay for all calls,
index construction, transfer, record keeping and other
overhead. At a hypothetical one second per fully
charged call the respective **total** savings over
5,306 calls are .00568% and .00660%. No physical
rate for this service has been demonstrated.

### Choosing a starting rank before inventory

The alternative uses a flat list of \(g(l+d-1)\)
ordinary windows. In each panel start at every integer
from \(1-d\) through \(l-1\), take \(d\) consecutive
positions and clip to that panel. One suffix call
returns the first occupied position or exhausts the
window. Each occupied position lies in exactly \(d\)
windows. Choose up to \(J\) independent uniform
windows, stopping at the first hit. Then examine
\(C\) occupied positions in cyclic order with at
most \(2C+g+1\) further calls. On \(J\) misses
use a fixed start. Allow \(Jg(l+d-1)2^{-128}\)
loss to scale the 128-bit words to the required
interval.

At fixed occupancy pattern write \(P_d\) for the
sum of \((d-\Delta)_+\) over unordered occupied
pairs in the same panel at distance \(\Delta\).
By Cauchy on the window counts, the number \(W\)
of nonempty windows satisfies
\[
        W\ge (dK)^2/(dK+2P_d).
\]
The expected pair sum is at most
\(g e_o d(d-1)(3l-d-1)/6\) by summing over
distances with the occupancy pair bound \(e_o\).
This padding avoids any need to search across a
panel boundary inside one window.

There is no loss when \(K\le C\). Otherwise at most
\(d(K-C)\) nonempty windows start a cyclic scan
missing a designated prime. Conditional on accepting
some window, the first accepted window is uniform
among them. Thus the loss on this branch is at
most
\[
 \frac{K-C}{K}\left(1+\frac{2P_d}{dK}\right)
 \le\frac{K-C}{K}+\frac{P_d}{2dC}.
\]
The chance of no accepted window is at most
\(\exp(-A/(1+u))\) with \(A=JdC/(g(l+d-1))\),
\(u=2P_d/(dC)\). Its derivative in \(u\) is
bounded by \(4\exp(-2)/A\). Sum the two losses
using the pair upper bound and
\[
 \mathbb E[(1-C/K)_+]\le
 \frac{\sqrt{V_K+(C-\mu)^2}-(C-\mu)}{2C}.
\]
This last estimate follows by raising the mean
to its upper bound, writing the positive part as
half the sum of the argument and its absolute
value, then applying Cauchy.

On the stated grid with the earlier prime tangent,
the best budgets were 5,225, 4,861 and 5,077 for
\(l=335872,352256,337726\), respectively. The
middle case used \(d=96,\ J=160,\ C=2342\).
At the same length and tangent the inventory bound
is 4,663. Retire this particular early-start price.

### A one-stream limit

Suppose the only way to reach index \(i\) is to
read the first \(i\) occupied heads in one stream.
Give \(K\) freely and charge \(B'\) calls excluding
panel ends, \(K<B'\le2K\). Test for one singleton
in an adversarial location. Run the no-singleton
path of any randomized mechanism. Its selected set
of locations has size \(T\) and maximum \(J\), taking
zero at the empty set. Then \(T+J\le B'\) and
\(T\le H'=\lfloor B'/2\rfloor\).
If \(p\) lower-bounds each location's detection
probability, the last is tested with probability
at least \(p\). In that event \(T\le B'-K\). Hence
\[
 Kp\le \mathbb E T\le H'-p(H'-B'+K),\qquad
            p\le H'/(H'+2K-B').
\]
Inventory attains \((B'-K)/K\) on the ideal cyclic
draw. For \(B'=2C\) and \(K=C+e\), the two success
values differ by \(2e^2/((C+2e)(C+e))\).
This is a limit on one fixed stream. The real
suffix interface may start at arbitrary positions.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_anchor.py
~~~

The [script](prime_norm_window_wheel_anchor.py)
checked 7,676 miniature inventories, including
1,792 underbudget examples with a mistaken panel
charge and 3,678 rounded location counts with
nonzero bias. Among 3,549 window lists, 2,708
gave nonuniform occupied starts. All 13,052
cyclic loss comparisons and 59,767 admissible
single-stream paths passed. The prime comparison
checked 12,423 moment pairs and 1,056 laws with
one nonzero count. The new lower probability was
strictly better on 384 such laws. The last replay
stops the index list at the reserved memory cap
even on overflow. Three low-priority M4 runs
used 2.37 CPU and 2.46 summed wall seconds, peak
RSS 20,381,696 bytes. No production candidates,
predictive holdouts, GPU or cloud.

The next test is to implement or falsify a first
occupied-index query on this ordinary ordering,
counting empty work. The inventory removes any need
for random-priority suffixes from that test.
