# How much can spacing alone improve prime discovery?

The [PrimeGrid replay](gfn_discovery_history.md#a-test-at-approximately-even-odds)
spread jobs across positions in the same list. A physical search
may need most of its list. We can bound what changing the spacing
buys even under arbitrary correlations among prime labels.

Consider a uniform random choice of Q distinct candidates, taking
all if fewer exist. Assume its **gross** chance s of hitting a
prime is at least one half. To match that same chance with quota
T ≤ Q, allow any schedule with equal inclusion probabilities
conditional on the realized inventory and labels. This includes
uniformly shifted patterns and choosing a group at random from
an equal partition. Under the [inventory and mean assumptions](#random-inventory)
below, the most this can save is **1.5924% of primary tests**
nominally or **1.3206%** in the .99 scenario.

These are ceilings for the count of jobs at a fixed quota. The
uniform benchmark is hypothetical. The production controller uses
width priorities and prices incidents, proof and replay separately.
An informative ranking can change the inclusion probability of a
sole prime. Cheaper arithmetic can change the cost of each job.

## A fixed list

Fix N ≥ Q ≥ 2. Let H count the primes, with arbitrary joint law
and \(EH\le\mu\). Write \(p_1=P(H=1)\), \(r=Q/N\) and
\[
 d=\frac{(N-Q)(N-Q-1)}{N(N-1)},\qquad u=1-d .
\]
For h primes the uniform hit probability is
\(u_h=1-\binom{N-Q}h/\binom Nh\). Its increments decrease,
since the first hit on the next position in a random ordering
of Q selected and N−Q omitted positions has probability
\(\binom{N-h-1}{Q-1}/\binom NQ\) after h prior positions
when counting the joint event of h misses followed by a hit.
Consequently \(u\le u_h\le hu/2\) for \(h\ge2\). Thus
\[
 s\le rp_1+u(\mu-p_1)/2,\qquad
 p_1\ge(2s-\mu u)/(2r-u).
\]
Here \(2r-u=Q(Q-1)/(N(N-1))>0\). Assume \(\mu u<1\).

For a proposed policy let a be the chance it chooses the sole
prime conditional on \(H=1\). Binary miss feedback is allowed.
Follow the path of all misses to form its list and include the
random seed in its inputs. Any side information affecting this
list can change a. On multiple primes even a perfect policy can
recover at most the uniform miss d in conditional probability.
Matching s therefore requires
\[
 (r-a)p_1\le d\,P(H\ge2)\le d(\mu-p_1)/2,
 \qquad
 a\ge r-\frac{d(\mu r-s)}{2s-\mu u}
 \ge r-\frac{d(\mu r-1/2)}{1-\mu u}.
\]
The subtracted term decreases in s. For a blind equal-inclusion
schedule \(a\le T/N\). For a different policy this lower bound
specifies the targeting ability it would need.

### Sharp examples

Set \(s=1/2,\ p_1=(1-\mu u)/(2r-u),\ p_2=(\mu-p_1)/2\)
and \(p_0=1-p_1-p_2\). When these are probabilities, put a
single prime at a uniform position or two primes on a uniformly
rotated pair of positions at distance \(\lfloor N/2\rfloor\).
A uniformly shifted arc with \(T\ge\lceil N/2\rceil\) hits
every such pair. Its chance is \(p_1 T/N+p_2\), attaining the
integer threshold whenever the required T is in this range.
The pairing illustrates a possible law under the mean constraint.
It makes no claim about the actual locations of primes.

The mean assumption matters. If pairs occur with probability
\(1/(2u)\) and otherwise the list is empty of primes, uniform Q
still has probability one half. A half-list arc on even N now
hits every pair, and \(EH=1/u>1\) when d is positive. Also,
equal prior chances that individual rows are prime do not impose
equal **selection** probabilities conditional on a singleton.
The schedule could identify such positions from side information.

### Fixed inventory illustration

Take N=1,673,666. Applying the [upper marginal in the model with
rates set at their floors](gfn_discovery_neighbors.md#observation-law-and-matched-control)
and rounding upward gives the mean caps below. Equivalently
one can assume just these caps on EH without any independence.
The [rational replay](gfn_discovery_history_spacing.py) checks
the bounds and integer neighbors.

| Q | Mean cap | Minimum singleton recall | Minimum equal-inclusion T | Maximum saving | Max test-count speedup |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,562,424 | .798058 | .928265948 | 1,553,608 | 8,816 (.5643%) | 1.005675× |
| 1,578,221 | .790077 | .939222554 | 1,571,945 | 6,276 (.3977%) | 1.003993× |

For example, nominally even if a selector hits every multiple-prime
list, it still needs at least 92.82% recall when there is only
one prime. At 1,406,181 tests this is 1.10484× uniform singleton
recall, at 781,212 tests 1.98871×, and at 14 tests 110,971.94×.
These are necessary performance levels.

The mean supply floor from the earlier campaign cannot be used
as a fixed inventory. Varying N while retaining the same rounded
mean cap per row gives nominal savings ceilings of .0583% at
1.6 million, 3.1390% at 1.8 million and 16.3211% at two million.

## Random inventory

Now N and H may be dependent. Use \(EN\in[l,t]\),
\({\rm Var}(N)\le\sigma^2\), \(Q<l,\ 2l\le3Q\), and
\(u_l=1-(l-Q)(l-Q-1)/(l(l-1))\ge2/3\).
The first absolute centered moment is at most σ, so each
one-sided centered deviation has mean at most σ/2.

For one prime, the uniform chance is at most
\(Q/l+(l-N)_+/l\). For two primes it is at most
\(u_l+(l-N)_+/l\). Indeed the pair miss on \(x\ge Q+1\)
has derivative at most \(2(1-Q/l)/Q\le1/l\) up to l, by
differentiating \((1-Q/x)(1-Q/(x-1))\). For smaller integer
inventories the miss is zero. For \(h\ge3\), \(h u_l/2\ge1\).
The **same** deviation allowance covers either of the first
two disjoint events. Consequently
\[
 p_1\ge b=\frac{1-\mu u_l-\sigma/l}{2Q/l-u_l}.
\]

On a singleton with \(N\ge Q\) the hit loss from reducing Q to T
is at least \((Q-T)/N\). The loss is nonnegative on smaller
inventories. Use \(t/N\ge1-(N-t)_+/t\) and Chebyshev on
\(N<Q\) to bound the unconditional singleton loss from below by
\[
 \frac{Q-T}{t}
 \left(b-\frac{\sigma^2}{(l-Q)^2}-\frac{\sigma}{2t}\right).
\]
For \(H\ge2\) the conditional advantage is at most
\(f(N)=(1-Q/N)_+^2\), zero for \(N\le Q\).
The maximum slope is \(8/(27Q)\) at \(3Q/2\).
Thus the unconditional advantage on these configurations is at
most \(f(t)(\mu-b)/2+4\sigma/(27Q)\). Matching s requires
\[
 Q-T\le
 \frac{t\big[(1-Q/t)^2(\mu-b)/2+4\sigma/(27Q)\big]}
 {b-\sigma^2/(l-Q)^2-\sigma/(2t)}
\]
when the denominator is positive. This calculation allows all
the multiple-prime cases to benefit even though a single
spacing pattern may be unable to cover them simultaneously.

### Inventory bounds for the physical grid

Condition on the archived mass and sign inequalities. Of
3,129,803 [measured 46-bit survivors](gfn_wave.md#conditioning-on-the-46-bit-census),
the mean removed fraction to 79 bits is at least .39938181,
rounding down the chord using 1.062268191059 and .015386471596.
Hence the 79-bit mean is at most 1,879,816.613.

For the [three later regions](gfn_wave_fifth.md#what-the-fifth-count-measures)
take harmonic masses \(h_j\) at least .09674630136322,
.00760143881745 and .00878699945115, using the [two late
endpoints](gfn_wave_late_signs.md#a-single-test-for-each-hypothesized-population).
Use only covered positions. For any realized subset of w rows
at 79 bits, in each region the loss in twice the compatible
count after clipping each compatible fraction \(f_{ij}\) at
1/2 is at most R=24,045. The first bound is
\(7,200,000\cdot.002452\). The last two are
\(11,520,000\) times .002046745514357 and .00208715416429.

Put \(z_i=\sum_j h_j\min(f_{ij},1/2)\) and \(M=\sum_j h_j/2\).
Then \(0\le z_i\le M\) and \(\sum_i z_i\ge M(w-R)\).
Under the independent higher lifts a row's removal probability
is at least \(1-e^{-z_i}\), hence at least
\((1-e^{-M})z_i/M\) by concavity. This bounds the expected
final supply above by \(R+(1,879,816.613-R)e^{-M}\),
less than 1,777,756. The [archived supply and variance bounds](gfn_wave_extend.md#transfer-to-the-discovery-calculation)
give \(EN\ge1,673,666\) and
\({\rm Var}(N)\le .253\cdot3,129,803 < 890^2\).

For a numerical sensitivity set each conditional 79-bit prime
marginal at the model floor, at most
\(1.781072417990198\cdot79\rho/332192807\). Every prime
survives the later screens. Multiply by the **79-bit** expected
inventory ceiling for the EH cap. This is an additional assumption
on prime yield. A lower bound on each marginal alone cannot imply
an upper bound on EH. The inequality for random inventory only
needs the resulting aggregate mean and inventory moments.

| ρ | Uniform Q | Mean cap | Minimum T | Maximum reduction |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,562,424 | .796222 | 1,537,545 | 24,879 (1.5924%) |
| .99 | 1,578,221 | .788260 | 1,557,380 | 20,841 (1.3206%) |
| 1.05 stress | 1,562,424 | .836033 | 1,526,779 | 35,645 (2.2814%) |

The proof subdivides the **mean** inventory into 105 closed
intervals of width at most 1,000. It never restricts the realized
inventory to those intervals. The largest limits in all three
cases occur at [1,776,666,1,777,666]. The .05 stress holds Q
fixed to isolate the effect of the mean bound. The [separate cost
calculation](gfn_discovery_history.md#cost-of-a-change-in-the-rate)
changes the job budget with the rate.

## Checks

The [driver](gfn_discovery_history_spacing.py) checked 8,872
placements on lists of 3 to 10 candidates, 4,395 mixtures of
counts and 1,268 exact attainments. Independent rational calculations
gave the same fixed thresholds and random-inventory ceilings at both
working quotas. The [reproduction commands](gfn_discovery_history.md#reproduction)
use one low-priority CPU thread.
