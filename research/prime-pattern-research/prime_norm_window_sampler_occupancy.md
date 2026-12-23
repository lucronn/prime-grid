# Occupancy and prices at unequal screening depths

In the [300-block schedule](prime_norm_window_sampler_stages.md),
each line starts with 32,767 slots. The expected number still
live after level 32 is between 20,459.73 and 20,501.37 per line.
After level 52 it is between 12,598.55 and 12,608.26. At the final
incremental call the expectation over **all 300 lines** is below
3.465 positions. These figures concern the full planned walk,
including the portion beyond an early stop.

For the incremental price of 120,000 seconds per span and .01
second per visit, the expected charge bound falls from 6,093,632
to 5,570,884 seconds. The conditional floor rises from .52557 to
.54784. This calculation tightens the load estimate. Generating
all the required Boolean answers within those prices remains open.

## A nearly exact conditional law at early levels

Use the [unwrapped lines](prime_norm_window_sampler_bulk.md)
\(n_i=o+m(x+iy)\) with \(x,y\) uniform and independent in
\([0,K)\), \(K=2^{219000000}\), \(w=32767\) slots,
\(W=2^{20}\) and \(V=\varphi(m)/m\). All prime divisors
of \(m\) lie at or below \(W\), and all primes through \(W\)
divide \(m\). For \(z=2^h\), let \(S_i(h)\) denote survival
at position \(i\) through \(z\). Write
\[
 A_h=\prod_{W<p\le z}(1-1/p),\qquad 20\le h\le 10^6 .
\]
At \(h=20\) survival is certain. Otherwise,
\[
 \left|\Pr(S_j(h)\mid E_i)-A_h\right|<2^{-352}
 \quad(i\ne j),
\]
where \(E_i\) is any event determined by \(x+iy\) having probability
at least \(2^{-24}\). This includes the whole sample space.
Under the inherited Dirichlet GRH supply bound it includes primality
of slot \(i\) and survival there at any depth up to 72 million.

Freeze \(x+iy\) at one permitted value. Along that fiber the
admissible slopes form an interval. A squarefree product \(d\)
of primes in the displayed range prescribes one residue for a hit
at \(j\), because \(m(j-i)\) is a unit modulo \(d\). Summing
the endpoint errors over fewer than \(wK\) fibers and dividing
by \(K^2\Pr(E_i)\) gives at most \(2^{39}/K\) per \(d\).
Bonferroni orders 199 and 200 contain at most \(z^{200}\)
distinct indices. In the complete-period comparison the difference
of these two partial sums is at most \(22^{200}/200!\). Indeed,
the reciprocal prime sum is bounded by \(-\ln A_h<11\) by the
[product estimates](quadratic_line_radius_strip_square_budget.md).
Even the looser 22 gives
\[
          2^{200h+39}/K+22^{200}/200!<2^{-352}.
\]
Multiplication by the probability of the conditioning event
gives the corresponding joint bound. In particular, at two
early levels the joint probability differs from the product of
the two \(A\)'s by less than \(2^{-351}\), and the absolute
covariance is below \(2^{-351}\) by comparing conditional and
unconditional probabilities of the second slot.

For numerical enclosures put \(a=h\ln2\). Bound \(1/A_h\)
between \(V e^\gamma(a-1/(2a))\) and \(V e^\gamma(a+1/(2a))\)
with \(.04049846092781<V<.04049846092782\) from the
[wheel calculation](prime_norm_window_sampler_log.py). Include
the finite error above. Denote the resulting endpoints by
\(l_h,u_h\). The variance of the number live on a line is
at most \(w[u_h(1-l_h)+(w-1)2^{-351}]\).

| Level | Survival range | Expected live per line | SD upper bound per line |
|---:|---:|---:|---:|
| 20 | 1 | 32,767 | 0 |
| 32 | .62440060 to .62567105 | 20,459.73 to 20,501.37 | 87.76 |
| 52 | .38448905 to .38478513 | 12,598.55 to 12,608.26 | 88.10 |
| 80 | .24997342 to .25005474 | 8,190.87 to 8,193.55 | 78.40 |
| 116 | .17241016 to .17243684 | 5,649.36 to 5,650.24 | 68.39 |

## Upper tails on an individual early line

For \(r\) distinct slots at a prime \(p>W\), the full-period
fraction of pairs missing all \(r\) slots is
\[
 \frac{(p-1)(p-r+1)}{p^2}
    =(1-1/p)(1-(r-1)/p)\le(1-1/p)^r.
\]
A zero slope leaves \(p-1\) starts. Each nonzero slope leaves
\(p-r\), since all gaps are units. For \(r=2\) the inequality
is equality.

For the finite sample apply Bonferroni to events indexed by
primes, each event a hit at any one of the specified slots.
For an intersection with prime product \(D\) and at most \(t\)
primes, at most \(D r^t\) residue pairs are admitted modulo \(D\).
Each pair probability differs from \(1/D^2\) by at most
\(2/(DK)+1/K^2\). Thus the total discrepancy through order \(t\)
is at most \(3r^t z^t/K\) when \(z^t\le K\).
The gap between the two adjacent full-period partial sums is
at most \((-r\ln A_h)^t/t!\).

For \(h\le80\), \(-\ln A_h<2\). Take \(r\le4096\),
\(t=65536\). The two errors sum to less than \(2^{-65536}\)
using \(t!\ge(t/e)^t\). If \(M\) counts surviving slots,
\[
 \Pr(M\ge k)\le
 \frac{\binom wr}{\binom kr}\big(u_h^r+2^{-65536}\big).
\]
Here are caps with overflow below one in a million per row per
line. The union over all 300 lines and all three cutoffs costs
less than .0009, without assuming independence among lines.

| Level | Order \(r\) | Maximum live slots | Overflow upper bound |
|---:|---:|---:|---:|
| 32 | 1,100 | 20,963 | .000000964 |
| 52 | 700 | 13,073 | .000000961 |
| 80 | 512 | 8,608 | .000000984 |

## Higher cutoffs and the number of lines still active

For \(10^6<h\le109499900/4\) use the
[smooth denominator sum](prime_norm_window_sampler_smooth.md)
at \(R=z^4\). In the error proof take \(b=4a\) and
\(\eta=2/a^2\). The sum of the three errors decreases with \(a\)
and is below .000062 at \(h=10^6\). In the notation of that proof
\[
 S(R,z)\ge a(4-I_1(4)+I_2(4)-I_3(4))
    +\gamma(1-J_1(4)+J_2(4)-J_3(4))-.0001 .
\]
The constant term after subtraction is positive. The resulting
survival bound is below \(20.022462/h\), including the inherited
\(1+2^{-122}\) endpoint allowance. At larger levels use the
original smooth lower sum with \(R=2^{109499900}\). Take minima
at the transition points by nesting. Call this combined upper
envelope \(f(h)\), using \(u_h\) at early levels. The same
bound holds conditional on another position surviving any of
the listed levels. For the smooth part use the same frozen
fibers as in the [staged proof](prime_norm_window_sampler_stages.md).

Let \(D\) count the blocks with at least one surviving position.
The marginal block probability is at most \(q=\min(1,w f(h))\).
At \(h=10^6\) one can tighten this by the first three terms of
inclusion-exclusion over slots. The three-slot error above with
\(t=200\) is below \(2^{-220}\), using \(33^{200}/200!\)
for the complete-period gap. Therefore use
\[
 q=w u_h-\binom w2(l_h^2-2^{-351})
           +\binom w3(u_h^3+2^{-220}).
\]
This reduces the expected block cap there from 196.614 to 146.261.

For the [stationary walk](prime_norm_window_sampler_walk.md),
let \(P\) multiply by the indicator of a live block, and \(T\)
be its transition. For any gap \(s\ge1\),
\(\|PT^sP\|\le q+\lambda\) on uniform \(L^2\), by decomposing
\(T^s\) into the constant projection and the centered part with
norm at most \(\lambda^s\). For \(r\) distinct ordered times the
probability all their blocks are live is at most
\(q(q+\lambda)^{r-1}\) using a factor \(\sqrt q\) at each end.
Sum over \(r\)-subsets and divide by \(\binom kr\) for a bound on
\(\Pr(D\ge k)\). Independent blocks allow \(\lambda=0\).
For \(t\)-wise independent blocks restrict \(r\le t\).

For another bound, enlarge each indicator by independent
random flips on zeros to bring its marginal to \(q\). The new
count dominates \(D\) and has the first \(t\) moments of
\(X\sim\mathrm{Bin}(300,q)\). Use Cantelli at \(t=2\). At
\(t=8\) also test the eighth moment around \(\lfloor300q\rfloor\).
The following are individual 99.9% caps, each with its own .001
overflow allowance. They count blocks needing further processing.
The pricing below uses its own cost tail and charges that debit
once.

| Level | Mean slots upper | Mean blocks upper | Pairwise | 8-wise | Independent | Walk |
|---:|---:|---:|---:|---:|---:|---:|
| 1,000,000 | 196.614 | 146.261 | 300 | 182 | 178 | 178 |
| 5,000,000 | 39.365 | 39.365 | 224 | 64 | 62 | 62 |
| 32,000,000 | 6.173 | 6.173 | 83 | 17 | 16 | 16 |
| 52,000,000 | 4.098 | 4.098 | 67 | 13 | 13 | 13 |
| 71,978,272 | 3.465 | 3.465 | 61 | 11 | 11 | 11 |

## Calendar and checks

Keep the [staged price models](prime_norm_window_sampler_stages.md),
three proofs, one independent replay, 300 blocks, target level
72,000,000 and the conservative .0001 arithmetic debit. The
remaining budget is 7,494,679.88 seconds. For comparison hold
the 120 input seconds and .25 seconds per transition fixed.
An implementation with independent starts would need to supply
16,425,000,000 random bytes in the allocated input time, or charge
the excess. The replay accepts alternate input and transition
costs. For pairwise or higher independence the variance inflation
factor is one. Computing discovery probability additionally needs
a stopping-law argument. The limited-independence rows assume
that its extra loss is at most .001. Pairwise independence by
itself justifies only the load calculation here.

For each stage \(j\) use exit mass \(f(h_{j-1})-f(h_j)\), taking
the second term as zero at the last stage. Weight the cumulative
cost and its square by these masses. Telescoping recovers the
two upper moments used in the earlier calculation. The walk
keeps its original spectral charge. Floors are rounded down.

| Plan | Expected calls upper | Expected variable units upper | Chosen price | Expected seconds upper |
|---|---:|---:|---:|---:|
| Restart | 16,384,201 | 112.703 | 50,000 | 5,798,975 |
| Incremental | 32,457,719 | 43.720 | 120,000 | 5,570,884 |

| Plan | Starts | Net at chosen price | Largest passing integer price | Net there | Net one second higher |
|---|---|---:|---:|---:|---:|
| Restart | Walk or independent | .54890526 | 56,044 | .50001422 | .49999747 |
| Restart | Limited with .001 debit | .54790526 | 55,984 | .50000978 | .49999335 |
| Incremental | Walk or independent | .54784682 | 136,590 | .50000505 | .49999936 |
| Incremental | Limited with .001 debit | .54684682 | 136,413 | .50000301 | .49999742 |

The [replay](prime_norm_window_sampler_occupancy.py) checked
96 conditional laws on complete and clipped affine intervals,
36 one-prime counts including zero slopes, and 108 exact
factorial moments for a 16-state dependent walk. Physical
thresholds use 180-bit intervals. Two low-priority offline M4
runs used 1.15 CPU seconds, 1.20 summed wall seconds and
73,678,848 bytes peak RSS. A scalar probe used .06 CPU and
.08 wall seconds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_occupancy.py
~~~
