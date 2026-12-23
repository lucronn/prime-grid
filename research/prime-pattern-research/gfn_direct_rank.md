# What a direct GFN ranking has to achieve

## Scope · December 21, 2026

The [one-bit study](gfn_noisy_classes.md) assumed conditional
independence of errors across residue classes. This calculation
lets a predictor rank the entire [40-bit inventory](gfn_class_screen.md)
of 5,197,025 shift-eight products, with arbitrary correlations.
It also resolves the price of selecting across classes, including
the zero class. The [sign-ranking experiment](gfn_sign_ranking.md)
used this 15-position objective on smaller panels. The separate
[symmetric family](gfn_symmetric_grid.md) has a different proof
and cost structure.

## A feasible execution order

In the reduced one-year sensitivity keep the [independent
windowed confirmation](gfn_window_replay.md), 10,800 s for
setup, sorting and extra screening, and the rule to stop on
dispute or quarantine. Select up to 15 distinct survivors
before the first power. Hold one with maximum \(a=v_2(D)\)
for last. A successful early path pays at most 14 primaries
at their largest possible price and a replay at a=0.
A last-position winner has replay tariff G(m) for m the
maximum valuation. A complete miss costs less than this
last bound. Reordering preserves the set hit event. The
conditional first-prime inconclusive allowance must cover
the chosen order.

For 15 primaries, cap retries at 49. Under the [incident
laws](gfn_clipped_pool.py) the larger conditional probability
of an incident is at most \(p=1-e^{-.00622298}\), between
.006203 and .006204 by the alternating quadratic and cubic
bounds. Coupling each attempt to a separate independent
uniform and padding unused attempts bounds the chance of
running out of retries by
\[
 \Pr(\operatorname{Bin}(318\cdot15+49,.006204)\ge50).
\]
The first term is .000198673924 rounded up, with successive
ratios at most .583756449. The geometric bound is below
.000477303. With 48 retries the first three omitted terms
at .006203 already exceed .00064350 in the dominating
model. Overloads and eight consecutive incidents cost at most
\(4819[\max(.00622298^3/6,.000169825^2/2)+.006204^8]\)
below .000193554. Both fit their .0005 suballowances.

Per initial power charge \(1856849.260236305+
1380.263086134126444544a-.005390360982187437g\)
seconds where g is a lower bound on the input bit savings.
Using \(H=3536515888,\ L=2^{23}\) gives
\[
 \lfloor L\log_2 H\rfloor-\lfloor L\log_2 D\rfloor
 \ge\lfloor (H-D)/300\rfloor
\]
by integrating \(1/(D\log 2)\), since \(300L>.7H\).
Use this bound on the 89 multiples of \(2^{21}\) coprime
to three in the closed strip. At each possible m include
the multiples with valuation at most m and 15 dummy prices
at \(\min(20,m)\) with zero width saving. Every omitted
valuation is covered. Take the 15 largest charges and add
G(m) and all retries. This relaxation can overprice any
one selection. The SHA-256 of the ascending 89 values as
little-endian uint32 is
~~~text
5285c27e101e1dbcf6c797d997c4531cf891848834aa08130299c4df948a9b6d
~~~

The largest upper bound occurs at m=23, with sum of
valuations 336 and guaranteed saving 2,853,051 bits.
Its price is 31,503,711.98 s versus 29,964,887.63 s for
the early path. The residual is **53,888.02 s**, about
10.37 ms per input if it were all available to a ranker.
With the former 53 retries the same argument leaves
6,992.70 s. Tightening the tail saves 46,895.32 s,
.14863% or 1.00149× at the previous upper bill.
This is an execution allowance for a hypothetical scorer.
It assumes the earlier protected tariffs and funds only
one winner. The full discovery campaign reserves much more
for recovery, verification and audit.

## Exact validation by a marked prime

For any panel distribution let M count its primes,
\(\lambda=E M>0,\ U=\Pr(M>0)\). Fix the ranking, screening
and randomized tie rules. For adaptive testing with binary
feedback use the all-miss path with precommitted random
coins. Uniformly mark an index J, then condition on J
being prime. Under this conditioning panels are weighted
in proportion to M. Let W mean that J is the **first**
prime on the actual funded list. Summing over J counts
exactly one success on any hit, so
\[
 \Pr(\mathrm{hit})=\lambda\Pr(W\mid J\ \mathrm{prime}).
\]
This uses no independence of scores or labels. A marked
case needs at most the fourteen earlier verdicts. Choosing
a random prime on a uniformly sampled occupied panel gives
different weights. For marked recall \(\rho\), the chance
that J is selected regardless of earlier hits, the expected
number of selected primes is \(\lambda\rho\). The union
bound and the number of missed primes give
\[
 U-\lambda(1-\rho)\le\Pr(\mathrm{hit})\le\lambda\rho .
\]

Use the earlier independent **prior** for numerical values
of \(\lambda,U\), with
\(p=1.781072417990198\cdot32\cdot6413294r/(332192807\cdot5197025)\),
\(r=1,.99\). At gross target .504091771761, including both
execution allowances and fixed-witness risk, the thresholds
are as follows.

| Density | Expected primes | Occupied | First-mark probability required | Sufficient marked recall |
| --- | ---: | ---: | ---: | ---: |
| Nominal | 1.100329 | .667238 | .458128 | .851729 |
| 99% | 1.089326 | .663557 | .462756 | .853611 |

With independent representative marked panels and zero failures,
the one-sided 95% lower limit is \(.05^{1/n}\). Four perfect
first marks or nineteen perfect recall cases would pass the
respective limits. At the previous oracle's gross .50942 at
99% density, a four-case test passes with probability only
\((.50942/1.089326)^4\approx.048\). No representative
physical marked-prime panels are available. Unresolved
inputs cannot substitute for negatives.

## Rank errors and extra screening

On an occupied panel let R count raw nonprimes before
the first prime and I the number of nonprime-before-prime
pairs. Put both zero on empty panels. Then \(R\le I\).
With raw cap L and 15 funded survivors assume for this
calculation that each nonprime survives the extra screen
independently even given all labels and the ranking, with
\(\tau=(t-p)/(1-p)\). A prime always survives. The chance
to find it given \(R=d\) is
\[
 b_d={\bf1}_{d<L}\Pr(\operatorname{Bin}(d,\tau)<15).
\]
Thus for \(c=\max\{1/L,\max_{0<d<L}(1-b_d)/d\}\),
\[
 \Pr(\mathrm{hit})\ge U-cE R\ge U-cE I .
\]
The pointwise loss coefficient is attained at the worst d.
All d beyond 31 have ratio at most 1/32, so the finite
calculation suffices even without a cap. At the 46-bit
product \(t=.869381314136\) the maximum occurs at 20,
\(c=.04811302714\) approximately. Every cap at least 21
preserves that linear guarantee. A cap of 32 loses at most
\(U\Pr(\operatorname{Bin}(32,\tau)<15)<6.10\cdot10^{-9}\)
in gross probability against unlimited screening. Directly
extrapolating the synthetic per-base control gives 8.55 M4
seconds for 32, conditional on similar throughput.

| Density | Sufficient mean R given occupancy, no extension | With 46-bit screen | Sufficient pooled AUC error at 46 bits |
| --- | ---: | ---: | ---: |
| Nominal | 3.66765 | 5.08200 | 5.92978e−7 |
| 99% | 3.60478 | 4.99487 | 5.85450e−7 |

Pooled AUC error weights by all opposite-label pairs and is
\(E I/[n(n-1)p(1-p)]\) under the independent prior. It is
only a sufficient diagnostic. For six inputs, primes at ranks
(3,4) and (2,5) both give four inversions but opposite results
at quota two. A ranker using the same extra sieve information
can violate the conditional independence assumption. Direct
measurements on held-out lists take precedence.

## Reproduction

The [driver](gfn_direct_rank.py) verifies the retry comparison
as rational inequalities and enumerates 3,854 small rank cases,
54,138 full survivor paths. Independent audits reproduced the
pricing envelope, stopping controls and thresholds. The separate
price audit used 6.95 CPU / 7.57 wall seconds including a
sparser actual-census refinement, peak RSS 72,400,896 bytes.
The rank audit used .66 CPU seconds. The combined driver used
.61 CPU / .62 wall seconds at low priority on one M4 thread,
peak RSS 69,353,472 bytes. No new target labels or GPU work.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_direct_rank.py
~~~
