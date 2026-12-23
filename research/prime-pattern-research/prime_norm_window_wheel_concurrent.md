# Simultaneous positive binary norms on the fixed wheel

## Protocol · December 20, 2026

Keep the [one-word sampling law](prime_norm_window_wheel_precision.md),
fixed passing residue, wheel through \(Y=2^{25}\), no extra
strikes and all original charges. A label is one at every
wheel prime from five up. Use the first \(k\) discriminants
in \(-8,-4,-7,-11,-19,-43,-67,-163\). Require a positive
representation count in every ring at the **same** rank.
Compare \(k=1\) with the [original density](prime_norm_window_wheel_caps.md)
and \(2\le k\le8\) with bounds from the geometric mean of
the \(d=2^k\) twisted Dirichlet series. Predict roughly
\((\log X/(3B))^{1/d}/\Gamma(1+1/d)\) hits per prime on
the retained lifts. Account for repeated factors and
dependence, including all powers of 2 in the conductors.
Use the explicit GRH Chebotarev bound on the real cut.
Check both sides of each interval with signed prime sums,
including principal regularization, wheel factors, smoothing
and vertical error.

Test three ordinary-order policies. First use a joint
suffix head plus the original second-site test at a
single rank, with cyclic local checking after inventory.
Next test an immediate stop at the first simultaneous hit,
using conditional independence only across panels.
Allow a global charge for earlier composites paired with
primes and a tangent to the geometric sum of continuation
probabilities. Finally count the actual price of **separate**
lists of one-form heads. Test an intersection by advancing
the lagging head to the leader, charging failed lookups.
Try to rule out transferring the apparent joint saving to
the separate readers for free. Include a direct coordinate
enumeration bound. Compare the original 20 × 268,536
population and \(g=10,\ldots,120\) equal prefixes up to
\(2^{19}\) and \(g l\le2^{23}\), coarse grid in total
length and refinement at useful boundaries. Report the
.50 budget with all proof and replay charges. These
optimize a mathematical inequality without fitted labels.

Use exact small norm forms and independent local factors.
Require all eight signs on unit classes, split and inert
squares, primes and composites. Test dropping the common
rank, counting all tuples, and treating the positive
conditions as independent. Check finite first-hit and
continuation inequalities against enumerated panels and
explicit correlated mixtures. Fail the one-hit proposal
if its net lower bound misses .50. Any speedup must
include obtaining actual replies on the physical inputs.
One low-priority M4 thread and symbolic exponents. No
production labels, training, holdouts, GPU or cloud.

### Separate-list control before replay

For any successful complete inventory using opaque single-form
suffix heads, every sliding window with a hit in each list
requires a returned endpoint inside it. Count all window
starts, using one-form second moments to bound empty windows
and Markov for the bad fraction. Test widths through 180,000
on the winning and original populations. Include first-hit
policies separately since these can leave suffixes unread.
Check the endpoint claim on all small list patterns, including
positive endpoints at the start, exhausted lists, crossing
gaps and adaptive advancement. Allow the reader free arithmetic
and arbitrary jumps when pricing this obstruction.

### An arithmetic reply after the first cut

The first price grid gave 120 inventory calls on two
forms and 11 first-hit calls on seven. Test removing
the certified head altogether. Use a **single scalar**
modulo \(2^{20}\) with coefficient \(2i+1\) at rank
\(i\), weighted by the product of normalized positive
counts. On an odd word propose its integer half rounded
down, otherwise continue. Ignore contamination of a
panel with no prime after charging the old composite
parity debit. Credit only one prime and no other
jointly occupied position in the chosen panel. Charge
ordered mixed pairs in both directions and compare
\(g=10,\ldots,120\) at their longest allowed prefix.
Check parity, both endpoint ranks, cancellation within
the modulus, arbitrary multiple-hit contamination and
the necessity of continuing on even nonzero words.
Report the price of the raw coefficient operation and
the direct search separately. Use the same scalar
whether or not the caller can certify an empty interval.

### Tighter deviation after the scalar replay

The independent check suggested bounding the standard
deviation of conditional panel success by applying
Cauchy to the difference from the conditional prime
mean. Replay the same caps after that change, including
the old just-below threshold. Repeat the signed prime
sum and direction checks. Keep previous results as
controls. Test also the neighboring shorter schedule
when the ordering of caps changes.

## Result

On the fixed wheel the first two positive norms reduce the
mean number of eligible ranks on the original draw from
about 2,219 to at most 41.56. With seven forms, the
intersection rate divided by the prime rate is at most
**1.139120**. These are bounds on one population under
Dirichlet GRH. At seven forms, eleven 20-bit sums and
one guarded proof give a **.50401317** net floor, conditional
on timely exact arithmetic. Obtaining even one sum at the
physical scale remains open.

### Positive counts

Use \(r=166096404,\ X=2^{2r},\ R=2^{r+128}\),
\(V=2^{r+240},\ D=2^{110730965},\ Y=2^{25}\),
\(P=\prod_{5\le p\le Y}p,\ B=P/\varphi(P)\).
Require the particular residue \(0\le c<P\) with
\(X+D(3+18c)=0\bmod P\). On the
[two-band law](prime_norm_window_wheel_twobands.md)
take \(2^{63}<q<2^{64}\) and otherwise keep the rounded
offsets and slope. All labels
\[
 N(y)=X+1+D(3+18(c+Py)),\qquad y=v+a_j+iw
\]
are one modulo \(8P\) and 17 modulo 72. They are
nonsquares, as seen modulo three. This choice of passing
residue matters for the extra odd discriminants.

For each indicated discriminant \(\Delta\) let
\(A_\Delta(n)=(1*\chi_\Delta)(n)\), counting ideals of norm
\(n\). At a split prime to power \(e\) the factor is
\(e+1\), at an inert one it is the indicator that \(e\)
is even. All selected discriminants have class number one.
For instance the reduced primitive forms
\([a,b,c']\) satisfy \(a\le\sqrt{|\Delta|/3}\) and
\(|b|\le a\le c'\). For the odd cases, testing odd \(b\)
up to sign leaves only \(a=1, |b|=1\) since
\(4a\mid b^2+|\Delta|\) is required. The two even cases
have only \(a=1,b=0\). Each ideal therefore has as many
generators as there are units. Counting conjugate pairs
up to units amounts to
\[
 C_\Delta(n)=A_\Delta(n)/2
\]
on the nonsquare labels. Use \(x^2+y^2\) at \(-4\),
\(x^2+2y^2\) at \(-8\), and
\(x^2+xy+(1+|\Delta|)y^2/4\) otherwise.
Divide the full signed counts by eight at \(-4\) and
four elsewhere. All target primes split by reciprocity,
so each \(C_\Delta\) is one there. The first count also
equals the [signed site count](prime_norm_window_thinning.md).

Let \(E\) be the compositum of these quadratic fields,
\(d=2^k,\ \alpha=1/d\). The odd discriminants have
distinct odd ramification primes, and the characters
at \(-8,-4\) are independent modulo eight. Thus the
degree is \(d\) and the character group \(G\) consists
of their products. A hit in all \(k\) lists at once
means precisely that every prime outside the completely
split class has even valuation. It follows that the hit
indicator \(f\) equals its twist by every member of \(G\).
This allows arbitrary repeated powers. A split semiprime
has **two** conjugate pairs per form and \(2^k\) tuples,
despite contributing just one hit.

### A joint density bound on every required interval

Use the [signed occupancy contour](prime_norm_window_wheel_caps.md)
on \(m\ge R/2\) consecutive lifts or lifts of step \(2j\),
\(1\le j<2^{19}\), in \([X,1.57X]\). The progression
modulus \(Q\) is \(18DP\) times the step. Its prime
divisors are exactly the primes through \(Y\), and all
members of \(G\) lift to \(Q\). For each character
\(\xi\bmod Q\), write \(F_\xi\) for the series of
\(f\xi\). The local Euler factors give
\[
 F_\xi(s)=
 \left(\prod_{\chi\in G} L_Q(s,\xi\chi)\right)^\alpha
 \prod_{\substack{p>Y\\p\ {\rm not\ completely\ split}}}
              (1-\xi(p)^2p^{-2s})^{-1/2}.
\]
Indeed a nonsplit prime has half each sign among the
characters. Use the branch from real \(s>1\) by
continuation of the Euler logarithms. Under Dirichlet
GRH the only cuts are at \(\xi\in G\). These \(d\)
series are identical and the progression weights at
the fixed residue are one. On the shifted line
\(\sigma=1/2+2^{-30}\), the extra product is bounded
by \(\sqrt{\zeta(2\sigma)}<2^{15}\). AM–GM followed
by averaging over \(\xi\) gives exactly the earlier
mean absolute \(L_Q\) bound. The normalized vertical
cost is below \(2^{-126+15+45}<2^{-60}\), including
all heights and the principal term. The two smoothed
brackets have relative length errors \(2^{-69}\).

For \(\tau=1-u,\ 0\le u\le10^{-5}\), write
\(A(s)=(s-1)^\alpha F_1(s)\) and \(a_p=1\) at split
primes of \(E\), zero otherwise. Continuation gives
\[
 \log A(\tau)=\alpha\log((\tau-1)\zeta(\tau))
   +\alpha\sum_{p\le Y}\log(1-p^{-\tau})
   +\sum_{p>Y}(a_p-\alpha)p^{-\tau}+\mathcal R.
\]
At one take the regularized limit. The fractional-part
integral puts \((\tau-1)\zeta(\tau)\) in \([\tau,1]\).
The second sum before scaling lies between
\(-\log(3B)-700u\) and \(-\log(3B)\), using the
logarithmic derivative bounded by
\(2Y^{.00001}\log Y(1+\log Y)<700\).
The higher-power remainder costs at most
\(2Y^{-2\delta}/(2\delta)\), where \(\delta=.49999\).
For example at a nonsplit prime the two logarithms
beyond their linear terms cost less than \(2p^{-2\tau}\).

Let \(\rho=d^{-1}\log|\operatorname{disc} E|\).
By conductor–discriminant this is half the sum of the
logs of the absolute discriminants, less \((\log2)/2\)
when both even characters occur. The four 2-parts
in that case are \(1,8,4,8\). The Dedekind zeta
hypothesis follows by Dirichlet factorization. Apply
[Grenié and Molteni, Corollary 1.2](https://arxiv.org/pdf/1709.07609#page=3)
to the identity conjugacy class in \(E\) and to the
rational field. With \(y_0=\log Y\), for \(t\ge Y\)
\[
 \left|\pi_{\rm split}(t)-\alpha\pi(t)\right|\le
  \sqrt t(a\log t+b),\qquad
 a=\frac{1+\alpha}{8\pi},\quad
 b=(1+\alpha)\left(\frac1{4\pi}+\frac6{y_0}\right)
      +\left(\frac1{2\pi}+\frac3{y_0}\right)\rho .
\]
This signed estimate permits continuation of the prime
sum by partial summation, uniformly on compact subsets
of \(\Re s>1/2\). At \(\tau\) the signed sum and the
higher powers together have absolute value at most
\[
 \epsilon=Y^{-\delta}
 \left[(ay_0+b)(1+1/\delta)+a/\delta^2\right]
       +2Y^{-2\delta}/(2\delta)<.0026 .
\]
In particular the error is controlled even at degree 256.
On the rest of the real cut use the small-character
periods at most \(5,496,233,512<2^{33}\) for each
nonprincipal \(L\), by partial summation. The grouped
finite omissions are at most one, since every local
product has just signs. Thus \(A<2^{48}\), absorbed
by \(X^{-.00001}\) even summing all \(d\) cuts.

The smoothed Mellin mass on the short cut changes by
between \(e^{-u}\) and \(e^u\). Integrate the equal jumps
with \(\sin(\pi\alpha)\Gamma(1-\alpha)/\pi=1/\Gamma(\alpha)\).
The factor \(d\) converts this to \(1/\Gamma(1+\alpha)\).
For the upper endpoint the possible factor \(e^u\) can
be replaced by \(1+2^{-70}\) since the support in units
of \(X\) starts at least at \(1-2^{-65}\).
A conservative lower allowance of 705 in the log
covers all short-cut variation. With the vertical,
smoothing and omitted gamma tails the hit rate lies in
\[
 \left[
 \frac{e^{-\epsilon}}{\Gamma(1+\alpha)}
 \left(\frac{3B}{\log X+705}\right)^{1-\alpha}-2^{-59},
 \quad
 \frac{e^\epsilon}{\Gamma(1+\alpha)}
 \left(\frac{3B}{\log X}\right)^{1-\alpha}+2^{-59}
 \right].
\]
Use the [wheel enclosure](prime_norm_window_wheel_conditional.md)
for \(3B/((2r+1)\log2)\). In the replay the log gamma
at \(16+\alpha\) uses Stirling through the negative
cubic term with the next positive term as upper error,
then the recurrence down to \(1+\alpha\).

| Forms | Lower hit rate | Upper hit rate | Upper hits per prime |
|---:|---:|---:|---:|
| 1, new bound | .00041266809 | .00041356671 | 3,085.383 |
| 2 | .000007720998 | .000007736400 | 57.716810 |
| 3 | .000001027843 | .000001030083 | 7.684855 |
| 4 | .000000372007 | .000000372944 | 2.782317 |
| 5 | .000000223281 | .000000223949 | 1.670751 |
| 6 | .000000172850 | .000000173476 | 1.294200 |
| 7 | .000000152029 | .000000152689 | 1.139120 |
| 8 | .000000142537 | .000000143280 | 1.068930 |

For the single-form baseline use its earlier narrower
interval. The two-form lower already exceeds the product
of the two separate upper rates by a factor above 45.
Independence of these tests would badly underprice the
number of hits.

### What an ordered search must actually return

For \(g\) panels of length \(l\), let \(M,K\) be the
conditional mean prime and joint-hit counts per panel
given \(q,v,w\). Use the [one-word moment bounds](prime_norm_window_wheel_ordered.md)
with joint rates \(o_-,o_+\) from the preceding calculation.
Write \(x=lp_-,\ s_p=l d_p,\ s_o=l d_o\). Then
\(EM\ge x,\ EK\le lo_+\), and the RMS deviations from
the two lower rates times length are at most \(s_p,s_o\).
For either orientation, at distinct ranks in one panel,
the upper probability of a hit at one rank and a prime
at the other is
\[
 e_{op}=(1+2^{-91})
        (o_+p_++\delta_1\sqrt{o_+p_+}),\qquad
 \delta_1<3.499\cdot10^{-11}.
\]
This is the same padded slope comparison as on one form.
The reference interval bound uses the later flag and
the Fourier error uses the two different indicator norms.

Use three policies on the same arithmetic.

* For inventory, ask for the first index in a suffix
  with all forms present or certify exhaustion. Use the
  [cyclic pass](prime_norm_window_wheel_anchor.md) after
  collecting all heads, with one 96-bit start. The local
  call only needs to check for two distinct sites in
  the original form, or to certify its singleton.
  Use the [previous cost calculation](prime_norm_window_wheel_precision.md)
  with the joint count mean and variance substituted.
* For direct nomination, stop on the first joint hit,
  charging one suffix call per panel visited. Let \(S\)
  be the conditional probability that a panel's first
  hit is prime, \(B_0\) its conditional chance of any hit.
  We have \(B_0\le K\) and \(0\le S\le M\).
  Every lost prime has an earlier hit, so
  \(E(M-S)\le h=\binom l2 e_{op}\).
* For the scalar policy obtain just the integer
  \[
    W=\sum_{i=0}^{l-1}(2i+1)\prod_{j=1}^k
                 C_{\Delta_j}(N_i)\pmod {2^{20}} .
  \]
  Continue on even and propose \(\lfloor W/2\rfloor\)
  on odd, aborting on an out-of-range proposal. Each
  product uses **one** rank. A composite with odd product
  has odd first count, already globally debited. Thus
  credit a prime alone among the joint hits in the
  first prime-bearing panel. Here \(S\) is the conditional
  probability of that clean singleton, \(B_0\) of any
  prime in a panel. Use \(B_0\le M\) and
  \(h=2\binom l2 e_{op}\), as every missed prime has a
  second hit somewhere else. The preceding panels have
  even words outside the debited event.

Put \(L_g(t)=\sum_{j=0}^{g-1}(1-t)_+^j\), including
the constant one. This is decreasing and convex.
Conditional panel independence gives gross credit
\(E[S L_g(B_0)]\). For \(r_s=\|S-x\|_2\),
\[
 r_s^2=E[(S-x)(M-x)]+E[(x-S)(M-S)]
   \le r_s s_p+xh,\qquad
 r_s\le (s_p+\sqrt{s_p^2+4xh})/2=:r_0.
\]
At \(x>h\), weight the expectation by \(S/ES\).
Use Jensen followed by Cauchy on the covariance with
\(K\) or \(M\). With \((u,s)=(lo_+,s_o)\) for direct
nomination and \((lp_+,s_p)\) for the scalar this gives
\[
        E[S L_g(B_0)]\ge
           (x-h)L_g\left(u+\frac{r_0s}{x-h}\right).
\]
The first replay used \(r_0=\sqrt{s_p^2+2xh}\) directly
from the difference of squares. An independent derivation
reproduced the eight first-hit numbers, the scalar
comparison and the stronger Cauchy estimate. At five
forms direct nomination improved from 80 panels to 76.
Ignoring the common seed failed 18 small mixture checks.

### Calendar thresholds

At the original \(20\times268536\) the inventory cost
at .50 goes from 4,539 to 159, 55, 39, 34, 33, 32, 31
calls as the form count increases from one through eight.
At two forms that is **96.50% fewer replies or 28.55×**
on matched positions. For example, granting the same
one second for every call and all associated overhead,
the full projected cost would move from 11,484,160.26
to 11,479,780.26 seconds, only .03814% saved. The
two-form joint reader could be up to 28.54 times
as expensive per call in the variable part before
losing the matched saving. Actual rates are unknown.

A separate grid used \(g=10,\ldots,120\), target counts
from 79 through 128 multiples of 65,536 rounded down to
equal panels, then a refinement every eight ranks within
one grid step at the winning panel count. Prune at the
unavoidable panel cost. The two-form inventory reaches
120 replies at \(12\times514830\), with .50029660 after
all charges, versus .49654473 at 119. Three and four
forms reach 32 and 22 replies at \(12\times524288\),
with .50090222 and .50689292 respectively. The five
through eight form schedules here use 19, 18, 18, 18.

The direct and scalar grids use
\(l=\min(2^{19},\lfloor2^{23}/g\rfloor)\). The previous
column evaluates the preceding panel count with its own
length. A failed floor rejects only the given certificate.

| Method | Forms | Panels | Length | Net floor | Previous | Seconds / reply |
|---|---:|---:|---:|---:|---:|---:|
| First hit | 5 | 76 | 110,376 | .50005636 | .49999597 | 264,183 |
| First hit | 6 | 13 | 524,288 | .52064859 | .49942966 | 1,544,459 |
| First hit | 7 | 11 | 524,288 | .50310720 | .47396346 | 1,825,270 |
| First hit | 8 | 11 | 524,288 | .51594754 | .48511754 | 1,825,270 |
| Scalar | 3 | 34 | 246,723 | .50247174 | .49731005 | 590,528 |
| Scalar | 4 | 14 | 524,288 | .50973712 | .48809006 | 1,434,141 |
| Scalar | 5 | 12 | 524,288 | .51078350 | .48316927 | 1,673,164 |
| Scalar | 6 | 12 | 524,288 | .52640088 | .49792784 | 1,673,164 |
| Scalar | 7 | 11 | 524,288 | .50401317 | .47298919 | 1,825,270 |
| Scalar | 8 | 11 | 524,288 | .50676914 | .47557271 | 1,825,270 |

At 120 panels two forms with scalar extraction reach
only .303575 to six-place rounding. For first hits four
forms reach .337221 there. The simpler earlier-extra
bound using all ordered cross-panel pairs gives only
.335384 on the original five-form population. For
that comparison use \(o_+-p_-\) in place of \(o_+\)
for the earlier flag, with the analogous lower rate.
Across panels use the product of the upper means plus
the two conditional deviations multiplied together.

All policies pay the original full-slot loss
\(.002002+2^{23}(13404080092/10^{17})2^{-23}
+2^{-59}+2^{-259}\) and a \(10^{-32}\) arithmetic pad.
There are over \(2^{166096620}\) prime lifts per slot
under GRH. Supply counts allow duplicates. At eleven
panels the seed takes 20,794,572 bytes. At most 363
small uniforms fit the failure debit through 120 panels.
Keep 75 reserve days, 9,400 assumed setup seconds,
.0010003 seconds per original slot, one CPU second
and 4,981,829.14 projected T4 seconds for the guarded
base-3 proof and independent base-6 replay. The budget
above shares the remaining 20,077,978.73 seconds over
all input generation, searches, certifications, records,
transfers and decoding, including unsuccessful calls.

### Why a joint suffix costs more work than a list merge

Suppose the only evidence about each list comes from
correct index replies or misses on arbitrary intervals
inside a panel. Require a complete intersection inventory
for every pattern consistent with the transcript. Each
width-\(b\) window with a hit on every list, possibly
at different ranks, must contain a reply endpoint. Count
the first returned position on a hit, the final queried
position on a miss. Otherwise every query covering the
window start must have found an earlier position, since
a search continuing past the start must end inside the
window or find a hit by then. Toggle intersection
membership at the start without affecting any response.
This contradicts completeness and permits adaptive calls.

For each list use its single-form rate bounds \(a_j,u_j\)
and pair bound \(e_j\). With \(v_j=bu_j+b(b-1)(e_j-a_j^2)\),
Cantelli and a union bound put the bad-window probability
at most \(D_b=\sum_j v_j/(v_j+b^2a_j^2)\). Each query
covers at most \(b\) window starts with its endpoint.
Thus for \(H=g(l+1-b)\) windows and \(c b<H\), success
is at most \(D_b/(1-cb/H)\) by Markov. At \(12\times514830\)
with two forms, \(b=15487\) and 175 calls give at most
.499862, even with free jumps. Hence **at least 176**
single-list replies are needed by this interface at .50,
versus the conditional 120 joint and local calls. At
\(12\times524288\) the three- and four-form lower counts
are 110 and 77. This obstruction is specific to certified
complete inventories using opaque single-list replies.
A direct sum or early stop has different requirements.

### Checks and unresolved cost

The [replay](prime_norm_window_wheel_concurrent.py) matched
14,112 signed counts after unit normalization, including
54 split and 74 inert prime squares. CRT gave all 256
sign patterns. Dropping rank alignment failed 259 times.
It checked 4,096 three-list patterns, 193,992 forced
reply endpoints, 42,492 earlier endpoints, 594 mixture
tests, both address limits, eight cancellations and 19
contaminated words. The independent audit additionally
checked 915 mixtures and 289,142 finite replies.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_concurrent.py
~~~

Three M4 runs used .73 CPU and .77 summed wall seconds,
peak 22,183,936 bytes. Independent contour work and
audit used another .83 CPU, 1.44 summed wall seconds,
peak 30,900,224 bytes. No production samples or external
compute. A literal coordinate sweep of just the first
form still visits over \(2^{166096400}\) positions.
Multiplying interval totals would include cross-rank
tuples and cannot supply this arithmetic. Computing an
individual score by scanning divisors likewise remains
infeasible. The [direct calendar](prime_norm_window_reciprocal.md)
remains about 138,222 years on a T4 with a concurrent
M4 thread at .50.
