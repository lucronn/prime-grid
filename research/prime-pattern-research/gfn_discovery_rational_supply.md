# How many grid bases can a rational formula supply?

## Protocol before the parent checks · December 21, 2026

Even when it gives no [factorization identity](gfn_discovery_dihedral.md#result-for-the-production-grids),
a reusable degree-five rational map might give many bases with
a better prime rate. Count its **distinct actual values** before
transferring any local density calculation to the short grid.
Use arbitrary rational arguments including infinity, no height
restriction on those arguments, and an arbitrary degree-d
rational function \(A/C\) of integral coefficient height at
most \(2^{159}\). Count all outputs \(B=16y,\ 3\nmid y\)
on the [physical strip](gfn_shift_four.md#inventory-and-the-shared-calculation)
\[
      52097788600\le y\le56583591575 .
\]
Ignore every sieve and product restriction beyond this. Compare
with the current 1,562,267 and 1,578,064 primary budgets and
the full 3,600,000 selected inventory. Allow any overlaps
between formulas, charging a repeated output once. No assumption
of equidistribution, prime density or random input.

Use a determinant at \(N=d(m+1)\) distinct outputs, with columns
\(y^j u^i v^{d-1-i}\) for input \([u:v]\) and \(0\le j\le m\).
Preliminary independent estimates at d = 5 using a 201-bit
input height gave fewer than 195,000 ignoring bad primes,
53,740 using universal factorial divisibility, and 21,160
using the full p-adic tree. Test the last method with
\(2^{200}\) as input bound, the grid restriction at three
and the exact rounded Hadamard resultant budget for each d.
Predict fewer than 25,000 for d = 5 and below one primary
quota at degrees 3, 4, 6 and 8. Try degrees 10, 12, 16,
24 and 32 as stress tests on the height losses. A sufficient
height inequality at any N is a certificate. Claim no sharp
minimum. Verify all numerical certificates with interval
arithmetic after any floating-point selection of the threshold.

* Derive the exact determinant factorization and p-adic
  content inequalities. Test the coefficient identity on
  coprime and singular pairs at degrees two through five,
  m = 1, 2, 3. Verify matrix evaluation, including negative
  coordinates, rational arguments and infinity. Try examples
  with nonintegral generic root depths, repeated common
  factors, a chain of blowups and separate branches. Require
  counterexamples to simply ignoring the determinant loss
  at bad primes.
* On all odd primes through 13 check the tree budget,
  content along input paths and determinant valuation versus
  the proposed bounds. Check the local convex inequalities
  on exhaustive small tuples and compare to a second proof
  or independent implementation. Recheck the driver on
  separate degrees six and eight. Use only small exact
  instances and formulas, one low-priority offline thread.
  Preserve failed bounds. Require numerical agreement with
  the independent calculation on at least the quintic result.
  Include the supply needed to affect cost under the existing
  screened rate and a separate bound conditional on a proposed
  map premium. Keep all charges including discovery, proof
  and independent replay. No target powers or new labels.

## Follow-up protocol on choosing the maps after screening

The deterministic certificates at degrees 2, 3, 4, 5, 6 and 8
passed, including a separate paired-input argument for degree two.
The [single-map large sieve](gfn_discovery_rational_panel.md#one-arbitrary-rational-quadratic-map)
does not decide coverage by two quadratic maps. Test whether
choosing **both** maps adaptively after seeing the entire screen
could be enough for half odds under the existing marginal floors.
Count every coefficient array of height through \(2^{159}\).
Condition on the archived sign estimates and 46-bit population.
Use the 46-bit-to-final Doob martingale of each fixed list with
the sharper telescoping term \(1-(\mu/t)^2\), where t is the
list size and \(\mu\) its mean survivor count. Use .586108 as
a per-row upper probability. Spend \(10^{-12}\) upper-tail risk
per degree, simultaneously over all maps of that degree. Report
how many maps are necessary to span each quota, before and after
screening. Check the full degree-five calculation independently.

Use [exact-floor thinning](gfn_discovery_oracle_cap.md#from-individual-survival-to-an-upper-success-probability)
for the guarantee question. Give the selector free choices,
arbitrary timing, all signs, all higher screen outcomes and
binary miss feedback. Count successful hits even before proof
costs. Predict two quadratics below 49% gross, one quintic
below 1%. Derive the extra marginal multiplier still needed
for 50% with and without the conditional replacement bound.
Test the telescoping and selection logic on exhaustive small
dependent systems. Require a failure of omitting the simultaneous
allowance. Charge all production costs for any proposed change.

## Extension protocol for arbitrary compressed lists

The two-map simultaneous bound gave .473811 gross nominal.
A pilot using the same martingale with a relative entropy
inequality gave at least 71,946 bits of dependence on the higher
screen for any adaptive 2,220,000-row cover to reach half under
the [joint oracle assumptions](gfn_discovery_oracle_cap.md#matched-score-limits).
Two height-bounded quadratics together specify fewer than 1,932
bits. Test whether exposing a product of row factors gets beyond
90,000 bits. Compare to the optimized variance inequality at both
densities. Require an independent calculation and direct dependent
controls. Invert for the smallest cover left open by the two
bounds at zero and 1,932 bits.

Use upper survival mean \(M=.60061819\,T p+24045(1-p)\) for
capacity T above 430,000, with p the exponential of minus half
the three archived lower late masses. Fix the exponential tilt
at the independent Bernoulli value for the product argument.
Charge pair excess and all omitted triple terms across primes
using the first twelve odd primes as a wheel. Give the adaptive
selector all screen observations even at omitted rows. Measure
information about the random higher columns in the **selected
cover**. This differs from information about hidden primality
labels. Keep private randomization, binary miss feedback and
arbitrary labels of unresolved rows outside the campaign.

## Deterministic supply on the strip

A single quintic formula supplies at most **20,089** distinct
bases before any expensive screen. A quadratic supplies at most
**1,110,000**. Each bound holds for every formula in its class
and every choice of rational arguments. Count a repeated value
only once when pricing tests. This is a supply result. A small
image could still contain an unusually high proportion of primes.

Write \(A,C\) as relatively prime binary d-forms, dividing out
any common integer content. For \(B=16y\) in the strip, the
coefficients of \(A-16yC\) have absolute values below \(2^{200}\).
The rational root theorem gives the same height bound for every
primitive root \([u:v]\). Remove any factors U and V first,
counting zero and infinity directly. The equation cannot vanish
identically.

### A nonzero integer determinant

Choose \(N=d(m+1)\) distinct projective input points giving
admissible outputs. Now allow the y values to repeat. Take the
determinant \(\Delta\) from the protocol and write \(D=16C\).
Multiplying row i by \(D_i^m\) gives evaluation on the forms
\[
 A^j D^{m-j} U^k V^{d-1-k},\qquad
 0\le j\le m,\quad 0\le k<d .
\]
Their degree is \(N-1\). The absolute coefficient determinant is
\(|\operatorname{Res}(A,D)|^{m(m+1)/2}\). To see this, first
dehomogenize with generic D having leading coefficient l and d
distinct finite roots. All blocks except the last are D times
the preceding basis at \(m-1\). The change to the basis of
multiples of D and remainders of degrees below d costs
\(|l|^{dm}\) by triangular division. The remaining quotient
map is multiplication by \(A^m\) modulo D. Evaluation at the
roots gives determinant \(\prod_{D(a)=0} A(a)^m\).
Together the step costs \(|\operatorname{Res}(A,D)|^m\).
Start with determinant one at \(m=0\). The identity up to
fixed sign is polynomial and extends to every specialization.
The projective Vandermonde determinant now gives
\[
 |\Delta|=\frac{|\operatorname{Res}(A,D)|^{\binom{m+1}2}
          \prod_{i<j}|u_i v_j-u_j v_i|}
          {\prod_i |D_i|^m}>0.
\]

For each k, replace \(y^j\) by the corresponding monic
Chebyshev polynomial on the strip, a triangular change of
determinant one. Its sup norm for \(j\ge1\) is \(2(W/4)^j\)
at width \(W=4485802975\). Hadamard on columns gives
\[
 \log_2|\Delta|\le
 N(\tfrac12\log_2N+200(d-1))+dm+
 d\binom{m+1}2\log_2(W/4).
\]

### Two simultaneous lower bounds at a prime

Let \(F(n,b)=b\binom q2+rq\) for \(n=bq+r,\ 0\le r<b\).
This is the minimum within-box pair count, by balancing.
For a prime p set
\[
 f(n)=\sum_{j\ge1}F(n,p^j),\qquad
 G(n)=\sum_{j\ge0}F(n,(p+1)p^j).
\]
Expanding by the d blocks of constant k gives a sum of
products of d Vandermondes on \(m+1\) integral y values,
with integral multipliers. Zero terms do no harm. Counting
equal residues at each prime power gives
\[
 v_p(\Delta)\ge b_p=d\sum_{j\ge0} F(m+1,c_p p^j),\qquad
 c_3=2,\qquad c_p=p\ \ (p\ne3).
\]
Here all physical y are units at three. Use this bound alone
at two to absorb the rescaling of C.

At odd p let \(r_p=v_p\operatorname{Res}(A,C)\).
The second bound keeps the projective input separation even
at primes of bad reduction. Use the tree of rational projective
residue classes, branching first into \(p+1\) classes and then
into p at each step. For a nonroot node T let \(e_T\) be the
increase in common p-adic coefficient content of A and C on
its disk over the parent, in valuation units. Use \(x=a+pX\)
in finite charts and \(v/u=pX\) for the first infinity chart.
Divide out the parent's content at each step. Put \(e_0=d\)
at the root as a mass convention, with actual content zero.
Then
\[
 \sum_{T\text{ child of }v} e_T\le e_v,\qquad
 \sum_{T\ne0} e_T^2\le r_p,\qquad
 v_p(C_i)=\sum_{T\ni i,\ T\ne0}e_T .
\]

Here is a proof of the two budget inequalities. Give independent
indeterminates s and t the Gauss valuation over \(\mathbb Q_p\),
and work in a valued algebraic closure. The form \(A+sC\)
has coefficient norm one. After any rational chart substitution
its content valuation is the minimum for A and C, by genericity.
The same holds for \(A+tC\). Factor each form into d linear
forms normalized to coefficient norm one and a scalar of norm
one. On a disk of depth h centered at a primitive point x, a
factor for normalized root z contributes
\(\min(h,v_p(x\wedge z))\) to the valuation of the restricted
coefficient norm. This follows by substitution in the unit
chart, also when the other coordinate of z is a unit instead.
Multiplicativity of the Gauss norm adds these contributions.
For fractional depth use a scale of valuation h at rational h
and extend by continuity.

Consequently the slope along a unit edge is the number of
roots in its disk at that depth, the same almost everywhere
for s and t. The integral of that count is \(e_T\), an integer
by the endpoint contents. Counts decrease along each edge and
the child disks are disjoint inside the parent. Roots in
nonrational directions can be lost. This gives the first
inequality. Cauchy–Schwarz on each unit edge bounds \(e_T^2\)
by the integral of the product of the two root counts. Each
ordered root pair contributes at most its wedge valuation
over the common path. The sum of pair valuations is
\(v_p\operatorname{Res}(A+sC,A+tC)=r_p\), since \(t-s\) is
a unit. This proves the second inequality and finiteness of
positive edges. Finally, as disks shrink to a rational input,
their coefficient valuation tends to the minimum of the two
evaluation valuations. Since \(A_i=16y_i C_i\) and \(y_i\)
is integral, that minimum is \(v_p(C_i)\).

### Balancing the signed counts

Let \(n_T\) be the input count in T and \(z_T=n_T-me_T\).
The Vandermonde contribution is \(\sum_T\binom{n_T}2\)
over nonroot nodes. Using the square budget in the exact
determinant formula and expanding gives
\[
 v_p(\Delta)\ge\sum_{T\ne0}
   \left[\binom{z_T}2+m\binom{e_T}2\right].
\]
Use \(z(z-1)/2\) even for negative z. At the parent end of
an edge write z and at the child end \(1-z\). Exactly one
end has a positive integer a, and \(\binom z2=\binom a2\).
Write \(w_v=e_v-\sum_{T\text{ child of }v}e_T\).
The incident integers sum to \(M_0=d+mw_0\) at the root
and \(M_v=1+mw_v\) elsewhere.

Put \(h(n)=\binom n2+f(n)\) on nonnegative integers.
It is discretely convex. Let \(B_k(n)\) minimize the sum
of h over k boxes. Balancing at every level gives \(B_p=f\)
and \(B_{p+1}=G\), since recursively balancing the children
of balanced boxes still gives sizes differing by at most one.
At a vertex let the positive ends there be \(b_i\), and let
the other incident integers be \(1-a_j\). With k positive
ends, \(\sum_i b_i=M_v+\sum_j(a_j-1)\), and \(M_v\ge1\).
If there is any such j then \(1\le k\le p\). Convexity gives
\[
 \sum_i h(b_i)\ge B_k(M_v)+\sum_j[B_k(a_j)-B_k(1)]
       \ge G(M_v)+\sum_j f(a_j).
\]
Indeed increments of length \(a_j-1\) cost at least their
cost starting at one. Without any j use \(k\le p+1\) directly.
Summing cancels the f terms on opposite ends. All terms past
a finite depth vanish since separated inputs give only zeros
and ones there.

For \(t=d-w_0=\sum_{\text{first level}}e_T\) we have
\(t\le\min(d,r_p)\) and \(\sum_{v\ne0}w_v=t\). Convexity
and \(G(1)=0\) give \(G(1+mw)\ge wG(1+m)\). Discarding
the extra nonnegative edge terms gives the second bound
\[
             v_p(\Delta)\ge G(N-mt)+tG(m+1).
\]

### Numerical certificates

Hadamard on the Sylvester matrix gives the odd-prime budget
\(\sum r_p\log_2 p\le B_d=318d+\lceil d\log_2(d+1)\rceil\).
For any nonnegative penalty \(\lambda\), a lower bound on
\(\log_2|\Delta|\) is
\[
 b_2-\lambda B_d+\sum_{3\le p\le N}
 \min_{0\le t\le d}
 \left[\max\{b_p,G(N-mt)+tG(m+1)\}+\lambda t\right]\log_2p ,
\]
where the sum is over odd primes and t is integral. Evaluate
at the actual t at each prime to see why the penalty is safe.
A positive lower-minus-upper margin contradicts the existence
of N inputs. The [160-bit driver](gfn_discovery_rational_supply.py)
certified these points, showing margins in bits rounded for display.

| d | N | Penalty | Margin | Penalty at N−d | Margin there | Distinct outputs at most |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 2,220,000 | 2,632,676,946 | 36,828,608,960 | | | 1,110,000 |
| 3 | 158,844 | 11,680,900 | 81,943 | 11,680,460 | −262,516 | 158,843 |
| 4 | 43,016 | 722,695 | 88,428 | 722,562 | −37,821 | 43,015 |
| 5 | 20,090 | 134,417 | 70,877 | 134,352 | −5,279 | 20,089 |
| 6 | 12,480 | 44,584 | 53,266 | 44,540 | −6,334 | 12,479 |
| 8 | 7,440 | 12,347 | 38,943 | 12,318 | −14,381 | 7,439 |

Each attained value of a rational quadratic has two distinct
rational preimages apart from at most two branch values. The
height proof covers both. Hence \(2s-2\le2,219,999\) for s
distinct outputs. The independent large sieve gave 1,147,756.
At degrees 10, 12, 16, 24 and 32, \(N=12000\) with
\(\lambda=\lfloor N^2/(500d)\rfloor\) gave margins exceeding
95 million bits in each case. The failed neighboring points
only test their stated penalties.

An independent fixed-point calculation used binary rescaling
and 14 terms of the atanh series at degrees three to eight
in the table. The intervals had widths below 1.63 bits and
confirmed every displayed sign. For degree two the independent
calculation rounded each prime down to its leading eleven bits,
took integer logarithms via 1,024th powers, and retained only
\(G(N)\) above 1,500 where \(G(N)\le\lambda\).
Even with those losses its margin exceeded 33,257,407,950 bits.

## Choosing a formula after the screen

The columns of this table give **lower bounds** on the size
of a dictionary. The raw columns divide the two paid quotas
and 3.6 million inventory by the physical ceiling and round
up. The last columns use an upper count of survivors per map
under the archived model. Overlap between images only costs
coverage. The last column concerns gross success.

| d | Raw nominal / .99 / inventory | Final ceiling per map | Maps for paid quotas | Maps for half odds |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 2 / 2 / 4 | 673,293 | 3 / 3 | 3 / 3 |
| 3 | 10 / 10 / 23 | 102,956 | 16 / 16 | 15 / 15 |
| 4 | 37 / 37 / 84 | 30,926 | 51 / 52 | 48 / 48 |
| 5 | 78 / 79 / 180 | 16,043 | 98 / 99 | 91 / 92 |
| 6 | 126 / 127 / 289 | 10,942 | 143 / 145 | 133 / 135 |
| 8 | 211 / 213 / 484 | 7,439 | 211 / 213 | 196 / 198 |

Condition on the 46-bit census and the archived sign and
mass inequalities, then expose independent higher columns
through \(k<13\cdot2^{56}\). For any fixed map take its
\(t\le T\) surviving rows at 46 bits, with T the deterministic
bound above. The [worst-row calculation](gfn_discovery_survival.md#a-worst-row-drawn-before-the-sample)
gives a final mean \(\mu\le .586108t\). For the count martingale
use the [neighbor bound](gfn_progression_holdout.md#joint-count-width-and-recovery-budget)
with \(K=2^{22}\). At a prime \(q=1+2^{24}k\), a compatible
live row has strike probability \(1/k\). Its increment is
bounded above by \(1/k\) times its future survival probability.
The positive off-diagonal contribution is at most
\(34912/(K-1)\) times the diagonal. Retaining the initial square
in the telescoping bound gives, for fixed row probabilities
\(s_i\) of final survival,
\[
 c=t/K,\qquad V\le
 \tfrac12(1+34912/(K-1))\sum_i(1-s_i^2)
 \le .505(t-\mu^2/t).
\]
Indeed \(v^2p(1-p)\le(v^2-v^2(1-p)^2)/2\) for each compatible
gate of probability p and subsequent survival v. Extending this
sum to every gate of a row is valid pathwise even after a strike.

Each of \(2(d+1)\) coefficients takes fewer than \(2^{161}\)
values. Set \(L=322(d+1)\log2+12\log10\) and \(z=cL/3\).
Freedman's upper bound \(\mu+z+\sqrt{z^2+2VL}\) has overflow
probability at most \(e^{-L}\). First increase t to T at
fixed \(u=\mu/t\). At T this expression with the displayed
variance upper bound increases through \(u=.586108\), since
\(1.01Lu^2<T(1-u^2)\) there. Floor the endpoint and cap by T.
The empty case is automatic. Union over coefficient arrays
spends \(10^{-12}\) per degree for **all** maps, permitting
adaptive choices. Combining degrees requires adding their tails.

For the [exact-floor law](gfn_discovery_oracle_cap.md#from-individual-survival-to-an-upper-success-probability)
let
\[
 a=\frac{1.781072417990198\cdot79\rho}{333192839-999742}
     \exp(.101087296434+.008053088075+.00932001100056+10^{-12}).
\]
Under this admissible choice of the unknown prime rates every
conditional marginal is at most a. Give the selector the whole
screen, all signs and binary feedback. On the synthetic path
where every test misses, let the union contain at most j final
survivors. Any actual hit must occur in that list. The
[remaining-column replacement](gfn_wave_final.md#conditioning-on-the-final-screen)
gives the gross upper probability
\[
 1-(1-a)^j+10^{-12}+256/(2^{55}-1).
\]
The first open j are 1,453,653 / 1,468,336. These give the last
column of the table. One quintic gives at most .762063% /
.754471%. Two quadratic maps give at most 47.381085% /
47.042134%. The [information argument](gfn_discovery_rational_information.md)
improves the latter to **46.192707% / 45.858195%**.

As a sensitivity, if each quintic-covered row were allowed a
common multiplier on the nominal a, even the union bound needs
at least 65.3611× to allow half odds. Retaining the replacement
error and the same screening law needs at least 90.6078×.
Actual calibrated rates above the floors could change these
comparisons. The [complete-period calculations](gfn_discovery_rational_density.md)
use different sampling assumptions and do not supply such a
multiplier for the physical grid.

## Controls and costs

At degrees two through five the seeded tests checked 96
coefficient determinants including five singular pairs, 300
input determinants and 348 positive content edges, 43 with
content increase above one. Degrees six and eight gave 48
identities with three singular pairs, 150 determinants and 264
edges, 31 thick. Each evaluation checked the resultant identity,
content paths and local bounds at its test prime. Across the
two suites 42 and 26 evaluations violated the tempting
good-reduction bound \(G(N)\) alone. For example take
\(y=t(t-1)/3,\ d=2,\ m=2,\ t=3j+(j\bmod2)\) for
\(-4\le j\le1\). The input change \([u:v]=[t+1:t]\)
includes infinity. At three the determinant valuation is zero
against two for that naive bound. This local example has no
unit restriction. The driver applies the stronger three-adic
factorial term only when all outputs are units there.

All 34,617 signed incident tuples with source at least one
passed the convex step. The two-column toy systems covered
3,375 paths, including coincident strikes in the first column,
and checked the telescoping variance and positive increments.
For a fixed 16-set of 32 independent fair rows, exceeding 14
survivors has chance \(17/2^{16}<e^{-3}\). Picking that set
after screening gives \(3013746563/2^{32}>e^{-3}\). The
simultaneous allowance matters.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_rational_supply.py
~~~

Final run .71 CPU / .71 elapsed seconds on one low-priority
M4 thread, peak 45,268,992 bytes. The initial polynomial shift
operator was unsupported and failed before the first observation.
Multiplication by the corresponding monomial fixed it. With
that start and the two earlier successful runs, 2.31 CPU /
2.38 summed elapsed seconds, peak 46,448,640 bytes. Independent
determinant, large sieve and simultaneous checks used 2.49 CPU /
2.65 elapsed seconds, peak 35,586,048 bytes. No GPU, cloud, new
labels or target powers.

The [conditional 50% budgets](gfn_discovery_survival.md#joint-support-and-revised-50-price)
remain 112,524.691365 / 113,642.000729 T4-years including
generation, screening, transfers, tests, retries, recovery,
deterministic proof, independent replay and audit. No change
to the test order or candidate exclusions. Savings 0%, 1×.
