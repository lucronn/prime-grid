# Odd multipliers and the 2-part of the local order

## Protocol · December 21, 2026

Extend the [earlier-power panel](gfn_sibling_density.md)
for \(N=B^{2^{22}}+1\) to every positive odd
multiplier m. At every eligible q past the
common screen, allow every earlier test
\(B^{m2^i}=\pm1\bmod q,\ 0\le i<22\).
As a second panel also reveal every positive
test of \(B^{m2^i}=-1\) at \(i>22\), and whether
B is zero. Exclude the target level in both.
Give both procedures zero feature cost in
the theoretical comparison. Compare with
direct local screening at the same q.

* Derive sufficient statistics for estimating
  local survival. Check full panels on complete
  small fields, including zero, odd order,
  k a power of two and mixed odd parts of k.
  Test whether exact order information inside
  the target sector would recover a direct
  screen. Compare cheap character tests to
  both panels. Exhibit a counterexample if
  pooling all higher and lower levels as a
  single earlier-level event gives wrong odds.
* Use precisely the independent local model and
  full-panel posterior caveat of the earlier
  study. Screen depths 32, 40, 61 and 70 are
  separate comparisons. For both panels bound
  the expected mean of the best 12 and best
  1,866,438 out of at most 6,038,901 normalized
  scores. Charge the actual prime band through
  40 and an infinite tail covering every larger
  k. Prove convergence even when the odd part
  of k stays small. Choose moment orders among
  the nearest integers to powers of two with
  quarter-bit steps from 2 to \(2^{40}\).
  Validate the selected bounds by directed
  arithmetic and independent review.
* At each depth ask if .5% lift at the larger
  quota is possible under these upper bounds.
  At 32 also compare the 12-slot bound to
  .5020021 gross success under the explicit
  additional posterior assumption. If a bound
  exceeds a gate, treat the result as undecided.
  For a regular schedule with a common 70-bit
  screen use only information beyond 70 bits.
  Never multiply the earlier-stage effect into
  that schedule. No new labels, physical screens,
  device trials or cloud use.

### Follow-up after the moment grid

The 40-bit full-panel bound did not resolve the
.5% gate. Use the progression sieve only for
prime moduli from 40 to 44 bits, then the same
infinite-tail argument from 44. Price each
finite variance from above by \(1/[(2k-1)r]\)
where r is the odd part of k. Round contributions
up at scale \(2^{64}\) and use order 512.
Do not screen or label any D.

Generalize the 70-bit result to arbitrary local
features, including additional positive equalities
at later levels. Require a bound on the conditional
fraction of target roots in any feature outcome
at q of the form \(\min(1,C/r)\). Find how large C
must be to leave .5% enrichment possible under
the same independent-coordinate assumption. Check
both quotas at integer order nearest
\(2\log(M/m)/\log(1.005)\). Use one-sided
rounding at the final comparison. Verify the
gcd rule for higher positive equalities on small
fields, including a case where two observations
together reproduce a direct screen.

### Character corollary after computing the concentration threshold

For each q, add any collection of full power
characters \(B^{(q-1)/n}\bmod q,\ n\mid(q-1)\).
Try a single formula for the surviving odd
subgroup size when combined with higher positive
tests. Compare every joint cell and conditional
root probability at all small fields through 257
with character orders through 18 and 22, and a
control granting order \(q-1\). Test the two
fixed cutoffs against the 70-bit thresholds in
the absence of extra higher positive tests.
This checks a theorem on local scores only.

## One character contains the relevant local information

At 70 bits, even the larger panel gives at most
**.00004655%** expected improvement in the mean
local score at 1,866,438 slots under the stated
model. A sparse set of possible local exclusions
remains after deep screening. At 32 bits, even a
6.552% advantage in twelve positions would still
give less than .000219% gross chance under the
[additional posterior condition](gfn_sibling_density.md).
The computation assumes free observations.

Write \(L=2^j,\ q=2Lk+1,\ k=2^d r\) with r odd.
For nonzero B write its multiplicative order as
\(2^a v\) with v odd dividing r. A negative
equality at odd m and level i holds precisely
when \(a=i+1,\ v\mid m\). A positive equality
holds when \(a\le i,\ v\mid m\). Hence

* The union of all earlier equalities is \(a\le j\),
  equivalent to \(B^{Lr}=1\), with Lr elements.
  One earlier test for either sign at multiplier r
  and level \(j-1\) suffices.
* The higher negative equalities cover \(a\ge j+2\).
  After identifying zero, the only unresolved
  sector is \(a=j+1\), equivalent to \(B^{Lr}=-1\).
  It has Lr elements, including all L target roots.
  Every indicator in the full panel is constant
  there. The local target probability inside is
  \(1/r\). For \(r=1\) this recovers the direct test.
* These conditions are different values of the
  character \(B^{(q-1)/2^{d+1}}\). For odd k it
  is the Legendre symbol. For even k a negative
  Legendre symbol identifies the highest possible
  a, outside the target sector.

For example at \(q=97,\ j=3,\ k=6,\ r=3\),
24 nonzero residues are earlier, 48 are higher
and 24 unresolved. The earlier-only nonhit rate
of target divisibility is \(8/73\). Merging both
sets of hits gives \(8/25\) if zero is still
unresolved, or \(8/24\) after observing zero.
Pooling the safe outcomes together is valid
with the correct mass. The [driver](gfn_order_panel.py)
matched the character and direct counts over
6,648 residues in 48 fields and levels. Ten
cases gave direct equivalence and 16 had both
r and \(2^d\) above one. Independent small
checks covered 589 residues.

### Infinite tail for the local product

Set \(a_0=L/q,\ u=a_0/(1-a_0)\). The safe mass
b is \(Lr/q\) for earlier only, \(1-Lr/q\) for
the full panel. Use the previous mean-one
likelihood factors \(1+u\) with probability b
and \(1-ub/(1-b)\) otherwise. Their variance is
\(u^2b/(1-b)\). Earlier only has \(b\le1/2\),
so over all \(k\ge K=2^h\), with \(w=1/(2K-1)\),
the sum of variances is at most \(w^2+w/2\).

For the full panel, the variance is at most
\(u/r\le Kw/(kr)\). Split \(k=2^d r\) by d.
For \(d<h\), write \(R=K/2^d\), an even number.
By convexity the sum of \(1/r^2\) over odd r
above R is at most \(1/(2R)\), integrating on
the intervals from \(r-1\) to \(r+1\).
Each d therefore costs at most \(w/2\).
For \(d\ge h\) use \(\sum_{r\ \mathrm{odd}}1/r^2
=\pi^2/8\) and \(\sum_{d\ge h}K/2^d=2\).
The total variance sum is at most
\[
 V_K=w(h/2+\pi^2/4).
\]
This covers even the rare cases with \(r=1\).
Apply the [earlier moment argument](gfn_sibling_density.md)
with either variance sum V. The log-moment
tail is bounded by \(t(t-1)e^{(t-2)w}V/2\).
For the 32-bit row add the exact moment factors
for 9,704 eligible primes through 40 bits.
Beyond the crossover \((t-2)w>30\), even the
tail price divided by t exceeds the earlier
grid choices. The replay recomputes the selected
orders with upward-rounded 112-bit MPFR.

The entries are upper bounds on **excess over
one** in the expected mean of selected scores.
Parentheses give the chosen integer moment order.
The two quota columns use M at most 6,038,901
and assume at least that quota is available.

| Depth | Panel | 12 slots | 1,866,438 slots |
| ---: | --- | ---: | ---: |
| 32 | Earlier | .025172 (1024) | .007504 (304) |
| 32 | Full | .065516 (512) | .022210 (108) |
| 40 | Earlier | .007165 (3444) | .002129 (1024) |
| 40 | Full | .033859 (861) | .009976 (256) |
| 61 | Earlier | 4.901 × 10⁻⁶ (4987896) | 1.467 × 10⁻⁶ (1482910) |
| 61 | Full | 3.211 × 10⁻⁵ (881744) | 9.598 × 10⁻⁶ (262144) |
| 70 | Earlier | 2.166 × 10⁻⁷ (112863206) | 6.480 × 10⁻⁸ (33554432) |
| 70 | Full | 1.557 × 10⁻⁶ (16777216) | 4.655 × 10⁻⁷ (4987896) |

At depth 32 direct target survival through 40
gives a local factor 1.23565134 on survivors.
Neither indirect panel rules out .5% at the
larger quota there. Under a posterior cap given
the entire panel and selector randomness, the
twelve-slot gross bounds are \(2.104330\cdot10^{-6}\)
and \(2.187143\cdot10^{-6}\) respectively.
The independent 144-bit audit matched every
selected order and reported bound.

### Refinement at 40 bits

For each of the 132,466 eligible primes between
40 and 44 bits, round \(1/[(2k-1)r]\) upward at
scale \(2^{64}\). The integer sum 45,192,293,473,392
gives a variance sum at most .000002449880.
The remaining tail from \(h=21\) adds at most
.000003091671. Using the initial 40-bit w and
\(t=512\) gives at most **.003718862** excess
for the larger quota, closing the .5% question
there. Independent segmented enumeration matched
the count, integer sum and 180-bit calculation.
This counts moduli only and adds no information
about survival of any physical D.

### A necessary condition on any local classifier

At 70 bits, suppose a feature of a uniform residue
at each q has conditional target-root fraction
\(U\le\eta=\min(1,C/r)\) on **every joint outcome**
at that q. This includes randomized observations
with independent per-q randomization. As before
the local coordinates must be independent within
each row. The survival score is
\(Z_q=(1-U)/(1-a_0)\). Since \(E U=a_0\),
\[
 \operatorname{Var}Z_q
 \le a_0(\eta-a_0)/(1-a_0)^2
 \le u\eta\le C/[(2k-1)r].
\]
Its maximum is still at most \(1+w\). Put
\(h=47\) and use \(C V_K\) as variance sum.
Writing m for the quota, reaching .5% requires
\[
 C\ge
 \frac{t\log(1.005)-\log(M/m)}
 {t(t-1)e^{(t-2)w}V_K/2}.
\]
Rounding the numerator down and denominator up
at t = 5,265 and 471 respectively requires
\(C\ge10270958.12745\) for 12 and
\(C\ge115063848.36786\) at the larger quota.
These are necessary lower bounds on the maximum
local concentration allowed by the classifier.
Larger values alone give no positive evidence.

### Additional signs and power characters

Within the unresolved sector, any higher positive
equality at multiplier m is true exactly when
\(v\mid m\). If any fails the target is excluded
locally. After all pass let
\(g=\gcd(r,m_1,\ldots,m_s)\), taking \(g=r\)
for an empty set. The remaining odd component
lies in a subgroup of size g. Exactly L of the
Lg possible elements are target roots. At
\(q=241,\ j=3,\ r=15\), the multipliers three
and five separately leave 24 and 40 possibilities,
together just the eight target roots. The 30
small gcd comparisons all passed.

Now also observe any characters of orders
\(n\mid q-1\), with least common multiple A.
On the full cyclic group their common kernel
has order \((q-1)/A\). Inside the odd subgroup
of size g the kernel has size
\(h_*=\gcd(g,(q-1)/A)\). By the direct product
of the 2-part and odd part, each compatible
character outcome selects a coset of that odd
kernel, independently of its restriction on the
2-part. Its target fraction is zero unless that
coset contains the identity, in which case it
is \(1/h_*\). Thus the individual bounds on
separately observed features cannot simply be
reused after combining them.

The independent review gives the combined index
\[
 r/h_*=\operatorname{lcm}(r/g,\operatorname{oddpart}(A))
\]
by taking the minimum of the two kernel
valuations at each odd prime. With no extra
positive tests \(g=r\), so
\(r/h_*\) equals the odd part of A. Granting all
available character orders through 18 gives
\(C\le765765\), below both 70-bit thresholds.
Through 22 gives \(C\le14549535\), below the
larger-quota threshold. Through 23 gives the
weaker bound 334,639,305. The driver checked
576 joint laws and 6,596 character cells with
and without higher positive tests, including
order \(q-1\) as a direct control.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_order_panel.py
~~~

Three low-priority M4 runs used 2.22 CPU and
2.43 wall seconds, peak RSS 80,789,504 bytes.
The two independent numerical checks used
.52 and .33 CPU seconds. No candidate labeling
or accelerator work. Keep the 134,637.07-year
mixed reference including proof and independent
verification, and the 132,184.68-year [conditional
verification sensitivity](gfn_coded_rows.md).
The 70-bit bounds concern information from
further coordinates only. The model does not
cover correlations of actual residues across
primes in a short interval. Next test whether
dependencies across such coordinates can
predict anything beyond matched screening.
