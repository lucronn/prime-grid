# How much local information can earlier generalized Fermat powers supply?

## Protocol · December 21, 2026

For \(B=2^{53}D,\ L=2^{22},\ N=B^L+1\), inspect
divisibility information for **all** earlier
\(F_i=B^{2^i}+1,\ 0\le i<22\). Unlike the
[leading phase](gfn_phase_rank.md), these tests
can guarantee absence of specific local exclusions.
Quantify even free access to the full panel of
indicators at every relevant prime past a common
screen. Compare to simply screening N itself.
Focus only on the local-density mechanism.

* At each \(q=2Lk+1\) prime, after conditioning
  on the small-prime screen, use a fresh uniform
  residue modulo q. Take independent coordinates
  across q within one row. Permit dependent rows
  for the moment bound on ranked local scores.
  Test whether the union of earlier root sets
  captures all the local likelihood change. Check
  the formula by enumeration on small powers,
  including the zero residue, and verify joint
  conditioning on two primes by direct counting.
  Compare also with direct target survival at the
  same moduli. Look for violations of the model
  on deliberately short intervals.
* Bound the largest possible **product of local
  likelihood factors** on a physical input using
  the product identity for all earlier powers
  and the actual size range. Prove a conservative
  upper bound even with adversarial placement of
  every hit. Use the admissible prime list through
  40 bits from the [census](gfn_bases.md) and
  the elementary wheel through 13 for the rest.
  A cap below 10× rules out even the first large
  milestone through this mechanism. Keep the
  distinction from a bound on actual prime flags.
* Under the independent-coordinate model bound
  the expected mean of the best 12 local scores
  among the [6,038,901 survivors](gfn_universal_witness.md)
  after 32 bits, even given all earlier-power
  indicators. Use moments of integer orders 1,000
  to 24,000 by 1,000, bounding all unenumerated
  terms analytically. Check the resulting 1%
  upper tail for any one row in the full list.
  Also use the bound for a 1,866,438-slot quota
  and for 12 selections after 61 and 70 bits
  with the same maximum list size. Require an
  expected lift of at least 1.005× to retain
  this route for realistic matched comparisons.
  Translate the 12-slot ceiling into gross hit
  probability only conditional on an explicit
  link from local scores to posterior rates.
* Check independently with a second derivation
  or high-precision replay. Use a single nice-19
  CPU thread, no candidate search, no GPU, cloud
  or new labels. Report limitations, screening
  history, costs and consequences for the current
  [mixed estimate](gfn_witness_budget.md).

## Earlier powers carry little local information

Even granting the full indicator panel for free,
the best twelve scores average at most **1.002452×**
in expectation in the stated model. At 1,866,438
slots the limit is **1.000395×**. Both fall short
of the .5% gate. Under an explicit posterior
assumption below, twelve tests have gross chance
at most **.00020577%**. This calculation leaves
the projected search prices unchanged.

### A sufficient local observation

Fix a prime \(q=2Lk+1\), and write \(a=L/q\)
and \(b=(L-1)/q\). In the nonzero cyclic group
the target roots have order exactly \(2L\), and
the earlier roots have distinct orders \(2^{i+1}\)
for \(i<22\). Their respective counts are L and
\(\sum_{i=0}^{21}2^i=L-1\). The residue zero
belongs to neither. Thus a hit at any earlier
level precludes a target hit at this q. Which
level hit carries no further information about
local target survival. At primes outside this
progression the target has no roots.

Normalize the conditional probability of target
survival by its unconditional value \(1-a\).
With \(u=a/(1-a),\ v=ub/(1-b)\), the ratio is
\[
 Z_q=\begin{cases}
 1+u & \text{earlier hit, probability } b,\\
 1-v & \text{no earlier hit, probability }1-b .
 \end{cases}
\]
In particular \(E Z_q=1,\ \operatorname{Var}Z_q=uv\).
A direct screen observes survival itself, with
normalized variance u. Given a target hit,
simulate no earlier hit. Given target survival,
draw an earlier hit with probability \(b/(1-a)\)
and assign the level by its root count. This
reconstructs all earlier indicators conditional
on the target event in the local experiment.
The ratio of variances v is at most
\(9.123\cdot10^{-7}\) in the 32-to-40-bit band.
Directly screening the target dominates that
experiment at equal cost.

The [driver](gfn_sibling_density.py) counted 21,132
complete two-prime residues across four levels.
All 16 conditional patterns agreed exactly. At
level three modulo 17, the odd bases 1 to 15 have
three earlier hits, four target hits and one
neither. The empirical hit ratio is 2 versus
\(17/9\) over a full period. A separate agent
found ratio 3 for \(B=2^5D\) with odd D from
1 to 11 at the same modulus. Local factors need
not be empirical odds on a short fixed interval.

### Deterministic bound on the product score

For every physical D, irrespective of any
probability law, the score \(Z=\prod_q Z_q\)
over any finite subset of eligible q above
\(2^{32}\) is at most **3.333477**. Drop all
nonhit discounts. Through 40 bits charge the
entire 9,704-prime band, a factor 1.23565134.
Every further distinct earlier hit divides
\[
 \prod_{i=0}^{21}(B^{2^i}+1)
 =\frac{B^L-1}{B-1}<2^{333192839}.
\]
Thus there are at most 8,329,820 further hits,
even granting the entire bit budget again.
For \(k\ge K=2^{17}\), the log gain is at most
\(1/(2k-1)\). In every 15,015 consecutive k at
most 5,760 values of \(2Lk+1\) are coprime to
3, 5, 7, 11 and 13. Assign the hits to the first
1,446 complete blocks plus 860 places, pricing
each block at its left endpoint. The log tail
is at most .992418. This bounds the explicit
product score, with no claim of a uniform prime
probability on this finite interval.

### Moments for the selected list

Within a row use independent uniform residues
across the prime coordinates above the common
screen. For a finite cutoff, Z is then the
likelihood ratio of survival through those
coordinates from the earlier-power indicators.
For any integer \(t\ge2\),
\[
 \log E Z^t=\sum_q\log[b(1+u)^t+(1-b)(1-v)^t].
\]
All terms are nonnegative. Since
\(u\le(2k-1)^{-1}\) and \(b/(1-b)\le u\),
\(uv\le(2k-1)^{-3}\). Bound the second derivative
of \(z^t\) on the support and use \(E(Z_q-1)=0\).
For the entire tail \(k\ge K\), with \(w=1/(2K-1)\),
the contribution to the log moment is at most
\[
 \frac{t(t-1)}2 e^{(t-2)w}
 \left(w^3+\frac{w^2}4\right).
\]
The parenthesis is the initial term plus an
integral bound. This is uniform over finite panels.
The products also converge in mean square under
the independent-coordinate law, since they form
a mean-one martingale with bounded second moments.
Use the finite bounds for the limit via Fatou.
Conditioning literally on survival at infinitely
many primes is unnecessary.

For M rows and any m selected, even adaptively,
the selected average is at most
\((\sum_{i=1}^M Z_i^t/m)^{1/t}\) pointwise.
With \(\log E Z_i^t\le H_t\), Jensen gives
\[
 E[\text{selected mean}]\le
 \exp((\log(M/m)+H_t)/t),\qquad
 \Pr(\max_i Z_i\ge1.01)\le M e^{H_t}/1.01^t .
\]
Only within-row independence is used in the
moment estimate. Subsets of fewer than m tests
can be padded when bounding their total score.
On \(M=6038901\), evaluating the best orders
from the registered grid gives the following
outward-rounded limits. The grid selects a
deterministic inequality, with no fitted data.

| Depth | m | Moment order | Upper excess over 1 |
| ---: | ---: | ---: | ---: |
| 32 | 12 | 7,000 | .002451227 |
| 32 | 1,866,438 | 4,000 | .000394360 |
| 61 | 12 | 1,099,511,627,776 | 1.531 × 10⁻¹¹ |
| 70 | 12 | 562,949,953,421,312 | 2.989 × 10⁻¹⁴ |

At 61 and 70 use the analytic tail alone at
\(K=2^{d-23},\ t=4K\). At 32 the probability
of any score at least 1.01 is below
\(3.295\cdot10^{-27}\) using order 10,000.
The 96-bit upward-rounded replay and independent
126-bit calculation using a midpoint tail bound
agreed to the shown precision. FLINT separately
recovered the same band and deterministic bound.

To translate this into a discovery probability,
require each candidate's conditional prime
probability given the **entire observed panel**
and selection coins to be at most
\(pZ_i,\ p=1.781072417990198\cdot32/333192839\).
With binary feedback only, fix those inputs and
follow the all-miss path. Every first hit lies on
that path, so the union bound and expected-score
bound give at most \(12p(1.002452)\). An assumption
given only each row's own measurements would not
control information in other rows. The local
experiment by itself does not justify the extra
posterior assumption. Independent tests returning
richer information require their own analysis.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_sibling_density.py
~~~

The M4 run used .47 CPU and .54 wall seconds,
peak RSS 60,112,896 bytes. Independent replays
used .10 and 1.02 CPU seconds. No new labels,
device work or production screening. Even zero
feature cost misses the gate. Retain 134,637.07
mixed years including screening, retry, winning
proof and independent replay, or the [conditional
seven-check price](gfn_coded_rows.md) of 132,184.68.
Next test whether allowing every odd multiplier
in the earlier exponents changes the limit.
