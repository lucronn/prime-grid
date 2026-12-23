# Selecting the wheel residues to shorten the parity circle

## Experiment · 2026-12-19

Test a different progression on the [23-shift cube](prime_cube_compact.md)
with exactly the same primorial, anchor distribution,
dyadic divisibility, denominator law and residue two
at five. Keep 1 modulo three. Change only the fixed
unit targets at odd primes above five, before sampling.
The [independent unary projections](prime_cache_unary.md)
for \(4x^2\) and \(3y^2\) filter an alias at physical
lag \(hP\) when \(hP\bmod p\notin A_p-A_p\). For every
inert prime \(p>5\) one can force both signs of one
chosen nonzero lag without coupling the two unaries.
At a prime \(p=11\bmod12\) take the nonsquare sign.
The same separation works after any shortening of
the bit mask, for all query and descent coefficients.

Use one full clipped rectangle \(0<4x^2,3y^2<7X/8\).
With \(P=X/2^a\) every alias to exclude has
\(1\le|h|<2^a\). Target first \(a=20\). Determine
the largest passing power through \(a=24\) in the
following inexpensive construction. At small primes
through 109 enumerate the exact difference sets over
all unit targets. Minimize the number of surviving
residue classes, then the actual surviving count in
the chosen range, with ties by smallest residue.
At larger inert primes assign the smallest surviving
lag not divisible by that prime, erasing its whole
class and the negative class. Compare the unchanged
progression, a fixed common lag, independent small
filters only, and adaptive assignment fixed before
the draw. Here the assignment adapts to the arithmetic
cover, never to unknown prime outcomes. If no progress,
test smaller heights. A failed assignment is only a
failure of that rule.

Try a second cover using an odd **normalized** period
and intentionally selected residues. Keep the normalized
period coprime to the wheel, include the two-adic tests
on \(4x^2\) and \(3y^2\) separately, and account for
passing between the original mask and the new period.
Compare total dense positions with the original clipped
circle and the fixed five-prime proof. Charge the CRT,
memory, shift formation and unary visits. Require
that the extra work still permit the original proof
and marker analysis. A reduction in formal length
is not a price for a working reader.

### Checks before accepting a result

Use the original formulas and a second replay by
different residue arithmetic, including all deleted
lags, congruence at five, CRT construction at small
heights and shifted labels. Check unweighted parity,
both signs of displacement and false matches when
the projections are removed. Check character omissions
directly for small and several larger primes. Limit
memory by keeping just a bitmap and bounded modulus
lists. No full physical labels, GPU or cloud jobs.

### Next test after the first sweep

All five powers through 24 passed. The same rule at
25 left 23,433 positive lag pairs, starting at
20,657,772. Retain the small-prime choices. Among the
first 16 surviving positive indices not divisible by
each larger inert prime, choose the pair of residue
classes striking the most remaining indices, breaking
ties by earliest index. Use a single pass through the
primes and a bitmap. At power 25 require zero remaining
positive lags below \(2^{25}\), confirm that every
erasure has a valid character or residue witness and
compare with the original first-survivor rule. A
passing sweep may be checked at power 26. Stop there.
Test the odd-square period rescaling at the first failed
power for a further fractional reduction. Report
absolute costs even if the reduction is large.

### Verification and extension after the sixteen-choice test

Power 25 passed using 33,221 of the 41,024 large
inert primes. At 26 the same rule left 26,815 pairs
starting at 32,775,060. Independently replay the first
cover, then extend its range to the next power with the
same physical step and small residues. Use the remaining
primes in order, assigning the first surviving lag as
in the original construction. Keep the longer coverage
only if the separate replay agrees. Check the first
remaining lag explicitly. Use a balanced CRT tree to
construct and check the physical odd representative for
the finished assignment without building a physical
label. Compare the whole rectangle's explicit source
count to the earlier five-filter calculation.

## A verified cover for the clipped product

Let \(U_0=X/2^a\), with \(H=\log_2 X=332192808\),
and \(F=4x^2+3y^2\). Clip both terms separately to
\((0,7X/8)\). Then \(|F-N|<X\) for every physical label,
including all descendants. The [local conic proof](prime_cache_unary.md)
gives the only possible difference omissions at every
prime above 109. At three only \(h=3j\) need be checked.
Storing positive \(j\) suffices by symmetry. The two
unary tests are
\[
 4x^2\in A_p(n_p),\qquad n_p-3y^2\in A_p(n_p),\qquad
 A_p(n_p)=\{4s^2:4s^2+3t^2=n_p\bmod p\}.
\]
Every true representation passes. If an alias
\(F=N+3jU_0\) passes, the difference of the two
projected values is \(3jU_0\bmod p\). At a large
inert prime \(p\nmid j\), take \(n_p=3jU_0\bmod p\),
negating it if \(p=11\bmod12\) and it is a square.
This excludes both \(j\) and \(-j\) modulo \(p\).
Set unused odd targets to one apart from the required
two at five. The [progression check](prime_cache_compat.md)
preserves the proof, grid, label supply, sieving history
and probability bounds for these choices.

### Measured positive lag counts

The first two controls keep all targets at one except
at five, or optimize only through 109. The third uses
the optimized small targets and assigns \(j=1\) at
every larger inert prime. For the last column use
the first surviving eligible index at each such prime.

| \(a\) | Original | Small only | Common index | First rule left | Inert primes used after 109 |
|---:|---:|---:|---:|---:|---:|
| 20 | 16,125 | 5,215 | 1,556 | 0 | 2,659 |
| 21 | 32,171 | 10,549 | 2,802 | 0 | 4,965 |
| 22 | 64,526 | 21,285 | 5,340 | 0 | 9,433 |
| 23 | 129,099 | 42,736 | 11,311 | 0 | 18,010 |
| 24 | 258,169 | 85,711 | 23,231 | 0 | 33,761 |

At \(a=25\), 171,760 remained after the small filters.
The first rule left 23,433. Maximizing strikes among
the first 16 eligible indices instead left **zero**
using 33,221 primes, ending at 832,889. At \(a=26\)
the new rule left 26,815 of 343,900. Its first gap
32,775,060 was already below \(2^{25}\). These counts
use the given finite algorithms and imply no optimality.

Return to \(a=25\). Extend the positive lag bitmap to
\(h<2^{26}\) with the first 33,221 choices unchanged.
Finish using the other 7,803 inert primes in ascending
order and the first eligible rule. The smallest surviving
positive lag is **37,618,980** and 53,923 remain below
the new limit. Independently reverse the order of
the assigned primes, test the [square-scaled period](prime_cache_odd.md)
and confirm exactly one survivor through that first gap,
at the endpoint. The arithmetic involves actual physical
exponents via modular powering, with no physical label
materialized.

### Exact sizes and costs

Use the [factor-32 normalization](prime_cache_rect.md).
For the first passing dyadic construction, or the
extended version at the same period, the product is
\[
 [z^{(N_*-31)/32}]
 \left(\sum_x z^{(4x^2-4)/32}\right)
 \left(\sum_y z^{(3y^2-27)/32}\right)
 \prod_{j\text{ free}}(1+z^{-m\Delta_j/32})
       \pmod{2,\ z^{X/2^{30}}-1}.
\]
Use odd \(x\) and \(y=\pm3\bmod16\), clipped and filtered
as above. Each exact pair contributes once per selected
label. No wraparound pair survives. The original odd
denominator product can still scale all the exponents.
A dense circle has \(2^{332192778}\) positions, **\(2^{26}\)**
times fewer than the original \(X/16\) clipped circle
and \(2^{20}\) times fewer than the two normalized
five-prime strips. The dyadic high section alone has
\(2^{167607763}\) positions even if its low section
were supplied free.

For the extended cover take \(H_0=37618980,\ e=125\)
and \(r=1063337722613671\). The measured integer excess
\(H_0r^2-2^e=4161977805222665197227748\) gives relative
slack below \(9.785\cdot10^{-14}\). Scaling the physical
period to \(Xr^2/2^{125}\) and retargeting the wheel
as in the odd-period construction reduces length from
\(X/16\) by **more than 75,237,959**. The high correction
requires only \(r^2\) as the odd modulus. One can also use
an odd normalized length with the same targets by CRT
rounding, including the correction for the actual
denominators. The retained-section alternative in that
note still fits its bit budget since
\(46+384\cdot23H_0/2048<2^{28}\).

The [independent calculation](prime_cache_period_check.py)
combined the extended **dyadic** target assignment via
a balanced CRT tree, inverted \(2^d\) once at its root
and checked every leaf by a separate remainder tree.
The wheel and odd representative have 1,510,927 and
1,510,924 bits respectively. The latter is 869,663,924
modulo 1,000,000,007. The 25-bit cover took .89–1.098
CPU seconds across two runs and the CRT build .420–.479
seconds. The full final verification including the
extension, local tests, CRT check and input sizes took
3.28 CPU seconds, 3.39 wall seconds and 118,145,024 bytes
peak RSS. These are setup and check measurements on one
low-priority M4 thread. They omit the enormous product.

For the dyadic assignment, explicit generation would
visit **between \(2^{166014381}\) and \(2^{166014382}\)**
projected unary inputs for just one full rectangle.
The code uses the [conic counts](prime_cache_compat.md)
and directed endpoint factors .4677–.4678 and .5400–.5401
for the two coordinate ranges, with at most \(3W\)
endpoint errors. In the ratio comparison even one
numerator unit of slack contributes more than \(3W\)
after scaling by \(2^k\). This saves over 82,000 bits
in the logarithm of the five-prime input count. Literal
enumeration still exceeds even \(2^{74}\) annual visits.
Moreover, the [uniform lag ceiling](prime_cache_compat.md)
forces at least \(X/2^{60}\) dense positions for **any**
such independent projection cover on the broad continuous
band. The replay checked the small maxima, large-prime
sum below .942572 after 227, fifth-order term below .005874
and the finite CRT discrepancy budget.

The [shift construction](prime_cube_certificate.md)
still needs one modular powering with a modulus of at
most 1,513,307 bits, the 23 short offsets, the dense
anchor product and the checks on denominators. Add
the mask corrections for a non-dyadic period. A single
packed bit per dense dyadic position already takes
\(2^{332192775}\) bytes. No measured acquisition cost
exists for a method avoiding those visits. The
probability floor remains conditional on obtaining the
answers inside 17,026,668–18,361,533 seconds after the
two proof paths, reserves and input construction.

### Replay and negative controls

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_cache_period.py
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_cache_period_check.py
~~~

For the additional first-rule failure use
`cover(primes_through(2**20), 25)[:4]` from the
[first replay](prime_cache_period.py). The second
implementation used 1,554 local comparisons, including
both unit square classes at every prime from 113
through 401 and at 1009, 1013 and 1019. On 328 small
shifted labels unfiltered wraps of both signs produced
1,362 false pairs and changed 142 parity bits. All
filtered counts agreed with direct enumeration.
Reversing a shift changed 135 adjacent-label XORs.
There were 47 square-scaling checks and 16 non-dyadic
mask cases that all needed the correction. An earlier
toy check used \(b=2,r=137,C=128\), violating
\(Cb\le r\), and failed its offset bound. The corrected
control uses \(r=263\) for that numerator and now
asserts the sampler condition.




