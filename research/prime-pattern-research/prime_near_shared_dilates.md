# One shared list of ordinary dilates for the raw geometric sums

## Protocol · 2026-12-20

Test a prime-researcher's replacement of the primitive
norm series on the [41 raw lines](prime_near_raw_series.md).
Keep the uniform-start menu, its 52,653,163 raw positions,
the same one-word geometric weights, proof and signed
replay, zero prior exclusions, .002002 execution and
.0001 error per answer. Use the ordinary positive
\(x^2+3y^2\) counts modulo two, which can include
composites of the form prime times a square. Can the
small-prime part of the primitive projection be selected
once for all answers while keeping an explicit error
budget for every unhandled square?

* Before reading any sum, enumerate strikes at the two
  roots modulo \(q^2\) for active primes \(q\le2^{31}\).
  Form one set of squarefree products \(d\le2^{64}\)
  of simultaneous prime hits at a slot, including one.
  Use precisely these dilations by \(d^2\) in the
  common norm series. Require an exact identity with
  excluding gcds divisible by any small prime, unless
  a product overflows. Bound the probability of the
  first crossing using \(d\le2^{95}\). Compare omitting
  the product terms and using only the individual
  prime hits. Test the whole list on multiple lines,
  including false marks and planted intersections.
* For \(f(d)=2^{\omega(d)}\) on squarefree products
  of active primes, zero elsewhere, check the partial
  bound \(\sum_{d\le x}f(d)\le x\) using the character
  modulo eight. Upper bound distinct list size using a
  deterministic small prefix \(K\), then the number
  of remaining incidences. Use the gcd decomposition
  of its second moment and pair inclusion to obtain
  a high-probability cap. Try \(K=2^{10},\ldots,2^{16}\)
  and enumerate \(f\) through \(2^{18}\) only. Use
  rounded-up integer reciprocals and direct small
  controls. Target 8,192 distinct dilates at .001
  debit and four million nonidentity incidences at
  .0001. Compare the coarser analytic bounds.
* Use the [modulus-eight theta bounds](prime_near_supply.md)
  up to \(2^{1990}\), and a norm-two Pell argument
  for \(q\ge2^{166096404-990}\). State the exact
  range left and the allowed unconditional mass at
  its first adverse hit. No independence, no unproved
  square exclusion and no extrapolated speed gain.
* Check the squared-modulus dispatch by lifting both
  signs through \(q^2\) at 7, 17, 23, 31, 41 and
  47, and small windows near the 16-, 24-, 30- and
  31-bit endpoints. Use uniform full-width start and
  odd step seed 208. Compare direct hits and planted
  boundary ranks with the [wrapped rotation](prime_near_affine_trials.py).
  Use exact toy ordinary versus primitive counts,
  including a dropped interaction and a clipped product.
  Compare all coprime-to-six odd labels 7 modulo 24
  through 40,000. Check small Pell bands and an
  over-wide counterexample. No prize-size evaluation.
* Price one pass over the public primes per line at
  10 ns per odd and 12 µs per active prime including
  both lifts, capped proposals, incidence storage,
  product generation, deduplication, sum acquisition,
  handoffs and the original two proof paths. Use
  .25 µs per proposal and .001 second per nontrivial
  incidence, with a \(2^{12}\) mean multiplier on
  all proposals together. Charge memory against 4 GiB
  for preparation. Keep unmeasured components explicit
  and require enough headroom for an adverse giant
  tail of .01 in addition to all other charges.

For the variance, write two divisors as \(ga,gb\)
with \(g\) their gcd. Bound the contribution of each
\(g\le K\) using the computed reciprocal tail above
\(K/g\), and use the total reciprocal sum squared
for \(g>K\). Bound the total incidence second moment
by the cube of the full Euler product minus one.
Compare the coarser \(12/K\) and size cap 65,536.
Try a further distinct cap 4,096. Use the actual
count of active squarefree integers below each \(K\).
Test the character majorant through \(2^{18}\), and
compare gcd and direct pair counts on a small subset.
For a separate toy population of all labels 7 modulo
24 include every possible prime content up to the
square root. For the actual affine-root calculation
only active primes occur. Test the union of dilates
on one common series before evaluating each tag word.

### Follow-up after the unfiltered replay

A prime-researcher proposed dropping a slot from the
*dictionary construction* when any of the 87 active
primes through 1093 has valuation exactly one in the
label. Such slots must still receive the common
geometric sum. Prove all their ordinary terms zero
apart from a Pell exception, and bound it. Require
direct CRT with the full small product and squared
lcm, with deterministic loss bounds on the physical
interval. Repeat the truncated sum through \(2^{18}\)
using exact or integer-rounded conditional weights.
Try \(K=4096,6144,8192,10240,12288,16384\) with
a target cap of 2,560. Charge additional first-power
strikes even though the small squares have already
been tested. Check discarded terms on physical-form
toy values and find a Pell exception by removing the
exception rule. Retain the initial accounting. For
quick replay only run the longest rotation at 47 and
larger primes. Keep the full small-prime pilot as
an optional control.

Also test per-line omission using exactly the same
ordinary series identity. Count only those line and
dilate pairs with at least one retained incidence.
Use \(K_i=\max(1,\lfloor4\sqrt{n_i}/5\rfloor)\)
for each line and bound their joint count by one
Cantelli debit of .001. Require under 9,000 calls.
Charge both cap events and print the resulting
average budget for one geometric coefficient.

## Results

The size of the small-square correction can be bounded
on the actual sample. With the optional 87-prime
filter the caps are **2,301 distinct dilations** and
**6,122 line–dilation pairs** over all 41 draws, with
.001 debit for each cap. Each requested coefficient
uses the original geometric tag order. The giant-square
exception probability and the cost of reading even
one ordinary coefficient remain unresolved. There
is no demonstrated calendar speedup.

### Finite support for the correction

Let \(B=2^{31}\), \(T=2^{64}\), \(S=52653163\),
\(R=2^{2040}\), \(k=166096404\). Use the unscreened
[uniform-start design](prime_near_raw_series.md) with
the same near-square labels \(N=L^2-2\), \(7\cdot
2^{k-3}<L<2^k\). For each occurrence \(i\) on
line \(j\), obtain all \(q\le B\) with \(q^2\mid N_{ji}\).
Only primes \(q=1,7\bmod8,\ q\ge7\) can occur.
Take every squarefree product of those primes, including
one. Abort if any product exceeds \(T\). Denote the
union of products over the batch by \(\mathcal D\).
Put \(\Theta(X)=\sum_{a>0}X^{a^2}\) and form the
following series over the binary field:
\[
  C(X)=\sum_{d\in\mathcal D}\Theta(X^{d^2})\Theta(X^{3d^2}).
\]
For the slot coefficient \(N\), a representation
\(x^2+3y^2=N\) contributes once for each \(d\mid\gcd(x,y)\)
on the list. If the gcd has \(v\) distinct prime
factors at most \(B\) this multiplicity is exactly
\(2^v\). All its divisors of the allowed form were
included by this very slot, and a divisor from
another slot can only count if it also divides
these coordinates. This is the [primitive marker](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
with the gcd condition enforced through \(B\).
A prime label always contributes one modulo two.
A discrepancy with the primitive answer requires
a larger square divisor. No assumption of random
cancellation enters this implication.

The word on a line is the constant term of
\(C(X)\sum_{i<n}z^i X^{-N_{ji}}\) with \(z\) the
same degree-24 generator as before. One may omit
\(d\) for this line if no slot on it has the required
square. This reduces the number of requested ordinary
geometric coefficients. Each such coefficient still
asks about all \(n\) original labels with their
original powers. A procedure that explicitly enumerates
the representation pairs would still need to pay
for generating all of them.

### A fixed-population size bound

Write \(f(d)=2^{\omega(d)}\) for squarefree products
of active primes and zero otherwise, \(f(1)=1\).
For these products the two roots lift uniquely through
each prime square. Thus the fraction with \(d^2\mid N\)
is at most \(f(d)(d^{-2}+R^{-1})\). With
\(\chi=(2/\cdot)\) on odd arguments and zero on evens,
\(f\le {\bf1}_{\rm odd}(1*\chi)\) pointwise, by the
Euler factors. Partial sums of \(\chi\) lie between
minus one and one. Summing over the odd first divisor
therefore gives
\[
 A(t)=\sum_{d\le t}f(d)\le(t+1)/2,\qquad
 T(t)=\sum_{d>t}f(d)/d^2
       \le1/t+1/(2t^2)-A(t)/t^2 \quad(t\ge1).
\]
In particular \(T(t)\le2/t\). At \(U=2^{18}\)
the [replay](prime_near_shared_dilates.py) found
\(A(U)=62739\). Apply the displayed tail there and
sum backwards with reciprocals rounded up at
denominator \(2^{60}\). This gives
\(C_0=T(0)<1.059759655\).

For a uniform physical slot, let \(Y\) count the
active products \(K<d\le T\) dividing its square
content. Enlarge to all active primes. Then \(EY\)
is at most \(T(K)\) up to rounding. For two products
\(d=ga,e=gb\), \(g=\gcd(d,e)\), the simultaneous
weight is \(f(g)f(a)f(b)/(gab)^2\). Dropping
coprimalities from the enlarged positive sum gives
\[
 E Y^2\le \sum_{g\le K}\frac{f(g)}{g^2}T(K/g)^2
              + C_0^2 T(K) + \text{rounding}.
\]
The first term is at most \(4A(K)/K^2\), giving
the coarser total \(12/K\) with \(C_0\le2\).
There are at most \(2^{128}\) pairs and each lcm
has at most \(2^{128}\) roots, so even summing
rounding over \(S\) costs less than \(2^{-1700}\).

For any nonnegative weight function of a site the
[odd-step inclusion bound](quadratic_line_stride.md)
implies that the variance of the sum within a line
is at most the line length times the population
second moment. Distinct inclusion indicators have
nonpositive covariance. Across independent draws,
variances add, including overlaps. Add the deterministic
number of eligible products up to \(K\) to the sum
of \(Y\) over the slots to majorize the distinct count.
At \(K=16384\) the deterministic part is 1,423.
The resulting mean and variance bounds on this
majorant are 2,299.088 and 1,005.697. Cantelli gives
cap 3,302 for .001 debit or 4,096 for .000311371.
The coarse cap 65,536 at \(K=10262\) costs .000030388.

For the total number of nonidentity incidences,
the mean bound is \(S(C_0-1)\) plus rounding.
For the second moment group by lcm. Each active
prime in it has at most three assignments to the
ordered pair of products. Thus the nonidentity
second moment is at most
\(\prod_q(1+6/q^2)-1\le C_0^3-1\) plus rounding.
The total mean is below 3,146,535 and variance
below 10,014,950. Four million incidences cost less
than .000013750 failure probability. This counts
all products even when the optional filter applies.

### Omitting small prime cores without masking the lines

In building the dictionary only, skip slots having
valuation exactly one at any active prime through
1093. Leave all the outer weights intact. If any
ordinary term is odd at such a slot, then
\(N/d^2=p t^2\) by the ordinary divisor count on
integers congruent to 7 modulo 24. The known simple
prime must be \(p\), so \(L^2-p(dt)^2=2\).

For each fixed odd positive \(m\), two solutions
\(L_j^2-mu_j^2=2\) in the physical band with \(L_j,u_j\)
positive odd would give an integral norm-one unit
\[
  \frac{L_2+u_2\sqrt m}{L_1+u_1\sqrt m}
 =\frac{L_1L_2-mu_1u_2+(L_1u_2-L_2u_1)\sqrt m}{2}.
\]
Both numerators are even. When larger than one the
ratio is at least \(2+\sqrt3\) since its rational
part is an integer above one. Yet
\(L+\sqrt{L^2-2}\) varies by a factor less than two
in the band. The square \(m\) case has no solution
by difference of squares. Hence at most one label
per small core is exceptional. Debit \(87S/R\).
On the complement every term on a skipped slot
is even, including terms retained by other slots.
This permits both global and per-line omission.

For a wheel prime let \(w_q=1-2/q+2/q^2\), the
fraction avoiding exact valuation one. Write
\(W=\prod w_q=.317614625538\ldots\) and
\(g(d)=f(d)\prod_{q\mid d,\ q\ {\rm in\ wheel}}w_q^{-1}\).
For an lcm \(l\) the complete-period probability
of its squared divisibility and wheel survival is
\(Wg(l)/l^2\). The product of the 87 prime squares
has 1,479 bits. Even multiplying by \(l^2\le2^{256}\)
gives total CRT error after summing over all pairs
and slots below \(2^{-145}\). In the moment formulas
replace \(f\) by \(g\), use \(T(U)/W\) to start the
new tail and multiply both residual moments by \(W\).
The prefix remains a deterministic count.

At \(K=10240\) this gives cap **2,301**, with
mean and variance bounds 1,479.103 and 675.496 on
the majorant. For the number of line–dilation pairs,
use \(K_i=\max(1,\lfloor4\sqrt{n_i}/5\rfloor)\) in
each line and add the bounds. The new mean and
variance bounds are 4,379.024 and 3,040.169. The
cap is **6,122**, including the identity per line.
Each uses its own .001 debit. A prime-researcher
independently proposed the gcd split and checked
a larger \(2^{20}\) numerical prefix, obtaining
2,124 for the same 87-prime wheel. The priced
schedule uses the smaller replay's conservative caps.

### Which square factors can change the answer?

* **Aborted product.** The first crossing lies in
  \(2^{64}<d\le2^{95}\). Summing the actual root
  fractions and using \(A(t)\le t\) gives at most
  \(S(2^{-63}+2^{-1945})<5.71\cdot10^{-12}\).
* **Medium square.** The [explicit prime estimates](prime_near_supply.md)
  imply \(.4995t\le\vartheta_{\rm active}(t)\le.5005t\)
  for \(t\ge B\). Below \(2^{43}\) the relative error
  is at most \(4.144/\sqrt B\), and above it the
  bound is \(1/(80\log t)\). Partial summation of
  \(\log q/q^2\) from \(B\), including the lower
  endpoint subtraction, gives
  \(\sum_{q>B,\ {\rm active}}2/q^2\le1.003/(B\log B)\).
  Through \(2^{1990}\) the per-slot rounding costs
  at most \(2^{-49}\). The total debit is .001144574.
* **Extreme square.** At \(q\ge2^{k-990}\) the
  residual \(m=N/q^2<2^{1980}\). The same norm-two
  argument gives at most one label per \(m\).
  The union costs \(S2^{-60}<4.57\cdot10^{-11}\).
* **Unresolved.** For \(2^{1990}<q<2^{166095414}\)
  the incidence of adverse squares on this thin family
  is unknown. An unconditional probability of any
  adverse event in this range below **.01372264**
  would suffice for the filtered schedule. A uniform
  per-slot upper bound \(2.6062\cdot10^{-10}\) would
  imply it by a union bound. These are requirements
  on a future proof or model. No value for the
  unknown tail is inferred from the small tests.

### Cost of the support computation

Lift \(r^2=2\bmod q\) to
\(r+q[((2-r^2)/q)(2r)^{-1}\bmod q]\), then solve
for the original index modulo \(q^2\) at both signs.
Since this modulus is odd and below \(2^{62}\),
the [wrapped dispatch and exact check](prime_near_affine_trials.md)
apply unchanged. Use direct substitution at length one.
There are at most \(2^{16}+.5005B/\log(2^{16})\)
active primes, rounded up to 96,979,979. For this
upper count \(H_B\) the total mean proposal bound is
\[
 S(C_0-1)+2H_B\sum_i n_i^2/2^{64}
\]
up to the previous rounding allowance. Use 12,911,415,615
as the cap, costing \(2^{-12}\) by Markov. Store hits
by slot and enumerate products incrementally, stopping
on either cap or the first overflow. Up to four million
16-byte product records use 64 MB. Even with two
ordering buffers, 32-bit slot offsets, separate hit
records, the previous working space and a segmented
public prime stream this fits 4 GiB. The coefficient
algorithm must pay for its own working storage.

The raw fixed bill is 103,408.96 seconds. Add 41
generations at 10 ns per odd and 12 µs per active
prime including lift and setup, .25 µs per proposal,
.001 second per nonidentity incidence for products
and deduplication and, when filtered, .25 µs per
slot per wheel prime. These are projections. Include
one T4 primary, its independent signed replay, handoffs
and 75 reserve days as in the [raw calendar](prime_near_raw_series.md).

| Preparation | Fixed CPU seconds | Reader at 0 ms | Reader at 1 ms | Giant loss allowance |
|---|---:|---:|---:|---:|
| 4,096 unfiltered | 158,791.20 | 20,452,434.45 s | 19,788,022.22 s | .01541127 |
| 2,301 and 6,122 filtered | 159,936.40 | 20,451,289.24 s | 19,786,877.02 s | .01372264 |

The filtered average is **3,340.62 or 3,232.09 seconds
per ordinary geometric coefficient**, including all
acquisition, validation and retries. Without line
omission the 4,096-by-41 comparison gives about
121.79 or 117.83 seconds per coefficient. A giant
loss of .01 would give a conditional filtered floor
of .50372264 with both caps and the previous execution
and answer losses. Neither the adverse tail nor
the full reader has been validated.

### Controls and reproduction

The [replay](prime_near_shared_dilates.py) matched
the primitive count on 1,667 toy labels using 23
shared dilates. Ordinary alone failed on 98, individual
prime corrections alone on four, and clipping at
31 on 14. The grouped second moment agreed on 784
divisor pairs. All 30 nontrivial square hits in the
short Pell bands had distinct residuals within each
band. Removing the width limit repeats \(m=7\) at
\(L=3,45\). Among 74 toy wheel-discarded terms three
required the Pell exception. The complete dispatch
pilot covered 180 roots and 2,803,526 true hits.
Unpadded dispatch lost 14. The reduced-cost replay
covers 150 roots and 45,878 hits with the same
negative control. An independent prime-researcher
checked 515 additional labels including a forced
\(119^2\) intersection, where omitting 119 failed,
and 122 square hits over 2,044 Pell inputs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_shared_dilates.py
~~~

Append the option --full for the long small-prime
rotation controls. The initial full dispatch run
and the filtered replay used 4.75 CPU seconds and
5.12 summed wall seconds on a low-priority M4 thread,
peak RSS 174,276,608 bytes. Auxiliary checks untimed.
No new labels, training, GPU, cloud or target powers.
