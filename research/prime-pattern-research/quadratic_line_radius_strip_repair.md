# Replacing just the struck residues of an affine array

## Protocol · 2026-12-18

Keep the [positive core](quadratic_line_radius_strip.md)
and its single lower prime-density assumption. Extend
the sieve to \(2^{26}\), including every split prime
above \(2^{20}\) in the period. For each independently
drawn array, replace a struck residue at a position by
a fresh uniform allowed residue for that prime. Make
the substitution in the actual signed integer used by
the theta calculation. Test whether the resulting
positions are pairwise independent uniform survivors.
Require an explicit rule for periods, multiple strikes,
uniform sampling, high carries, clipping, failure and
extraction of the recovered candidate.

* Target five independent arrays of length \(2^{20}\),
  using a single 64-bit word each, with the fixed
  full-order norm-one tag. Charge the first oversized
  nonzero word, all edge and composite losses, and the
  probability of exhausting the sampler. Test the
  entire allowed prime fraction, using finite
  inequalities over closed subintervals. Check four
  arrays on the same assumptions. Compare with the
  original unmodified [three words](quadratic_line_radius_strip_direct.md)
  at identical proof and replay prices.
* Compare exact correction, omitting the original
  marked composites, and plain survivor deletion. Price
  the sparse correction terms, setup, transient memory,
  acquisition time and a separate direct test model.
  Verify the new period and per-residue upper bound
  using exponent arithmetic. Count repeated positions
  and all random draws, including multiple hits.
* At \(Q=35,77\), use the factor seven for repair
  with forbidden classes 1 and 6 and width four.
  Enumerate every intercept, step, pair of positions
  and all relevant repair outcomes with exact weights.
  Separately check simultaneous repairs at factors
  seven and eleven with \(Q=385\), using the classes
  2 and 9 at eleven. Require a counterexample when
  struck positions at a prime share one replacement.
* On actual signed labels take \(X=2^a\) for
  \(a=7,9,11,13\), \(L=1\), repair primes 7 and 17
  when coprime to \(A\), eight positions and the
  first admissible toy cofactor coprime to those
  primes and to position differences. Compare plain,
  filtered and corrected words to positive point
  enumeration on the final labels, including wraps,
  zero stride and multiple strikes. Check signs,
  deterministic primality and lookup on every
  recovered singleton and pair. One low-priority
  thread, no target powers or new training data.

The width-eight toy uses seven even though the first
and last indices then have a nonunit difference.
Retain this as an arithmetic control and check the
failure of the pair law separately. For unambiguous
pair tests use width four as above. For the production
sieve use a streamed outward-rounded product through
\(2^{26}\) and compare the split count to the earlier
four-class census. Charge a cap of \(2^{21}\) changed
digits over all five words and check a version charging
every deleted theta term a second time.

## Exact construction

Write \(n=2^{20}, B=2^{26}\), and preserve the
[strip](quadratic_line_radius_strip.md) with
\(X=2^{166096417}, A=X-1,\ L\) the 755,450-bit
split wheel through \(n\), \(Y=A/(L\sqrt X)\) and
\(Y_c=(1-2^{-27})Y\). For all positive labels
\(N_y=A^2-XL^2y^2\) use the usual signed odd arguments
and the binary theta marker \(c(j)\) at
\(y=1+2j\bmod 2Q\) in \([-Q,Q)\), zero beyond \(Y\).
Every prime in the core counts once per sign.

Let \(P\) be the product of the split primes in
\((n,B]\), and \(D\) the product of all primes through
\(n\). The [independent four-class census](quadratic_line_window.md)
shows that none divides \(A\). The [streamed calculation](quadratic_line_radius_strip_repair.py)
gives 1,937,662 primes in \(P\), a 47,641,987-bit
product, and
\[
 .769366107834663911265698\ \le\
 s=\prod_{q\mid P}(1-2/q)
 \ \le\ .769366107834663911302631 .
\]
For each block of 48 primes multiply the two bounds
by the exact rational product and round outwards on
the \(10^{-24}\) grid. Keep a 96-bit interval
mantissa for the product bit count. In particular
\(\lambda=\sum_{q\mid P}2/q\le-\log s<.265\).

Take \(H_0\) least above \(Y/P\) congruent to
\(P^{-1}\bmod D\). Use \(H=H_0+tD\) for the first
\(0\le t<2^{22}\) with \((H,P)=1\) and set \(Q=PH\).
Such a \(t\) exists. Each \(q\mid P\) forbids one
residue, so the excluded proportion is at most
\(\lambda/2+1937662/2^{22}<1\). One short bitmap
suffices. The central binomial estimate gives
\(\log_2 D<2^{21}\), hence
\[
           0<Q-Y\le PD\,2^{22}<2^{-150}Y .
\]
In particular \(Q=1\bmod D\), every nonzero position
difference is a unit, and the old rounding bounds
apply. The prime 6,700,417 divides \(P\). Use the
**fixed full-order** tag \(\alpha\) of order
\(641\cdot6700417\). Since \(641\nmid Q\), the tag
order does not divide any step order in this cycle.
The finite mask and its cyclic inverse both work.
An element of order 6,700,417 alone could fail here.

In each independent array take \(j_i=a+bi\bmod Q\)
for uniform independent \(a,b\bmod Q\). For each
\(q\mid P\), reduction modulo \(q\) is insensitive
to the signed wrap. There are precisely two forbidden
residues of \(j\), obtained by solving
\[
             1+2j=\pm A/(2^{83048208} L\sqrt2)\pmod q .
\]
For \(b\ne0\bmod q\), each has at most one position
in the array. If \(b=0\bmod q\) it can strike every
position. Include these events in the work and
probability bounds. For each struck pair \((i,q)\)
replace the forbidden digit by an independent
uniform allowed residue \(r_{i,q}\). An allowed
digit is obtained by skipping the two forbidden
values in order. Keep all other coordinates,
including the residue modulo \(H\). The new slot is
\[
 j_i'=j_i+\sum_{q\ {\rm striking}\ i}
    \frac{Q}{q}\left((r_{i,q}-j_i)
                   (Q/q)^{-1}\bmod q\right)\pmod Q .
\]
One may update successively, reducing after each
term. The multipliers are ordinary integers.
The final signed representative must be recomputed.
In particular the correction to the square uses
\(y'^2-y^2=2y(y'-y)+(y'-y)^2\) with the actual
wrap included.

### Why independent repairs work

An original uniform digit at \(q\) sends probability
\(1/q+2/(q(q-2))=1/(q-2)\) to each allowed value.
The digit choices over prime factors and \(H\)
are independent by CRT. Thus \(j_i'\) is exactly
uniform on the \(sQ\) survivors. Any two original
positions are independent even when some strides
are nonunits. Applying independent correction
kernels preserves this joint law. Entire arrays
use independent randomness. Forcing two struck
positions to share a uniform replacement instead
would raise their equality probability modulo \(q\)
from \(1/(q-2)\) by \(4(1-1/(q-2))/q^2\).
An independent prime-researcher checked the
construction, including the period divisibility
and cofactor search.

Every core prime is a survivor. The original
supply of more than \(2^{82292757}\) distinct
positive odd core labels is reduced by the
sieve, leaving more than \(2^{82292756}\).
Indeed complete periods have fraction \(s\)
and the last period loses at most \(P\) labels.
The collision probability for any repeated
absolute argument among \(T\) slots is at most
\(2\binom T2/(sQ)\), already in the pair law.
The new marginal \(\rho\) obeys
\[
 \frac{p}{s}\le \rho\le\frac{u}{s},\qquad
 p=(1-2^{-27})\, .87/2^{23}-2^{-100},\quad
 u=8.67\cdot10^{-7}.
\]
Only the original whole-core lower assumption
enters. No extra prime-density model for survivors
is required. The original composite and edge
charges per new slot are at most
\(\delta/s\) with \(\delta=.0004/2^{23}+2^{-45}\).

For later conditioning, fixing a surviving residue
modulo \(P\) leaves \(H>2^{82292758-47708000}\)
consecutive lifts. Represent them on one signed
step-\(2P\) interval. Delete the additional split
primes from the [one-slope ideal bound](quadratic_line_radius_moments.md).
This costs a factor at most
\(\prod(1-1/q)^{-2}\le1/s\). Clip labels outside
the core to zero. With \(z=2^{16895000}\), the
Selberg square endpoint is below \(2^{-600}\).
The conditional prime probability is bounded by
\[
 \frac{7.696031554}
 {s\cdot .31161166(16895000-20)\log 2}
       +2^{-600}<2.75\cdot10^{-6}.
\]
This cap is unconditional and is not used as
the success density.

## Work limits and probability

Generate ten affine parameters from ten independent
82,292,888-bit blocks by rejection of the final
incomplete interval before reducing modulo \(Q\).
Allow each replacement up to four independent 64-bit
attempts using the same rule modulo \(q-2\).
Each attempt fails with probability below \(2^{-38}\).
For a hard cap of \(2^{21}\) replacement digits
this costs at most 169,974,974 random bytes,
with combined exhaustion chance below \(2^{-100}\).

For \(T=5n\) the number of struck digits has mean
\(T\lambda<1389363.2\) and variance at most its mean.
Indeed indicators at distinct positions are pairwise
independent and within one slot the original digits
are independent. Chebyshev gives excess probability
below .000002774 for the cap. Couple to unrestricted
sampling and subtract this probability rather than
assuming the accepted draws retain their pair law.
The expected number of **positions** changed is
\(T(1-s)=1209185.82\ldots\), including multiple
digit hits only once.

For the [whole-word priority rule](quadratic_line_radius_strip_direct.md)
use \(h=n\rho-\binom n2\rho^2\),
\(d=\binom n2\rho^2/3\). A singleton or pair has
probability at least \(h\), and larger supports
cost at most \(d\). From a lower-priority floor \(f\)
use \(h+(1-h-d)f\), starting from zero. For each
of 512 equal closed subintervals of the allowed
density range take the smaller endpoint of \(h\)
and the larger endpoint of \(d\). All multipliers
are nonnegative. Subtract \(T\delta/s\) and the
sampler losses. The four-call check uses the same
conservative cap loss even though it samples less.

| Words | Sieve range used | Lower endpoint | Whole interval | Also retaining the old struck marks |
| ---: | --- | ---: | ---: | ---: |
| 5 | .76788–.77061 | .50126842 | .50117259 | .50092244 |
| 4 | Streamed | .42823165 | .42816862 | .42796850 |
| 5 | Streamed | .50181282 | **.50171697** | **.50146682** |

The final column uses the following actual scalar.
For \(I\) the positions with at least one change,
write
\[
  V_0=\sum_{i<n}\alpha^i c(j_i),\qquad
  V'=V_0+\sum_{i\in I}\alpha^i\{c(j_i)+c(j_i')\}.
\]
This is exact in characteristic two. Dropping the
\(c(j_i)\) terms **in the correction sum** leaves
\(V_0+\sum_{i\in I}\alpha^i c(j_i')\). Its additional
false marks come only from struck originals and
are charged by a further \(T\delta\) over all slots.
Both schemes decode the first nonzero answer, map
the chosen index back to its corrected representative,
check core membership, prove deterministically by
the quarter exponent and repeat independently.
The relaxed version preserves the original geometric
mask at the price of extra corrected taps.

## Acquisition and price

Compared with 7,340,032 positions and three words,
the corrected schedule uses 5,242,880 final positions
and five words, a reduction of \(2/7\) in position
count and 128 more answer bits. On the original three
arrays the identical additional sieve leaves
\(7340032s=5647171.85\ldots\) expected survivors
up to a boundary error below \(7340032P/Q_{\rm old}\).
The new final count is 7.16% lower on that comparison.
The relaxed expansion exceeds both survivor counts.
Plain deletion in five
arrays would leave only \(sT\) expected positions and
retain the original unconditioned prime marginal per
nominal index. The gain here comes from refilling
the struck positions. Each corrected label still
needs its actual bit or a joint method for the word.
The [mixed-stride analysis](quadratic_line_radius_strip_pieces.md)
prices representing the new support by geometric
progressions.

For preparation, budget the two prime products,
integer square root, selection of \(H\), and root
generation at each \(q\). Each of 9,688,310
array-prime combinations needs the two small residues
of the input parameters and a stride inversion or
zero test. Wide reductions can be batched by a
product and remainder tree. A flat table at four
32-bit words per prime uses 31,002,592 bytes. A
packed array of index, prime and correction at
12 bytes per strike costs at most 24 MiB at the cap.
These are component sizes. A full tree, wide
buffers and the coefficient algorithm need their
own memory. Streaming a single \(Q/q\) per changed
digit could itself read 21.58 TB at the cap.
Actual machine time for these operations is open.

The [365-day price](quadratic_line_radius_moments.md)
reserves 75 days for setup, sampling, retries,
reconstruction and validation, charges 1 ms per
nominal position, and allocates two full proof
paths of 25.722–38.582 days each. Five answers
have average budgets of 4,121,213 / 4,054,775 /
3,676,744 seconds at free, 1 ms and full-square
doubling prices. Direct expansion would have
3.506–3.930 seconds per final position. Expanding
the relaxed form includes an average of 6,452,066
original and corrected taps, allowing 2.849–3.194
seconds apiece. At density \(p/s\), independent
**individual** survivor trials would require
\(\lceil\log(.5)/\log(1-p/s)\rceil=5141966\)
attempts. At 1 ms generation, 75 reserve days and
one additional verification path this is 362,355
to 543,532 modeled T4-years. The five-array law
uses pairwise independence within each array and
the priority calculation above, not independent
trials. The end-to-end one-year cost is unverified.

## Replay

The [control](quadratic_line_radius_strip_repair.py)
used 2.54 user and .19 system seconds, 3.26 wall
seconds and 93,765,632 bytes peak RSS on the M4.
The streamed prime products used .617 CPU seconds.
At periods 35, 77 and 385 there were 932,274 actual
input pair draws and 625, 3,025 and 50,625 distinct
repaired pairs respectively. Every output pair at a
given period had equal mass. All shared-digit controls
failed independence. Across the signed miniature
inputs, 170 positive residues passed the independent
primality comparisons. There were 672 multiple
strikes and 3,808 word checks. The repaired answer
differed from plain deletion 971 times, and deletion
changed the original word 91 times. All 1,423
singleton and pair recoveries agreed with the
direct positive-point flags. The tests use
deterministic allowed digits for the arithmetic
checks and the full kernels for the pair checks.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_repair.py
~~~
