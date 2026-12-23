# Supplying a known part of the ordinary center

## Protocol · 2026-12-19

For the [ordinary masked query](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
test whether drawing centers until their odd factors are
small can make an explicit odd-prime transfer affordable.
Bound the smooth part under the original distribution,
then bound the number of distinct fully smooth centers
even if a different distribution is allowed. Compare to
the support required by the current packing and conic
estimates. First allow primes through \(2^{70}\), then
through \(2^{75}\), above a full year of \(10^{15}\)
branch visits per second.

Try forcing one large known power of an inert prime,
and then a product of independently supplied inert
primes. Require selection at five, the uniform distance
and square-error debits, the terminal collision estimate
and the projected price through proof and replay. Use
the same 24 answers and mark debit .000788. Test the
new masks and progression slopes on widths 16 and 20,
then 24 and 28. Test the two-draw distance bound on
small exact residue boxes. Reject an identity at any
failure. Use only small integers, with no large powers
or center generation.

## Almost no fully smooth centers in the original box

Use the original \(B=2^{20}\), odd primorial \(C\)
through \(B\), \(R=107245323,\ U=105148096\) and
\(Y=2^{R+1}-Cu\) for uniform \(0\le u<2^U\).
Every odd prime divisor of \(Y\) exceeds \(B\).

Put \(Z=2^k,\ k\ge20\), and let \(Y_{\le Z}\) be the
full part of \(Y\) supported on primes at most \(Z\),
including two. If \(Y_{\le Z}\ge2^h,\ h+k\le U\),
multiply its factors until first reaching \(2^h\).
The resulting divisor \(b\) is less than \(2^{h+k}\).
The probability of \(b\mid Y\) is at most
\(1/b+2^{-U}\le2/b\) because \(\gcd(b,C)=1\).
Using \(s=1-1/k\), sum over all possible divisors:
\[
 \Pr(Y_{\le Z}\ge 2^h)
 \le 2\cdot2^{-h/k}
       \prod_{\substack{p\le Z\\p\nmid C}}(1-p^{-s})^{-1}
 \le 6\cdot2^{-h/k}\frac{Z(Z-1)}{B(B-1)} .
\]
The factor at two is below three. At all other eligible
primes \(p^{-s}\le2/p\), so using every integer above
\(B\) gives a telescoping product. For \(h=100000000\)
and \(k=64\) the bound is **below \(2^{-1562400}\)**.
This also bounds the chance of full smoothness. The
estimate concerns rejection sampling under the original
law, including the isolated draw \(u=0\).

## How many centers does the current bound require?

Keep \(K=166490646,\ H=2K+3,\ d=K-W,\ M=W-75\) and
\(R=K-d/2\), with \(d>2W+7\). In particular \(R+1<111000000\).
Count **all** \(Y\le2^{R+1}\) with prime factors either
two or in \((B,2^{75}]\), even discarding the upper and
lower interval and progression restrictions except this
size bound. For each such \(Y\), charge
\((2^{R+1}/Y)^{.73}\ge1\). Extending the resulting sum
to an Euler product gives the following base-two log bound:
\[
 .73(R+1)+2+
   1.5\left(8+\frac8{30}\frac{2^{20}\cdot(5/4)}{.27}\right)
 <82975000.
\]
Indeed the prime two costs less than two bits. For larger
primes \(p>B\) use
\(-\log_2(1-p^{-.73})\le1.5p^{-.73}\) since
\(p^{-.73}<2^{-14}\). Each of the eight invertible
residue classes modulo 30 contributes at most
\(1+(2^{75})^{.27}/(30\cdot.27)\) by integration,
and \(2^{.25}<5/4\).

Let \(2^{-E}\) be the largest point probability of any
center distribution, independent of \(v\). There are at
least \(2^E\) distinct centers. The current
[large-square proof](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
charges the constant term in its box count up to
\(2^z\) by \(3\cdot2^{z-M-E}\), using an integer sum
over the possible primes. The subsequent conic bound
charges every residual below \(2^{H-2z}\), conditional
on the center. Even replacing the representation allowance
by one leaves the upper expression \(2^{H-2z-M}\).
For both of these **particular upper estimates** to be
below one requires
\[
          z<M+E,\qquad z>(H-M)/2,\qquad
          E>(H-3M)/2>83245400 .
\]
There are too few fully smooth centers for this proof
template. Improving the packing or residual charge, or
grouping many branches of a large prime, remains possible.
The support comparison gives no lower bound on the true
false-mark probability.

## A forced odd part and a remaining uniform parameter

Increase \(W\) to 55,000,000, retaining \(B,C\). Put
\[
 \begin{gathered}
 d=111490646,\quad R=110745323,\quad M=54999925,\quad
 p=1048589,\quad A=p^{1150000},\\
 l=23000000,\qquad 2^l\le A<2^{l+32},\qquad
 V=R-75-2B-l-32=85648064 .
 \end{gathered}
\]
Trial division certifies \(p\) prime, and \(p=5\bmod8\)
is inert for two. The size estimate follows from
\(p=2^{20}+13\) and \(1150000\cdot13/2^{20}<32\log 2\).
Compute the least nonnegative residue
\(u_0=2^{R+1}C^{-1}\bmod A\), and use
\[
 \begin{split}
  u&=u_0+At,\qquad 0\le t<2^V,\quad 0\le v<2^M,\\
  Y&=2^{R+1}-Cu=A Z,\qquad
  Z=(2^{R+1}-Cu_0)/A-Ct,\qquad y=2^{d/2}Y,\\
  b_i&=27+90v+i2^{W-a},\qquad x_i=1+2^{d-1}b_i,\qquad
  N_i=2y^2-x_i^2.
 \end{split}
\]
Draw the free parameters independently and uniformly,
afresh at each of the five lags. Then \(Cu<2^{R-75}\).
The [same geometry](quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.md)
gives the same signed positions and digit counts,
\(x_0=0\bmod5,\ 2y^2=3\bmod5\), and no proper powers
since \(3(d-1)>H\). Keep \(x_i=0,\pm1\bmod5\).
Use the ordinary mask through \(B\) and additionally
strike \(p\mid x_i\). At this prime \(p\mid Y\) makes
\(p^2\mid N_i\) equivalent to \(p\mid x_i\). Removing
these composites restores unit progression slopes at
every prime needed for the error estimates. The active
primes in the terminal sieve are unaffected by the extra
factor because it is inert.

### Distance for a shorter progression

Put \(D=2^d,\ L=2^{2W+5}\). Retain the same distance
test \(\|2Y^2-D/4\|_D>L\), sufficient for every position.
The old count \(16L/2^V\) is now vacuous. Write
\(t=t_0+2^{d/2}n\) with independent low and high parts,
the latter of length \(h=V-d/2=29902741\) bits.
Let \(P_{\rm bad}\) be the probability of failing the test.
Draw two independent high parts \(n,n'\) with the same
low part. By the second moment inequality the probability
that both fail is at least \(P_{\rm bad}^2\).

For fixed \(n\ne n'\), the difference of the two doubled
squares is
\[
     -2^{d/2+2}CA\,Y(t_0)(n-n')\bmod D .
\]
Since \(CA\) is odd, \(Y(t_0)\) is uniform modulo
\(2^{d/2}\). The difference is uniform on a subgroup
of size \(2^{d/2-2-v_2(n-n')}\ge2^{d-V-1}\).
Two bad draws require distance at most \(2L\) from zero.
Counting multiples in that window gives
\[
 P_{\rm bad}^2
 \le2^{-h}+4L/D+2^{-(d-V-1)}
 =2^{-29902741}+2^{-1490639}+2^{-25842581}.
\]
Hence a failure costs below \(2^{-745300}\) per group.
Charge the whole failure event without resampling.

### Remaining square errors

Apply the [three square-divisor ranges](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
with \(V\) replacing \(U\), omitting the supplied prime.
The norm differences still lie in the same rescaled
rectangle because \(Cu<2^{R-75}\). The two decaying
packing exponents become \(-29902741,-4805429\).
The upper packing cutoff is \(2^{140647861}\), leaving
a residual less than \(2^{51685573}\).

To average the number of representations of the
residual use
\[
 \tau(2y^2)\le(d+2)\tau(A^2)\tau_3(Z),\qquad
                 Z\le2^{R+1-l}.
\]
This inequality also covers \(\gcd(A,Z)>1\).
Sum over the shortened range of \(Z\) using
\(\sum_{n\le X}\tau_3(n)\le X(1+\log X)^2\).
The conic debit per slot is bounded by
\[
 6(d+2)(2\cdot1150000+1)(R+2)^2
 2^{51685573-M+R+1-l-V}
 <2^{120-1217092}.
\]
The active-prime loss in the single-cofactor sieve
uses only the possible factors of \(Z\) and that
cofactor. The previous multiplier eight suffices,
and the harmonic denominator increases. The small-prime
bounds, finite endpoints and distance loss give total
debit below **.000738** over the five groups.
The terminal collision product still uses the affine
unit slope \(CA\) at every active prime above \(B\),
with \(V>40\cdot2048+2048\).

### Random known products

Alternatively sample any product \(A\) of inert primes
\(B<p<2^{32}\), with the factors supplied, until the
product first reaches \(2^{22000000}\). This gives
\(l=22000000,\ A<2^{l+32}\). Choose this product before
drawing \(t,v\), and mask each distinct supplied prime.
All bounds above are conditional on the chosen product.
At most 1,100,001 prime factors occur with multiplicity.
The divisor multiplier satisfies
\(\tau(A^2)\le3^{\Omega(A)}<2^{2200004}\), whereas
the exponent before that multiplier is \(-3217092\).
The distance and packing bounds still leave over
\(2^{256}\) in slack against unit error. Repeated
primes are allowed, including a fixed list or sampling
from a precomputed short list. This gives a genuinely
random supplied part without assuming an unknown
center can be decomposed. The residual \(Z\) still
needs its own evaluation.

## Cost and checks

At the [ordinary rates](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
the two inputs take eight and sixteen chunks.
Charge 52 microseconds per terminal prime, giving
18.90827 serialized M4-days. The mixed product's
extra strikes cost at most 295 seconds for five groups,
using one root per supplied prime, the same visit
price and 50 ns per strike on at most
\(142359399\cdot1100001/B+5\cdot1100001\) indices.
The fixed product needs just one extra root per group.
Allow an hour for all setup including the original
masks, these strikes, supplied factor generation, product
and residue construction, and decoding. This rate for
the new construction has not been measured.

The two dense proof paths use 554,471,940 modular squares
each. Proof and independent replay cost 86.06894–111.78257
T4-days. With 75 reserve days the projected allowance
is **6.63614–7.70754 T4-days per answer**. Retaining
.000788 for the mark and distance debit, .002 for
acquisition and 1.0023 for wheel inflation gives conditional
floors .50020447 and .50224326 at \(\delta=672,1024\).
They require fresh 5% adverse genuine-prime moments on
the chosen population.

Even for the repeated prime, simply counting \(p+1\)
neighbors once per level would give 1,205,878,500,000
branch visits. This model would require combining all
prior contributions at each level. It omits the growth
of distinct [projected rows](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md),
and \(Z\) can still require 87,745,324 bits. The construction
supplies part of the input. Neither transfer nor parity
acquisition has a demonstrated runtime.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddsupply.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddsupply.py)
checked 12,960 toy slots with repeated and mixed factors.
The additional mask caught 624 positions after selection
and the previous strikes. All 64 residual-root checks,
41,600 distance choices and 6,571 jointly bad pairs agreed
with the predictions. All 28 tested boxes had nontrivial
distance bounds and both successes and failures.
The initial calculation, larger smooth cutoff and mixed
case used **.21 M4 CPU seconds** together, .25 wall,
20,234,240 bytes peak RSS. No production powers, GPU,
training, physical sieve or cloud.
