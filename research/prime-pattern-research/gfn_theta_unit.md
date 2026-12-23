# Fundamental negative Pell coordinates for powers of even bases

## Protocol before testing · December 21, 2026

The [physical height argument](gfn_theta_rectangle_power.md)
used \(3\nu_2(X)>\log_2 X\). Try to replace it by a
condition involving only an upper bound on the base
width. Take \(k=2^s\), \(s\ge2\), and even B with
\(2\le B\le2^{2k-s-1}\). If a norm-minus-one unit
\(X+Y\sqrt q\) with \(X=B^k\) has a fundamental unit
with integral coordinates, predict it must be that
fundamental unit. Use a prime divisor p of a putative
odd power. Write \(X=A f_p(A^2)\) and exploit both
\(f_p\equiv p\bmod A^2\) and the high power condition
at odd primes. Check a direct valuation argument and
seek an independent proof. Apply the result to
ordinary parity at *any* even 80-bit base, distinguishing
the signs at three and five. Determine integer cutoffs
using rational overestimates and test the next bit
with tighter logarithms. Do not assume a complete
census at these cutoffs.

* For \(p=3,5,7,11,13,17,19,23\) and even A through
  256 compare the polynomial, an independent recurrence
  and powers of the integral unit in the ring for
  \(A^2+1\). Verify divisibility at the common prime,
  the two-adic valuation, and the need for p prime in
  the common-factor shortcut by testing p equal to 9.
  Require a counterexample to claiming fundamentality
  from evenness alone.
* For k equal to 4, 8, 16 and 32 enumerate all even
  bases up to the smaller of 2,048 and the bound,
  and use a monotone inverse of odd powers to check
  the possible smaller coordinates without factoring
  target numbers. Reserve k equal to 32 for transfer.
  Require nontrivial cases where the old height-only
  proof fails. Test the same inverse on deliberately
  constructed proper powers. Compare the valuation
  bound for t via direct exact powering on small rows.
  Use below one M4 CPU second, no accelerator, cloud
  or physical primality tests.

## Perfect powers and the fundamental unit

Let q be a positive nonsquare integer. Let
\(X+Y\sqrt q>1\) have norm minus one with X and Y
positive integers. For \(X=B^k,\ k=2^s,\ s\ge2\), take B even,
\(2\le B\le2^{2k-s-1}\). **The given unit is fundamental.**
In the independent review the integrality hypothesis
proved redundant. Absorb the square part of q into Y,
retaining the same field and using q for its squarefree
part. Then \(qY^2=X^2+1\equiv1\bmod8\), so Y is odd
and \(q\equiv1\bmod8\). A unit with odd numerator
coordinates and denominator two would have norm
numerator zero modulo eight instead of plus or minus
four. Thus all units have integral coordinates.

If the unit were a proper power of the fundamental unit,
the exponent would be odd. Take a prime p dividing it,
and write \(X+Y\sqrt q=(A+C\sqrt q)^p\) with
\(A,C>0,\ C^2q=A^2+1\). Evenness of X forces A even,
since an odd A gives odd real part in every positive
power of this norm-minus-one unit. The expansion is
\[
 X=A f_p(A^2),\qquad
 f_p(A^2)=\sum_{\substack{1\le j\le p\\ j\ {\rm odd}}}
     \binom pj A^{j-1}(1+A^2)^{(p-j)/2}.
\]
Here \(f_p>p,\ f_p\equiv p\bmod A^2\). It is odd, so
\(\nu_2(A)=\nu_2(X)\ge k\). Since \(X>A^p\),
\(p<\log_2 B\le 2k-s-1<4k\).

* If \(p\nmid A\), then \(\gcd(A,f_p)=1\). Their
  product is a kth power so \(f_p=t^k\) for some odd
  t. Every such power is one modulo \(2^{s+2}=4k\).
  The congruence modulo \(A^2\) gives \(p=1\bmod4k\),
  impossible in the displayed range.
* If \(p\mid A\), then \(f_p\equiv p\bmod p^2\).
  Every prime of \(f_p\) other than p has valuation
  divisible by k. Thus \(f_p=pt^k\) with odd
  \(1<t<B\). We have \(t^k=1\bmod 2^{2k}\).
  Lifting the exponent instead gives
  \[
    \nu_2(t^k-1)=\nu_2(t-1)+\nu_2(t+1)+s-1
      \le 2k-s-1+s=2k-1,
  \]
  since one neighbor has valuation one and both are
  at most B. This excludes the remaining case.

The argument uses the perfect power on the entire real
coordinate. Evenness alone permits the familiar
\(268+65\sqrt{17}=(4+\sqrt{17})^3\).
For a composite exponent the common prime need not
occur just once, as \(9\mid f_9(6^2)\) illustrates.

## Application to the ordinary bit

Let \(k=2^{21},\ 2^{79}\le B<2^{80}\) with B even.
A positive ordinary bit of \(N=B^{2k}+1\) forces
\(N=qY^2\) with q prime, so the preceding proof gives
\[
 \log_2\epsilon>\log_2 X\ge79k=165675008.
\]
This also holds when B is divisible by only two to
the first power. In particular the proof covers all
in-width alternative even multipliers used for the
[aggregate interpolation test](gfn_theta_slice_power.md).
An odd prime factor of N has order \(4k\) for the
base B. The [Gaussian upper bound](gfn_theta_raw_tail.md#extending-the-bound-through-46-bits)
applies at q, and the [removed Euler factors](gfn_theta_rectangle_power.md#removing-known-negative-signs-before-the-poisson-split)
apply at three and five when those primes do not divide
B. In each such case \(N=2\bmod\ell\) gives
\((\ell/q)=-1\) by reciprocity. With only five removed
the same formula gives
\[
 L(1,\chi)<\tfrac13\log q+
   \tfrac23(\log(5/2)+\tfrac14\log5)+5/171 .
\]
Use \(\log(5/2)<.917,\ \log3<1.099,\ \log5<1.610,\)
\(\log(15/2)<2.015,\ .693<\log2<.694\). Apply the
class number formula with class number at least one
and replace the square root at the tested endpoint
by its integer part plus one.

| Negative signs used | Necessary q | Upper bound on regulator bits at cutoff | Same analytic expression at next bit |
| --- | ---: | ---: | ---: |
| None | \(>2^{47}\) | 139,937,107 | 201,810,680.1 |
| Five | \(>2^{48}\) | 145,413,520 | 209,313,287.2 |
| Three | \(>2^{49}\) | 160,095,538 | 230,295,601.7 |
| Three and five | \(>2^{50}\) | 164,521,432 | 236,325,266.6 |

The last column is a numerical sensitivity of the upper
bound. Each preceding integer ceiling lies below the
required height. Consequently **any simple strike below
the applicable cutoff gives zero ordinary parity**.
Even multiplicities are different. The original
shift-44 products already had the last two cutoffs.
The generalization extends them to other valuations
without an assumed factor census.

## Controls and cost

The [integer replay](gfn_theta_unit.py) checked 1,024
proper powers including 123 sharing the exponent prime.
The recurrence, ring multiplication, direct polynomial,
valuation rule and inverse all agreed. The exhaustive
small-base counts were

| k | Bases | Odd inverse checks | Old height test inconclusive |
| ---: | ---: | ---: | ---: |
| 4 | 16 | 6 | 6 |
| 8 | 1,024 | 2,350 | 854 |
| 16 | 1,024 | 2,350 | 854 |
| 32 | 1,024 | 2,350 | 854 |

No inverse recovered a smaller coordinate. The search
allows every odd exponent up to the height bound.
The last row was reserved for transfer. No fitted
labels or held-out physical outcomes were used.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_unit.py
~~~

One low-priority M4 run cost .14 CPU / .15 elapsed
seconds, peak 17,072,128 bytes. No GPU or cloud.
There is no saving against the [matched rectangular
model](gfn_rectangle.md#matched-cost-results) of
124,636.58 T4-years including proof and replay.
A remaining question is whether these restrictions
permit evaluating many simple-strike contributions
together without scanning all the possible primes.

### Independent strengthening

The [continued-fraction audit](gfn_theta_unit_audit.md)
found the fundamental coordinate on all 75 exact
squarefree kernels, including a denominator of 17
at \(B=40,\ k=4\). It checked 359 proper powers
among 540 negative solutions in 412 fields. The
coefficient of \(A^2\) in \(f_p\) is
\(p(p^2-1)/6\), divisible by four. Thus
\(4A^2\mid f_p-p\). For \(p\mid A\) the stronger
valuation makes \(t\ge2^{2kh+2-s}-1\) with
\(h=\nu_2(B)\). At \(p=3\) the equation forces
\(t^k-1=3(2A/3)^2\). Using \(t^{k/2}\), itself a
square, in the primitive right-triangle formula before
common-factor removal gives area three times a square.
The independent descent excludes that area. Hence any
proper power requires
\(B/2^h\ge5(2^{2kh+2-s}-1)\). The coprime case
already has the stronger exponential lower bound
\(B/2^h>2^{4kh}\). This improves the allowed base
range, with the same regulator price at 80 bits.
