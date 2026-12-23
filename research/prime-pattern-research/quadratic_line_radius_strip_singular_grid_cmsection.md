# How many Lambert coefficients enter the prescribed parent?

## Protocol · 2026-12-19

Use the [ordinary series](quadratic_line_radius_strip_singular_grid_cmordinary.md)
with the true lag-21 residue, not the unrestricted sum.
The first \(r=d-3\) low bits of the desired section
are zero. Predict that \(U^r A\) agrees with the odd-part
square series \(V\) up to a long gap, yet
\(U^r(A/L)\) already disagrees at one, by the residue
of \(2^d-1\) at eleven. Test the proposed replacement
by \(V\) before convolution and by \(V\) only where
the gap proves it. Check separate, exact coefficients
from the appropriate section of \(A L^{2^h-1}\).

Estimate the number of distinct subscripts needed in a
literal expansion of the specific coefficient after
combining all equal arguments of \(A\), dropping the
whole known gap and the first guaranteed correction.
Use the leading shift of the true mask and count nonzero
bits of \(1/L\) by covering triangular numbers with their
positive differences. Seek at least \(2^{70000000}\)
distinct low sections and \(2^{140000000}\) remaining
subscripts. This prices a representation of the functional
on input coefficients. Allow identities between the
actual values to evade the bound.

Use odd heights \(n=2k+1\) with \(k=h+3\).
Take all \(1\le w<2^h,\ w=1\bmod4\), \(h=2,3,4\)
then 5, 6. Compare the exact contraction with direct
marks on every position, including every square content.
Check the first \(2^{2h}\) mask coefficients, all
triangular witnesses with \(a<2^h\), and the two
sections above. Require errors from dropping all
corrections on the combined windows. Check the
coefficient-one prediction on small \(d=10,20,\ldots,100\)
by odd-exponent certification at eleven. No target
powers, fitting, sieve, accelerator or cloud.

## The requested section

Put \(k=166096422,\ n=2k+1,\ d=k-2112\) and
\(m=2^{n-1}\). For a lag-21 root take
\(h=k-24,\ M=2^h\) and
\(w=1+(9+18u)2^{d-1},\ 0\le u<2^{2040}\).
The signed integers in the mask are \(y=w\bmod4M\).
Write \(K_y=(y^2-1)/8\), \(P=\sum_y t^{K_y}\)
and \(z=-K_w\bmod M\). Every \(m-K_y\) is in this
same residue. For \(C_z\sum f_i t^i=\sum f_{Mj+z}t^j\)
the exact required series is
\[
                 C_z(A/L)=C_z(A L^{M-1})/L
\]
because \(L(t)^M=L(t^M)\). The answer XORs its bits
at \(\lfloor(m-K_y)/M\rfloor\) for \(K_y<m\).
The same identity applies at intermediate depths.
In particular \(v_2(K_w)=d-3=r=166094307\).
The first \(r\) sections therefore simply retain
even coefficients.

The gap for \(U^r A\) fails at **index one** for
\(U^r(A/L)\). The latter coefficient is
\(\tau(2^d-1)/2\bmod2\). Ten divides \(d\) and
eleven does not divide \(d/10\). Since
\(2^{10}-1=3\cdot11\cdot31\), the exponent of eleven
in \(2^d-1\) is exactly one by binomial expansion.
The remaining quotient is three modulo eight, hence
nonsquare. Its divisor count is even, proving that
the bit is zero. The odd-part square series \(V\)
has first bit one. This is an obstruction to transferring
the gap through division. It does not determine the
final target coefficient.

## A finite support bound for that single mask

Let \(B=1/L=\sum B_j t^j\) and \(\kappa=K_w\).
Since \(0<w<2^h=M\), the smallest shift is \(\kappa\)
and the next is larger by
\[
               K_{w-4M}-K_w=2M^2-Mw>M^2 .
\]
Thus \([t^{\kappa+j}]PB=B_j\) throughout \(0\le j<M^2\).
This already combines all equal arguments of \(A\)
from all 23,726,567 slots in the single query.

Take an even integer \(D\le 2r\). For each
\(1\le a<2^{D/2}\), the coefficient at \(T_a=a(a+1)/2\)
in \(LB=1\) gives
\[
                      \sum_{0\le b<a} B_{T_a-T_b}=1 .
\]
So each \(a\) needs at least one witness \(j=T_a-T_b\)
with \(B_j=1\) and \(0<j<2^D\). The factorization
\(2j=(a-b)(a+b+1)\) has one odd and one even factor,
both below \(2^{D/2+1}\). Hence \(v_2(j)<D/2\).
The first factor recovers the pair once \(j\) is known,
so each \(j\) witnesses at most \(\tau(2j)\) values of \(a\).

An elementary uniform majorant suffices. For primes
\(p\ge 2^{16}\), \(e+1\le 2^e\le p^{e/16}\).
For smaller primes use \(e+1\le16\cdot2^{e/16}\)
by grouping exponents in blocks of sixteen. There
are at most 32,768 such primes including two. Therefore
\[
  \tau(2j)\le 2^{131072+(D+1)/16},\qquad
  \#\{j\text{ witnessed}\}>
       2^{D/2-1-131072-\lceil(D+1)/16\rceil}.
\]
For every witnessed \(j\), the requested Lambert
subscript \(i=m-\kappa-j\) has \(v_2(i)=v_2(j)<r\).
It exceeds \(2^{2h+47}\), since \(m=2^{2h+48}\)
and \(\kappa+j<2M^2\). Thus it lies beyond even
the first correction \(2^v(2^{v+1}+1)\) in its
own even section \(v=v_2(i)\). No shallower even
section extends that guarantee.

* At \(D=h\), the distinct \(j<M\) give more than
  **\(2^{72536101}\)** distinct residue sections of
  \(A\) modulo \(M\) for this one output.
* At \(D=2r\) there are more than **\(2^{145201445}\)**
  distinct subscripts after removing the guaranteed
  part and its first correction. The smaller exponent
  \(2r\) in the proof ensures that adding the nonzero
  shift \(\kappa\) cannot raise the two-adic valuation
  of those witnesses.

Either count rules out the direct expansion even at
one bit of traffic per listed argument. The one-answer
allowance under idealized 320 GB/s is less than
\(2^{61}\) bits. These are nonzero multipliers in a
linear functional on the Lambert coefficients. The
actual coefficients are related. The proof gives no
lower bound on an evaluation using those relations,
or on the number of input values that are themselves
one.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmsection.py)
forms \(A\) using a packed geometric progression per
odd denominator. It applies the triangular factors at
successive doubled strides, extracts the selected residue,
and divides at the reduced precision by another sequence
of triangular factors. Independent direct marks count
odd divisors up to the square root. All 341 slots on 31
parents agreed, 17 parents odd. Replacing \(A\) by \(V\)
before the same calculation failed on 5 of 7 initial
parents and 12 of 24 subsequent ones. Within the initial
mask intervals, 90 visits with valuation at least the
toy depth fell inside or at the gap and 37,935 with
lower valuation were beyond it. All 119 triangular
witness counts, their valuations and multiplicity bounds
passed. The test of the exponent of eleven passed at
the ten small heights and the production exponent.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmsection.py
~~~

The first run printed the support count at \(D=2h\).
That count alone does not control the shift valuation.
The revised target calculation uses \(D=2r\) for both
properties. The two runs used .16 and .21 M4 CPU seconds,
.42 summed wall and peak RSS 17,383,424 bytes. No full
production powers were formed. A remaining possibility
is cancellation among the Lambert progressions themselves
before multiplication by the reciprocal series.
