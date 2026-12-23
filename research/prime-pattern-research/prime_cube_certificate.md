# Certification on the 23-bit cube with a deeper wheel

## Parameters and interval

Keep \(k=166096404,\ H=2k,\ X=2^H\), the circle \(M=8X\) and
\(C=2048\) of the [rounded sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Let \(W\) be the odd primorial through \(2^{20}\), and write
\(w=\operatorname{bits}(W)\). The [earlier directed
scan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.md)
gives 1,510,925 bits for the product starting at five. Including
three gives \(w\in\{1510926,1510927\}\). Both choices are covered
in the pricing below.

Use the smallest odd \(\ell\ge w+457\), and set
\[
 d=k-\ell,\quad D=2^d,\quad S=2D,\quad m=SW,\qquad
 K=2^{k+\ell-w-8},\qquad Y=\lfloor X/(256m)\rfloor.
\]
The same proof and distance arguments work for larger odd \(\ell\)
through 1,999,999. In particular \(k-2000000\le d\) and \(d\) is
odd. Scaling the anchor with the progression step gives
\[
          2^{-8}\le mK/X<2^{-7},\qquad K/2\le Y<K .
\]
The bound on \(Y/K\) matters in the shift transfer. Holding \(K\)
fixed while lowering \(d\) by thousands of additional bits can
invalidate that bound.

Take the odd representative \(0<c_0<2W\) with \(Dc_0=2\bmod W\).
For \(A_0=m\lceil3X/(4m)\rceil+Dc_0-1\) the labels are
\[
 N_e=A_0+m(a+e\cdot\Delta)=Dc_e-1,\qquad
       0\le a<K,\quad 0\le\Delta_j<Y,\quad e\in\{0,1\}^{23}.
\]
Since \(A_0<3X/4+2m,\ mK<X/128,\ 23mY\le23X/256\), all labels
lie in \((3X/4,7X/8)\) and have [100 million decimal
digits](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md).
Every \(c_e\) is odd, \(N_e=1\bmod W\) and \(N_e=7\bmod24\).
The assertions below also apply if the residue at five alone is
changed to two as described at the end.

## Primitive marks and the certificate

The positive primitive \(x^2+3y^2=N\) parity equals the prime
indicator on this entire interval. Here \(x=2u\) with \(u,y\) odd
by reduction modulo eight, so it is exactly the primitive version
of the [circle marker](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
To see the count, factor in the Eisenstein integers, with
\(\omega=(-1+\sqrt{-3})/2\). An inert prime divisor forces a
common divisor of \(x,y\). With only split primes present, each
prime power must go wholly to one of its two conjugate factors
for a primitive representation. For each of the \(2^{\omega(N)}\)
choices, where \(\omega(N)\) counts distinct prime divisors, two
of the six unit multiples reduce to one modulo two in
\(\mathbb F_4\). These are precisely the elements of odd norm
of the form \(x+y\sqrt{-3}=(x+y)+2y\omega\). Both coordinates
are nonzero since \(N\) is neither a square nor divisible by three.
Dividing by four sign choices gives \(2^{\omega(N)-1}\) positive
primitive pairs. Thus an odd count forces a split prime power.
Every prime in this progression splits.

If \(N=p^a\), the exponent is odd since \(N=7\bmod8\). Odd
powering permutes the units modulo \(D\), so \(p=-1\bmod D\).
But \(3(d-1)>H\) throughout the allowed range, hence
\((D-1)^3>X\). This excludes every higher odd power.

For the actual proof use \(V_0=2,\ V_1=4,\ V_{j+1}=4V_j-V_{j-1}\)
and test \(V_{(N+1)/4}=0\bmod N\). For prime \(N\), the roots
\(\alpha,\alpha^{-1}\) of \(x^2-4x+1\) are interchanged by
Frobenius, because \((3/N)=-1\). Also \((2/N)=1\). From
\((\alpha+1)^2=6\alpha\) one obtains
\(\alpha^{(N+1)/2}=-1\), proving necessity. Conversely a zero
forces this negative half-power at every prime divisor \(p\mid N\).
The order has exact two-part \(D\), since \(N+1=Dc\) with \(c\)
odd. The order divides \(p-1\) or \(p+1\) by Frobenius.

Every prime divisor therefore equals \(\pm1\bmod D\). If \(N\)
is composite, select a divisor \(p=-1\bmod D\), which exists
since \(N=-1\bmod D\). Its cofactor is greater than one and
equals one modulo \(D\). Thus
\[
 N=(Df-1)(Dg+1),\qquad c=Dfg+f-g,\qquad
 \operatorname{dist}(c,D\mathbb Z)\le |f-g|
         <\max(f,g)\le(c-1)/(D-1).
\]
The last inequality follows by taking \(f,g\ge1\) in the
expression for \(c\). Since \(N+1\le7X/8\) and \(D>8\),
\[
              (c-1)/(D-1)<2^{H-2d}=2^{2\ell}.
\]
Require distance at least \(2^{2\ell}\) on the decoded candidate.
At fixed shifts \(c_e\) varies with the anchor in steps of \(2W\).
Since \(K\) is divisible by \(D/2\), it is uniform on the odd
residues modulo \(D\). Exactly \(2^{2\ell}\) such residues are
too close to zero, counting both ends. The probability of any
failure on the whole cube is at most
\[
                   2^{23+2\ell+1-d}=2^{3\ell+24-k}
                                    \le2^{-160096380}.
\]
It suffices to debit this risk once. No statistical assumption
about primes is needed for the marker or the distance argument.

## Price of the two trace-four paths

The [integer half-trace ladders](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
have \(b=H-d-1=k+\ell-1\) prefix bits after the initial one
and \(z=d-2\) terminal doublings, exactly since
\(3X/4<N<7X/8\). The primary path uses \(U_j=V_j/2\) and the
replay uses \(-(-1)^jU_j\). Each path is budgeted
\[
   2b+z=3k+\ell-4\ \text{squares},\qquad
   4b+z+2=5k+3\ell-4\ \text{linear operations}.
\]
The counts include the upper allowance for conversion. The
replay reconstructs the candidate and runs the other recurrence
from the start. Independent verification requires its own
implementation and execution.

| \(w\) | \(\ell\) | \(d\) | \(\log_2 K\) | Combined squares | Combined linear upper |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,510,926 | 1,511,383 | 164,585,021 | 166,096,853 | 999,601,182 | 1,670,032,330 |
| 1,510,927 | 1,511,385 | 164,585,019 | 166,096,854 | 999,601,186 | 1,670,032,342 |

At the [provisional rates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
of .0066899224 T4 seconds per square and zero to .001 seconds
per linear operation, the combined price lies between
**1,857.570 and 2,321.469 T4-hours**, less than 96.728 T4-days
at the upper rate. The deeper wheel adds about 5.61 to 8.13 hours
to the earlier pair of paths. Each further unit of \(\ell\)
would add two squares and six linear operations across both
paths. The permissible step in \(\ell\) is two.

Using 365 days, reserving 75 days and two setup hours, and
rounding **down** to full seconds leaves
**16,691,513–18,361,545 seconds** for acquisition. This is about
1.990–2.189 seconds per physical slot, including generation,
reading the coefficient, memory, checks and retries. It charges
one successful primary test and its replay. Any further attempts
must be separately budgeted.

## Storage and setup

The accepted anchor and 23 pairs of 103-bit denominator and
92-bit numerator occupy at most 20,762,668 packed bytes.
The odd wheel takes at most 188,866 bytes. Charge a prime sieve
through \(2^{20}\), the primorial product, the CRT representative,
the progression start, the capped random sampler and its prime
checks. Only the compact grid description is included in the
accepted-input count.

For the [circle shifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md),
put \(P=\prod_{j=1}^{23}r_j<2^{2369}\) and \(R=M-CmY\). One
remainder of \(2^{H+2-d}\) modulo \(CWP\), followed by division
by \(CW\), yields \(Y\bmod P\) and \(R/S\) as quotient and
remainder. The modulus has at most 1,513,307 bits, and binary
powering uses at most 27 squarings and 27 doublings after the
leading bit. The integer shift data
\[
 \frac{u_j}S=\frac{P}{r_j}
       \left(b_j\frac RS+W(CYb_j\bmod r_j)\right)<2WP
\]
fit in 1,513,297 bits each, or at most 4,350,749 bytes for
23 separately packed entries. The \(u_j/8\) have at least
\(d-2\) common low zero bits. This guaranteed common section
is roughly 1.51 million bits shorter than on the earlier wheel.
Any reader that depends on its length needs to be repriced.
Computing \(A=A_0+ma\) still requires the dense anchor product.
For a decoded tag the identity
\(PN_e=PA+M\sum_j e_j(P/r_j)b_j-\sum_j e_j u_j\)
recovers the original label by exact division.

Keep the 48-bit field and tag generator of order \(2^{24}+1\).
The admitted exponents are now \(0\le I<2^{23}\), so 2,897 baby
steps and at most 2,897 giant steps per recovered root suffice.
Naively shrinking the group order to \(2^{23}+1\) creates a
three-cycle. If \(y=\zeta^{2796203}\) then \(1+y=y^2\), and
all three exponents \(0,2796203,5592406\) would be admitted.
The [one-or-two decoder](prime_cube_seven.md) would confuse a pair
with a singleton.

One full modulus and two full trace words occupy 124,572,303
packed bytes. Additional workspace for modular arithmetic, the
reader, checkpoints and independent verification depends on the
implementation. The input sizes above are neither a working-set
estimate for that reader nor a timing measurement.

## Optional change at five

With the original residue \(N=1\bmod5\), trace three fails on
prime labels. Its discriminant five is a square, so the order
divides \(N-1\), whose two-part is only two. More generally any
odd integer trace \(t\) with \(t^2-4\) supported on wheel primes
has \(( (t^2-4)/N)=1\) on that progression by reciprocity,
since \(t^2-4=1\bmod4\). In the full-trace identities
\[
 V_{2j}=V_j^2-2,\qquad
 V_{2j+1}=(V_{j+1}\pm V_j)^2/(t\pm2)\mp2
\]
a denominator of \(1\) or \(-1\) requires \(t\in\{-3,-1,1,3\}\).
Traces \(\pm1\) have bounded root order. This rules out a free
denominator in this particular ladder on the original wheel.

Instead take \(Dc_0=3\bmod5\) and \(Dc_0=2\) at every other
odd wheel prime, still choosing the odd representative. This gives
\(N=2\bmod5\) and retains \(N=7\bmod24\). The density calculation
uses a reduced residue at five, and the marker and distance
arguments above still apply. For a prime the roots of
\(x^2-3x+1\) are now interchanged, with
\((\alpha+1)^2=5\alpha\) and \((5/N)=-1\), so the same order
proof applies. Conversely all prime divisors are coprime to
ten, and trace zero gives the same order restriction and
distance contradiction.

Use the [trace-three primary](quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.md)
starting at \((3,7)\), with middle term
\((V_{j+1}-V_j)^2+2\) and the indicated even neighbor.
It takes \(2b+z\) squares and \(3b+z\) linear operations. Use
the independent signed trace-four path from \((2,-7)\) for
verification. Both test zero at the final index, using different
discriminants. No agreement of intermediate residues is required.

The combined linear allowance becomes 1,502,424,542 or
1,502,424,552 with the same respective square counts in the
table. The upper price is below **2,274.912 T4-hours**, leaving
at least **16,859,121 acquisition seconds** at the upper rate.
Relative to the older shallow-wheel trace-four pair, the largest
square increase is 3,018,676 and the smallest linear saving is
158,551,762. At the assumed square rate a linear charge of at
least .128 ms offsets that increase. The square-only price
still increases. No production benchmark establishes a faster
square count or the acquisition time.
