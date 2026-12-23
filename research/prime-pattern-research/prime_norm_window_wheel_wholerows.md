# One narrow triangle for a complete class of norms

## Protocol · December 20, 2026

Use the [complete class schedule](prime_norm_window_wheel_dissect.md)
at \(H=325221,\ m=163,\ d=m2^j\) along each recovery path.
Write \(A=N_u,\ M=dJ,\ b=1+\lfloor(H-1-u)/d\rfloor\),
\(T=A+(b-1)M\). Predict that the sum of positive
\(x^2+2y^2\) counts over this class equals the count of
points in one rational triangle, with a single exceptional
straight cut. Keep only one congruence, even across the two
carry cases. Test the identity as an integer count before
reducing modulo two.

* Put \(\tau=\sqrt{-2},\ k=66,\ p=1+2(33)^2=2179,\ h=37\)
  and \(S=2p^{2h-1}\). For each \(z=a+c\tau\) require
  \(0<kc<a\le\lfloor\sqrt{ST}\rfloor\) and
  \(a^2+2c^2=SA\bmod SM\). Partition the quadrant by
  successive rotations of angle \(2\arg(k+\tau)\). Test
  whether the powers of the two conjugate factors above
  \(p\) identify a unique inverse rotation automatically.
  On the outermost rotation test one extra linear inequality
  selected by a residue modulo \(p\). Prove that no active
  seam can be lost at a strict boundary and no extra radial
  level can enter even on the longest initial class.
* Compare with literal positive counts on two disjoint
  miniature ranges, complete classes and descendants.
  For brute force in the transformed region use the smaller
  odd analogue \(k=3,\ p=11,\ h=2,\ S=11^3,\ b\le4\).
  Separately exercise the physical rotation coefficients on
  small norm values by enumerating all possible inverse
  rotations. Force errors by dropping the seam test, dropping
  the scale from the modulus and exceeding the radial limit.
  Check the exact angular inequalities and wheel coprimality.
  Reject on any discrepancy in the supported ranges.
* Price the remaining operation on the 16-panel calendar
  with all previous setup, proof and replay charges. Test
  whether enumerating columns **after** all fixed wheel,
  class and rotation congruences can be cheap. Attempt a
  deterministic lower bound above \(2^{6000000}\) surviving
  columns by fixing just one admissible CRT class. Include
  the seam there as well. An exact evaluator would still
  have to enforce the remaining slope congruence. Use one
  low-priority offline thread, under about one CPU second,
  symbolic production sizes, no fitting, cloud or GPU.

### Refinement after the first replay

The fixed-class calculation gives over \(2^{6962013}\)
columns before the odd slope. For a primitive panel now
test the stronger filter that checks existence of an
unrestricted horizontal coordinate at **every** prime
power of \(SM\), including the slope. Restrict the vertical
coordinate only modulo \(24p\), then require a nonzero
square at each other odd prime. Use completion with the
prime Kloosterman bound on the product of these predicates.
Predict more than \(2^{157110669}\) vertical columns after
this filter, even imposing the seam condition. Check
small complete transforms, both signs of the zero-frequency
correction, intervals on products of small primes, dyadic
square conditions and the physical exponents. Reject the
bound on a single violation. Keep the exact horizontal
clip as a separate requirement.

## Result

One triangle and a single straight correction give the
**integer sum** of the representation counts over an entire
class, including every recovery query. The construction
eliminates the two coordinate lists and quotient carries
from the specification. It introduces an 811-bit scale
factor. The remaining operation is counting solutions to
one quadratic congruence in a triangle.

A reader that enumerates one vertical coordinate per
locally soluble column has **more than \(2^{157110669}\)**
columns in a single primitive class, even after checking
every prime power in the scaled modulus and imposing the
seam rule. This count permits horizontal roots beyond
the finite clip. It rules out enumerating those roots
before testing the clip. It leaves direct summation over
the clipped region open.

### The one-triangle formula

For \(N_i=N_0+iJ\) on the [extended line](prime_norm_window_wheel_dissect.md)
we have \(X<N_0<J,\ X=2^{2r},\ r=166096404\), and
\[
 J=18DPw,\quad D=2^{110730965},\quad
 P=\prod_{5\le q\le2^{25}}q,\quad w=2^{173058923}+1+2t'
\]
with the product over primes. On every queried class use
\(A=N_u,\ M=dJ,\ b,T\) as in the protocol. Then
\(0<A<M,\ b\le1996,\ T<bM\). The labels are 17 modulo
72 and 1 modulo every prime in \(P\).

In \(\mathbb Z[\tau]\), \(\tau=\sqrt{-2}\), let
\(Q(a+c\tau)=a^2+2c^2\). Write \(k=66,\ h=37\),
\(\beta=1-33\tau,\ p=2179=Q(\beta)\), and
\(S=2p^{73}\). The edge normal \(u_*+v_*\tau\) is
\((66+\tau)^{73}/2^{36}\). Put \(U=\lfloor\sqrt{ST}\rfloor\).
Count the integer pairs
\[
 0<66c<a\le U,\qquad a^2+2c^2\equiv SA\pmod{SM}.
 \tag{1}
\]
Discard precisely those pairs also satisfying
\[
 33a+c\ne0\bmod p,\qquad u_*a\le2v_*c.                 \tag{2}
\]
The result is \(\sum_{i=0}^{b-1}\#\{x,y>0:x^2+2y^2=A+iM\}\).
Use its parity for the reply.

First, any point in (1) has \(Q(z)=S(A+iM)\) for
\(z=a+c\tau\) and \(i\ge0\), by \(A<M\). Also
\[
  Q(z)<a^2(1+2/k^2)\le ST(1+2/k^2)<S(T+M)
\]
because \(b\le k^2/2=2178\). Thus every such point lies
at a desired level. In the other direction the height
cap on \(a\) is automatic for every desired level. This
argument uses both the zero starting quotient and the gap
after the last allowed level. It requires no bound on a
fractional part of a square root.

### Recovering the angular sector from the norm

Write \(\theta=\arg(k+\tau)\) in the complex embedding.
For \(0\le j<h\) use the integral normals
\[
 \lambda_j=p^{h-1-j}\frac{(k+\tau)^{2j+1}}{2^j}
           =(-1)^j\tau\beta^{h+j}\bar\beta^{h-1-j},
 \qquad \lambda_{-1-j}=\bar\lambda_j .
\]
Each has norm \(S\) and angle \((2j+1)\theta\), for
\(-h\le j<h\). The last positive center obeys
\((2h-1)\theta<\pi/2<2h\theta\). The replay checks
positive real and imaginary parts at every positive center
and \(k u_*<2v_*\) at the last. Successive angles differ
by \(2\theta<\pi/2\), so these checks also exclude an
unobserved turn around the circle.

The ring is norm-Euclidean by rounding the two coordinates
separately, which leaves normalized error at most \(3/4\).
The two distinct prime factors \(\beta,\bar\beta\) of \(p\)
are conjugate and nonassociate. Since \(Q(z)/S\) is odd
and a unit at \(p\), \(z\) has exactly one factor above
two and its two valuations above \(p\) sum to \(2h-1\).
Exactly one \(\bar\lambda_j\) divides \(z\), determined by
\(\nu_{\bar\beta}(z)=h+j\). This uses only the known small
prime. All 74 angular choices are implicit in (1).

For this index set \(\zeta=z\lambda_j/S=x+y\tau\).
The triangle gives \(0<\arg z<\theta\). Thus the only
sector able to yield \(x\le0\) is \(j=h-1\). In that
sector \(x=(u_*a-2v_*c)/S\), and
\(j=h-1\) exactly when \(\beta\nmid z\), tested by
\(33a+c\ne0\bmod p\). This proves (2).

For each positive representation let
\(\alpha=\arg(x+y\tau)\in(0,\pi/2)\). If
\((2j+1)\theta<\alpha<(2j+2)\theta\) for \(j\ge0\),
use \(z=(x+y\tau)\bar\lambda_j\). If instead
\(2j\theta<\alpha<(2j+1)\theta\), use
\(z=(x-y\tau)\bar\lambda_{-1-j}\). This gives exactly
one accepted point and inverts the preceding construction.
At an odd multiple of \(\theta\), the rotated point would
be real, impossible since its norm has odd \(p\)-valuation.
At an even multiple one can rotate to \(a=kc\), making
the original label \(c^2/p^{2h-2}\) a square. The labels
are 2 modulo three. These exclude all boundary ties.

### A surviving grid before the free slope

The two fixed sides of the triangle can admit many points
passing all tests except the slope factor \(w\). Let
\(G=S\cdot18DPd\). First choose \(x,y\) modulo \(18DPd\)
with \(x^2+2y^2=A\) modulo that number. At two use a
square root of \(A=1\bmod8\) and \(y=0\). At nine take
\((0,2)\). At each remaining wheel prime take \((1,0)\)
and lift the simple horizontal root through any higher
power, including at 163. Combine by CRT. Multiply the
result by \(\lambda_{h-1}\) to get a pair \(a_0,c_0\)
passing the norm congruence modulo \(G\) with
\(33a_0+c_0=0\bmod p\). Any independent translates by
\(G\) still pass.

Here \(2^{804}<S<2^{877},\ d\le163\cdot2^{11}<2^{19}\),
so \(G<2^{159134784}\) and \(U\ge2^{r+402}\).
Choose one translated \(a\) in \((U/2,U]\). Over
\(2^{6962013}\) translated positive \(c\)'s lie below
\(U/132\) and thus in the triangle. This comparison keeps
the real clip while relaxing one modular factor.

### All prime powers before the horizontal clip

Now retain the entire congruence and the lower bound
\(a>66c\). Defer only \(a\le U\). Consider any primitive
panel, meaning \(\gcd(N_0,w)=1\). In a nonprimitive
panel every label has a common proper divisor since
\(w<X<N_0\). Every successful panel must be primitive.
In particular every prime divisor of \(M\) is prime
to \(A\).

Restrict \(1\le c\le U/132\) by
\[
        c\equiv1\bmod8,\qquad c\equiv0\bmod3,\qquad
        c\equiv1\bmod p.
\]
These form a progression \(c=c_0+24p\,t\) of length
\(n>2^{166096781}\) since \(24p<2^{16}\).
Set \(F(c)=SA-2c^2\). At two, \(F(c)=4\bmod32\)
since \(A=1\bmod16,\ S=6\bmod32\). Hence \(F(c)/4\)
is an odd square at every dyadic precision. At three,
\(F(c)=1\bmod3\). At \(p\), take the simple root
\(33a=-c\bmod p\) of \(a^2=F(c)\), using
\(2\cdot33^2=-1\bmod p\). This avoids the seam and
lifts to any required power of \(p\).

Let \(Q_0\) be the product of the distinct primes
\(q\mid M\) apart from \(2,3,p\). Require a **nonzero**
square \(F(c)\bmod q\) at each. Every resulting root
lifts through the entire corresponding prime power.
CRT supplies a root modulo \(SM\), and a large enough
translate gives \(a>66c\). It suffices to lower bound
the number of \(c\) passing these simple-root conditions.

With \(\chi_q\) the quadratic character and
\(R_q=\#\{v:2v^2=SA\bmod q\}\le2\), the local indicator
and its average are
\[
 w_q(v)=\frac{1+\chi_q(SA-2v^2)-[2v^2=SA\bmod q]}2,
 \quad \rho_q=\frac{q-\chi_q(-2)-R_q}{2q}.
\]
Indeed the conic \(a^2+2v^2=SA\bmod q\) has
\(q-\chi_q(-2)\) points since \(q\nmid SA\). At
frequency \(j\ne0\bmod q\), summing the conic against
\(e_q(jv)\) by two Gauss sums gives
\[
 \chi_q(-2)\sum_{t\ne0\bmod q}
              e_q(-tSA-j^2/(8t)).
\]
By the [prime Kloosterman bound](prime_norm_window_wheel_diagonal.md)
the magnitude is at most \(2\sqrt q\). Remove the \(R_q\)
points with \(a=0\) and halve. Every nonconstant
unnormalized transform of \(w_q\) has magnitude at most
\(\sqrt q+1\). Restriction to the progression preserves
these bounds as the change of variable is invertible
at every \(q\).

Write \(\omega=\omega(Q_0)\). In the Fourier expansion
of \(\prod w_q(c_0+24p\,t)\), a frequency of exact
denominator \(l\mid Q_0\) has normalized magnitude at
most \(2^{\omega(l)}/\sqrt l\) by CRT, since every
constant component costs at most one. The sum of the
interval multipliers at nonzero frequencies of denominator
\(l\) is at most \(l(1+\log l)\) by the geometric sum
bound \(l/(2\min(j,l-j))\). Thus the absolute deviation
from \(n\prod\rho_q\) is at most
\[
 (1+\log Q_0)\prod_{q\mid Q_0}(1+2\sqrt q)
 \le(1+\log Q_0)\,3^\omega\sqrt{Q_0}.                \tag{3}
\]

The [wheel count](prime_norm_window_wheel_diagonal.md)
is 2,063,687. Further prime factors of \(w\) exceed
\(2^{25}\) and \(w<2^{173058924}\). Consequently
\(\omega\le8986043\), \(Q_0\le Pw<2^{221461842}\).
In increasing order \(q_i\ge i+4\) for \(i\ge1\), giving
\[
 \prod\rho_q\ge2^{-\omega}\prod_{i=1}^{\omega}
 \left(1-\frac3{i+4}\right)
 =2^{-\omega}\frac{24}{(\omega+2)(\omega+3)(\omega+4)}
 >2^{-\omega-68}.
\]
The main term exceeds \(2^{157110670}\), whereas (3)
is below \(2^{128703035}\). More than \(2^{157110669}\)
distinct columns pass the unrestricted-root filter.
This deterministic count allows the local tests and
all index preparation for free. At even one bit per
survivor, the entire annual 320 GB/s transfer budget
of less than \(2^{67}\) bits fails on a single class.

### Cost and replay

The same class parities give the preceding conditional
floor .500000130209 under Dirichlet GRH, the wider guard
and previous error allowances. Keep the entire 75-day
reserve, setup, raw costs, random tape, guarded base-3
proof and independent base-6 replay. From the previous
19,919,554.706349 s subtract 18 s of extra setup and
proof, 2,619 reply seconds, two microseconds on each
of 5,203,536 charged slots and one byte per slot and
reply at 320 GB/s. The remaining 19,916,907.299261 s
allow a uniform **7,604.775601 s per class** on one
T4 and a concurrent M4 thread. This includes building
the scaled operands, the integer square root, the
straight cut, acquisition and all recovery paths.
The explicit column method fails even at this price.
An actual saving needs a sum that enforces the finite
horizontal interval during the congruence count.

Run the [replay](prime_norm_window_wheel_wholerows.py)
with

    /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_wholerows.py

For the brute-force triangle use \(k=3,\ p=11,\ h=2\)
and \(\beta=3+\tau\). Then \(S=p^3\), and the normals
are \(p^{h-1-j}\beta^{2j+1}\) and their conjugates.
The outermost test uses \(a-3c\ne0\bmod p\). Compare
with positive counts by an independent square-root walk at
\(N_i=17+72(t+11i)\), \(0\le i<8\), starts \(0\) to 3
and 7 to 10, dropping the start divisible by 11 in label
value. Use initial moduli 2 and 3 and their descendants.
All 124 and 93 class sums agreed, counting 162 and 78
representations across those queries. Omitting the cut
changed 10 and 22 parities. Testing lengths 5 through
23 outside the supported range leaked odd extra counts
24 and 11 times. Omitting the scale in the modulus gave
883 points in place of two at the first start, step
\(2\cdot72\cdot11\) and length three.

At the physical \(k,p,h\), all 71,632 signed rotations
on 242 reduced positive representations selected exactly
one image each. Two reflected images required the cut.
The initial 320 labels plus a vertical example reached
72 sectors. A second run added two examples near the
axes and failed the requested full-coverage assertion
with 73 sectors reached. The final run planted one
separate point inside each open sector and checked all
74. The replay also checked 1,360 local transforms,
30 completed intervals and 1,020 dyadic column choices.

Three M4 runs used .21, .22 and .17 CPU seconds, with
.22, .23 and .18 seconds elapsed and peak RSS 21,266,432
bytes. All physical exponents were symbolic. No fitting,
accelerator, cloud or production draw was used. The
reduced checks establish the arithmetic comparisons.
The physical operation still needs an independent
implementation and price.
