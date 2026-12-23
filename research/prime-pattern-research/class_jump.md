# Reading a whole interval of class group returns

## Protocol · 2026-12-16

Use the notation of [the orbit calculation](class_orbit.md)
for \(e\ge3\), odd \(a>1\), and \(L=\lceil\log_2 a\rceil\).
The order \(m\) of the class of the prime above two is
the first positive return. Test two exact locators.

* For \(T=\lfloor e/(4L)\rfloor\), locate every return
  \(0<m<4Te\) using the reduced forms of the two classes
  at \(3Te\) and \(3Te+\lfloor e/2\rfloor\). Try reading
  the distance to a return from the factorization of the
  reduced leading coefficient over 2 and \(a\) and the
  orientations of the middle coefficient. Use Newton
  lifting at the odd modulus to get each form directly.
  Check the possibility of mixed orientations at the
  different primes of \(a\). Also try intervals far from
  zero of length \(2Te\), looking for multiples of \(m\).
* Take \(J=\lfloor3e/(4L)\rfloor\), \(h=e-JL\).
  From the centered residue of \(a^J\bmod 2^h\) try
  recovering the only possible quotient \(q\le J\)
  in a return \(qe+r\). Use a discriminant and two
  square tests for both orientations. Require a proof
  of sufficiency including common factors. Independently
  test the shortened residue at target for the first
  114 possible quotients, through 5,932,128, with
  a single modular power per eligible odd part. Keep
  only the necessary odd parts near \(2^{28}\) using
  the earlier binomial bound. Record any exceptions.
* For every \(3\le e\le16,\ 3\le a\le63\) odd,
  compare the two locators to the direct walk. Check
  the sign decoder at both shifts, a distant interval
  centered on a known multiple of \(m\) and a second
  one with a varying offset. Test both empty and
  occupied intervals. Verify every even hit by extracting
  a proper divisor at its half-power. Recheck direct
  jumps by unreduced binary lifting at small widths.
  Compare a second implementation using composition of
  reduced ideals, independent of the odd Hensel lift.
* Repeat the timed TF64 comparison on the same small
  ordinary pool as before, charging all screening and
  sending every inconclusive input to full proof and
  replay. Compare literal stepping, uniform, TF997, the
  residue and both jumps. Verify all labels separately.
  Compare cost scaling for the two jumps, the centered
  residue and binary powering on \(a=2^{28}-1\) at
  \(e=256,512,1024,2048,4096,8192\).
  These are arithmetic inputs, with no primality
  classification or need to sieve at the larger sizes.
  No speedup credit from interval width alone. Require
  evidence of enough orders in the interval and an
  affordable total cost including proof and replay.

All cutoffs fixed before the census. Keep the ranking
and cyclotomic holdouts intact. Use no large operands
for the target inequalities and no GPU time.

### Added positive controls

Neither initial locator found any positive order in
the original 434-case grid. Only 23 cases even had
\(T>0\). The 25 occupied distant intervals tested the
sign decoder. To exercise the boundary, try
\(3\le a\le127\) odd and \(3\le e\le128\) for both
initial locators. Verify any successes by independent
composition, removing each prime divisor of the returned
order. Do not walk to an unbounded return. For the
one-residue method also test the exact inequalities
with \(J,h\) variable, using the powers themselves
instead of the bit-length envelope for this extension.
Separately exercise reconstruction on actual returns
outside either size bound by passing in \(w=uy\)
from small signed integer solutions, trying
\(3\le a\le31\) odd, \(3\le e\le12,\ 1\le q\le6\),
\(0<r<e,\ |u|,|y|\le15\), both odd. Include mixed
orientations as negative controls. This last test is
only of the reconstruction step.

### Precision refinement

The exact residue inequalities detected three short
orders, including the even order at \(e=14,a=41\).
The conservative value of \(T\) at that input is zero.
On the same extension grid check the exact sufficient
width \(2^{2\lceil e/4\rceil}a^{2T}<Q\) for \(L_*=\log_2
a<e\). This is a post-hoc arithmetic control of the
locator, with no claim of out-of-sample yield. Check
every reported order and factor by the same independent
composition method. Test all known even hits and the
mixed-orientation failures separately.

## Computing an arbitrary jump

Take \(N=4Q-1,\ Q=2^e a\). Use the plus sign convention
\([M,b,c]\leftrightarrow (M,(b+\sqrt{-N})/2)\).
Write \(t=qe+r,\ 0\le r<e\). The relation in
[the direct walk](class_orbit.md) permits replacing
\(P^t\) in its ideal class by \(P^r\bar A^q\). This
ideal has norm \(M=2^r a^q\) and middle coefficient
\(b\) determined modulo \(2M\) by
\[
 b=1\bmod 2^{r+1},\qquad b=-z\bmod a^q,
 \qquad z^2=-N\bmod a^q,\quad z=1\bmod a.
\]
Indeed \(P^r=(2^r,\alpha)\) and at each prime in \(a\)
we need the conjugate orientation. Compute \(z\) by
lifting an inverse square root from one. With
\(D=-N\), the iteration \(x\gets x(3-Dx^2)/2\)
squares the divisibility of \(1-Dx^2\) at every odd
prime in \(a\). Then \(z=Dx\) at final precision.
Use CRT and reduce
\([M,b,(b^2+N)/(4M)]\). There is no need to form an
integer of \(t\) bits. Before reduction the leading
coefficient uses at most \(r+qL+1\) bits. For distant
centers one can instead exponentiate by repeated
composition, keeping the forms reduced throughout.

## Two jumps and a signed distance

Fix \(T=\lfloor e/(4L)\rfloor,\ T>0\). For any center
\(C\ge Te\), look for multiples of \(m\) in the interval
\([C-Te,C+Te)\). Evaluate only \(t=C,C+\lfloor e/2\rfloor\).
If there is a multiple \(u\) in the interval, write
\(u-C=je+s,\ -T\le j<T,\ 0\le s<e\). Choose the nearest
of \(0,\lfloor e/2\rfloor,e\) to \(s\). In the third
case use the first jump and increment \(j\). Thus for
one jump
\[
 t-u=qe+r,\qquad |q|\le T,\quad |r|\le\lceil e/4\rceil .
\]
For a negative exponent take the conjugate ideal instead
of a fractional inverse, which preserves the class.
The integral representative for \(P^{t-u}\) is supported
on one side above each prime dividing \(2a\). Its norm
satisfies
\[
 M=2^{|r|}a^{|q|}\le 2^{e/2+3/4}<\sqrt Q ,
\]
the last step using \(a\ge3\). Centering the middle
coefficient gives a reduced form already: its last
coefficient is at least \(Q/M>M\). Ties at \(|b|=M\)
would force \(M\mid N\), hence \(M=1\). By uniqueness,
the leading coefficient of the jump's reduced form
must equal this \(M\).

To invert, strip the power of two and require the odd
part to be an exact whole power of \(a\). Use divisibility
by successively squared powers of \(a\) and descending
division. This takes logarithmically many divisions
in the exponent, even in the rare case of a large power.
Read the signs as follows.

* When \(r\ne0\), \(b=1\bmod4\) gives positive \(r\)
  and \(b=-1\bmod4\) gives negative \(r\).
* When \(q\ne0\), \(b=-1\bmod 2a\) gives positive \(q\)
  and \(b=1\bmod 2a\) gives negative \(q\). Reject mixed
  orientations at the primes of \(a\).

These checks suffice even if \(a\) is composite. The
ideal contains an element with coefficient one on
\(\alpha\), so cannot be divisible by a rational prime.
At each split prime its entire norm valuation is on
one side, determined by the middle coefficient modulo
that prime, or modulo four at two. Conversely any decoded
\(t-qe-r\) is a multiple of \(m\) by this same factorization.
Keep it only when inside the requested interval.

### Initial interval and exact width

Write \(\ell=\log_2 a\). A positive return \(m=qe+r\)
in the ordinary nonnegative division has
\(a^{2q-1}>2^{e+1}\). In particular \(m>2Te\). Therefore
taking \(C=3Te\) finds the first return when it is below
\(4Te\), and there is no second positive return here.
The same argument gives at most one hit in any interval
of width \(2Te\).

For a larger certified \(T\), when \(\ell<e\) the
[orbit inequalities](class_orbit.md) give
\[
 m\ge q(e-\ell)+e+\ell >
 (e+\ell)^2/(2\ell).
\]
Choose any positive integer \(T\) with
\(2^{2\lceil e/4\rceil}a^{2T}<Q\). This ensures the
norm condition above and
\(2Te<e^2/(2\ell)+e<m\). The implementation tries
this refinement after the original protocol. At an
even first return, one more jump to \(m/2\) extracts
a proper factor by the ambiguous form criterion. In
a distant interval a returned multiple may be even
when the order is odd, so the half-power must actually
be checked for nonprincipal ambiguity.

## One scalar covering many consecutive quotients

Use a top quotient \(J\ge1\) and precision \(h\ge1\)
such that
\[
 a^J<2^{e-h},\qquad
 a^J/(2\sqrt Q-1)<2^{h-1}.
\]
For example \(J=\lfloor3e/(4L)\rfloor,\ h=e-JL\)
work whenever \(J>0\), since \(4JL\le3e\) and
\(2\sqrt Q-1>\sqrt{2Q}\). The initial range here
is \(0<m<(J+1)e\). There is at most one positive
return by \(2q>e/\ell+1\) for the first return and
\(J<e/\ell\).

For a possible return \(m=qe+r\) the integer norm
equation is
\[
 a^q=2^r u^2-uv+2^{e-r}a v^2,\qquad
 |uv|\le a^q/(2\sqrt Q-1).
\]
The two end terms' individual lower bounds imply
\(r,e-r\ge h\). Thus \(uv\) is odd. At each prime
in \(a\), the generator \(-2^r u+v\alpha\) must
have all its valuations on the side \(\bar A\).
It is a unit at the opposite prime, hence
\(\gcd(u,a)=1\) and \(v=2^r u\bmod a\).
In particular \(uv\) is prime to \(a\).

Multiplying by \(a^{J-q}\) makes the left side independent
of the unknown quotient. The centered residue \(c\) of
\(a^J\bmod 2^h\) must satisfy the **integer equality**
\[
 c=-a^{J-q}uv .
\]
The magnitude condition prevents wraparound. Strip as
many whole powers of \(a\) as possible. This determines
\(q\) and \(w=uv\) uniquely. The two roots of
\[
 X^2-(a^q+w)X+Qw^2=0
\]
must be \(2^r u^2,\ 2^{e-r}a v^2\) in some order.
After verifying a square discriminant, try both choices
and get \(r\) from the valuation of the first root.
Check both integer squares, the product, and the local
orientation conditions. Conversely these checks force
the right norm and prime ideal valuations: \(v\) odd
makes the generator a unit at \(\bar P\), and \(u\)
prime to \(a\) makes it a unit at every prime on the
\(A\) side. Hence \(P^r\bar A^q\) is principal as
required. This needs no enumeration of \(q\), \(r\)
or divisors of \(w\).

### Uniform short calculation at target

For the first 114 possible quotients take \(J=5932128\)
and \(E=332192805\), allowing all \(e\ge E\) and all
odd \(a<2^{28}\). The [previous binomial bound](class_orbit.md)
at \(J\) leaves 71,655 possible odd parts. For each one,
all earlier prospective returns through \(J\) would force
\[
 |c|<2^{28J-(E+29)/2}=2^{3167}.
\]
At \(h=3231\) the minimum floor log base two of the
actual centered magnitudes was **3215**, a margin of
48 bits. This is a uniform exclusion. It uses no
randomness model for powers modulo two. The new lower
bound is
\[
 m\ge (J+1)E+E-28J+1=1970610738225067 .
\]

The full conservative locators, if evaluated separately
on each candidate, have exclusive upper endpoints at
least 3,941,144,739,918,540 for the two jumps and
2,955,858,887,131,710 for the one-residue variant.
These use \(L=28,\ e=E\), with the two-jump \(T=2966007\).
The one-residue variant here would need **83,048,217**
bits at these worst-width parameters. The 3,231-bit
calculation above covers just the initial quotients.
No large jump or full-width residue was computed on
the target candidates.

## Does a long interval actually hit an order?

A conditional calculation illustrates the scale still
missing. Fix a finite abelian class group \(G\) with a
cyclic quotient of order \(d\ge2^{256}\). Model the
labels \(P,P_p\) as uniform group elements conditioned on
the known relation divided by \(g\), with its right side
a prescribed element of exact order \(g\), using the
[earlier notation](class_orbit.md). This retains the
known torsion. It is an assumption about labels, with
no claim of uniformity for the actual ideals.

Project onto the cyclic quotient. In additive notation
the random \(P\) is uniform on a coset containing a
translate of \((f_p/g)G\) for any \(p\mid a\).
Indeed adding \((f_p/g)Y\) to \(P\) and subtracting
\((e/g)Y\) from \(P_p\) preserves the equation.
Thus every projected mass is at most \(27/d\) since
\(1\le f_p/g\le27\). For \(s\ge1\) at most \(s\)
elements of the quotient are killed by \(s\).
Both initial locators, even with the tightened width,
cover fewer than \(2^{57}\) positive exponents, using
\(\ell>1.5\). A union bound gives probability below
\(27\cdot 2^{114}/d\) for any return. Conditioning
additionally on the proved absence of earlier returns
only removes possibilities from the event of a hit in
the full initial interval. Across fewer than \(2^{23}\)
inputs the upper bound is **\(2^{-114}\)** under these
assumptions. No independence between candidates is needed.

The very large [class number bound](quaternion_product.md)
does not by itself prove a large cyclic quotient or a
random label. The calculation is a sensitivity test.
For distant jumps further information about the order
would be needed to choose centers. As an illustration,
suppose one can estimate a multiple of the order to
additive error less than \(Te\). Two such reduced classes
then decode the multiple. An even multiple alone can
have a principal half-power. Repeated halving may cost
further jumps. No sufficiently accurate estimator is
known here.

## Checks and price

Run [python3 -B class_jump.py](class_jump.py) for the
uniform inequality and [python3 -B class_jump_check.py](class_jump_check.py)
for the census. The second implementation multiplies
both ideal bases, uses Bézout coefficients to normalize
the resulting lattice, and powers by squaring. It shares
the form reduction with the first implementation.
The direct small-exponent Hensel check lifts instead at
two. All 1,302 three-way comparisons agreed. The sign
decoder returned a valid distance on 974, including
the trivial zero-width cases. On the 23 inputs with
\(T>0\) the distant windows contained 25 hits and 21
empty intervals. All were classified correctly. The
signed reconstruction checked 95 distinct inputs with
43 valid, plus 22 rejected mixed orientations.

No order was short enough for the conservative initial
locators in either the 434-case control or the 7,938-case
extension. With the exact inequalities the scalar
located orders 41, 33 and 38 at \((e,a)=(9,3),(12,27)\)
and \((14,41)\). The last gave factor 575 of 2,686,975.
The refined pair of jumps found ten orders, seven even.
Each even hit gave a proper divisor. **All seven had a
prime divisor at most 41**, so even TF64 would have
removed them already. The two refinements were tested
after inspecting earlier results.

On the 48 TF64 survivors neither locator rejected any
input. Only one had \(T>0\) and 36 had \(J>0\). The
tightened versions also found no returns. All 32 primes
survived with unit lift. Uniform testing, TF997, complete
stepping, the two jumps and the residue took respectively
0.000264, 0.000473, 0.010038, 0.000255 and 0.000253
seconds through independent replay. The last two include
many zero-width cases and these timing differences carry
no evidence of a saving.

At \(a=2^{28}-1\) the two prescribed jumps and independent
binary powering agreed at all six widths. At 256, 2,048
and 8,192 exponent bits the pair of direct computations
used 0.0272, 0.477 and 8.98 ms versus 0.0792, 1.267
and 18.09 ms by powering. The residue check used 0.00154,
0.00267 and 0.0134 ms. These are single short timings.
The direct version uses full Euclidean reduction and
large integer inversions. The bit length, reduction work
and probability of a useful order all matter at target.

On Apple M4 with Python 3.14.6 the uniform calculation
used 4.91 seconds wall, 4.87 CPU and 23,298,048 bytes
peak RSS. The final controls took 0.31 seconds wall,
0.29 CPU and 24,199,168 bytes peak RSS. Three earlier
controls together used under 0.8 CPU seconds.
No target-scale discount to the [TF28 model](eta.md)
is warranted. The existing selection budget of
20,632,909 seconds leaves about 2.66 seconds per
survivor including screening and extraction at the
assumed proof and replay speed.
