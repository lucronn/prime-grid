# Decoding one supplied wheel class

## Protocol · 2026-12-20

Keep the [single-level draw](prime_norm_window_free_period.md)
with the wheel through 105,250,000. For a supplied
pair of residues on its live conic, test the next
linear congruence on two integer lift coordinates
and the rank. Use one three-dimensional reduction
on a scaled box covering both signed clips and
all \(2^{18}\) ranks. Predict exact recovery by
three nearest-plane rounds on separated classes.
Flag uncertified boxes explicitly, then check the
full norm before paying any prime credit. Test a
fallback by ordinary exact enumeration on tiny
examples.

Use the full accepted start law to bound the event
that any actual site uses an uncertified class.
Test the stronger version for *all* pairs passing
modulo the wheel squared, including false sites.
Sum the gcd losses in the two displacement
coordinates. Check the outward log bounds by the
existing integer census. Try replacing the full
second congruence by a divisor of the wheel near
\(2^{28600000}\) for true sites and \(2^{139400000}\)
for all squared matches. Reuse one reduced basis
for every exact class sharing the reduced residue
pair. Require the true-site loss below \(2^{-100}\)
over the whole 50-term schedule before relying on
the smaller test. Charge all bases, variable right
sides, final verification and acquisition.

Check small wheels with exhaustive clipped boxes,
partial moduli, signed endpoints, nonunits,
multiple solutions, false survivors and rank changes.
Compare unreduced integer equations against
the lifted congruence, nearest-plane output and
the prefix formula for its right side. Test wrong
sign, lost carry, and an uncertified rounding
as controls. Check complete residue counts in the
collision proof separately. Use one low-priority
thread, small integers only and no production
draws, GPU, cloud, training or holdouts.

## Result

For a supplied wheel class **three exact rounding
steps** recover the only possible triple in a
certified box. One basis handles every rank and
every rank mask. The probability that *any*
clipped pair passing the squared-wheel congruence
uses an uncertified box is below \(2^{-12525002}\)
on the full 8,650,752-position draw. This includes
false survivors. The argument is unconditional on
prime locations.

For actual sites alone the reduction can be shared
by over \(2^{123216262}\) different wheel classes
at once, at a loss below \(2^{-39672}\). Even
one byte for each distinct reduced input lattice
still exceeds \(2^{28599996}\) bytes per start.
The decoder presumes a supplied class or a method
of contracting many class queries.

### Dividing once

Keep the [full accepted start law](prime_norm_window_free_period.md)
and the enlarged wheel \(W\). Put \(r=166096404\),
\(T=2^r,\ X=T^2,\ A=2^{110730963},\ n=2^{18}\).
Write
\[
 F(x,z)=2x^2+x+9z^2-2z,\qquad
 t_i=t_*+Au+AWi,\qquad 0\le i<n,
\]
where \(t_*=(X+1+12A-17)/72\). A shorter start
or mask restricts the recovered rank afterward.
As in the [projection calculation](prime_norm_window_alias_projection.md),
both unaries are clipped at \(X/32\) and fit in
\([-T/2,T/2)\) on the signed axes. The accepted
population is \(\varphi(W)2^L=Y/B\) with
\(2^{221461823}\le Y=W2^L<2^{221461824}\)
and \(B=W/\varphi(W)<12\).

The [integer log bins](prime_norm_half_lottery_common_guard.py)
give \(2^{151816293}<W<2^{151846098}\) from
6,046,252 primes. Let \(h=14280111,\ H=2^h\),
so \(T/W<H\). Supply \(0\le x_0,z_0<W\) with
\(F(x_0,z_0)\equiv t_0\bmod W\). All clipped
points in this class have
\[
       x=x_0+Wj,\quad z=z_0+Wl,\quad |j|,|l|\le H.
\]
Write \(\alpha=4x_0+1,\ \beta=18z_0-2\),
\(b=(t_0-F(x_0,z_0))/W\). Exact expansion gives
\[
 \frac{F(x,z)-t_i}{W}
    =\alpha j+\beta l-Ai-b+W(2j^2+9l^2).
\]
For any divisor \(P\mid W\) the test modulo \(WP\)
is precisely
\[
                  \alpha j+\beta l-Ai=b\bmod P.       \tag{1}
\]
The full \(P=W\) case tests modulo \(W^2\).
If \(P<W\), reuse (1) at \(W\) after recovering
a candidate. Once it passes, equality needs only
the **28,560,218 low bits** of \(F-t_i\).
Indeed \(W^2\,2^{2h-4}>X/16\), \(W\) is odd and
\(|F-t_i|<X/16\). Both tests together are exact.
This avoids squaring the two full lifted indices
in the final check. The initial right side still
requires the indicated quotient or its CRT version.

### A certified box

Use the [three-dimensional kernel](prime_norm_window_blocks.py)
and [nearest-plane routine](prime_norm_window_progressions.py).
An unscaled homogeneous basis is
\[
  (1,0,A^{-1}\alpha),\quad
  (0,1,A^{-1}\beta),\quad (0,0,P),
\]
using residues modulo \(P\). A particular solution
is \((0,0,-A^{-1}b)\). This remains valid if
either coordinate coefficient is a nonunit.
For the physical box scale the coordinates by
\((1,1,H/n)\). The input entries may be centered
and have magnitude at most \(PH/n\), while all
possible answers have norm at most \(\sqrt3 H\).

Obtain a size-reduced basis with squared
Gram–Schmidt lengths \(g_1,g_2,g_3\) satisfying
\(g_i\le2g_{i+1}\), as in ordinary LLL with
parameter \(3/4\). Verify the inequalities exactly.
Certify the box when every \(g_i>12H^2\).
Starting with the particular solution subtract
the nearest integer multiple of each basis row
in reverse order, using its orthogonal component
for the projection. Any point in the ball must
give that last rounding since its projected
distance is strictly less than half the spacing.
Fixing this multiple and repeating proves uniqueness
and recovery. Undo the scale. Check the actual
clip, rank, full congruence and final low bits.

An uncertified basis has \(g_1\le48H^2\).
Its first row therefore gives a nonzero
homogeneous displacement \((d,e,k)\) with
\[
        |d|,|e|\le7H,\qquad |k|\le7n.
\]
On the physical moduli \(P>7n\), \(d=e=0\)
would force \(k=0\). The small replay enumerates
the full enclosing ball on uncertified examples.
One may instead omit these classes with the
explicit loss below. Rounding them without
checking the certificate can lose answers.

### Probability over the full start draw

At a point in the class the displacement implies
\[
        (4x+1)d+(18z-2)e=Ak\bmod P.                   \tag{2}
\]
Let \(g=\gcd(d,e,P)\). The unit multipliers
4 and 18 at \(P\) give at most \(Pg\) pairs of
residues in (2), exactly \(Pg\) when \(g\mid k\).
Each integer pair and rank fixes **at most one**
possible \(u\) for a squared-wheel match. Indeed
\(A\) is a unit modulo \(W^2\) and \(Y<W^2\).
This also holds for exact sites. Dropping the
wheel-unit condition in the numerator, the signed
square contains at most \(4T^2g/P\) such pairs
for each displacement since \(P<T\).

For actual sites also require \(F=t_*\bmod A\).
The horizontal quadratic permutes modulo \(A\)
since its difference quotient is odd. Thus there
are exactly \(A\) pairs there. When \(AP\le T\),
CRT gives at most \(4T^2g/(AP)\) in the signed
square. This extra saving applies only with the
dyadic requirement.

Take \(U=7H\). Summing \(g=\sum_{s\mid g}\varphi(s)\)
over \(|d|,|e|\le U\), excluding the zero pair,
gives at most
\[
 \sum_{s\le U}s\big[(2\lfloor U/s\rfloor+1)^2-1\big]
 \le4U^2(2+\log U)<2^{2h+32}.
\]
There are fewer than \(2^{22}\) choices of \(k\)
and fewer than \(2^{24}\) sampled positions in
the 50-term plan. Divide by \(Y/B\) and use
\(4B<2^6\). With \(\delta=110730963\) for the
extra dyadic test and zero otherwise, the total
risk is below
\[
       2^{\,2r-221461823-\delta+2h+32+22+24+6}/P .
\]
For a prefix of threshold \(b_0\), take increasing
wheel primes until their product first exceeds
\(2^{b_0}\). This gives \(P<2^{b_0+27}\) and
allows \(AP<T\) for the short prefix.

| Classes charged | \(P\) | Probability of any uncertified hit |
|---|---:|---:|
| All squared matches | \(W\) | \(<2^{-12525002}\) |
| All squared matches | Prefix at 139,400,000 | \(<2^{-108709}\) |
| True sites | Prefix at 28,600,000 | \(<2^{-39672}\) |

In particular outside the first exceptional event
all squared matches of one start occupy distinct
wheel classes, across every rank. The probability
is over the original draws. The argument does
not assert that a class chosen after seeing the
draw is uniformly random.

### Reusing the basis and the right side

Put \(C=W/P\), and let \(r_0,s_0\) be the canonical
residues of \(x_0,z_0\) modulo \(P\). Prepare
one basis using \((4r_0+1,18s_0-2,-A)\bmod P\).
The remaining conic can be listed independently
in coordinates \(d_x,d_z\in[0,C)\) satisfying
\(F(Pd_x,Pd_z)=t_0\bmod C\). Define
\[
 \rho_x=P^{-1}r_0\bmod C,\quad
 J_x=d_x-\rho_x+C[\,d_x<\rho_x\,],
 \qquad x_0=r_0+PJ_x
\]
and similarly \(J_z\) with \(s_0\).
Expanding once at the prefix gives
\[
 b=C^{-1}\left[
  \frac{t_0-F(r_0,s_0)}P-(4r_0+1)J_x-(18s_0-2)J_z
 \right]\bmod P.
\]
Thus the variable right side is affine on four
carry rectangles. Each uses the same three
orthogonal directions, and the inner products of
the particular lift and basis rows with those
directions can be cached. This reduces a supplied
suffix to modular linear arithmetic, three
scalar roundings with affine corrections and
the validation steps. It does not locate the
successful suffixes.

At a wheel prime the number of conic pairs is
\(p-\left(\frac{-8}{p}\right)\) by the split
product or nonsplit field norm at the live unit.
Over any wheel divisor \(Q\) the number lies
between \(Q/B\) and \(BQ\). The short prefix
therefore shares each basis across more than
\(2^{151816293-28600027-4}=2^{123216262}\)
classes. In the fixed coordinate system distinct
prefix pairs have distinct homogeneous lattices:
the possible third entries over \((1,0)\) and
\((0,1)\) recover both coefficients modulo \(P\),
hence both prefix residues. A table that explicitly
stores each distinct basis needs over
\(2^{28599996}\) entries even at the short prefix.
The longer prefix needs over \(2^{139399996}\).
The full conic has over \(2^{151816289}\) classes.

### Price and replay

The [50-term schedule](LEDGER.md) has conditional
net .500453645426 before this optional omission.
The short-prefix omission fits inside the previous
\(2^{-80}\) alias charge when using the ordinary
exact equality here. Keep the projected primary
2,444,106.93 T4 seconds plus one CPU second and
independent replay 2,554,987.85 T4 seconds. After
75 reserve days and .0010003 seconds per slot,
20,069,850.87 seconds remain. Assuming 4,700
seconds per start leaves 398,107.02 seconds per
term for preparation overruns, acquisition, checking,
transfer and records. Even 398,108 seconds at
320 GB/s moves less than \(2^{57}\) bytes.
This excludes explicit setup tables at the
stated budget, including at one byte per entry.
The price of a physical reduction on demand
and the work to find its input remain open.
No measured time saving enters the direct
[138,222-year projection](prime_norm_window_reciprocal.md).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_class.py
~~~

The [replay](prime_norm_window_wheel_class.py)
used 1.20 wall, .99 user and .06 system seconds
with peak RSS 94,715,904 bytes. A preliminary
log census used 1.11 wall and .90 CPU seconds.
All 600 full and 600 prefix decodes agreed with
exhaustive boxes. There were 733 certified cases
and 467 fallbacks, with 15 true sites, 21 extra
squared matches and 71 additional prefix matches.
Uncertified rounding lost answers in 39 cases,
the wrong rank sign changed 30 tests and missing
CRT carries changed 406 right sides. All 828
local collision counts agreed. The next test is
to count successful affine right sides across
the four suffix rectangles without materializing
the distinct prefix lattices.
