# Narrower annuli and exact agreement on a nearby value

## Protocol · 2026-12-19

Continue the [bounded congruence test](prime_norm_joint_box.md).
Before summing many boxes along the ellipse, try a single
integer shear at the equal-coordinate point. A tangential
increment costs only its square in the norm. Use
\(w=1440000\) bits of relative accuracy, \(M\le2^{214000000}\)
on the same prime support and any surviving unit target.
Check both sides of both arcs, integer rounding, all
period sizes and the complete Fourier estimate after
the change of basis. Compare the earlier square box
and charge any restriction to a shorter period.

Next demand equality of the two norms on an integer
strictly different from the target. Test whether Dirichlet
GRH guarantees a prime with both exact representations
on each side in the available window. Consider the
smaller combined modulus \(M\le2^{164650000}\) and,
separately, keeping the actual slope, all wheel and guard
requirements and a legally sampled anchor. Account for
the ends of the anchor interval. Credit only an actual
prime at the requested label as a discovery.

Test the shear and sign at both forms on \(k=96,128,192\)
and \(w=12,24,40\), excluding cases with normal width
below 128. Use both extreme label sizes and integer
endpoints of both increment intervals. Check an
omitted tangent cancellation as a negative control.
Check the permutation and direct Fourier transform on
moduli 12, 35, 48, 63, 96 and 120. At \(M=96,480,672\)
test every reduced target \(31\bmod96\) between 100,000
and 120,000 for exact paired representations at the
nearest distinct primes in its class on both sides.
Use FLINT and direct enumeration. No inference from toy
prime gaps.

## An oblique box instead of a sum of small squares

Use \(k=166096420,\ X=2^{2k},\ w=1440000\) and
\(X/2^{27}<N<511X/512\). For \(Q=ax^2+by^2\) choose
\[
 (a,b,c,d)=(4,3,1,-1)\quad\text{or}\quad(1,6,1,0).
\]
In both cases \(ac+bd=1,\ a+b=7\). Write
\[
 r=\sqrt{N/7},\quad f=\lfloor r\rfloor,\quad
 U=2^{k-w-32},\quad V=2^{k-w/2-32}.
\]
Use \(0\le v<V,\ U\le |u|<2U\) with a fixed sign of
\(u\), and
\[
      x=f+cu+bv,\qquad y=f+du-av.
\]
The first derivative in \(v\) vanishes identically at
the center. The exact formula is
\[
 Q-N=7(f^2-r^2)+2fu+a(cu+bv)^2+b(du-av)^2 .
\]
The first term is in \((-14r,0]\) and the last two
squares including coefficients sum to at most \(448V^2\).
Since \(r>2^{k-16}\), \(V^2/(rU)<2^{-16}\), \(U>128\)
and \(8V<r/2\), both coordinates are positive. The sign
of the error equals that of \(u\), and
\[
                     0<|Q-N|<5rU<N2^{-w}.
\]
In particular the improvement in precision applies on
both sides. It comes from the exact cancellation of the
linear tangential term.

The matrix has determinant minus one. After translation
it permutes residue pairs and its inverse transpose
preserves the common gcd of a frequency pair with any
modulus. Thus the complete coefficient bound from the
[box proof](prime_norm_joint_box.md) holds without any
change in the error estimate. Let \(m=\operatorname{lcm}(96,M)\)
as before. If \(m\le U\) full periods suffice. Otherwise
use the first \(\min(m,V)\) tangential positions. The
main contribution is at least
\(U\min(m,V)/(m(\omega+1))\). All earlier losses together
in the comparison with \(\sqrt m\) use
\(D_0=9004000+20000+36+60+24\) bits. Thus the margins
in the two remaining ranges are at least
\[
 \begin{array}{ll}
 U<m\le V:& \log_2 U-\tfrac12\log_2 V-D_0=72944074,\\
 V<m:& \log_2(UV)-\tfrac32(214000007)-D_0=8645.5.
 \end{array}
\]
Every surviving unit slot therefore admits both signs
of error for both forms even at the higher precision.
The [local six-read success ceiling](prime_norm_joint_local.md)
below \(2^{-36}\) still applies to substituting this
test for the exact capped count. No density assumption
is used here.

## Requiring both forms to have exactly the same norm

Suppose the test requires **one** integer \(P\) with
\(0<|P-N|\le N2^{-w}\), both forms exactly representing
\(P\), and \(P=N\bmod M\). For this part assume Dirichlet
GRH and \(M\le2^{164650000}\), with the same prime support.
The label is a unit modulo \(m=\operatorname{lcm}(96,M)\)
and \(m\le2^{164650007}\). Take either one-sided interval
of length \(N2^{-w}\). The [explicit progression
estimate](quadratic_line_radius_strip_grh.md) bounds the
two endpoint errors together by \(2^{29}\sqrt X\)
throughout \(X/2^{28}<y<X,\ \log m<\log X\).
Indeed the displayed per-endpoint bracket there is less
than \(\log X<2^{28}\). The main term on that side is
at least
\[
 \frac{N2^{-w}}{\varphi(m)\log X}
       >2^{2k-27-w-164650007-28}
       =2^{k+29+6329}.
\]
Removing a possible endpoint prime at \(N\) costs at
most one. Consequently each side contains a distinct
prime \(P\) in the class. By [the prime
representation proof](prime_norm_joint.md) both counts
are exactly one at that **same** integer. A test accepting
such evidence still accepts every locally surviving
slot and inherits the same obstruction under GRH.
The two coordinates in a representation are unrestricted
apart from positivity in this version. The prime can
depend on the chosen combined modulus.

### Requiring a legal anchor on the original row family

There is a separate implication at lower precision for
the original fixed slope and modulus \(m_0\) of the
[guarded row](prime_scalar_bands.md). Let \(C=2^{k+100}\).
On at least one side of every anchor there are \(C\)
other consecutive raw anchors, since \(K=2^{k+400}\).
Their labels at the same slot and slope differ from \(N\)
by at most \(m_0 C<N2^{-329}\). Here
\(m_0<2^{k-456}\). Keep all original guard restrictions.

Count prime labels over the common physical interval of
length \(m_0 C\), using endpoints shifted by one when
necessary to exclude the original label. Subtract the
prime counts on each forbidden anchor class by a union
bound. There are at most \(2l\) such classes. For prime
\(p_b\mid m_0\) each has modulus \(m_0p_b\), totient
\(p_b\varphi(m_0)\) and a unit residue at the slot.
The main terms thus retain a fraction greater than
\(1-.22=.78\), even allowing duplicates. The same
endpoint estimate applies to every class. The count
of **different accepted prime anchors** exceeds
\[
 .78 C/\log X-(1+2l)2^{k+29}
       > .78\cdot2^{k+72}-2^{k+52}>2^{k+70}.
\]
This compares different legal anchors, with no extra
modulus prescribed. At an edge only the inward side is
guaranteed. It gives no primality verdict on the original
label and adds no extra trials to the discovery calendar.

## Checks

The [small replay](prime_norm_joint_tangent.py) passed
288 geometric endpoint tests. Changing the tangent sign
in the second coordinate broke 72 sign tests. The
inverse-transpose formula and gcd agreed on 62,516
frequencies. The three nearby-prime controls counted
208, 166 and 179 targets including 154, 112 and 125
composite centers. The maximum observed step counts
were ten, sixteen and nine. All 66 distinct neighboring
primes gave exactly one positive point in each form.
These are arithmetic controls. The large-interval prime
existence assertions rely on GRH.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_joint_tangent.py
~~~

One low-priority M4 run used .32 CPU seconds, .38 wall
seconds and 61,521,920 bytes peak RSS.
