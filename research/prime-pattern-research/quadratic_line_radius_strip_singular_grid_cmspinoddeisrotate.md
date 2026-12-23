# Can a unit rotation restore the long binary suffix?

## Protocol · 2026-12-19

On the [coupled dyadic origin](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
with [the full signed row](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md),
test whether norm-preserving changes of coordinates can
return all prime targets to the [doubled shell](quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble.md).
Seek the exact distribution of the shortest exponent that
makes the transformed center a multiple of \(2^t\), for
\(2\le t\le d\), especially \(t=d/2\). Give the evaluator
the entire input, even the identity of a prime, and allow
a separate exponent for every slot. Test whether the resulting
addresses can share one real height.

Require a finite lifting proof, all signs and both conjugate
prime ideals. Compare the residue orbits to independent
square-root enumeration, the minimum exponent counts to a
complete-period histogram and signed positive-height units
to every small representation of the same prime. Include
the omitted class at three, a nonprime control with different
ideal factorizations and the incorrect sign rule at odd
exponents. Use disjoint widths in the second sample. Reject
an identity on the first discrepancy. Price an explicit
height with at most \(2^{70}\) bits and count every attempted
draw. Use only small integer arithmetic.

## Result

Every signed position on a coupled row needs the **same
unit exponent modulo \(2^{t-1}\)** to rotate its center
to a multiple of \(2^t\). That exponent is uniform before
the draw. At \(t=55745323\), the probability that **any
prime on the row** has **any** such representation with
center below \(2^{2^{70}}\) is less than
\(2^{-55745251}\). Even giving an evaluator the identities
of all prime slots would leave this bound in place. It
uses neither a density hypothesis nor GRH.

The proposed shortcut was to make the coefficient index
\(y'/2-1\) end in the long string of ones used by the
[doubling transfer](quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble.md).
The result rules out this route via explicit equal-norm
coordinates for the existing distribution. Symbolic unit
exponents and direct evaluation at the original address
have different costs.

## Signed real transformations

Let \(K=166490646,\ T=2^K,\ d=111490646,\ D=2^d\),
\(h=d/2\). Draw \(T/4\le y<T\) uniformly even and prime
to three. The [coupled law](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
requires \(a=1\bmod4\), \(0<a<D\), with
\[
 a^2-2y^2=1-D\bmod 2D,\quad x_i=a+Dv+2^k i,\quad k\ge d .
\]
Keep the full shell \(N_i=2y^2-x_i^2>0\); selected
positions have \(3\nmid x_i\). Write \(\xi_i=x_i+y\sqrt2\),
and let
\[
 U=3+2\sqrt2,\qquad U^j=P_j+Q_j\sqrt2,\quad j\in\mathbb Z .
\]
The following maps preserve the positive shell, the
integer norm, the class of \(x_i\) at four and the
two-part of \(N_i+1\).
\[
     x'_i=(-1)^j(P_jx_i+2Q_jy),\qquad y'_i=Q_jx_i+P_j y.       \tag{1}
\]
Indeed \(P_j=(-1)^j\bmod4,\ Q_j\) is even, and
\(P_j>\sqrt2|Q_j|\). For odd \(j\), multiplication by
\(U^j\) alone gives \(x'=3\bmod4\). Apply negative
conjugation afterwards to restore the sign. On selected
positions both coordinates are units at three. Since
\(U=-\sqrt2\bmod3\), odd exponents exchange the roles
of those coordinates modulo three up to signs, and even
ones preserve them. Thus the selected class persists.
For a dropped position \(3\mid x_i\), an odd exponent
gives \(3\mid y'_i,\ 3\nmid x'_i\). It remains a zero:
in the [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
the first sum of two squares would vanish modulo three,
forcing both its arguments, hence the second target
coordinate, to vanish there as well.

The [ideal-divisor sum](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
is unchanged in (1) at every selected slot, since a
unit preserves the ideal and conjugation preserves the
multiset of divisor norms. In particular a single-slot
transfer keeps the full integer multiplicity.

These transformations exhaust the integral affine symmetries
of the indefinite norm after orienting to \(y'>0\) and
\(x'=1\bmod4\). The quadratic part forces an invertible
linear isometry, and the linear terms then force zero
translation. A first column \((r,s)\) has \(r^2-2s^2=1\);
its orthogonal second column must be \(\pm(2s,r)\).
The norm-one units are \(\pm U^j\), so this gives unit
multiplication with optional conjugation. The signs above
select multiplication by \(U^j\) at even \(j\), and
negative conjugation after multiplication at odd \(j\).

For a prime \(N_i\) the conclusion is stronger. Every
other representation of that prime has an equal or
conjugate ideal because the two primes over \(N_i\)
exhaust the ideals of that norm. Dividing generators then
gives a norm-one unit. Thus even a separate arbitrary
choice of representative for each prime is covered by
(1). Composites can have more ideal orbits.

## Exact binary lift

Use \(\eta=-U\) for the congruence argument. For a fixed
\(2\le t\le d\), consider classes modulo \(2^t\) with
even second coordinate, first coordinate one modulo
four, and norm \(1-D\bmod2^{t+1}\). The norm condition
is well defined on these classes. For every even second
coordinate there is exactly one first coordinate by the
four square roots of a unit one modulo eight at the
next precision. In particular \((1+D/2,0)\) is in the
set. Multiplication by \(\eta\) preserves it.

For \(j\ne0\),
\[
            \nu_2(Q_j)=1+\nu_2(j).
\]
Odd powers have \(Q_j=2\bmod4\) by expansion. Double
using \(Q_{2j}=2P_jQ_j\), and use \(Q_{-j}=-Q_j\).
The first coordinate \(A_j=(-1)^j P_j\) is one modulo
four, so \((A_j-1)(A_j+1)=2Q_j^2\) gives
\(\nu_2(A_j-1)=2\nu_2(Q_j)\). Therefore \(\eta\)
has exact order \(m_t=2^{t-1}\) modulo \(2^t\).
Starting from the odd scalar \(1+D/2\), its powers give
that many distinct classes, exhausting the set.

Write \((a,y)\equiv(1+D/2)\eta^\ell\bmod2^t\).
After multiplication by \(\eta^j\), the second coordinate
is \((-1)^j y'_i\), since every \(x_i=a\bmod2^t\).
Consequently
\[
         2^t\mid y'_i\quad\Longleftrightarrow\quad
                    j=-\ell\bmod m_t.                       \tag{2}
\]
Conjugating the output when \(j\) is odd makes no
difference to this zero condition. At \(t=h\) equation
(2) also forces \(x'_i=1+D/2\bmod D\) by the original
norm condition modulo \(2D\). This is the low origin
of the old law. Its extra odd conditions would impose
further restrictions.

The center interval is an exact multiple of \(3D\) in
length. Among the even residues prime to three, every
even class modulo \(2^t\) occurs equally often. Therefore
\(\ell\) is uniform modulo \(m_t\). If \(J_*\) is the
minimum absolute exponent in (2), for any integer \(b\ge0\)
\[
             \Pr(J_*\le b)=\min(1,(2b+1)/m_t).               \tag{3}
\]
This is a statement about the whole row before observing
any of its prime indicators. Bounding a joint event by
(3) requires no independence between those indicators
and the residue of the center.

## Real size and distinct heights

Both \(\xi_i\) and \(-\bar\xi_i\) lie in \((0,4T)\)
and their product is a positive integer, so both exceed
\(1/(4T)\). Thus
\[
 y'_i=\frac{U^j\xi_i+U^{-j}(-\bar\xi_i)}{2\sqrt2}
                 >2^{2|j|-K-4}.
\]
An explicit center of at most \(L\) bits requires
\(2|j|<L+K+4\). There are at most \(L+K+4\) integers in
this window. For \(L=2^{70}\) the count is below \(2^{71}\).
By (2) and (3), the event that any prime admits such a
center with \(2^h\mid y'_i\) has probability below
\(2^{72-h}\) per draw, and below **\(2^{-55745241}\)**
even across all 521 attempted draws. This budget allows
more than \(2^{70}\) aggregate bits if every slot gets
its own allowance. As a scale comparison, one continuous
year of 320 GB/s transfers carries under \(2^{67}\) bits.
These are size bounds for an explicit representation.

For any \(L+K+4<2^{t-1}\) there can be at most one
qualifying exponent in that entire window. Even in the
exceptional draws admitting such an exponent, if it is
nonzero the transformed heights are pairwise distinct:
\[
              y'_i-y'_{i'}=Q_j 2^k(i-i').
\]
They share low bits but no two of these transformed
positions belong to the same exact height. The identity
is available only at already divisible centers. On the
original row equality of the norms would itself force
\(x_i=\pm x_{i'}\), hence \(i=i'\) by orientation.
Thus unit pairing between distinct slots cannot cancel
terms of the readout. This argument concerns equal-norm
pairing, leaving identities that relate different norms
or work before the projection open.

## Controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisrotate.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisrotate.py)
compared direct roots to signed powers at \(d=4,6,8,10\),
testing 5,688 center and precision combinations and every
minimum-exponent histogram. It separately enumerated all
orientations and positive heights below \(2^K\) at
\((K,d)=(6,4),(7,6)\), then \((8,6),(9,6)\).
The unit images exhausted the equal-norm sets of all
65 then 461 prime slots in the input range, including
36 then 236 with another height. Extending that claim
to all composites failed 64 then 895 times. The checks
included 820 omitted slots and 27,912 orientation changes
needed at odd exponents. One run used **.10 M4 CPU seconds**,
.12 wall and 16,662,528 bytes peak RSS. Independent
production validation remains open. No target powers,
training, accelerator or cloud.
