# Grouping the shifted conic addresses by rational squares

## Test and scope · 2026-12-19

For the [Laurent projection](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarylaurent.md) try one
ordinary parity per squarefree part, allowing equal parts at
different scales and different norms to cancel. Give the
grouping and all trial divisions through \(2^{1000000}\)
for free. Compare with the [integer-address lower](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough.md)
on the same clipped signed inputs. Test the stronger claim
that more than \(2^{K-149}\) terms per norm survive even as
**singleton rational square classes**, with the sole address
in each class squarefree. A grouping shortcut by itself would
need to avoid visiting the surviving classes. This is a paper
test of support, with no assumption that their bits are one.

Take \(K=166490646,\ D=2^{111490646}\) as before, and
fewer than \(2^{24}\) distinct retained norms after removing
duplicates by parity. Use any identities of the earlier form
\[
 X^7=\sum_{(J,L)} T_L H_J,\qquad
 H_J=X^7Y^{J^2},\qquad L=1\bmod24,\quad J=2^a,\ a\ge0 .
\]
The identities may be chosen separately at the different
norms. All indices \(L\) must be below \(2^{111490500}\).
For each norm choose some \(J\) for which a scale contributes
at output seven, then the largest \(L\) at that \(J\).
In particular \(7L\ge7+24J^2\). One can also take any
\(J\) whose largest scale satisfies this inequality directly.

The singleton claim holds in either of the following cases.

* Every scale at every norm is below \(2^{84000000}\).
* At the norm being bounded, the chosen \(L\) is at least
  \(2^{-24000000}\) times the largest scale used anywhere.

The second applies at **all** norms for a common fixed-\(J\)
formula, including the full [inverse Euler witness](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydual.md)
within the stated cap. Both include the small tested scales.
All estimates below are unconditional.

## The squarefree part and the actual bit

If \(A=7\bmod24\), its squarefree part \(b\) is also seven
modulo 24. Write \(A=bv^2\). The ordinary bit
\(O(A)=[q^A]X^7=\tau(A)/2\bmod2\) follows from the
[ordinary parity computation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
If \(b\) has two or more prime factors, \(O(A)=0\).
For \(b\) prime the answer is \(1+\nu_b(v)\bmod2\),
since all other divisor-count factors are odd. Thus a
blind XOR of the multiplicities at a common squarefree
part can fail. For instance \(O(7)=1\) and \(O(343)=0\).
With the appropriate correction, each group can be
resolved by knowing whether its squarefree part is prime.
The singleton result below concerns the number of groups
before resolving those primality questions. It does not
bound a joint method that obtains their parity implicitly.

## Excluding large square factors

Use the uncorrected term of the chosen \(J,L,N\) with
odd \(0<s<2^{K-70}\), giving \(M=2^{K-71}\) choices.
Write \(A_s=LN-24(Js)^2\). From the [free sieve](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough.md)
each is larger than \((121/128)LN\), and more than
\[
                 M(2^{-77}-2^{-120})-2^{156000156}            \tag{1}
\]
avoid every prime through \(z=2^{1000000}\). Put
\(W=2^{160000000}\).

For \(z<p\le W\) with \(p\nmid LN\), at most two classes
modulo \(p^2\) give \(p^2\mid A_s\), by lifting two simple
roots at most. Their total loss is bounded by
\(2M/z+2W\), using the sum of reciprocal squares over
all integers above \(z\). For \(p\mid LN,\ p>z\) one
must have \(p\mid s\). There are fewer than 445 such
prime divisors since \(LN<2^{444471792}\). Charge at
most \(445(M/z+1)\) in addition.

For \(p>W\), write \(A_s=k p^2\). Then
\[
              (12Js)^2+6k p^2=6LN,\qquad
                       1\le k<2^{124471792}.                 \tag{2}
\]
For each fixed \(k\), map a solution to
\(12Js+p\sqrt{-6k}\) in the maximal order of
\(\mathbb Q(\sqrt{-6k})\). This is an injective map
for the fixed positive \(J\), including when \(6k\)
has square factors. There are at most \(\tau(6LN)\)
ideals of norm \(6LN\) by counting local prime ideal
choices, and each principal ideal has at most six
generators in an imaginary quadratic field. Hence
at most \(6\cdot2^{30000000}\) solutions per \(k\)
by the elementary divisor estimate with bit cap
\(444471795\). The total loss in this last range
is less than \(2^{154471795}\).

## Overlaps after grouping

Fix a squarefree \(A_s\) still present after these
deletions. Another positive address in its rational
square class must equal \(b^2 A_s\) for a **positive
integer** \(b\), since a denominator in a reduced ratio
would have its square dividing \(A_s\). Also \(b\) is
odd and prime to three. Every competitor, including
a common-divisor correction, has the form
\[
            b^2 A_s=C-24(J's')^2,\qquad
            C=L'N'/d^2,\quad d\mid(L',N').
\]
Here \(2^{2K-133}<N,N'<2^{2K-1}\). Consequently
\(b^2<2^{133}L'/L\). The first scale regime allows
\(b<2^{42000067}\), the second \(b<2^{12000067}\).

If \(b^2 LN=C\), then
\(b^2Ld^2=L'N'/N<2^{132}L'<2D\). Reducing modulo
\(2D\) with the common odd norm class gives
\(b^2Ld^2=L'\) and \(N=N'\). Equal shifts imply
\(bJs=J's'\). The oddness of \(b,s,s'\) forces
\(J=J'\), so maximality of \(L\) forces \(b=d=1\)
and the original term. Here it is essential to choose
the maximal scale at this \(J\).

Otherwise
\[
                  (bJs)^2-(J's')^2=(b^2LN-C)/24 .
\]
For each fixed \(b,C\) this gives at most \(2^{30000000}\)
pairs of roots by the divisor bound, since \(b^2LN<
(128/121)C\) for a collision and \(C<2^{444471792}\).
The bound includes all possible \(J'\), determined by
the second root's dyadic part. For each choice of \(L'\)
at a norm there are at most \(2^{9000000}\) possible
\(d\), again by the [divisor estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough.md).
Thus the two respective total collision losses are below
\[
 2^{24+84000000+9000000+42000067+30000000}=2^{165000091},
 \qquad
 2^{24+111490500+9000000+12000067+30000000}=2^{162490591}.
\]
Subtracting the appropriate loss and the three square
factor bounds from (1) leaves more than \(2^{K-149}\)
singleton squarefree classes at the chosen norm. We
charged even competitors that would have been removed
by the free sieve. The proof concerns positive integer
addresses and their classes before looking up the bits.

## Controls and next question

For a small replay, group the [direct scale witnesses](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.md)
on repeated and distinct norms. Compute each squarefree
part by trial division, compare the exact valuation-corrected
group parity with the original conic, and drop the valuation
correction as a negative control. On the singleton rows
verify (2) and the difference-of-squares parametrization
for all overlaps. The scale and width constants in this
paper proof do not predict toy counts. No new arithmetic
runs or measured speedup are claimed here.

A stronger question is whether many of the private addresses
are actually prime for a typical sampled input. The free
sieve and large-square estimates alone leave that question
open.
