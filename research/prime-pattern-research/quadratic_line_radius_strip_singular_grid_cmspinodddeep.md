# Isolating every odd row at one deep address

## Protocol · 2026-12-19

The [28-answer schedule](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
allows dropping all preliminary strikes. Test a universal
identity on the full signed two-adic shell for a **fixed**
legal target address at the real precision. First take
the supplied prime power, then the entire odd part of
a center. Try to isolate any one [dual row](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md)
by rotating that row to the coordinate axis and varying
the other two coordinates on a conic. Derive the exact
valuation at a coincidence. Bound the sum of all possible
coincidences by grouping near rows using a congruence on
their middle coefficients.

Compare direct rows against rotated ones, try repeated
and mixed multipliers, signs at both dyadic types and
highly divisible centers. Enumerate whole small conics,
test all pairwise coincidences against the predicted
valuation, row congruence and two possible residue
classes, including cases where the separation valuation
exceeds the precision. Check isolation by explicit points
at a larger precision. Use a small training list through
eleven, then disjoint multipliers including 27 and 49.
Reject the exact assertions on any discrepancy. Use
only a low-priority local run, with no production powers.
The shell contains local states. Keep integer-shell sums
and their cost separate.

## A private point for every row

Fix \(y\) even and
\[
 \mathcal S_y=\{(z,x,w)\in\mathbb Z_2^3:
   2z^2+x^2+5w^2=2y^2,\quad z=x=w=1\bmod4\}.
\]
Use any fixed \(b=1\bmod4\) modulo \(2^k\). Here
\(k\) counts **all** bits including the sign bits.
Taking \(k\ge166490620\) covers the actual root and
every finer query. Fix odd \(1\le m\le 2^{110745324}\)
prime to five. For \(r=(t,c,s)\in\mathcal R_m\) put
\[
             f_r(v)=[(2tz+cx+5sw)/\widehat m=b\bmod2^k].
\]
Then all these functions on \(\mathcal S_y\) are
**linearly independent**. In fact each has a point
where it alone is one.

For a chosen row take a matrix \(A\) with that physical
\(x\) row, as in the [row theorem](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md).
The transformation \(v'=Av/\widehat m\) permutes
\(\mathcal S_y\) because its inverse is the normalized
adjoint. Both are integral at two also in physical
coordinates by the [dyadic calculation](quadratic_line_radius_strip_singular_grid_cmspinoddskip.md)
and factorization into neighbors and scalars.
Drop primes on coordinates. Fix \(x=b\) exactly.
For every \(z=1\bmod4\), there is a unique
\(w=1\bmod4\) with \(w^2=(2y^2-b^2-2z^2)/5\),
since the right side is one modulo eight.

In these coordinates any rival row is
\((2t z+\beta b+5s w)/m^2\), reusing \(t,s\) for
its new coefficients. Its numerator is the rival
functional composed with \(A^*\), so it is a row
of multiplier \(m^2\). In particular
\[
 2t^2+\beta^2+5s^2=m^4,\qquad
 0<\delta=m^2-\beta<2m^2 .
\]
Parallel rows are excluded by distinctness and the
common sign. A rival hit gives
\(2tz+5sw=\delta b+2^k u\) with \(u\in\mathbb Z_2\).
Let \(L=v_2(\delta)\), so \(L<2k-1\). The determinant
\(J=10(tw-sz)\) satisfies
\[
 \begin{aligned}
 J^2&=10\big((m^4-\beta^2)(2y^2-b^2)-(2tz+5sw)^2\big)\\
    &=20\delta\big((m^2+\beta)y^2-m^2 b^2\big)
                    -10(2^{k+1}\delta b u+2^{2k}u^2).
 \end{aligned}
\]
The first parenthesis on the second line is odd. The
error valuation is at least \(\min(k+L+2,2k+1)>L+2\).
Thus a hit forces \(L=2e\) and \(v_2(J)=e+1\),
even for \(L\ge k\).

Group hits by the two possible residues of
\(J/2^{e+1}\bmod4\). Subtracting the affine congruences
and the norm equations of two hits in one group gives
a homogeneous system on their coordinate differences
modulo \(2^k\), with rows
\[
          (2t,5s),\qquad(2(z_1+z_2),5(w_1+w_2)).
\]
The determinant \(J_1+J_2\) has valuation \(e+2\).
Hence the two \(z\)'s agree modulo \(2^{k-e-2}\).
The measure of this rival's hits among \(z=1\bmod4\)
is at most \(2^{e+5-k}\).

## Summing the near coincidences

For \(e\ge1\), \(v_2(m^2+\beta)=1\) and
\(v_2(2t^2+5s^2)=2e+1\). The two summand valuations
have opposite parity, so \(2^e\mid t,s\). The rival
and chosen functionals after rotation therefore agree
modulo \(2^e\), and so do their original middle
coefficients since the rotation and scale are units
over \(\mathbb Z_2\). For \(e=0\) the congruence is
automatic.

There are at most \(1+2m/2^e\) possible middle
coefficients \(c'\) in \([-m,m]\). For each one,
\(2t'^2+5s'^2=m^2-c'^2\). If the right side vanishes
there is one pair. Otherwise the element
\(2t'+s'\sqrt{-10}\) has norm \(n=2(m^2-c'^2)\)
in the full ring of integers of \(\mathbb Q(\sqrt{-10})\).
There are at most \(\tau(n)\) ideals of that norm
by the split, inert and ramified prime ideal counts.
Each principal ideal has only two generators up to
equality because the only units are the two signs.
No unique factorization of elements is needed.

For primes at least 256 use \(j+1\le2^j\le p^{j/8}\).
At each of fewer than 255 smaller primes use
\(j+1\le16\cdot2^{j/8}\), checked directly through
31 and by successive ratios thereafter. Thus
\(2\tau(n)\le2\cdot16^{255}(2m^2)^{1/8}
<2^{1022}m^{1/4}\). Since \(2^e<\sqrt2m\)
and there are fewer than \(2^{27}\) possible \(e\),
the fraction where **any** other row hits is below
\[
 2^{27+2+1022+5-k}m^{5/4}
        \le 2^{-28057909}.
\]
The private points exist uniformly in \(y,b\). This
bound concerns conditioning on one rotated coordinate,
not a random integer center.

The argument also works if the test includes any
nonempty independent odd local survival sets at
moduli coprime to \(m\). For a chosen row, prescribe
a surviving output at those moduli and pull it back
by the same invertible matrix. All rival rows already
miss the required dyadic address. At an odd prime
away from the center one may take \((y,0,0)\) as
the output, including at five for its selector. When
several matrices have one output row, tests depending
only on that output coordinate agree, and their
multiplicity is odd.

## Consequences and scope

For a power \(m=p^a\), the normalized supports of
the lower \(F_j(D_p)\), \(0\le j<a\), are exactly
the scaled sublists from \(p^j\), by the scalar
inclusion. Each new level introduces primitive
rows, and the polynomials are monic. The functions
\(F_j(D_p)f\) through \(a\) are therefore independent.
This rules out the unstruck identity and the
additional-strike zero as universal operations at
**every** supplied exponent through 1,150,000.
The latter refers to the polynomial \(F_a+F_{a-1}\)
representing the strike after integer-shell summation.

For a fixed center the same argument gives more than
\(2^{110745324-21}\) independent row tests if the odd
part exceeds that threshold, and at least \(m\) in
general. An alternative rank bound uses different
multipliers. Take all primitive rows for odd
\(j\le U=2^{55496871}\) away from five. Their reduced
denominators are distinct across \(j\). There are at
most \(\sum_{j\le U}\sigma_1(j)\le U^2\) rows by the
primitive count and \(\sum_{h\le U}h\lfloor U/h\rfloor\).
For the comparison after rotation the denominator
is now \(D=j_1j_2\le U^2\) after sign adjustment.
Replace \(m^2\) by \(D\) in the determinant argument
and use \(2^e<\sqrt2 U\). The union fraction is
below \(2^{6-k}U^3\le1/2\). This gives independence
of the normalized sums as well, by primitive rows
at the largest remaining denominator. Even restricting
to primes above \(2^{20}\) coprime to a fixed center
of at most 166,490,648 bits gives more than
\(2^{55496845}\) independent sums. Indeed
\(\binom{U}{U/2}\ge2^U/(U+1)\) divides
\(\operatorname{lcm}(1,\ldots,U)\le U^{\pi(U)}\).
Discarding \(2^{20}+166490648\) primes suffices.

This obstructs a universal linear representation on
all local input states, even for a single scheduled
address and without odd strikes. A private point may
have no integer lift at the fixed center. A small
calculation of the **sum** on the sparse integer shell,
or a different nonlinear evaluation, remains open.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinodddeep.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinodddeep.py)
checked 27,522 ordered comparisons under the valuation
hypothesis on complete small conics. There were 25,504
hits including 2,208 with \(L\ge k\). Seventy further
pairs at small precision fell outside \(L<2k-1\).
At 24 bits the inverse rotation gave private points
for all 760 row and shell choices. Independent paper
review found the secant determinant and checked the
weighted summation. An initial check treated a finite
lift as satisfying the integer norm exactly. The replay
uses its actual norm for the equality and the required
congruence for the target norm. The next run lacked
high-valuation hits, so the four-bit control was added.
All attempts cost **.31 M4 CPU seconds**, .36 summed
wall, 21,250,048 bytes peak RSS. No target powers,
model fit or accelerator.
