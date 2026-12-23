# Exact row count after all odd factors

## Protocol · 2026-12-19

Iterate the [signed neighbors](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md)
over an odd multiplier \(m\) prime to ten and the
initial center. Predict that all integral normalized
similitudes of multiplier \(m\) occur once in parity.
On projection to \(x\), test whether every one of
the primitive rows occurs exactly once. Try to cancel
every locally primitive map with a nonprimitive row
in pairs. Predict that the surviving distinct rows
are the primitive rows at every divisor, scaled to
multiplier \(m\), with at least \(m\) survivors.
Try to enumerate normalized rows by a single dual
ternary norm without the factors of \(m\). Determine
the price of literal expansion even if all factors
and branch lists are free.

Compare matrix products, a direct dual norm count,
direct shell labels and the row formulas at all
odd \(m\) coprime to five through 39, then through
99. Include repeated and mixed primes, all three
local Legendre symbols, two dyadic normalizations,
signs, sieve masks and occupied addresses.
Test retaining only primitive rows, retaining only
the scalar branch and counting repeated backtracks
without correction. Reject a formula on any mismatch.
Use one low-priority thread and small integers.

## Odd multipliers without a factorization

Let \(S_y\) be the [normalized shell](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md)
of triples \(v=(z,x,w)\) with
\[
       2z^2+x^2+5w^2=2y^2,\qquad z=x=w=1\bmod4 .
\]
Take even \(y\), odd \(m\) with \(\gcd(m,10y)=1\).
Define the rows
\[
 \mathcal R_m=\{(t,b,s)\in\mathbb Z^3:
       2t^2+b^2+5s^2=m^2,\quad 2t+b+5s=1\bmod4\}.
\]
For **any** test on the signed output coordinate,
including the five selector, the dyadic address and
the full strike mask at center \(my\), one has
\[
 \boxed{\displaystyle
 \sum_{(z',x',w')\in S_{my}} F(x')
  \equiv\sum_{(t,b,s)\in\mathcal R_m}
           \ \sum_{(z,x,w)\in S_y} F(2tz+bx+5sw)
                       \pmod2.}                                \tag{1}
\]
Both sides are defined by positive integer quadratic
forms. The right side needs no list of prime factors
or matrices. Its rows are distinct signed functionals.
Their exact number is
\[
 \boxed{\displaystyle
 |\mathcal R_m|=\prod_{p^a\parallel m}
 \left(1+\left(p-\left(\frac{-10}{p}\right)\right)
                                  \frac{p^a-1}{p-1}\right)\ge m.} \tag{2}
\]
This counts before combining contributions at specified
arguments. The proof also gives the exact multiplicity
of every row in the uncombined list of matrices.

## Which matrices occur

Use \(L,Q,G\) and \(M_\ell\) of the
[neighbor proof](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md).
Write \(\mathcal A_m\) for all integral endomorphisms
of \(L\) scaling \(Q\) by \(m^2\), reducing to the
identity on \(L/2L\), with the common sign normalized
for \(S_y\). In particular \(\mathcal A_1=\{I\}\).
For \(A\in\mathcal A_m\) put \(A^*=G^{-1}A^tG=m^2A^{-1}\).
This adjoint is integral at every prime away from ten
by \(G\), and at two and five by \(\det A=\pm m^3\).
It is again normalized: the inverse preserves the
normalized sign classes locally at two and \(m^2=1\bmod4\).

For \(p\mid m\) the image modulo \(p\) is totally
isotropic, hence either zero or a single line. In
the latter case call the matrix primitive at \(p\).
It factors uniquely as \(M_\ell C\) with
\(C\in\mathcal A_{m/p}\), where \(\ell\) is its image
line. Indeed vectors not divisible by \(p\) in the
image belong to the lattice \(H_\ell\) by their norms.
For any others add and then subtract one image vector
nonzero modulo \(p\). This proves inclusion of the
whole image. In the former case the matrix is exactly
\(\widehat p C\) for \(C\in\mathcal A_{m/p}\), with
\(\widehat p=(-1)^{(p-1)/2}p\).

For a given left neighbor \(M_\ell\) its kernel modulo
\(p\) is the perpendicular plane to the image line of
\(M_\ell^*\). That plane contains exactly one isotropic
line. The adjoint permutes all \(p+1\) neighbors.
Consequently in products \(M_\ell C\) for \(C\in\mathcal A_n\)
every matrix primitive at \(p\) of multiplier \(pn\)
occurs once. A nonprimitive matrix \(\widehat p D\)
with \(D\in\mathcal A_n\) has one preimage per \(\ell\)
for which \(C=M_\ell^*D/\widehat p\) is integral.
The count is zero when \(p\nmid n\), one when \(D\)
is primitive at \(p\), and \(p+1\) when \(p\mid D\).

Write \(T_n\) for the sum of the normalized matrix
actions on vector measures, and \(P_p\) for the
neighbor sum. Thus as integer operators
\[
 P_pT_n=T_{pn}-[p\nmid n]\,(\widehat p I)T_n
                  +[p\mid n]\,p\,(p^2 I)T_{n/p}.
\]
Comparing with the signed shell transfer modulo two,
where \(\left(\frac{-5}{p}\right)=1\bmod2\),
gives \(S_{my}=T_mS_y\bmod2\) by induction.
Here \(p\nmid y\) for every prime added. If it repeats
in \(m\), the repeated-prime term is essential.

## Dual rows and multiplicities

In physical coordinates a row \(r=az+bx+cw\) is
integral on \(L\) and agrees with \(x\bmod2\) precisely
when its values on the three basis columns are
\(1,0,1\bmod2\). In particular \(a\) is integral and
\(2b,2c\) are integral. Its dual length for the inverse
of \(\operatorname{diag}(2,1,5)\) is
\(a^2/2+b^2+c^2/5\). For length \(m^2\) the equation
forces \(2c=5C\), giving
\[
                     2a^2+(2b)^2+5C^2=4m^2 .
\]
If \(a\) were odd, the last two squares would have
to sum with weights \(1,5\) to two modulo eight,
impossible. Thus \(a=2t\), and \(2b,C\) are both
even by reduction modulo four. Writing \(c=5s\)
now gives \(2t^2+b^2+5s^2=m^2\), with \(b,s\)
of opposite parity, which also proves the converse.
Exactly one sign gives \(2t+b+5s=1\bmod4\).
In particular the output projection \(xA\) of any
normalized matrix has the asserted form. Its sign
is independent of the parity of \(y/2\). At \(m=1\)
the only oriented row is \(x\).

Take a primitive row from \(\mathcal R_m\), meaning
\(\gcd(t,b,s)=1\). For \(p\mid m\) the vector of its
dual \(r^\#=G^{-1}r^t\) in lattice coordinates is
nonzero modulo \(p\) with \(B(r^\#,r^\#)=4m^2\).
Its line \(\ell\) is isotropic. Over \(\mathbb Z_p\)
the vector belongs to \(H_\ell\) by the norm test.
Thus \(M_\ell^{-1}r^\#\) is integral there, and
\(r'=r(M_\ell^*)^{-1}\) is a dual row integral on \(L\)
everywhere. It has the required parity and orientation,
and length \((m/p)^2\). It stays primitive since
\(r=r'M_\ell^*\) and an odd prime in the row content
would divide \(m\). Content at five is impossible
from the original norm as \(5\nmid m\). Conversely
any matrix giving \(r\) has adjoint image line \(\ell\),
so its right factor must be \(M_\ell^*\). Induction
gives **exactly one** matrix for each primitive row.
Scaling by the signed content gives existence for
every row.

For the full count, a row of content \(c\) occurs
with multiplicity
\[
          \boxed{\displaystyle
             \prod_{\substack{p^j\parallel c\\(-10/p)=1}}
                          (2j+1).}                              \tag{3}
\]
Here the symbol in the subscript is the Legendre symbol.
Fix \(p\mid c\). Matrices divisible by \(p\) give
the count at \(r/\widehat p\). For a primitive-at-\(p\)
matrix \(M_\ell C\), divisibility of the output row
requires that the image line of \(M_\ell\) lie in
\(x=0\). There are \(\eta=1+\left(\frac{-10}{p}\right)\)
such lines by \(2z^2+5w^2=0\). For either special
line, \(xM_\ell/\widehat p\) is an integral dual row
of unit length with the required parity and sign,
so \(xM_\ell=\widehat p x\). The adjoint preserves
this subset since \(M_\ell M_\ell^*=p^2I\).

When \(\eta=0\) there is no extra multiplicity. When
\(\eta=2\) and \(j=1\), each \(C\) giving \(r/\widehat p\)
permits both left neighbors: its image is either
invertible or a line outside \(x=0\), so neither
product is divisible by \(p\). For \(j>1\) use only
\(C\) primitive at \(p\). Its image is then a special
line, and exactly one of the two left neighbors
annihilates it modulo \(p\). Thus the number of
primitive-at-\(p\) lifts remains twice the count at
the row with all \(j\) factors of \(p\) removed.
Summing this contribution over \(j\) and including
the scalar lifts gives \(2j+1\). Iterating at the
other primes proves (3). All multiplicities are odd,
which proves (1).

At \(p^a\) a primitive-row product must start on the
left with one of \(p+1-\eta\) nonspecial lines.
Each further neighbor to the right has \(p\) choices,
since exactly one line is annihilated by the preceding
rank-one product. Thus there are
\((p-\left(\frac{-10}{p}\right))p^{a-1}\) primitive
rows. For coprime factors the counts multiply. Indeed
the prime blocks are removed uniquely in fixed order
from the left of any primitive matrix. Other blocks
are invertible at the prime in question, and a
nonprimitive projected row at a later prime must be
tested after the preceding factors act. More explicitly,
for a primitive left block \(A\) of coprime multiplier,
the incoming dual vector for the next \(p\) is
\((xA)^\#\), of norm four times a nonzero square
modulo \(p\). Its perpendicular again contains exactly
\(\eta\) isotropic lines. This gives the same count
of first choices regardless of \(A\). Summing the
primitive count over all divisors of \(m\) proves (2).
The analogous count without a row condition replaces
\(p-\left(\frac{-10}{p}\right)\) by \(p+1\).

## Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddrows.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -c 'import quadratic_line_radius_strip_singular_grid_cmspinoddrows as r
s=r.Counter()
for m in (49,343,539):
    for k in (0,1):
        r.verify(m,k,s)
    assert r.maps(m,0)==r.maps(m,1)
print(s)'
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddrows.py)
compared independent direct row enumeration, normalized
matrix products, multiplicities and actual shell counts
for 40 odd multipliers through 99 at each parity.
There were 5,704 matrices, 5,224 signed rows, 3,780
output coordinate checks and 8,121 selected bins.
Keeping only primitive rows changed 563 coordinate
bits and the scalar-only control changed 2,284.
Ignoring repeated backtracks changed 92 matrix bits.
The first count assertion mistakenly included only
the divisor sum instead of all scalar levels. At a
prime even the scalar map adds one to \(p+1\).
Correcting the count and rerunning passed. A further
check at \(7^2,7^3,7^2\cdot11\) compared 2,734
matrices and 1,862 rows, also verifying equality
of both normalized matrix sets. All three runs used
**1.11 M4 CPU seconds**, 1.21 summed wall and
24,379,392 bytes peak RSS.

At a nonzero [ordinary start](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
let \(\ell=v_2(Y)=v_2(u)\le U-1\).
Use \(y=2^{d/2+\ell},\ m=Y/2^\ell\) in (1). Then
\(m>2^{R-U+1}=2^{2097228}\). Except on a set of
probability \(2^{-128}\) we even have
\(m>2^{107245196}\). At the 6.7352 T4-day allowance
a hypothetical \(10^{15}\) row visits per second
buys fewer than \(2^{70}\) visits. The [base shell](quadratic_line_radius_strip_singular_grid_cmspinoddstart.md)
has \(y/2\) normalized points, so the naive pair
loop has at least \(my/2>2^{166490645}\) pairs even
at the zero start. These estimates concern literal
expansion. A joint calculation on two quadratic shells
at one signed address could avoid generating rows.
