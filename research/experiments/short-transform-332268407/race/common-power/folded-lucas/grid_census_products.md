# Can a short product of shifted bases reuse a previous power?

For a prime exponent \(p\ge332192807\) put \(M=2^p-1,\ h=(p-1)/2\)
and \(X_a=1+2^a\) for \(1\le a\le h\). Let P,Q be products of
m,n such factors, allowing repeats. For **at most 14 factors in total**,
\[
              P\equiv \sigma 2^t Q\pmod M,\quad
              \sigma\in\{1,-1\},\quad 0\le t<p
\]
requires \(\sigma=1,\ t=0\) and identical multisets after replacing
each \(X_3\) by two \(X_1\)'s. Conversely those replacements preserve
the product. On the [saved census](grid_census.md), with at most six
factors per side, multiplying either side by \(p^k\) for
\(1\le k\le11\) makes a match impossible.

This tests a way to reuse the [shift powers](grid_census_orbit.md).
All \(X_a\) are units because two has odd order p at every prime
divisor of M. Nonzero indices fold into the stated range by
\(X_{p-a}=2^{-a}X_a\bmod M\). A rotation costs nothing after raising
to \(E=(M-1)/2\) since \(p\mid E\). The identity \(X_3=X_1^2\)
already supplies the base-three probable-prime residue. Squaring a
putative match involving \(G^k\) for the [Gauss sum](grid_census_gauss.md)
introduces \((\pm p)^k\), ruling out that substitution for up to three
factors per side and the same k. These results concern identities
**before** powering. The actual powered entries may obey additional
relations, and the full doubling orbits give longer products.

[Arithmetic checks](grid_census_products.py) · [Rational exponents](grid_census_radicals.md)

## Lifting the congruence

We give two sufficient bounds. The coefficient A below is either
one or \(p^k\) placed on Q. Interchange sides and renormalize the
rotation if needed. The objective is an equality over the reals
\[
            \prod_i(1+2^{a'_i})=\sigma 2^{t'} A
                              \prod_j(1+2^{b'_j})                 \tag{1}
\]
with rational exponents reducing to the original indices and rotation
modulo p. Denominators in the lift are coprime to p.

Both bounds use this linear algebra fact. Suppose \(Dx=b\bmod p\)
is consistent and r independent columns over the rationals span D.
Assume the order-r minors on those columns are bounded in absolute
value by B and \(|b_i|\le g\). When \(p>(r+1)gB\) with \(g\ge1\),
a nonzero rank minor stays nonzero modulo p. Hence the chosen
columns span D there too. Every order-\((r+1)\) minor appending b
vanishes modulo p and has magnitude below p by expansion along b.
It vanishes over the integers. This gives rational consistency.
Fix the other coordinates at their original integers and solve on
the nonsingular minor. Cramer's rule gives the required residues.
For rank zero the same argument uses the empty determinant one.

### Bound from consecutive gaps

Give every occurrence its own variable, even repeated indices.
Expand \(P-\sigma 2^t A Q\), folding each binary exponent into
\([0,p-1]\) by subtracting a fixed multiple of p. The folded sum
is \(zM\). For \(A=1\) set \(L=\max(m,n)\). For \(A=p^k\) and
\(p<10^9\) set \(L=\max(m,n+30k)\). Use \(g=L+1\).
Each product has coefficient mass at most \(2^L\). Thus
\(|z|\le 2^{p+L}/(2^p-1)\), giving \(|z|\le2^L\) by integrality
when \(L<p-1\). Append \(-z2^p+z\). Each sign now has mass at
most \(3\cdot 2^L\).

Sort all terms by exponent. A gap greater than g splits an exact
zero sum into two. If the lower part ends at exponent e, its
magnitude is below \(2^{e+g+1}\) and it is divisible by that power.
Within each group retain every consecutive exponent difference,
including ties, as the right side of a linear equation. Dropping
multiples of p from the forms makes these equations true modulo p,
with right sides at most g. Their matrix has \(m+n+1\) columns for
the shifts and t.

The coefficient vectors of the terms, omitting p, are
\((u,0,0)\) and \((0,v,1)\) with u,v binary. The appended terms
use the origin. Choose an independent column basis including t
whenever its column is nonzero. In the difference matrix add half
the t column to each selected left column and subtract half from
each selected right column. Divide the left, right and t columns
by \(\sqrt m,\sqrt n,\sqrt2\) respectively, omitting empty sides.
Within either box a difference has squared norm at most one.
Across boxes the three contributions are at most \(1/4,1/4,1/2\).
If t is identically zero there are only within-box differences.
By Hadamard's inequality, undoing these operations yields
\[
        B=\left\lfloor\sqrt{2m^m n^n}\right\rfloor,\qquad
        p>(m+n+2)gB                                             \tag{2}
\]
as a sufficient bound, with \(0^0=1\).

After the rational lift, set the formal p in the exponents to zero.
The coefficient A stays fixed. Each group has exactly its old
relative exponents, so it still sums to zero. The appended terms
cancel and the folds disappear, giving (1).

### Bound using only the shorter side

Use \(A=1,\ m\ge n\ge1\). Expand P and the rotated Q into binary
tokens at positions modulo p. Carry equal positions forward one
step cyclically until no repeats remain. Each carry reduces the
count by one. For \(2^m+2^n<p\) a negative match is impossible,
since carrying the combined nonempty sum could never give the
p ones required for a positive representative of zero. A positive
match gives identical final words. Write \(L=2^m-1\), an upper
bound on every leaf's path length to its final bit.

For every left subset S choose one right subset T ending at the
same bit. With left and right path lengths \(l_S,r_T\) write
\[
          R_S=b(T)+r_T-l_S,\qquad a(S)=t+R_S\bmod p,
\]
where a and b on subsets mean the corresponding sums of shifts.
In the n right variables impose equality with the same expression
for **every other T** ending at that bit. Also impose
\(R_{S\cup\{i\}}-R_S-R_{\{i\}}+R_\varnothing=0\) for each
\(i\notin S\). The coefficients have magnitude at most two and the
constants at most \(4L\). Hadamard's inequality and the lifting fact
give the sufficient condition
\[
           p>4L(n+1)\left\lfloor(4n)^{n/2}\right\rfloor.          \tag{3}
\]
This also implies the token-count condition above.
Set \(t'=-R_\varnothing\) and \(a_i'=R_{\{i\}}-R_\varnothing\)
at the lifted solution. Subset additivity restores every left
subset sum. At each terminal all lifted leaves on both sides end
at the same real exponent. In each binary carry tree the sum of
\(2^{-\mathrm{depth}}\) over leaves is one, by induction on
the two branches. Thus both sums agree, proving (1).

### Finishing the lift

Positivity gives \(\sigma=1\). Normalize negative exponents by
\(1+2^{-x}=2^{-x}(1+2^x)\). A lifted shift cannot be zero since
its residue is nonzero. By the [rational shift argument](grid_census_radicals.md)
all nonintegral indices cancel and the resulting exterior power
of two is one, since A is odd. For \(A=1\) the remaining integer
indices cancel after \(3\mapsto1,1\). Reducing absolute indices
back modulo p up to sign gives exactly the original representatives
in \(1,\ldots,h\). Consequently \(P=Q\) as integers and \(t=0\)
by the order of two modulo M.

## A short target word

For \(m\le27\) and any odd positive integer A of at most \(H=2^{24}\)
bits, \(P\equiv\pm2^t A\bmod M\) forces \(P=A\) as integers with
positive sign and \(t=0\). As before there are fewer than p tokens
in total, and a path on the left has length at most \(L=2^m-1\).
Every initial subset sum and its path must lie in the cyclic interval
from \(t-L\) through \(t+H-1\), of span \(W=L+H-1<p/2\).
Unwrap there. Adding an index \(a_i\) to a subset omitting it must
change the unwrapped position by exactly \(a_i\), the only possible
representative in \([-W,W]\) since \(1\le a_i\le h\).
The ordinary carry trees now give \(2^u P=2^t A\) with u the
unwrapped empty subset position, a multiple of p. Oddness gives
\(u=t=0\). Taking \(H=1\) gives the empty-side bound in the table.

For one repeated index \(P=X_d^m\), the same proof covers
\(m\le8192,\ H=2^{26}\). First combine each of the \(m+1\)
binomial weights into binary separately. Each has at most \(m+1\)
bits and adds at most m to the path length. Carrying the resulting
at most \((m+1)^2\) tokens gives the safe bound
\(L=m+(m+1)^2\). Both the span and token conditions still hold.
Thus a target \(3^j\) in this range can only match a nonempty
product built from indices 1 and 3, by the ordinary integer result.

## Why a power of the exponent cannot help on the census

After the lift and cancellations for \(A=p^k\), suppose the largest
remaining integer index d, after removing \(X_3=X_1^2\), exceeds one.
A primitive divisor of \(2^{2d}-1\) exists by Bang–Zsigmondy.
It divides \(X_d\) and none of the smaller factors. Therefore every
primitive divisor at \(N=2d\) must equal p. In particular \(N\mid p-1\).
The [archived minimum period](grid_census_orbit.md) gives \(d\ge165\)
because the order of two modulo p is N. Direct evaluation showed
\(2^{p-1}\ne1\bmod p^2\) for all 2,329,806 exponents. Hence the
primitive part of \(\Phi_N(2)\) is exactly p.

For an odd prime q with \(f=\operatorname{ord}_q(2)\), the valuation
of \(2^{fu}-1\) is \(v_q(2^f-1)+v_q(u)\) by lifting the exponent.
Möbius inversion gives a nonprimitive contribution to \(\Phi_N(2)\)
only for \(N=fq^j,\ j\ge1\), of valuation one. Then q is the largest
prime divisor of N since \(f\mid q-1\). Thus \(\Phi_N(2)\le pN\).

On the other hand \(\Phi_N(2)\ge2^{\phi(N)}/4\) by its Möbius
product. The numerator factors \(1-2^{-i}\) have product at least
\(1/4\), using \(1/2\) for the first and \(1-\sum_{i\ge2}2^{-i}\)
for the rest. The denominator factors are at most one.
For \(330\le N<400\) the minimum totient is 80. From 400 to
\(10^9\) there are at most nine distinct prime divisors, so
\(\phi(N)\ge400\prod_{q\le23,\ q\ {\rm prime}}(1-1/q)>65\).
This contradicts \(pN<10^{18}<2^{63}\). The remaining index 1
only supplies powers of three. The archive matters here, since
\(p=715827883\) outside it satisfies \(X_{31}=3p\).

## Numerical checks

The following sufficient limits come from the smaller of (2) and
(3), using the short-word argument for n zero. Each row fixes the
shorter side and gives the largest longer side covered at the
minimum exponent. The next threshold exceeds the minimum in every
row. For \(p^k\) the worst bound at six per side and \(k=11\) is
311,298,358 by (2).

| n | m | Required p greater than |
|---:|---:|---:|
| 0 | 27 | 268,435,454 |
| 1 | 24 | 268,435,440 |
| 2 | 21 | 201,326,496 |
| 3 | 18 | 171,965,808 |
| 4 | 15 | 167,767,040 |
| 5 | 12 | 175,724,640 |
| 6 | 9 | 197,793,792 |
| 7 | 7 | 149,077,120 |

The replay checked 73,639 short products at 20 small prime exponents.
It detected an extra modular relation at \(p=7\) between \(X_1X_3\)
and \(X_2^2\), outside the bound. At \(p=263\), 8,778 products
through length two gave 8,777 distinct classes up to signed rotation.
The only repeat was \(X_3=X_1^2\). The census check reconstructed
the exponent digest and cross-checked every 10,007th modular power
in FLINT. The \(p^2\) loop used 8.78 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_products.py
~~~
