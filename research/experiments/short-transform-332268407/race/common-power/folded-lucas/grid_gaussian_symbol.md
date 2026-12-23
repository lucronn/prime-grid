# Reciprocity and the common Gaussian elliptic orbit

In a reduced experiment, two groups of 14 labels have identical
aggregate quartic characters at every Gaussian prime above
\(2\cdot3\cdot5\cdot W C\). One group contains a prime and the other
contains none. At the full parameters the channels above \(2,3,5\)
and W give the same individual character values at all **8,388,608**
positions. The extra factors of C admit a bound on the number of
independent statistics they can determine.
[Replay](grid_gaussian_symbol.py) · [Orbit, notation and base-three proof](grid_gaussian_shared.md)

## A parity law for all prime divisors of the terminal integer

Use \(E:y^2=x^3-225x,\ P=(60,450),\ T=(0,0),\ F=2^s\), \(s\ge4\).
Let d be any positive odd scalar and use the projective ladder for
\([d]P\) followed by the \(2s-4\) steps of the common recurrence.
Write V for the final denominator in that recurrence. For **every**
prime \(q>5\) dividing V,
\[
 E[F]\subseteq E(\mathbf F_q),\qquad q\equiv1\bmod 2F,\qquad
 q\ge(F-1)^2,\qquad
 \left(\frac3q\right)=\left(\frac5q\right)
                  =(-1)^{\#E(\mathbf F_q)/F^2}.
\]

To prove this, \(H=[d]P\) has \([F/2]H=T\). The usual doubling
formula at the preimage of T gives \(i^2=-1\) in the residue field,
so \([i](x,y)=(-x,iy)\) acts over that field. The relation argument
in the [converse](grid_gaussian_shared.md#converse-at-any-prime-divisor)
gives rational \(E[F/2]\). In particular the four-torsion is rational.
Doubling to \((15,0)\) gives a square 15 by the abscissa formula for
a double. Hence the two Legendre symbols agree.

As in the [explicit lift](grid_gaussian_shared.md#forward-construction-at-a-prime-label),
\(P=[1+i]Q\) with Q rational, since 60 is a square.
Put \(J=[d]Q\). Then \([F]J=[1-i]T=O\) and
\([1+i][F/2]J=T\). Thus \([F/2]J\) is one of \((\pm15,0)\).
Its i-image is the other, so \(J,iJ\) generate \(E[F]\) by
independence modulo two. The Hasse bound now gives the size inequality.

On \(E[2F]\) choose a lift of J under doubling and its i-image as
a basis. Frobenius has matrix \(I+FA\bmod 2F\), commuting with
the matrix of i. Modulo two the latter exchanges the coordinates,
so the two diagonal entries of A agree modulo two. The determinant
is one modulo \(2F\), and the Weil pairing identifies it with q.

If both characters are negative, \(x(P)-15=45\) is a nonsquare, so
neither P nor its odd multiple H is a rational double. If the group
were larger at two than \(E[F]\), there would be a rational point Y
of order \(2F\). Either \([F]Y=T\) or \([F](Y+iY)=T\).
For such an X with \([F]X=T\), we would have
\(H-2X\in E[F/2]=2E[F]\), a contradiction. Thus the quotient of
the group order by \(F^2\) is odd. If both characters are positive,
\(x(P), x(P)-15, x(P)+15\) are all squares. The elementary halving
criterion gives a rational half of P, so H has a rational half of
order \(2F\). The quotient is even. For the criterion, choose
\(r_j^2=x(P)-e_j\) at the three roots \(e_j=0,15,-15\), with
\(r_1r_2r_3=-y(P)\). The point of abscissa
\(x(P)+\sum_{i<j}r_i r_j\) and ordinate
\(-y(P)-(\sum_i r_i)(\sum_{i<j}r_i r_j)\) doubles to P by substitution.

For the unnormalized ladder, \(V\equiv1\bmod15\). Indeed the
normalized starting abscissa 4 is \(1\bmod3\) and \(-1\bmod5\).
At each of these two moduli the ladder alternates between the original
abscissa at odd multiples and infinity at even multiples, directly
by its projective formulas. Hence \(U_0=0\) and \(V_0\) is a unit
modulo 15. After two steps \(U_2=V_2=V_0^4=1\bmod15\).
Positivity follows since \(V_0\ge |U_0|\) and
\(V_{j+2}=2V_j^4-U_{j+2}\ge V_j^4\ge U_{j+2}\)
whenever \(|U_j|\le V_j\). V can include a power of two from projective scaling.
Both coordinates at the first doubling have a common power of two
if the initial pair does, and after two recurrence steps V has
two-adic valuation divisible by four. Indeed divide the starting
coordinates by their common two-part. The result has one odd and
one even coordinate for an odd scalar, as in the normalized ladder,
so the resulting recurrence denominator stays odd. Scaling both
coordinates by \(2^e\) multiplies V by \(2^{e\,2^{2s-3}}\).
Consequently the total multiplicity of the nonsquare cases among
odd prime factors of V is even, by reciprocity at three.

For the actual \(d=WC\), take any subset with k prime labels, let M
be its product and \(D=\gcd(V,M)\). Each of its primes belongs to
the nonsquare cases, and
\[
                  D\equiv2^k,\qquad V/D\equiv2^{-k}\pmod{15}.
\]
Thus the common V has fixed characters even as its gcd changes.
A quartic character modulo five taking 2 to i would return \(i^k\)
when applied to the gcd itself.

The replay screened every prime \(5<q\le65536\) for
\(d=\operatorname{lcm}\{j:1\le j<128,\ \gcd(j,30)=1\}\).
At \(s=4,5,6,7\) there were respectively 9, 2, 1 and 0 hits.
Direct point counts verified both character signs at every hit.
Only \(q=51361\) had both signs positive.

## How much aggregate character data distinguishes

In the Gaussian family write \(\pi_t=1+FW\alpha_t\),
\(N_t=\pi_t\bar\pi_t\). The product over a selected subset is
\(\Pi=\prod_t\pi_t\). At every prime over W, each factor is one
in the residue field. At primes over 3 or 5 it is \(1+FWi\),
the same unit for all positions. Any character of power-of-two
order at an odd prime power factors through its residue field:
the kernel of reduction is an odd-order group. At two, each
\(\pi_t\) belongs to \(1+2^s\mathbf Z_2[i]\), and hence is a
\(2^{s-2}\)-th power by the logarithm and exponential on
\(1+4\mathbf Z_2[i]\). This proves the position independence for
characters with order dividing \(2^{s-2}\) at these places.

At any additional rational prime \(p\mid C\), \(p\equiv1\bmod4\)
by construction. For each of the two roots \(j^2=-1\bmod p\)
record
\[
                 \Pi(i=j)^{(p-1)/4}\bmod p .
\]
Each value has five possibilities including zero. Together they
give every aggregate character of order dividing four at both
Gaussian primes over p and all their powers. They also give the
rational quartic projections of \(\Pi\bar\Pi\). In the reverse
direction, quartic reciprocity for odd primary Gaussian integers
has sign one here since the norm of \(\Pi\) is one modulo eight.
Unit factors contribute one since it is one modulo 16. This covers
quartic residue symbols of odd numerators supported over \(3,5,W,C\)
against the oriented product.

### A collision with different prime counts

Use \(r=6,\ s=373,\ W=323323\). The two sets are

* \(0,2,4,6,12,15,20,21,25,33,40,42,43,55\)
* \(1,5,17,23,24,26,28,30,34,41,48,52,54,58\).

All 32 projections over the 16 distinct prime divisors of C agreed
and were nonzero. The first set contains the prime at 20. The second
has no primes. Both the common gcd and the base-three proof checked
these results. In particular their gcd residues modulo 15 are 2 and 1.
I found the sets by writing the quartic projections as exponents
modulo four. After fixing coefficient one at 20 and zero at the
other primes, I solved for pivot columns with random signed entries
on the free columns, retaining a solution with coefficients in
\(\{-1,0,1\}\) and ordinary sum zero. The replay checks the two
sets directly with no random input.

### Dimension bound at prize scale

For \(r=23\), repeated division of C by its gcd with W leaves
3,407 bits. Apply the same removal separately to each rotation.
For a remaining factor of b bits, at most \(\lfloor(b-1)/25\rfloor\)
prime divisors are possible since each exceeds \(2^{25}\). Use the
bound one on the five factors FLINT proves prime. The resulting
bounds in rotation order are

~~~text
1 5 4 5 4 5 1 6 5 1 5 4 6 6 6 1 5 6 6 6 1 7 7
~~~

Their sum is 103. Suppose the subset size and all the aggregate
characters above determined 488 linearly independent real additive
statistics on arbitrary subsets. Each statistic assigns a weight to
each index and returns the sum of its selected weights. Choose 488
indices where the weight matrix is invertible. On their subsets,
the joint outputs would distinguish all \(2^{488}\) possibilities.
The number of observations is at most \(489\cdot5^{206}<2^{488}\).
So at most **487** independent additive statistics are recoverable
in this model. This leaves open the particular prime indicator at
full size, extra conductors and observations on multiple subsets.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_gaussian_symbol.py
~~~
