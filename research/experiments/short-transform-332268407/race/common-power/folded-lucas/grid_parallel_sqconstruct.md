# A Gaussian descent for an eighth-length elliptic order witness

A supplied abscissa for the family below needs **41,524,082 elliptic
doublings** and three short ladders to verify. The scalar length is
about one eighth of the candidate bit length. Each doubling costs four
modular products, and preparing the witness costs another 124,572,247
doublings. A direct base-five Proth test uses about half as many
products as preparing and checking this witness. The shorter verifier
does not accelerate discovery. [Offline replay](grid_parallel_sqconstruct.py)

## Family and check

For distinct primes \(5<q<r\), both 3 modulo 4, and integer \(s\ge2\),
put
\[
 k=qr,\quad D=2^s k,\quad L=2^{4s-2}k^2,\quad
 N=1+L^2=1+(2^{2s-1}k)^4 .
\]
An affine abscissa \(x\) with \(\gcd(x^3-x,N)=1\) gives
\(Q=(x,1)\) on \(E_d:d y^2=u^3-u\), where \(d=x^3-x\).
Compute \(T=[2^{s-1}]Q\). Require the following in every reduction
at a prime divisor of N.

* T has finite abscissa away from \(0,\pm1\).
* \([qr]T\) has abscissa \(1\) or \(-1\).
* Both \([2q]T\) and \([2r]T\) are finite.

The [projective formulas](grid_reuse_construct.md#arithmetic-and-cost)
work with the same fixed abscissa throughout each ladder. Doubling
has no common projective zero in odd characteristic. A common zero in
differential addition would require the difference point to be the
identity or \((0,0)\), excluded by the input checks. The code requires
unit denominators by gcd and checks \(X^2=Z^2\bmod N\) for the second
condition. This allows a different sign at each prime divisor.

## Rational torsion and a Gaussian factor

For any prime \(p\mid N\), \(p\nmid D\), and \(I=L\bmod p\) satisfies
\(I^2=-1\), so \(p\equiv1\bmod4\). The map
\([i](u,y)=(-u,Iy)\) is rational over \(\mathbf F_p\).
The checks imply that Q has order D. For each \(a\in\{2,q,r\}\),
the nonzero points \([D/a]Q\) and \([iD/a]Q\) are independent in
\(E_d[a]\). For \(a=2\), i interchanges \((1,0)\) and \((-1,0)\).
For the odd primes, dependence would give a square root of minus one
modulo a. Reducing a relation prime by prime shows Q and \([i]Q\)
are a basis of \(E_d[D]\). In particular the whole basis is rational.

Write \(p=A^2+B^2\), choosing the sign so \(A+BI=0\bmod p\).
The endomorphism \([A+Bi]\) has degree p by its dual and zero
differential. Thus it factors as p-Frobenius followed by an
automorphism fixing the origin. These automorphisms are the four
Gaussian units because \(j=1728,\ p>3\). Frobenius therefore equals
\([\pi]\) for a Gaussian integer of norm p. It fixes Q, and the basis
above implies \(\pi\equiv1\bmod D\). Since
\[
 p=\pi\bar\pi\mid N=\alpha\bar\alpha,\qquad \alpha=1+iL,
\]
either \(\pi\) or its conjugate divides \(\alpha\). Both are 1 modulo D.
The next argument forces \(p=N\).

## Gaussian divisor exclusion by descent

Let \(H=-4ik^2\), \(h=|H|=4k^2>16\). Then
\(\alpha=1+D^4/H\), \(H\mid D^2\), and \(H\nmid D\) since the
odd primes occur squared in H. All Gaussian prime factors of D divide
H. Also H is nonsquare in \(\mathbf Q(i)\), since \(-i\) is nonsquare.

Suppose a proper nonunit divisor of \(\alpha\) is 1 modulo D.
Its cofactor is also 1 modulo D. Write
\(\alpha=(1+DX)(1+DY)\) with \(XY\ne0\). Then
\(X+Y=tD,\ XY+t=D^2/H\) for \(t\in\mathbf Z[i]\), giving
\[
 X^2-tDX+D^2/H=t .
\]
If \(t=0\), \(H=-(D/X)^2\) is a square, impossible. For fixed nonzero
t, the equation admits the two root exchanges
\[
 X'=tD-X,\qquad D'=HtX-D.
\]
They preserve Gaussian integrality and \(H\mid D^2\), now treating D
as a variable. Whenever both coordinates are nonzero, write
\(u=|X|,\ v=|D|/\sqrt h\). Both are at least one since \(D^2/H\)
is a nonzero Gaussian integer.

If \(u\ge v\) and \(|X'|\ge u\), then
\[
 |t|\sqrt h\,uv/2\ \le |XX'|\ \le v^2+|t|\ \le uv(1+|t|).
\]
This contradicts \(\sqrt h>4\) and \(|t|\ge1\). If \(v\ge u\) and
\(|D'|\ge|D|\), the same contradiction follows from
\[
 |t|\sqrt h\,uv/2\ \le |DD'|/h\ \le u^2+|t|\ \le uv(1+|t|).
\]
Thus a root exchange strictly decreases the integer \(|X|^2+|D|^2\)
until a coordinate vanishes.

D stays congruent to its original value up to sign modulo H, hence
cannot vanish. At the endpoint \((0,D_0)\), reverse the exchanges.
Both coordinates remain divisible by \(D_0\), and \(D/D_0\) remains
\(\pm1\bmod H\). For the original D the quotient must be a unit,
since every Gaussian prime dividing the original D divides H.
Therefore the magnitude of D never decreased. Only one X exchange
could have occurred because that exchange is an involution. This
would give \(Y=tD-X=0\) in the original factorization, a contradiction.

## Preparing a witness and the fixed seed

At prime N the untwisted curve \(E:y^2=u^3-u\) has
\(E(\mathbf F_N)=E[L]\simeq(\mathbf Z/L)^2\). Indeed,
\([1+iL]\) has degree N and zero differential. It fixes the rational
point \((I,1-I)\) of order four since \(4\mid L\). Of the four units,
only the identity fixes this point, so \([1+iL]\) is Frobenius.
[Related half-length construction](grid_reuse_construct.md#why-one-small-scalar-is-enough-at-a-prime)

Choose an abscissa b with quadratic characters
\(\chi(b^3-b)=1,\ \chi(b)=-1\), and project the corresponding point
P to \(Q=[L/D]P=[2^{3s-2}k]P\). The square twist given by \(b^3-b\)
lets the producer start at \((b,1)\) without extracting a square root.
The fixed choice \(b=5\) always meets the character conditions at a
prime N since \(N\equiv2\bmod3,5\), \(N\equiv1\bmod8\), and
\(5^3-5=120\).

To see why \([L/2]P\) must be \((\pm1,0)\), suppose i fixed it.
Then \((1-i)P\in E[L/2]=[2]E(\mathbf F_N)\), so
\(P\in(1+i)E(\mathbf F_N)\) because the kernel of \(1-i\) consists
of \(O,(0,0)\) and both are in the image of \(1+i\). Yet every
nonzero finite abscissa in that image is square by the addition law
\[
 x((1+i)(u,y))=\big((1-I)y/(2u)\big)^2 .
\]
This contradicts \(\chi(b)=-1\). A point with the required two-primary
part and full q and r components exists by the direct product structure
of \(E[L]\). The fixed seed can miss an odd component, so a failed
witness is inconclusive. A reduced example below requires a retry.

## Target grid and work

Set \(s=41{,}524{,}083\). The row parameters are the first 8,192 primes
3 modulo 4 above \(2^{19}\), from 524,347 to 743,279. The column
parameters are the next 8,192, from 743,339 to 966,659. The products
\(qr\) are distinct by unique factorization. The binary bounds
\(2^{332192812}<N<2^{332192820}\) give 100,000,001 to 100,000,004
decimal digits by interval arithmetic.

Only a prime \(p\equiv1\bmod8\) can strike N since a root of
\(z^4=-1\) has order eight. Group columns by \(r^4\bmod p\) and
strike the group \(-(2^{8s-4}q^4)^{-1}\bmod p\) per row. The sieve
through 997 left **28,120,436 of 67,108,864** labels, checked against
direct primorial gcds at three positions per row. The packed strike
mask in row order, first column in the low bit of the first byte,
has SHA-256 bf741d0d44deb815fe1aa47178ab451f4093e4f5d25966d63a6e1f916621321c.
Target-size primality is open for every survivor.

A binary ladder of m bits uses \(10m-6\) modular products including
squares. The long powers of two cost four products per doubling.

| Calculation | Scalar chain | Product ceiling |
|---|---|---:|
| Prepare | 40-bit ladder, then \(3s-2\) doublings | 498,289,382 |
| Verify | \(s-1\) doublings, then 40-, 21-, 21-bit ladders | 166,097,130 |
| Both | One seed, excluding normalizations and gcds | 664,386,512 |
| Direct Proth | Base 5, exponent \(k^4 2^{8s-5}\) | 332,192,977 |

The Proth comparison is exact for primality because
\(k^4<2^{160}<2^{8s-4}\) and the Jacobi symbol of five is minus one.
Its initial exponent \(k^4\) takes at most 159 squarings and 159
multiplications by five. Product counts give no full-size device
timing. The direct method wins on total work for this implementation.

## Reduced checks

For \(2\le s\le20,\ 5<q<r\le103\) on the stated family, FLINT
certified 126 primes among 1,482 labels. All 126 passed with seed 5.
A separate affine group law verified projection and order. Removing
the factor 2, q or r, or replacing the witness by its image under
\(1+i\), gave 504 rejected witnesses. Each of 1,356 composites rejected
three arbitrary inputs and the seed-five attempt. Complete integer
factorizations of 449 labels up to 96 bits gave 14,840 proper Gaussian
divisors including associates, all excluded as predicted.

* \(s=2,q=7,r=11\) gives \(N=143986855937\), with witness
  \(x=137524989859\) from seed 5.
* An additional prime at \(s=2,q=7,r=6011\) gives
  \(N=12839231214668583079937\). Seed 5 fails and seed 6 gives
  \(x=4726722303903819261375\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqconstruct.py
~~~
