# Exact divisibility of a signed circle sum

Take a Mersenne prime \(P\ge7\), \(M=P^a,\ a\ge1\), and a primitive
\(n=X^2+Y^2=17\bmod24\) with X odd and \(M\mid Y\).
Over all positive \(x^2+y^2=n\) with x odd, including nonprimitive
points, put
\[
 C=\#\{(x,y)\},\qquad
 B=\sum\chi_{12}(x)\chi_{-3}(y)y .
\]
Here \(\chi_{-3}\) takes the signs of the units modulo three and
\(\chi_{12}=\chi_{-4}\chi_{-3}\).

**\(M\mid B\) if and only if n is prime** under each of these strict
upper bounds. Each row has a composite equality example.

| M | Extra hypothesis | Upper bound on n |
|---|---|---|
| P | None | \((P^2+4)(P^2+36)\) |
| \(P^2\) | None | \((P^2+36)(P^2+144)(4P^2+1)\) |
| \(P^a\) | \(\gcd(C,2P)=1\) | \((16M^2+1)(M^2+4)^2\) |

The last row needs only odd C when \(3a\le P-1\). For a cube,
the simple bound \(n<M^3\) alone admits a composite. [Replay](grid_parallel_sqjointcmcheck.py)

## Local factors

Primitivity forces every prime q of n to split in the Gaussian
integers. Write \(z=X+iY=\pm\prod\pi_q^{e_q}\) with odd real parts.
For a Gaussian integer u of odd norm coprime to three, let
\(\lambda(u)\) be the unique fourth root of unity congruent to
\(u^2\bmod3\). Then
\[
 \psi(u)=\chi_{-4}(\Re u)\lambda(u)u,\qquad
 w(u)=\overline{\psi(u)}/\psi(u)
     =\chi_{-3}(N(u))\bar u/u
\]
are multiplicative on these odd-real generators. The real parts
multiply modulo four, and \(\lambda(u)^2=\chi_{-3}(N(u))\).
The value of \(\psi\) is invariant under negation. At norm n,
\(\lambda(x+iy)=-i\chi_{-3}(xy)\), so the two conjugates contribute
twice the signed weight. Choosing the allocation of each split prime
between its conjugates gives
\[
 2B=\prod_{q^e\parallel n}\left(\psi(\pi_q)^e
                   \sum_{j=0}^e w(\pi_q)^j\right).
\]
A prime has exactly one point and \(M\mid B\).

For the converse \(P\nmid n\) by primitivity. Modulo P the Gaussian
ring is a field, and w belongs to the norm-one group of order
\(P+1\), a power of two. Also \(w(z)=-1\bmod M\). If a geometric
sum vanishes modulo \(P^t\) and \(w\ne1\bmod P\), its order modulo
\(P^t\) is even and divides \(e+1\). Half that order h gives
\(w(\pi_q^h)=-1\bmod P^t\), since the only square roots of one in
this local ring are the two signs. At a composite, \(\pi_q^h\) is
a proper nonunit divisor of z because \(h\le(e+1)/2\). If instead
\(w=1\bmod P\), a zero requires \(P\mid e+1\), and \(\pi_q\)
already has w equal to one modulo P.

## Two and three Gaussian factors

A nonunit divisor of z has neither coordinate zero by primitivity.
If its w is a sign modulo \(L=P^t\), one coordinate is divisible
by L. The complementary factor has the same coordinate divisible
by L when \(L\mid Y\). If both imaginary parts are divisible by L,
each norm is at least \(4L^2+1\). Otherwise each norm is at least
\(L^2+4\), and one is one modulo three. That norm is at least
\(L^2+36\), since a real part of magnitude L forces the even
imaginary part to be a multiple of six, and the next real magnitude
is at least \(3L\). This proves the first row.

For the second row, a factor with \(w=1\bmod P\) causing a zero
already costs \((P^2+4)^{P-1}\), above the bound. If a single
geometric sum vanishes modulo \(P^2\), the preceding two-factor
argument with \(L=P^2\) also exceeds the bound. Otherwise two
distinct local factors vanish modulo P. Their two extracted divisors
each have \(w=-1\bmod P\). The remainder also has \(w=-1\bmod P\)
and is a nonunit. Each of these three factors is one of two types.

* Real coordinate divisible by P, norm one modulo three. Its norm
  is at least \(P^2+36\), rising to \(P^2+144\) if four divides the
  imaginary coordinate.
* Imaginary coordinate divisible by P, norm two modulo three.
  Its norm is at least \(4P^2+1\), rising to \(16P^2+1\) if four
  divides the imaginary coordinate.

At least one factor is of the second type by reduction modulo three.
At least one has imaginary coordinate divisible by four, since three
norms equal to five modulo eight would give five modulo eight.
Multiplying the smallest allowed bounds gives the second row.

## With the representation count

The identity \(2C=\prod(e_q+1)\) shows that odd C leaves exactly
one odd exponent \(e_p=1\bmod4\), so \(n=p s^2,\ p=17\bmod24\).
If \(P\nmid C\), a local zero requires even order dividing \(e_q+1\).
Only p can supply it, with order two modulo P. Write \(\pi_p=r+ib\).
Then \(w(\pi_p)=-\bar\pi_p/\pi_p\), and
\[
 \sum_{j=0}^{e_p}w^j=(1+w)\sum_{j=0}^{(e_p-1)/2}w^{2j}.
\]
The second factor is a unit since its reduction is \((e_p+1)/2\).
Thus \(M\mid B\) forces \(M\mid b\). Also \(4\mid b\) by reduction
modulo eight, so \(p\ge16M^2+1\).

Write \(z=\pm\pi_p(u+iv)^2\), with u odd and \(u^2+v^2=s\).
The imaginary part gives \(M\mid uv\). Since u and v are coprime,
M divides one of them. At a composite both are nonzero, so
\(s\ge M^2+4\). This proves the third row. When \(3a\le P-1\),
any contributing local zero with \(P\mid e_q+1\) has
\(q\ge P^2+4\) by its signed ratio whenever its order is one or
two, the only possibilities under odd C. An even exponent is then
at least \(P-1\) and leaves \(p\ge17\). An odd exponent is at least
\(2P-1\). Either costs at least \(17(P^2+4)^{3a}\), above the bound.

## Sharpness and the cube

| M | Composite n | Primitive \((X,Y)\) | C | B |
|---:|---:|---|---:|---:|
| 31 | 962,105 | (949, 248) | 4 | −1,736 |
| 49 | 3,231,785 | (1,787, 196) | 8 | −6,272 |
| 31 | 14,319,446,825 | (16,333, 118,544) | 9 | 4,092 |

The rows attain the three respective bounds. For \(M=127^3\),
\[
 (127+12i)(127+1140i)(95+8\cdot127i)
     =-148412209+8Mi .
\]
The three norms are distinct primes. Their product is
22,294,719,646,799,777, below \(M^3\). The four conjugation choices
up to global conjugation give \(B=-32M\).

The replay used direct circles and independent FLINT primality at
11,486 candidate visits across \(M=7,31,127,49,343\), including
2,687 primes. The first two rules covered 4,434 visits, and the
count rule covered 3,118 with overlap. Every applicable decision
agreed. The equality cases used fresh direct circles. One low-priority
thread took about 0.06 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_sqjointcmcheck.py
~~~

