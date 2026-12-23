# A base-3 prime test using roots of order \(5^k\)

On this grid the test saves **11 or 12 binary squarings per candidate**
relative to the base-3 Euler comparison. At least **332,192,889** remain.
The two screens remove 38.10% of the signed inputs through one million.
The [full viewer scan](grid_aurif_pixels.md) reduced those 10,328,265
survivors to 6,902,298.

[Reproduce the checks](grid_aurif_tower.py) · [Quintic test](grid_aurif_quintic.md) · [Order proof](grid_aurif_order.md)

## Test and proof

Take \(k\ge1,\ m=5^{k-1},\ D=5m,\ c=\pm2^a5^b,\ a\ge2,\ b\ge k\).
Define
\[
 T=5^{(m-1)/2}c^m,\quad B=5c^2,\quad r=B^m=5T^2,\quad
 N=f(T)=25T^4+25T^3+15T^2+5T+1.
\]
At every prime divisor of \(N\), \(r\) has order 5 since
\(f(T)f(-T)=\Phi_5(r)\) and \(5\nmid N\). Thus \(B\) has order
\(D\). In particular every prime divisor is 1 modulo \(2D\).

Let \(\zeta\) be a primitive \(D\)-th root of unity and put
\(z=\zeta^m,\ S=z+z^{-1}-z^2-z^{-2},\ \alpha=1+cS\zeta\).
We have \(S^2=5\). Compute \(j\) modulo \(D\) once for each class
\(c\bmod3\) by the finite field equality
\[
 \alpha^{(3^{4m}-1)/D}=\zeta^j\pmod{3},\qquad w=-j/4\bmod D.
\]
The inverse of 4 is taken modulo \(D\). Then
\[
 \boxed{\quad N\ \text{prime}\quad\Longleftrightarrow\quad
 3^{(N-1)/(2D)}\equiv -B^w\pmod N.\quad}
\]
Here \(2D\mid 5|T|\mid N-1\). Two computations gave the same entries.

| \(k\) | \(D\) | \(j,\ c\equiv1\bmod3\) | \(w\) | \(j,\ c\equiv-1\bmod3\) | \(w\) |
|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 4 | 4 | 2 | 2 |
| 2 | 25 | 4 | 24 | 22 | 7 |
| 3 | 125 | 29 | 24 | 22 | 57 |
| 4 | 625 | 29 | 149 | 397 | 57 |
| 5 | 3125 | 654 | 1399 | 1647 | 1932 |

**Necessity.** In \(K=\mathbf Q(\zeta)\), the relative norm of \(\alpha\)
to \(\mathbf Q(z)\) is \(1+TSz\), since the conjugates of \(\zeta\)
over that field are all the roots of \(x^m-z\). The absolute norm is
\(N\) by the quintic norm identity. The prime 3 is inert, since 3 has
order 4 modulo 5 and \(v_5(3^4-1)=1\), giving order \(4m\) modulo
\(5^k\). Thus the residue field at 3 has \(3^{4m}\) elements.

Suppose \(N\) is prime. The ideal \((\alpha)\) is prime of norm \(N\).
The Hilbert reciprocity product formula for the \(D\)-th symbols of
\(3,\alpha\) gives
\[
 (3/(\alpha))_D=(\alpha/(3))_D.
\]
Indeed, at the unique place over 5, normalize \(v_5(5)=1\). We have
\(v_5(\alpha-1)=b+1/2\). The logarithm has the same valuation, and
\(v_5(\log(\alpha)/D)\ge1/2>1/4\). Hence the local exponential
of that quotient gives a \(D\)-th root of \(\alpha\). At complex
places the symbol is trivial. At finite places away from 5 the tame
formula gives 1 for two units. The two remaining places have valuations
\((1,0)\) and \((0,1)\) for the pair, contributing the two residue
symbols with opposite orientations. Both residue symbols identify roots
of unity by raising the numerator to the residue field size minus one,
divided by \(D\).

Modulo \((\alpha)\) we have \(B\zeta^2=1\), whence
\(3^{(N-1)/D}=B^{-j/2}\). Taking a square root gives \(\pm B^w\).
Since \(N\equiv5\bmod12\), the Legendre symbol of 3 is \(-1\).
Raising the square root to the odd power \(D\) fixes the minus sign.

**Sufficiency.** Raising the finite field definition of \(\zeta^j\)
to \(m\) and taking the relative norm to the field of 81 elements
gives \(z^j=(1+TSz)^{16}\) modulo 3. As \(m\equiv1\bmod4\), we have
\(T\equiv c\bmod3\). Direct reduction modulo \(\Phi_5\) gives \(j=4\)
or 2 modulo 5 respectively. In particular \(5\nmid w\).
Raising the accepted comparison to \(m\) recovers exactly the
[quintic test](grid_aurif_quintic.md) with exponent \((N-1)/10\).

One can also verify sufficiency just from the order proof on this grid.
At every prime \(q\mid N\), the right hand side has order \(2D\).
Therefore the 2- and 5-parts of the order of 3 at \(q\) include the
whole 2- and 5-parts of \(N-1\). In particular \(5|T|\mid q-1\).
The [even range of the descent](grid_aurif_order.md) applies by the
bounds below. This direction of the proof requires no reciprocity.

## Screening the grid

For \(k=5,\ 5\le b\le16299,\ 0\le i<512\), take both signs and put
\[
 a=132876-\lfloor b\log_2 5\rfloor+i,\qquad
 X=|T|=2^{625a}5^{625b+312}.
\]
The bit length of \(5^b\) gives the floor exactly. Distinct signed inputs
give distinct labels, since \(f(-X)<f(X)<f(-(X+1))\) for \(X\ge1\)
by expansion. The [algebraic exclusion](grid_aurif_quintic.md#rejecting-reducible-parameters-before-exponentiation)
removes both signs whenever \(\gcd(a,2b+1)\) has a prime divisor other
than 5. Indeed the exponents of \(X\) are \(625a\) and \(625b+312\),
with \(2(625b+312)+1=625(2b+1)\).

Of the 37 primes \(q\equiv1\bmod6250\) through one million, 32 struck
the grid. One implementation used periodic substitution. The replay
computes roots of \(f\) modulo \(q\), groups rows by their first \(T\)
and walks the roots backwards by multiplying by \(2^{-625}\) each
column. Direct substitution checked the corners and sampled rows.

| Stage | Positive | Negative | Total |
|---|---:|---:|---:|
| Raw | 8,343,040 | 8,343,040 | 16,686,080 |
| After algebraic exclusion | 7,044,424 | 7,044,424 | 14,088,848 |
| Through one million | 5,164,138 | 5,164,127 | 10,328,265 |

Both methods matched the following SHA-256 digests of the raw byte
arrays, ordered by increasing \(b\), then increasing \(i\), with bit
0 for positive and bit 1 for negative.

~~~text
02145b75cce88605a6c66a0ac30a4c8defc3c75ee478205e3aed8de0b6045e7b
d927499b08a1789f6edd93502dee77804ae0d7f5d2a14b17def57f704c8d0f08
~~~

**Size bounds.** Since \(2^{132876}\le |c|<2^{133388}\) and \(5^{312}\)
has 725 bits, \(2^{83048224}\le X<2^{83368225}\). For the odd part
\(h=5^{625b+312}\), use \(625b+312\le10187187,\ 5^{1000}<2^{2322}\)
and \(5^{187}<2^{435}\) to get \(h<2^{23654649}\). Hence
\(X^2/(9h^7)>2^{513901}\). Also \(16X^4<N<32X^4\) in this range.
Raising each of \(10^{1000000}<2^{3321929}\) and
\(2^{3334730}<10^{1003854}\) to the 100th power proves
\(10^{100000000}<N<10^{100385400}\).

## Checks and cost

The program computes each symbol by sparse Frobenius products modulo
\(x^D-1\) followed by cyclotomic reduction, and separately by direct
FLINT polynomial powering modulo \(\Phi_D\). Against FLINT primality
testing, the comparison agreed on 372 level-one cases (18 primes) and
36 level-two cases (all composite). Six explicit primes passed the
comparison, the quintic test and the full-order check
\(v=3^{(N-1)/(5X)},\ v^{5X}=1,\ \gcd(v^{5X/p}-1,N)=1\) for \(p=2,5\).
Each meets the even bound independently of the general descent.

| \(k\) | \(a\) | \(b\) | Sign | Bits |
|---:|---:|---:|:---:|---:|
| 1 | 10 | 1 | − | 54 |
| 1 | 11 | 1 | − | 58 |
| 1 | 40 | 2 | + | 184 |
| 2 | 34 | 2 | − | 797 |
| 2 | 80 | 8 | + | 1,995 |
| 3 | 61 | 4 | − | 7,145 |

At \(k=1,a=11,b=1\) the positive sign gives 274904752062515201,
divisible by 11 and 31. The script explicitly checks this rejection.
A separate FLINT calculation rebuilt the three largest inputs from
\(\Phi_5(r)/f(-T)\) and confirmed full order. The largest prime has
2,151 decimal digits. Levels four and five have independent character
checks. Positive prime controls reach level three.

Two full-size composites test both branches at level five. Both
use positive \(c\) and \(b=5\). A mismatch modulo a prime divisor
\(q\) proves failure modulo \(N\). Computing \(N-1\) modulo
\(6250(q-1)\) before division gives the exact exponent modulo \(q-1\).
Both examples were already struck by the sieve.

| \(a\) | \(q\) | \(w\) | Left modulo \(q\) | Right modulo \(q\) |
|---:|---:|---:|---:|---:|
| 132865 | 37501 | 1399 | 1 | 19627 |
| 132872 | 318751 | 1932 | 314612 | 129757 |

On the largest control, ten alternating-order measurements of GMP
modular powering gave median CPU times of 39.109, 39.254 and 39.278 ms
for divisors 2, 10 and 250 of \(N-1\). The respective binary squaring
counts were 7,143, 7,141 and 7,136. A prior run gave 38.821, 38.718
and 38.756 ms. The timings show no consistent speed advantage.

For the grid, the leading term of the shortened exponent is
\(2^{2500a-1}5^{2500b+1245}\). The remaining terms change it by less
than \(2^{-90}\) in relative value. The replay encloses the power of 5
by outward rounding to 128 significant bits after each row, widens
for the smaller terms, then verifies that both endpoints have the same
bit length. Multiplication by 3125 gives the Euler exponent comparison.
This determines the exact count for binary powering initialized at
the leading bit.

| Squarings saved relative to Euler | Signed survivors |
|---:|---:|
| 11 | 4,031,319 |
| 12 | 6,296,946 |

The mean saving is 11.60968. The remaining range is 332,192,889 to
333,472,889 squarings per survivor, before any other operations.
The right side can use \(B^{1399}=B^{149}r^2\) and
\(B^{1932}=B^{57}r^3\), where
\(r^2\equiv-25T^3-15T^2-5T-1\) and \(r^3\equiv-10T^2-5T-2\bmod N\).
Even with this side free, the savings are below 0.0000037% of the
squarings. Increasing \(k\) under these hypotheses has limited scope.
Already \(k=11\) gives \(X\ge (4\cdot5^{11})^{5^{10}}\), exceeding
the grid's upper size bound. Thus \(D\le5^{10}<2^{24}\) at this size,
saving at most 24 squarings by this division.

The grid supplies a deterministic proof route. Its survivor count
alone gives no prime-density estimate or discovery ETA. The
[Mersenne timing model](grid_census.md) measures different arithmetic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_aurif_tower.py
~~~
