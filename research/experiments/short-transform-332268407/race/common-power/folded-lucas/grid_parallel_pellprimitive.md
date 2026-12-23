# Primitive roots on the odd ternary positions

On the odd positions of the [ternary grid](grid_parallel_pellseed.md),
**15,379** is a primitive root at every prime label. The smaller base
**91** suffices for an exact primality test. On rows with the target
exponent class, choosing between **5 and 41** also gives a primitive
root. The sixth-power test saves one or two binary squarings per label.
The [replay](grid_parallel_pellprimitive.py) checked 1,300 reduced
positions including 29 primes.

Take \(s\ge28,\ s\equiv4\bmod24\), odd \(1\le j\le s/2\), and
\[
 x=2^{s/2}3^{(j-1)/2},\qquad N=1+3x^2 .
\]
The classes \(j=1,7\bmod12\) give multiples of seven. In the four
remaining classes choose a base g and exponent a from the table.

| j mod 12 | x mod 91 | a at 7 | a at 13 | a for g = 91 | a for g = 15,379 |
|---:|---:|---:|---:|---:|---:|
| 3 | 12 | 1 | 2 | 0 | 1 |
| 5 | 36 | 2 | 0 | 2 | 2 |
| 9 | 51 | 2 | 2 | 1 | 2 |
| 11 | 62 | 1 | 0 | 1 | 1 |

For either of the last two columns the test is
\[
 N\text{ prime}\quad\Longleftrightarrow\quad
 2g^{(N-1)/6}\equiv
 \begin{cases}
 -2 & a=0,\\
 1+3x & a=1,\\
 1-3x & a=2
 \end{cases}\pmod N .
\]
Each right side divided by two cubes to minus one since
\((3x)^2=-3\bmod N\). A pass forces the order of g at every
prime divisor to contain \(2^s\). As \(3^j<2^s\), this proves primality.

## Deriving the endpoints

Write \(\omega^2+\omega+1=0,\ h=1+2\omega=\sqrt{-3}\) and
\(\pi=1+xh\). At a prime label, \(-\pi\) is a primary Eisenstein
prime since \(3\mid x\). Modulo \(\pi\), \(h=3x\). Let a denote
the exponent in \(g^{(N-1)/3}=\omega^a\bmod\pi\).
Cubic reciprocity evaluates it at the small factors of g.
Signs disappear because minus one is a cube.

For each split prime \(q=7,13\) use both roots z of
\(z^2+z+1=0\bmod q\), respectively \((2,4)\) and \((3,9)\).
Express \((1+x(1+2z))^{(q-1)/3}\) as \(z^e\) with
\(e=0,1,2\). Add the two exponents modulo three. This gives the
two local columns. For \(91=7\cdot13\) add the columns. For
\(15379=7\cdot13^3\) only the first contributes.
Quadratic reciprocity gives \((91/N)=-1\) in all four classes,
also the sign for 15,379. At a prime, dividing the half power
by the third power gives \(-\omega^{-a}\), proving the formula.
When \(a\ne0\), the order contains both \(2^s\) and \(3^j\), so g is
a primitive root.

For an inert prime \(q=5,41\), compute
\((1+xh)^{(q^2-1)/3}\) in the quadratic field. At five, \(x=1,3\)
gives \(\omega\) and \(x=2,4\) gives \(\omega^2\). Consequently
the [shared base](grid_parallel_pellseed.md) \(2275=91\cdot5^2\)
has exponents \(1,1,2,2,2,0,0,0\) at
\(j=3,5,9,11,15,17,21,23\bmod24\). The last three classes include
actual reduced primes at \((s,j)=(196,17),(52,21),(292,47)\).

On \(s\equiv52\bmod120\), including \(s=332192932\), the following
choices all have negative quadratic sign and nonzero cubic exponent.
Use the same endpoint test.

| j class | g | x mod g in order | a in order |
|---|---:|---|---|
| 3, 7 mod 8 | 5 | 2, 3 | 2, 1 |
| 1, 5, 9, 13 mod 16 | 41 | 23, 2, 18, 39 | 1, 1, 2, 2 |

## Minimality and checks

Among positive integer bases, 91 is the least giving negative
quadratic sign at every prime of the stated family. The primes at
\((52,15),(52,21),(76,11),(124,51)\) leave only 91 through that bound.
The least constant primitive root is 15,379 even on the narrower
rows \(s=52\bmod120\). The replay verifies ten prime labels there
by Proth's theorem and tests each smaller base for the two necessary
order conditions. It also enumerates pairs from 2 through 41,
allowing either member to work at each prime. The only remaining
pairs are \((b,41)\) with \(b=5,10,15,20,30,40\). Thus the split
choice minimizes the larger base.

For the single target position \(j=305\), the trial divisors from
the [deeper screen](grid_parallel_pellseed.md) all miss. **If this
label is prime**, its least primitive root is 41. Through 40 only
13, 26, 29, 31 and 39 have negative quadratic sign. The cubic
symbols of 13, 29 and 31 are one. The symbol of two is one since
\(\pi=1\bmod2\), and that of three follows from
\(2^s3^{305}=-1\bmod N\) and \(3\nmid305\).

For \(s=28,52,\ldots,604\) all three constant-base endpoints
agreed with FLINT on the 1,300 eligible odd labels. The split
test agreed on the applicable 240 labels, including six primes.

## Limit for roots of unity

At a prime where g is primitive, reaching a sixth root of unity
by a positive power \(g^e\) requires \((N-1)/6\mid e\).
More generally suppose the endpoint reduces from an algebraic root
of unity of degree at most D. Its reduced order \(m=2^a3^b\)
divides its original order, so \(m/3\le\varphi(m)\le D\).
Since \(N-1\mid em\), we obtain \(e\ge(N-1)/(3D)\).
Even \(D=2^{64}\) saves at most 65 binary squarings relative to
the half power under this restriction. Computing these symbols alone
leaves the modular power to evaluate.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with numpy==2.5.5 --with python-flint==0.9.0 --python 3.12 python -B grid_parallel_pellprimitive.py
~~~
