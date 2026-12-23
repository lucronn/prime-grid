# Elliptic starting points for all four rotations

The [five deeply screened candidates](grid_affine_word_gaussian.md#checking-the-award-boundary-and-the-cost-of-batching)
all admit the same starting abscissa **305**, with squared coordinate
**93,025**. A choice among three other abscissas covers every survivor
of the [rotation grid](grid_affine_word_gaussian_grid.md). Selection
needs only the shift modulo six and the ordering of the parent coordinates.
All five primality questions remain open.

[Replay](grid_affine_word_gaussian_seed.py) · [Elliptic recurrence](grid_affine_word_gaussian_orbit.md)

## Coordinates and signs

Write \(A=90107176919498753,\ B=2^{55},\ P=A^2+B^2\). Choose
\((r,s)=(A,B)\) or \((B,A)\), and use \(\sigma=-1,-1,+1,+1\)
for \(h=0,1,2,3\bmod4\), respectively. Let
\[
 U=1+\sigma r2^h,\quad V=\sigma s2^h,\quad N=U^2+V^2,\quad I=-U/V\bmod N .
\]
Here \(h\ge3\), \(\gcd(U,V)=1,\ \gcd(N,455)=1\), as ensured on
the screened grid. Then \(N=1\bmod8\), \(I^2=-1\bmod N\).
For reduced controls we allow other \(A,B\) congruent to these values
modulo 455 with odd norm P.

Let \(\chi\) denote the Jacobi symbol modulo N and
\(\lambda_q(t)=(t/q)\) for small primes q. The two required conditions are
\[
                        \chi(x)=\chi(x^2-1)=-1 .
\]
When N is prime, \(x^3-x\) is then a nonzero square and x is the
abscissa of a rational point Q on \(y^2=x^3-x\). The nonsquare x
puts Q outside the image of \(\eta=1+i\), since every finite nonzero
image abscissa is \((-I/2)(y/x)^2\) and \(-I/2=((1-I)/2)^2\).

For 305 the two signs reduce by quadratic reciprocity to
\(\lambda_5(N)\lambda_{61}(N)\) and
\(\lambda_{19}(N)\lambda_{17}(N)\), since \(305=5\cdot61\) and
\(305^2-1=2^5\cdot3^2\cdot17\cdot19\). Modular powering of two gives
the following table without expanding N.

| h | r | 5 | 61 | 19 | 17 |
|---:|:---:|---:|---:|---:|---:|
| 166,096,347 | B | + | − | + | − |
| 166,096,347 | A | + | − | − | + |
| 166,096,350 | B | − | + | − | + |
| 166,096,350 | A | − | + | − | + |
| 166,096,419 | A | + | − | − | + |

## Covering all shifts

Take \(x=4I/7\) for \(r=A,\ h=0\bmod6\). For \(r=B\) with
\(h\bmod6\) outside \(\{0,1\}\), take \(x=(1+2I)/2\). Use \(x=3-2I\)
elsewhere. The signs and the allowed shift residues are as follows.

| x | \(\chi(x)\) | \(\chi(x^2-1)\) | \(h\bmod12\), r=A | \(h\bmod12\), r=B |
|---|---|---|---|---|
| \(3-2I\) | \(\lambda_{13}(U+8V)\) | −1 | 1,2,3,4,7,8,9,10 | 0,1,6,7 |
| \((1+2I)/2\) | −1 | \(-\lambda_5(N)\lambda_{13}(U-8V)\) | | 3,4,9,10,11 |
| \(4I/7\) | \(\lambda_7(N)\) | \(\lambda_5(N)\lambda_{13}(N)\) | 0,6 | |

For the identities, \(\chi(V)=1\) by reciprocity on its odd part
since \(N=U^2\bmod V\). Also \(\chi(I)=1\) since \(N=1\bmod8\)
and \(I^2=-1\) at each prime divisor (the factors \(5\bmod8\)
occur with even total multiplicity). For \(L=U+V\) or \(U+2V\),
\(\gcd(L,V)=1\), and \(N=2V^2\) or \(5V^2\bmod L\) respectively.
The first L is 1 modulo 8, the second is \(\pm2\bmod5\), giving
\(\chi(1-I)=1,\ \chi(2-I)=-1\). Thus \(\chi(2+I)=-\lambda_5(N)\).

For \(T=(3V\mp2U)/2\), T is odd and coprime to V, and
\(4N=13V^2\bmod T\). Hence
\(\chi(3\pm2I)=\chi(T)=\lambda_{13}(U\mp8V)\).
Now \((3-2I)^2-1=4(1-I)(2-I)\) and
\(((1+2I)/2)^2-1=I(2+I)(3+2I)/4\).
The remaining identities follow directly. All terms are units since
the relevant odd primes are 5, 7 and 13. The powers of two modulo
these primes have orders 4, 3 and 12. The replay checks both signs
in each of the 19 admissible classes. The five omitted classes have
a divisor of 7 or 13.

## Restriction on a single fixed abscissa

Suppose \(x\in\mathbb Q(i)\) and both x and \(x^2-1\) are supported
only on Gaussian primes above \(2,3,5,7,13\), allowing denominators.
For the three grid entries below, the character of \(2-i\) is always
−1. The characters of i and \(1+i\) are always +1. The other generators
have these signs.

| h | r | 3 | \(2+i\) | 7 | \(3-2i\) | \(3+2i\) |
|---:|:---:|---:|---:|---:|---:|---:|
| 166,096,392 | A | − | + | − | + | + |
| 166,096,380 | B | − | + | + | − | − |
| 166,096,414 | A | + | + | − | − | − |

Each row survived division through \(2^{18}\). Only \(2-i\) has
negative product down the rows. To have both requested signs on
all three rows would require both x and \(x^2-1\) to have odd valuation
at \(2-i\). For positive valuation of x the other valuation is zero,
and for negative valuation the other is twice as large in magnitude.
Thus one fixed abscissa on this support cannot satisfy the two signs
everywhere. The same three residue classes also occur among the
reduced prime controls. The integer 305 uses larger primes.

## Verification and cost

Put \(c=x^3-x\). The twist \(y^2=X^3-c^2 X\) has the explicit point
\((cx,c^2)\). At a prime N, c is a square, so scaling X by c
identifies the twist with the original curve over the prime field.
At every prime divisor of N it is nonsingular since c is a unit.
The [first-infinity argument](grid_affine_word_gaussian_orbit.md#first-infinity-at-a-prime)
therefore applies to \([P]Q\). It uses \(U+iV=1\bmod4\), its
norm N, and \(U+iV-1=2^h\sigma(r+is)\). For a prime, the first
infinity occurs after \(2h\) updates. The same proper-divisor exclusion
applies when \(\sqrt P<2^h-2\). Thus the projective pair for the
squared normalized abscissa after \(2h-3\) updates has coordinate
sum zero modulo N exactly for primes.

For \(x=t/w\), the differential ladder uses the neighboring pair
addition \((w(XY+ZW)^2,t(XW-YZ)^2)\), together with the original
duplication formula. A 113-bit scalar costs 565 squarings and at
most 898 products, including the final squaring of both coordinates.
For \(x=305\), multiplication by the tiny constants 1 and 305
leaves 674 general products. Each of the following \(2h-3\) updates
costs one square and one product. A known abscissa supplies a starting
point, with the full sequence still to evaluate.

The replay used 11 prime-norm parents with \(A'=378+455j,\ 0\le j<6\),
\(B'=128+455k,\ 0\le k<12\). It checked both orderings from the
bit length of \(A'^2+B'^2\) through h = 110, applying the stated
coprimality conditions. FLINT agreed on all **1,380** decisions,
including **78 primes** across all 19 classes. Independent affine
arithmetic verified 8,896 updates. On the overlapping subset with
both signs for 305, all 284 decisions agreed, including 19 primes and
2,448 affine updates. The [marked certificate](grid_affine_word_gaussian_witness.py)
also agreed with FLINT on both sets, using the same starting points.
On these prime controls the raw point before
multiplication by P had a nonzero odd component every time. This last
property remains unproved for the five large candidates conditional
on primality.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_affine_word_gaussian_seed.py
~~~
