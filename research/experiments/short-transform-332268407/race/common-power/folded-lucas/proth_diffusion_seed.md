# Signed sums with a supplied square root of minus one

All **440 unresolved square cases** admit a small starting point for
an exact elliptic primality criterion. So do **75 verified composites**
from the same 28-bit trial survivors. The proof still needs 664,385,612
full modular products after the initial small scalar. The shortcut
that computes the expected signed sums directly passes every one of
the composites. This experiment gives zero new exclusions.
[Replay](proth_diffusion_seed.py) · [Signed sums](proth_diffusion_signed.md)

## Prize-size controls

Write \(n=1+(2+3t)2^{332192807}\), \(0\le t<2^{26}\). The exact squares
\(n-1=B^2\) have
\[
  B=u2^s,\quad s=166096404,\qquad
  t=2(u^2-1)/3,\quad 1\le u\le10033,\quad 3\nmid u .
\]
There are 6,689 such labels, including 515 that survive the archived
28-bit trial division. Checking the archived bitmaps and records by
SHA-256 gives 31, 10 and 33 distinct square cases with later factors
through 30, 31 and 34 bits respectively. For each matched record the
replay checks primality of \(q\), verifies \(B^2=-1\bmod q\), and
checks \(q\parallel n\) by a separate power modulo \(q^2\). A further
label, 47,601,666, has \(B=2v^2\), \(v=65\cdot 2^{83048202}\). Its
two factors are \(2v^2\pm2v+1\).
[Archive through 34 bits](proth_eta_band34.md) ·
[Algebraic factorization](proth_eta_quartic.md)

## What quartic reciprocity supplies

More generally let \(B>0\), \(4\mid B\), \(3\nmid B\) and \(n=1+B^2\).
Then \(n\equiv17\bmod24\). Write \(\chi_n\) for the Jacobi symbol,
\(\pi=1+Bi\) and
\[
 S_n(z)=\sum_{x\bmod n}\chi_n(x)\chi_n(zx^2-1),\qquad
 \Lambda(z)=(z/\pi)_4,\qquad
 T_n(z)=-2\Re(\pi\overline{\Lambda(z)}) .
\]
Take \(z\) a unit. The quartic Jacobi symbol uses the primary
Gaussian denominator, with odd real part \(a\), even imaginary part
\(b\) and \(a+b=1\bmod4\). Every prime \(q\mid n\) splits, and
\(\pi=\prod_q\pi_q^{e_q}\) with primary \(\pi_q\) over \(q\)
chosen so \(i\mapsto B\bmod q\). The conjugate cannot also divide
\(\pi\) since the real part is 1. At a single factor, the symbol
\(\lambda_q(z)=(z/\pi_q)_4\) reduces to \(z^{(q-1)/4}\bmod q\).
Consequently
\[
 \Lambda(z)=\prod_q\lambda_q(z)^{e_q},\qquad
 \Lambda(z)^2=\chi_n(z),\qquad
 T_n(zt^2)=\chi_n(t)T_n(z)
\]
for every unit \(t\). The replay obtains \(\Lambda\) without these
factors by Gaussian Euclidean reduction and quartic reciprocity.

Here \((-1/\pi)_4=1\) and the primary Gaussian prime \(-3\) has
norm 9. Reciprocity gives \(\Lambda(3)=(\pi/-3)_4=\pi^2\bmod3
=-\chi_3(B)i\). Hence on every input
\[
 T_n(1)=-2,\qquad T_n(3)=2B\chi_3(B),\qquad
 T_n(1)^2+T_n(3)^2=4n,\qquad T_n(z)\equiv1+\chi_n(z)\pmod4.
\]
At prize size the trace at 3 is just the coefficient \(u\chi_3(u)\)
shifted by \(s+1\) bits. The normalized sign of \(T\) gives perfect
[depth-one transport](proth_walk.md) even on composites.
For example at \(n=65\) the actual \(S_{65}(1)=-12\).
In the target progression every composite has \(S_n(1)=0\bmod4\)
by the [support count](proth_diffusion_signed.md) and
[proper-power exclusion](proth_eta_shift_extract.md).

### Exactness on primes

Fix a split prime \(q\) and put \(\lambda=\lambda_q,\ \chi=\lambda^2\).
Substitution \(v=x^2\) gives
\[
 S_q(z)=\overline{\lambda(z)}J+\lambda(z)\bar J,\qquad
 J=\sum_{v\bmod q}\lambda(v)\chi(1-v).
\]
Indeed the sum of \(\chi(x)\) over the two square roots of \(v\)
is \(\lambda(v)+\bar\lambda(v)\), which also vanishes for nonsquares.
The Jacobi sum has norm \(q\) by the usual Gauss sum identity since
\(\lambda,\chi,\lambda\chi\) are nonprincipal. Modulo \(\pi_q\)
the summand is \(v^{(q-1)/4}(1-v)^{(q-1)/2}\). Its degree is below
\(q-1\) and the constant term vanishes, so \(\pi_q\mid J\).

To pin the unit, \(E:y^2=x^3-x\) has full rational 2-torsion and
\((i,1-i)\) doubles to \((0,0)\). Thus \(8\mid q+1+S_q(1)\).
The real part of the primary \(\pi_q\) is 1 modulo 4 if \(q=1\bmod8\)
and 3 modulo 4 otherwise. The congruence \(2\Re J=-q-1\bmod8\)
forces \(J=-\pi_q\). This proves \(S_p=T_p\) when \(n=p\) is prime.
The same point of order four is present at every factor of a composite.

### Exact loss of information

For squarefree \(n\) with \(r\) prime factors the Chinese remainder
theorem gives \(S_n=\prod S_q\). Its expansion contains \(2^r\)
orthogonal characters on the units, choosing \(\lambda_q\) or
\(\bar\lambda_q\) at each factor. Each coefficient has magnitude
\(\sqrt n\). Only the two matching orientations occur in \(T_n\).
Their coefficients in \(S_n\) are \((-1)^r\pi\) and its conjugate.
Thus for a uniform unit
\[
 \mathbb E S_n^2=2^r n,\qquad \mathbb E T_n^2=2n,\qquad
 \mathbb E S_nT_n=(-1)^{r+1}2n,\qquad
 \operatorname{corr}(S_n,T_n)=(-1)^{r+1}2^{(1-r)/2}.
\]
Even the exact projection onto one character still requires a sum.
Writing \(\mu=(-1)^r\), its value by the same local calculation is
\[
 \sum_{z\bmod n}\Lambda(z)\chi_n(z-1)=\mu\pi .
\]
The imaginary part has signed imbalance \(\mu B\) in
\((\prod_{q\mid n}(q-2)-\mu)/2\) nonzero votes. The count follows
by summing \(\chi_n(z)\) over units with \(z-1\) also a unit. Each
prime supplies a sum of \(-1\). At a prime the average vote is
\(-2/B\), again small for independent sampling.

The replay checked 1,520 direct sums on units for
\(B=4,8,16,20,32\), including 672 prime cases and the repeated
factor control \(1025=5^2\cdot41\). The Gaussian symbol agreed with
the product of local Euler powers. Independently reconstructing all
sums via local tables gave the exact moments and projection above.

| \(n\) | \(r\) | Units | Correlation |
|---:|---:|---:|---:|
| 17 | 1 | 16 | 1 |
| 65 | 2 | 48 | \(-1/\sqrt2\) |
| 12,545 | 3 | 9,216 | \(1/2\) |
| 262,145 | 4 | 186,624 | \(-1/(2\sqrt2)\) |

## An exact elliptic criterion

Write \(B=u2^s\), \(s\ge2\), and require \((2^s-1)^4>n\).
Find \(a\) with \(\chi_n(a)=-1,\ \chi_n(a^3-a)=1\). Each small
Jacobi sign is computed by stripping factors of 2 and reducing \(n\)
modulo the small odd part. On \(D y^2=x^3-x,\ D=a^3-a\), take
\(P=(a,1)\), \(I(x,y)=(-x,By)\). Then
\[
 \boxed{\quad n\text{ prime}\quad\Longleftrightarrow\quad
 x\big((1+I)^{2s-2}[u]P\big)=(-1)^s\chi_n(a-1).\quad}
\]
An equality of projective abscissas requires a unit denominator.

If \(n=p\) is prime, \(D\) is a square. Identify the twist with
\(E\) above. Its Frobenius \(F\) has trace \(2\) since \(S_p(1)=-2\).
The characteristic equation gives \((F-1)^2=[-B^2]\). As \(I\)
commutes with \(F\) and the endomorphism ring has no zero divisors,
\(F-1=\pm I[B]\).

For a half \(H\) of \(P\), use the three square roots of \(a-e\)
at \(e=0,1,-1\), with product equal to the negative ordinate on \(E\).
Exactly the radical at \(\eta=\chi_n(a-1)\in\{1,-1\}\) is fixed
by Frobenius. Flipping the other two translates \(H\) by
\(T_\eta=(\eta,0)\), as in the [halving formula](fixed_twist.md).
Indeed \(x(H)-\eta=(r_\eta+r_j)(r_\eta+r_k)\) for the other roots
\(j,k\). Its product with the conjugate is
\((\eta-j)(\eta-k)\), the translation identity. The two points
double to the same point with nonzero ordinate, fixing the sign.
Thus \(\pm I[B/2]P=T_\eta\), so \(x([B/2]P)=-\eta\).
Finally \((1+I)^2=2I\), proving the claimed endpoint.

Conversely, reduce a passing result at each \(q\mid n\). The twist
is smooth since \(D\) is a unit. The point \([u]P\) and its image
under \(I\) have distinct nonzero \(2^{s-1}\)-multiples among
\(T_1,T_{-1}\). They generate a subgroup of order \(2^{2s}\).
Indeed any nontrivial relation modulo \(2^s\) can be multiplied
by a power of two until at least one coefficient is \(2^{s-1}\)
and the other is zero or \(2^{s-1}\), contradicting independence.
Hasse gives \(q\ge(2^s-1)^2>\sqrt n\), excluding composites.

### Cost and measurements

The replay uses a small differential ladder for \([u]P\) with
difference \(P\). For abscissas \((x:z),(y:w)\) its sum and first
double are
\[
 ((xy+zw)^2:a(xw-yz)^2),\qquad ((x^2+z^2)^2:4xz(x^2-z^2)).
\]
They follow by the chord and tangent law. If the abscissas coincide
the points are opposite, since the difference is finite. The sum
numerator then cannot vanish, since doubling would give abscissa
zero in conflict with the unit \(a\). Each subsequent \(1+I\) step is
\[
 (x:z)\longmapsto((x-z)(x+z):2Bxz).
\]
This takes two full products plus multiplication by \(2B\), a shift
and a small multiplier followed by reduction. There are \(2s-2\)
such steps. The 664,385,612 products already exceed the ordinary
base-3 Proth powering count.

All 1,445 scaled controls with \(9\le s\le25\), odd \(1\le u<256\),
\(3\nmid u\) agreed with both FLINT primality and base-3 powering.
These include 125 primes and 1,320 composites. For real inputs
only the starting points and predicted endpoints were computed.
The table gives the first admissible \(a\) from 2 upward.

| \(a\) | 5 | 6 | 11 | 12 | 23 | 29 | 33 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Unresolved | 287 | 91 | 36 | 17 | 3 | 5 | 1 |
| Proven composite | 49 | 17 | 5 | 2 | 0 | 2 | 0 |

The complete replay took 0.563 CPU seconds, 0.72 elapsed seconds and
61,046,784 bytes peak resident size on one low-priority CPU thread.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_seed.py
~~~
