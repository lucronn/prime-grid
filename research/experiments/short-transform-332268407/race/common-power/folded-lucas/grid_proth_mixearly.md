# One five-bit score for both mixed progressions

One Laurent product detects every prime in both
[mixed progressions](grid_proth_mix.md). Each decision reads a single
coefficient saturated at 30. The two signs share the first factor, and
the target residue modulo eight selects the appropriate three terms
in the second. This extends the [positive score](grid_circle_score.md)
to the Riesel list using two additional imaginary quadratic fields.

The [replay](grid_proth_mixearly.py) checked 5,569 labels against FLINT
including 1,651 primes. The multiplication took 11 ms on the reduced
example. Explicit expansion at prize size would use more than
\(2^{166096419}\) monomials in the first factor. Fast extraction of
the requested coefficients remains open. Zero new candidates were
eliminated.

## From the mixed seed to an involution

The projective matrix of the mixed seed and a simpler involution are
\[
 U=\begin{pmatrix}1&-2\\1&1\end{pmatrix},\qquad
 J=\begin{pmatrix}0&-3\\1&0\end{pmatrix}.
\]
The eigenvalue ratio of \(U\) is the mixed seed \(g\). Both matrices
have determinant 3, and \(J^2=-3I\). On the projective line over
\(\mathbb Z/n\mathbb Z\), **either permutation has negative sign
exactly when the mixed label is prime**. This uses a single action.

For prime n, elementary upper and lower unipotent matrices have odd
order. Reducing either matrix by those operations to a diagonal one,
the sign is therefore the sign of multiplication by 3 on the affine
line, namely \((3/n)=-1\). Equivalently, the sign homomorphism on the
general linear group factors through the determinant because those
unipotents generate the special linear group.

For a composite mixed label there are at least two distinct prime
factors. A square is excluded modulo three or eight. For an odd
power \(n=a^j\), \(j>1\), the odd quotient
\((a^j-\sigma)/(a-\sigma)\) forces \(2^M\mid a-\sigma\).
That contradicts \(n<(2^M-1)^2\). By CRT the projective line is a
product of local lines, each of even size \(q^{e-1}(q+1)\) at \(q^e\).
Every component permutation is repeated an even number of times,
giving positive sign.

The equivalent prime bit from \(J\) is
\[
 \frac{\psi(n)-\#\{x\bmod n:x^2+3=0\bmod n\}}{2}\pmod2,
 \qquad \psi(n)=n\prod_{q\mid n,\ q\ {\rm prime}}(1+1/q).
\]
Indeed a fixed primitive pair has both coordinates units and its
ratio squares to \(-3\). The displayed quotient counts transpositions.
The two counts still need evaluation. The following method obtains the
same bit by different means, without a projective-line enumeration.

## Simultaneous square series

Put \(B=2^{332192807}\). The retained positive values and the negative
values are
\[
 n_+=(2+3t)B+1,\quad 2\le t<2^{28},\qquad
 n_-=(2(2^{30}+1)+12i)B-1,\quad 0\le i<2^{27}.
\]
The two smallest positive values have divisors 97 and 7, so we omit them.
Let \(N_+,N_-\) be the respective maxima and \(N=\max(N_+,N_-)\).
Form
\[
 X(z)=\sum_{1\le x\le\sqrt{2N}} z^{x^2},
\]
\[
 Y(z)=
 \sum_{j>0}\left(2z^{16j^2}+3z^{8j^2}+2z^{-8j^2}\right)
 +\sum_{u>0,\ u\ {\rm odd}}\left(2z^{3u^2}+3z^{6u^2}+2z^{-2u^2}\right).
\]
Keep each term individually when the absolute exponent is at most
\(N_+\) for the first sum and \(N_-\) for the second.

Use \(P_0=1,\ P_1=3,\ P_{r+2}=6P_{r+1}-P_r,\ c_r=(P_r+1)/2\).
For either sign take \(k=\max\{r:(c_r-1)n\le N_\sigma\}\). Then
\[
 \boxed{\quad n\ {\rm prime}
   \iff \min(30,[z^n]X(z)Y(z))\in\{5+2k,7+2k\}.\quad}
\]
At the positive endpoints \(d=8,805306367\), the values of k are 11
and 1. At both negative endpoints \(d=2147483650,3758096374\) the
value is 1. Hence the largest passing score is 29. Saturating
nonnegative contributions at 30 preserves every decision.

## Why it works

Every first-sum shift is zero modulo eight, excluding the negative
class \(7\bmod8\). The second-sum shifts are \(3,6,6\bmod8\).
Their complements to \(1\bmod8\) are nonsquares, excluding the
positive class. The score is therefore \(2A+3D+2R\), with positive
integer variables in the following table.

| Class | A | D | R |
|---|---|---|---|
| \(17\bmod24\) | \(x^2+y^2=n,\ x\) odd | \(x^2+2y^2=n\) | \(x^2-2y^2=n,\ 2y^2\le N_+\) |
| \(7\bmod24\) | \(x^2+3y^2=n\) | \(x^2+6y^2=n\) | \(x^2-2y^2=n,\ 2y^2\le N_-\) |

Modulo eight forces the other displayed series restrictions on y.
Let \(C\) count positive solutions to \(x^2-2y^2=n\) with \(x>2y\).
In each row \(A,D,C\) are half the respective counts of ideals of
norm n in the quadratic fields with radicands
\((-1,-2,2)\) or \((-3,-6,2)\).

* The Gaussian, \(\sqrt{-2}\) and real counts use the
  [unit intervals](grid_circle_sections.md). In the real ring,
  \(1+\sqrt2\) has norm \(-1\). Modulo positive norm-one units and
  conjugation, one representative of each conjugate pair has
  \(x>2y>0\). Each pair contributes exactly one positive solution in
  each interval \(c_r n<x^2<c_{r+1} n\). Indeed
  \(c_r=\cosh^2(r\log(1+\sqrt2))\), and multiplication by the
  positive norm-one generator shifts the logarithm of
  \((x+y\sqrt2)/\sqrt n\) by twice that step. Conjugation negates
  the logarithm. The endpoints would force n square or even. The
  cap \(x^2\le n+N_\sigma\) gives \(kC\le R\le(k+1)C\).
* The Eisenstein ring of integers has class number one. For odd n
  a generator is nonzero modulo 2 in \(\mathbb F_4\). Its six units
  map onto the three nonzero residues with kernel \(\{\pm1\}\).
  Exactly two associates reduce to 1, precisely those in
  \(\mathbb Z[\sqrt{-3}]\). Taking signs and conjugation gives A.
* For discriminant \(-24\) the two reduced positive forms are
  \(x^2+6y^2\) and \(2x^2+3y^2\). Indeed a reduced form has first
  coefficient at most \(\sqrt{24/3}<3\), and the discriminant and
  reduction inequalities give this list. The second form cannot
  represent \(n=1\bmod3\). Thus all ideals of norm n are principal
  by the form–ideal correspondence. Only the units \(\pm1\) occur.
  Conjugation pairs the ideals. In all cases a vanishing coordinate
  would force a square or a multiple of two or three.

At primes n all three fields in the appropriate row split, so
\(A=D=C=1\). Conversely a passing score is odd, making D odd.
Every prime divisor q is unramified. In the D field, inert prime
exponents must be even and the count \(2D\) equals the product of
\(e+1\) over split prime powers \(q^e\parallel n\). Hence there is
exactly one odd exponent, at a prime p with exponent \(1\bmod4\).
Then \(p\equiv n\bmod24\), since squares of integers coprime to six
are 1 modulo 24. This p splits in all three fields. Thus \(A,D,C\)
are all positive odd integers.

In each row the product of the three radicands is a square. Every
extra prime factor splits in at least one field. A positive even
exponent there makes the corresponding count at least three. An
exponent of p greater than one has the same effect. With \(k\ge1\)
any of these increases adds at least four to the minimum prime
score \(5+2k\), beyond the passing range.

## Checks

* Directly permuting 196,102 projective points on 44 reduced labels
  gave 19 negative signs for each matrix, exactly the 19 FLINT primes.
  The fixed points of J were also checked by counting square roots.
* A single product with caps 24,065 and 109,567 recovered all 341
  primes among 1,003 positive-class labels and all 1,310 primes among
  4,566 negative-class labels. Twenty-seven scores reached saturation.
  The [independent prime criteria](grid_proth_mix.py) agreed at the
  24 mixed progression labels inside this check.
* The endpoint computation used pairs of coefficients of B and 1.
  Replaying everything took about 0.36 CPU seconds on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_proth_mixearly.py
~~~
