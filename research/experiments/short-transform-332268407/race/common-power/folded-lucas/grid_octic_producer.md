# Cost of producing the octic grid witness

The [elliptic certificate](grid_octic_point.md) checks a supplied
residue in 221,461,884 products. Two obstacles arise when using that
certificate to discover a prime in the [octic grid](grid_octic.md).

* The exact CM multiplication map for a generator of the full group
  needs at least **664,385,613 products** through the terminal doubling
  in the division-free projective model below. Even if an individual
  seed has no odd component, its mandatory power of two alone gives
  **332,192,596** products. Direct Euler powering takes at most
  332,192,827 squarings, with multiplications by seven counted as linear.
* A common algebraic formula for the last square root in either test
  cannot hold in the octic number field. A resultant gives an explicit
  height bound even for a formula that works at only one prime label.

These bounds concern specific formulas and arithmetic models. They
leave open algorithms exploiting a particular input numerically,
different point constructions and other primality proofs.
[Replay and scaled checks](grid_octic_producer.py)

## Which CM multipliers can work?

Use the notation of the [point construction](grid_octic_point.md):
\[
  t=2^r v,\quad X=1-4t^3+5t^4,\quad Y=t^2(t-2)^2,\quad
  N=F(t)=X^2+3Y^2,\quad
  \pi=X+Y(1+2\omega),\qquad \omega^2+\omega+1=0.
\]
Write \(\mathcal O=\mathbf Z[\omega]\), \(a=2r+2\), \(G=2^h\) and
\(\theta=(\pi-1)/2^a\). For the full grid,
\(r=41,524,074,\ h=55,365,472\). Assume \(N\) prime. On
\(E:y^2=x^3+1\), the group \(\mathcal H=\ker(\pi-1)\) consists of
the points on which Frobenius acts by the specified sign. Its size is
\[
  M=\operatorname{Norm}(\pi-1)=N+1-2X=(X-1)^2+3Y^2.
\]
Here \(\pi-1\) is separable since its differential is \(-1\).
Its kernel has 2-primary part \(E[2^a]\). Every seed \(Q\) passing
the point construction's two character checks lies in
\(\mathcal H\setminus 2\mathcal H\) and has exact 2-primary order \(2^a\).

Suppose a multiplier \(\alpha\in\mathcal O\) makes \(\alpha Q\)
have order \(G\). Two is inert, so the odd part of \(\alpha\) is
invertible on \(E[2^a]\). This forces
\[
              \alpha=2^{a-h}\beta,\qquad 2\nmid\beta,
              \qquad a-h=27,682,678
\]
and \(\beta\) must annihilate the odd part of \(Q\). In particular,
an integral polynomial in \(t\) with small Eisenstein coefficients
cannot supply \(\alpha\). Its constant term would need this exact
valuation since all its other terms are multiples of \(2^r\).
This argument applies even to a single favorable character-selected seed.

If \(\alpha\) works for every \(Q\in\mathcal H\setminus 2\mathcal H\),
then \(G\alpha\) kills the entire group. Indeed, every element of
\(2\mathcal H\) is a difference of two points outside it. The Eisenstein
gcd of \(G\alpha\) and \(\pi-1\) also kills the entire group by Bézout's
identity. Its degree is at least \(M\), and since it divides \(\pi-1\)
its degree is at most \(M\). Thus it is associate to \(\pi-1\), giving
\[
  \frac{\pi-1}{G}\mid\alpha,\qquad
  \operatorname{Norm}(\alpha)\ge M/G^2 .
\]
The same conclusion holds for one seed generating \(\mathcal H\) as
an \(\mathcal O\)-module. If \(\alpha=u+w\omega\), then
\(u^2-uw+w^2\le3\max(|u|,|w|)^2\), hence at least one coefficient has
magnitude \(\ge\sqrt{M/3}/G\).

## Arithmetic lower bound for the projective map

Consider straight-line arithmetic with arbitrary input pair \(U,V\),
free field constants and linear combinations, and \(b\) products
including squares. Require the polynomial outputs \(P,Q\) to induce
the desired rational map on the projective line as a formal identity.
The intermediate polynomials may be inhomogeneous and the outputs may
have a common factor. If the rational map has degree \(d>0\), then
\[
                              2^b\ge d^2.
\]

To see this, write the reduced map as coprime homogeneous forms
\(A:B\) of degree \(d\). Necessarily \(P=KA,\ Q=KB\) with polynomial
\(K\ne0\), say of degree \(c\). The affine map \((U,V)\mapsto(P,Q)\)
has generic fiber of length \(d(d+c)\), counting multiplicities.
Indeed with \(x=U/V,\ z=V\), the ratio \(P/Q=A(x,1)/B(x,1)\)
has degree \(d\) in \(x\), and
\(Q=z^d K(xz,z)B(x,1)\) has degree \(d+c\) in \(z\) over the field
of rational functions in \(x\). The tower through \(k(x,Q)\) gives
\[
       [k(x,z):k(P/Q,Q)]=(d+c)d .
\]
This argument also counts inseparable degrees. Introduce one coordinate
for each product gate, whose defining equation has degree at most two.
Fixing the two affine output values adds two linear equations. For a
generic target the solutions are isolated, and the affine Bézout bound
on the sum of their multiplicities is \(2^b\). This proves the inequality.

For any nonzero CM endomorphism \(\gamma\), its induced abscissa
map has degree \(\operatorname{Norm}(\gamma)\), by composing with
the degree-two abscissa projection on each side. The shifted coordinate
has the same degree. In particular the four-product doubling kernel
attains the bound for \(d=4\), and its \(j\)-fold iteration attains it
for \(d=4^j\).

The fused map from \(Q\) through the terminal point is induced by
\(\gamma=[G/2]\alpha=2^{a-1}\beta\). Rotation by a unit has no effect
on its degree. Even if \(\beta\) were a unit, the lower bound is
\(4(a-1)=332,192,596\) products. For a multiplier that works uniformly,
the degree is at least \(M/4\). Since
\[
  M>t^8>2^{332192808},\qquad N<32t^8<2^{332192829},
\]
the projective producer alone needs at least 442,923,729 products,
and the fused map needs at least 664,385,613. For comparison,
binary powering by \((N-1)/2\) uses at most 332,192,827 squarings.

For an **affine** variable input with divisions allowed, a separate
bound is \(2^b\ge d\), counting each division as one operation.
Keeping all quantities over a common denominator at most doubles
the largest degree per multiplication or division. The uniform
producer then needs at least 221,461,865 operations, or at least
442,923,749 including the existing four-product verifier.
The stronger projective argument requires division-free variable
pair arithmetic. Neither bound forces a program evaluated only on a
fixed numerical seed to implement the corresponding rational map.

## Reusing one square-root formula

The shifted coordinate one step before the final elliptic doubling
satisfies \(w^2=3\bmod N\) at a passing prime, since the numerator
of the next step is \((U^2-3V^2)^2\) and its denominator is a unit.
In the Euler test the corresponding residue
\(7^{(N-1)/4}\) squares to \(-1\bmod N\).

Let \(K=\mathbf Q[T]/F(T)\). The polynomial is irreducible and
has eight simple roots modulo 103, namely
\(30,50,52,58,67,79,97,99\). Hensel lifting one of them embeds
\(K\) in \(\mathbf Q_{103}\). Both \(3\) and \(-1\) are nonsquares
modulo 103 and therefore have no square root in \(K\). Thus a shared
algebraic identity in \(K\) supplying either penultimate residue is
impossible. This also rules out a witness in \(K\) whose entire
elliptic chain succeeds as a field identity.

For an actual passing label, suppose \(A(t)/B(t)\) gives one of those
roots, where \(A,B\in\mathbf Z[T]\) have degree at most \(d\), all
coefficient magnitudes \(<2^b\), and \(B(t)\) is a unit modulo \(N\).
Write \(c=3\) or \(-1\). The integer
\[
       J=\operatorname{Res}(F,A^2-cB^2)
\]
is a multiple of \(N\) because both polynomials vanish at \(t\bmod N\).
It is nonzero since any shared algebraic root would require either
a square root of \(c\) in \(K\) or \(F\mid B\). The latter would make
\(B(t)\) a multiple of \(N\), by primitivity of \(F\).

Every complex root \(z\) of \(F\) has \(|z|<4\), by comparing the
leading term with all lower terms for \(|z|\ge4\). Thus
\(|A(z)|,|B(z)|<2^{b+1}4^d\). Taking the product over the eight roots
gives
\[
   N\le |J| < 28^{2d}(16\cdot 2^{2b}4^{2d})^8
                   \le 2^{32+16b+42d}.
\]
In particular a degree-at-most-seven ratio needs
at least **20,762,031 coefficient bits**. This bound applies even if
the coefficients vary between labels.

The same obstruction covers the available power shifts
\(S=2^{r/3}\), \(2^r=S^3\), \(G=2^{40}S^4\). Use \(F(vS^3)\) in
place of \(F(T)\). Each of its roots generates an extension of its
embedded copy of \(K\) of degree one or three. Indeed \(K\) contains
\(\sqrt{-3}=-X/Y\) and thus the cube roots of unity, so adjoining
a cube root of \(T/v\) gives an odd-degree extension. Neither
square root of interest can appear. For each irreducible
factor of \(F(vS^3)\) vanishing at the chosen label modulo \(N\),
the denominator must be nonzero at its algebraic roots. Choose such
a primitive integral factor \(f\), which exists by Gauss's lemma since
the constant term of \(F(vS^3)\) is one. Then
\[
   N\mid\operatorname{Res}(f,A^2-cB^2)\ne0 .
\]
The degree of \(f\) is at most 24, its leading coefficient has
magnitude at most \(28v^8<2^{237}\), and every root has magnitude
less than \((4/v)^{1/3}<1/2\). Hence the same calculation gives
\[
                         N<2^{474d+96+48b}.
\]
Even allowing degree 700,000 and 1,024-bit coefficients in \(S\)
falls below the grid's lower bound on \(N\). These are degree and
height restrictions on the penultimate formula. Iterated modular
operations can exceed them, and agreement after reduction at isolated
labels does not require an identity over the number field.

## Scaled checks

The replay rechecked all 595 scaled inputs against FLINT and recovered
the seven prime witnesses. For each, write \(Q_o=[2^a]Q\).
The odd scalar \(m=M/(2^{2a}v^2)\) kills \(Q_o\), since
\(\theta=v^2 C\) for \(C\in\mathcal O\) and \(m=v^2 C\bar C\).
The replay extracts the part \(L\) of the order of \(Q_o\) supported
on primes at most one million. For each such prime dividing \(m\),
it projects to that primary component and checks its exact order by
successive prime multiplications. Multiplication by the entire smooth
part of \(m\) leaves a nonzero point in all seven cases. Thus
\(\operatorname{ord}(Q_o)\ge L(10^6+1)\). Since \(\beta\) kills
\(Q_o\), so does \(\bar\beta\beta\), giving a lower bound on its norm.

| \(r\) | \(v\) | Seed \(x\) | \(L\) | Fused projective products, minimum | Euler squares |
|---:|---:|---:|---:|---:|---:|
| 42 | 11 | 19 | 48,349,073,977,743 | 471 | 367 |
| 78 | 53 | 21 | 1,316,103,579 | 729 | 673 |
| 84 | 403 | 3 | 9,430,976,657,653,413,343 | 842 | 745 |
| 96 | 11 | 4 | 247,135,819,953 | 888 | 799 |
| 102 | 739 | 3 | 806,620,717 | 920 | 896 |
| 108 | 1271 | 4 | 282,148,078,737 | 984 | 950 |
| 114 | 25 | 3 | 514,375 | 994 | 952 |

The replay also exhibited a 16-point affine fiber of one doubling
modulo 97. It verified 28 nonzero resultants divisible by the respective
prime by expanding the two computed square roots in both integer bases
\(t\) and \(S\). The scaled replay took 3.61 CPU seconds on one thread.
The full-size bounds used integer inequalities only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_producer.py
~~~
