# A small resultant for 21,235,644 candidate factors

A balanced tree computed the product of all **21,235,644 labels**
modulo \(R=5000000063\) and its derivative in **0.16 CPU seconds**
per multiplier after setup. The same calculation returned the oriented
product in the quadratic extension. The largest resultant used degrees
3,258 and 6,520. These values include composite labels. An explicit
collision below shows why reducing the raw operands to this field
loses the information needed for the prime-selecting gcd.

[Replay](grid_eisenstein_resultant.py) · [Original grid](grid_eisenstein_monomial.md) · [Extended wheel](grid_eisenstein_wheel.md)

## Full-grid results

Use all four positions for each pair of the 3,259 split primes at most
65,536, before any additional screening. Define
\[
 F(Y)=\prod_{\ell=1}^{m}(1+c_\ell Y),\qquad
 c_\ell=a_\ell^2/d_\ell,\qquad
 L(Z)=F(Z(Z+1)),\qquad m=21235644 .
\]
Here m counts labels. The exponent in the definition of Z belongs
to the respective construction. Every value in the table is modulo R.
The last column uses coordinates in the basis \(1,\omega\) with
\(\omega^2+\omega+1=0\).

| Grid | Z | L(Z) | L′(Z) | Oriented product |
|---|---:|---:|---:|---:|
| Original | 4,239,094,302 | 2,802,092,852 | 3,658,186,364 | (1,976,161,208, 1,713,660,032) |
| Extended | 2,999,091,742 | 3,024,511,576 | 2,528,670,279 | (3,393,626,736, 3,713,637,566) |

The first coefficients of F are 1, 4,447,573,657 and 2,012,298,551.
The coefficients of degrees m and \(m-1\) are **2,513,920,716** and
**4,139,495,929**. The replay computes the first 17 coefficients.
For both multipliers, direct enumeration of the grids on the first
2, 3, 8 and 17 split primes verified the products, orientations,
derivatives and coefficient formulas. The entire replay including the
wheel construction and collision control took 1.34 CPU seconds.

## Pair products

Put \(h=1+2\omega\), so \(h^2=-3\), and write each small split prime
as \(r=x_r^2+3y_r^2\) with positive coordinates. Define
\[
 \rho_r=x_r+y_rh,\qquad
 \theta_r=\bar\rho_r/\rho_r,\qquad
 t_r=\theta_r+\theta_r^{-1}=2(x_r^2-3y_r^2)/r .
\]
Since \(\rho_r=1\bmod2\), the four orientations
\(\gamma=\omega\rho_r^{(\epsilon)}\rho_s^{(\delta)}\), where each
parenthesized sign selects the original factor or its conjugate,
have \(\gamma=\omega\bmod2\). They give the four labels from the
[base-two test](grid_eisenstein_monomial.md#why-one-power-works).
A global minus sign on \(\gamma\) has no effect. This orientation
supplies the same cubic sign for every prime label. The eight-byte
locator uses a different sign convention.

For \(v=\theta_r^\epsilon\theta_s^\delta\), one has
\(\bar\gamma/\gamma=\omega v\). Introduce variables C and Z. Then
\[
 (C+Z\omega v)(C+Z\omega^2/v)=(C-Z)^2+c_\ell CZ,\qquad
 c_\ell=2+\omega v+\omega^2/v .
\]
For \(C=1+Z\), the first factor is precisely
\(\pi_\ell=1+Z a_\ell/\gamma_\ell\) with
\(a_\ell=\gamma_\ell+\bar\gamma_\ell\). Its norm is the candidate N.
Write D for the product of both factors over all labels. Thus
\(D(1+Z,Z)=L(Z)\).

For a subset S of the small primes take
\[
 P_S(X)=\prod_{r\in S}(X^2-t_r X+1),\qquad
 H_S(X)=\prod_{r\in S}
 (C^2+CZ\omega t_r X+Z^2\omega^2X^2).
\]
Writing \(H_S=f+g\omega\) gives
\(Q_S=H_S\bar H_S=f^2-fg+g^2\) in the base field.
For disjoint sets U and V, the product D restricted to pairs
crossing from U to V is
\[
 \operatorname{Res}(P_U,Q_V)=\prod_{\alpha:\ P_U(\alpha)=0}Q_V(\alpha).
\]
Indeed each root is one orientation of a left prime. The right-hand
quadratic factors of H multiply the two orientations of a right
prime. Conjugating the coefficients replaces \(\omega\) by
\(\omega^2\). The complete list of v values is closed under inversion,
so the second product gives exactly the conjugate factors needed.

Recursively bisect the split-prime list and use the cross resultant
once per internal node. This counts each unordered pair exactly once.
The oriented product uses the same tree to reduce f and g down to
each leaf of U. A remainder \(a+bX\) there contributes
\(a^2+t_rab+b^2\) after multiplying over both roots. Its norm agreed
with the scalar resultant at every node. With fast polynomial
arithmetic and multiplication cost \(\mathcal M(n)\) for degree n,
the balanced computation uses \(O(\mathcal M(n)\log^2 n)\) field
operations for n split primes.

## Derivative and coefficient projections

For one crossing let \(P=P_U,\ Q=Q_V\). Because the particular
resultants are nonzero, Q has a polynomial inverse modulo P.
The trace of W in the quotient by monic P of degree k is the
coefficient of degree \(k-1\) in \(WP'\bmod P\). This follows by
partial fractions of \(P'/P\). In particular define
\[
 S=XQ'/Q\bmod P,\qquad T=S+X^2Q''/Q-S^2\bmod P .
\]
The variable Z enters Q only through ZX. Summing the two traces over
all crossings therefore gives \(t=Z\partial_Z\log D\) and
\(u=(Z\partial_Z)^2\log D\) with C held fixed. Here logarithmic
derivatives mean quotients of polynomials. Homogeneity then gives
\[
 L'(Z)=L(Z)\left((2m-t)/(1+Z)+t/Z\right).
\]
At \(C=Z=1\), the individual quadratics give \(t=m\) and
\(u=2\sum_\ell 1/c_\ell\). Thus the two highest coefficients of F
are \(D(1,1)\) and \(uD(1,1)/2\).

For low degrees use \(b_{r,k}=\theta_r^k+\theta_r^{-k}\) with
\(b_{r,0}=2,\ b_{r,1}=t_r,\ b_{r,k+1}=t_rb_{r,k}-b_{r,k-1}\).
The angular sums satisfy
\[
 A_k=\sum_{\ell}v_\ell^k
 =\big((\sum_r b_{r,k})^2-\sum_r b_{r,k}^2\big)/2 .
\]
In particular \(A_0=m\) and \(A_{-k}=A_k\). Expanding
\((1+\omega v)^j(1+\omega^2/v)^j\) gives
\[
 \sum_\ell c_\ell^j=m\binom{2j}{j}+
 \sum_{k=1}^j\binom{2j}{j+k}(\omega^k+\omega^{-k})A_k .
\]
The parenthesized factor is 2 for k divisible by 3 and −1 otherwise.
Newton's identities now give the coefficients through any chosen
small degree below R.

## A collision at the actual readout modulus

Take \(B=13\), \(A=185910725\), \(U=3^{189}\),
\(K=A^2 f,\ Z=UK,\ E=A^2Z(Z+1)/3\). Compare
\(f=1\) and \(f=1+6R(R-1)=150000003750000023437\).
Both multipliers are odd, coprime to 3 and satisfy \(U>4K^2+1\),
so the [primality criterion](grid_eisenstein_wheel.md#construction-and-proof)
applies. This control permits any such extra multiplier without
requiring the full wheel's particular product of primes.

The four labels use r=7 and s=13. Both instances have
\(Z=3285012196\bmod R\), and their raw powers \(2^E\) equal
3,889,137,563 modulo R because the exponent difference is divisible
by \(R-1\). The projected factors, oriented products, resultants
and derivatives all agree. The first instance contains no primes.
The second contains exactly the prime at \((a,b)=(17,5)\).
The common gcd, individual cubic tests and FLINT all agreed.

The collision rules out recovering the prime marker from those raw
projections alone across this multiplier family. An algorithm that
also uses information about reduction modulo the large candidate
product or the exact fixed wheel requires separate analysis.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_resultant.py
~~~
