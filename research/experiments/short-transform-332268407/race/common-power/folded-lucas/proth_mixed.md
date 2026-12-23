# Combining bit predictions with exact residue symbols

In the [Proth twist test](proth_twist.md), a prime input gives the
predictor \(z=t^{2^\ell}\bmod p\), with \(t\) a uniform unit. The
desired sign is \(\chi(t)\), the Legendre symbol. A prediction engine
can combine classifiers on all the bits of \(z\) with **exact Legendre
symbols of polynomials in \(z\)**. In the ranges below its prime
accuracy is still at most \(1/2+2^{-240}\). The result holds at each
depth from one to the specified maximum.

| Maximum depth \(\ell\) | Classifier degree | Thresholds | Legendre queries |
|---:|---:|---:|---:|
| 100,000 | 7 | 1,024 | 1,024 |
| 64 | 9 | 256 | 1,024 |
| 64 | 6 | 320 | 100,000 |
| 64 | 3 | 1,024 | 1,000,000 |

The decisions can be adaptive. Each threshold uses real coefficients,
each Legendre query gets all three outcomes for a polynomial of degree
at most \(2^{1000000}\) over the field. A straight-line field calculation
from \(z\) with additions, constants and up to one million
multiplications fits that degree. The engine can use arbitrary
advice independent of the fresh draw, including its previous training.
The answers to those decisions are its only access to the input.
[Replay](proth_mixed.py)

## A complete sum for the Proth sign

Put \(W=2^\ell\). Choose a multiplicative character \(\xi\) of order
\(2W\) on the prime field since \(2W\mid p-1\). Write \(\chi=\xi^W\)
and extend characters by zero at zero. On a generator the geometric
sum gives
\[
 G(z)=\sum_{t^W=z,\ t\ne0}\chi(t)
     =\sum_{1\le a<2W,\ a\ {\rm odd}}\xi^a(z).
\]
In particular \(|G|\le W\). One regular leaf of the decision tree
uses tests \(\chi(P_i(z))=b_i\). For \(v\in\{0,1,-1\}\) the indicator
of outcome zero is \(1-v^2\), and of either sign \(b\) is
\((v^2+bv)/2\). Remove constant queries first. Thus an expansion term
multiplies \(G(z)\) by \(\chi(P(z))\), where \(P\) is a product of
nonzero query polynomials, each used zero, one or two times.
The sum of coefficient absolute values over all three branches of a
query is at most four. This accounts also for the exceptional zeros.

Use \(h=d+1\) blocks for bit degree \(d\), with \(r=2^h\) corners.
In the final off-diagonal step of the [block argument](root_cube.md)
one needs correlations of \(G\chi(P)\) at \(r\) distinct translates.
Expand \(G\), at cost \(W^r\). Each product is \(\xi(A(x))\) for
\[
 A(x)=\prod_{\nu=1}^r (x+a_\nu)^{e_\nu}P(x+a_\nu)^W,
 \qquad e_\nu\text{ odd}.
\]
The multiplicity at \(-a_1\) is odd even when many probe factors
vanish there. Let \(D=2^{1000000}\) and \(U\) be the query cap.
There are at most \(M=r(1+2UD)\) distinct geometric roots.

Allow an additive phase of any frequency multiplying \(\xi(A)\).
Square the absolute sum and group by differences \(j\).
At most \(M\) shifts have \(A(-a_1+j)=0\), each costing at most \(p\).
For all others the polynomial \(A(x+j)A(x)^{2W-1}\) still has odd
multiplicity at \(-a_1\). It cannot be a \(2W\)-th power and has
at most \(2M\) distinct roots. The multiplicative Weil bound limits
the inner sum to \(2M\sqrt p\). The additive phase is constant at
each difference. Thus the original complete sum has magnitude at most
\(\sqrt{3M}\,p^{3/4}\), uniformly in the additive frequency.

## Digit accounting

Use the complete product grid \(0,\ldots,p-2\) with
\(p=1+k2^m,\ m=332192752\). Zero has signal zero and the omitted
label \(p-1\) has weight at most \(W/(p-1)\). A digit ending below
position \(e\le m\) is an interval test after the affine transformation
\(y=(x+1)(p-1)/2^e\bmod p\), since
\(\lfloor 2^e y/p\rfloor=x\bmod 2^e\) on the grid. When completing
to the whole field we exclude \(x=p-1\) by one extra mask of Fourier
absolute sum at most two. All corners produced by the digit masks
then lie within the grid.

Set
\[
 s=\left\lfloor\frac{m/4-31h-30-500000}{r}\right\rfloor-\ell,
 \qquad b_i=(s+\ell)2^i .
\]
Use successive disjoint \(b_i\)-bit blocks below \(m\), without guards.
Each threshold phase factors into functions missing at least one
block. Apply the [successive Cauchy bounds](root_cube.md) with
\(F=G\chi(P)\). The diagonal term at step \(i\) is at most
\(W^{2^i}2^{-b_i}=2^{-s2^i}\). Grouping pairs by digit differences
and using the complete sum above, the last off-diagonal average is
at most
\[
  2^{30h+1}W^r\sqrt{3M}\,\frac{p^{3/4}}{p-1}\le 2^{-sr}.
\]
Indeed \(U<2^{20}\) gives \(3M<2^{h+1000024}\), and \(p-1\ge2^m\).
The same backwards induction gives \(2^{1-s}\) per product.

There are fewer than \(2^{29}-1\) input bits. The real-threshold
argument with \(29d\) in place of \(39d\) charges at most
\(2^{29d+12}\) per decision, including its branches. With threshold
cap \(T\) the total exponent is \(L=(29d+12)T+2U\). This applies to
interleaved decisions by induction on the remaining budgets.
The correlation is bounded by \(2^{L+1-s}+W/(p-1)\).
The integer checks give \(s-L\ge244\). By the [paired identity](proth_twist.md)
the fair-twist mean score on primes is the square of this correlation.

Four small primes supplied 1,112 digit checks and 763 character
entries. With a Legendre probe deliberately vanishing at the shifted
roots, the replay compared 1,632 squared absolute sums with direct
difference sums. It also checked the regular-shift bounds numerically.

    rtk proxy nice -n 19 python3 -B proth_mixed.py
