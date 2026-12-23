# Dense coset products at the second reverse Lucas step

Let \(p\ge p_0=332192807\) be an odd prime,
\(M=2^p-1\), and \(r=2^{(p+1)/2}\bmod M\). The first reverse
Lucas step gives \(\pm r\) for free. The next requires
\[
 x^2=2\pm r=r(r\pm1)\pmod M.
\]
For the product formulas below, the number of factors can grow with
\(p\). At the three [archived exponents](grid_census_orbit.md)
332211157, 332268407 and 337223773, **every product with constant
folded weights on doubling orbits fails for absolute weights up to
2,933,528**, even allowing arbitrary rotations by powers of two.
The proof works for prime or composite \(M\).

This extends the [short product analysis](grid_census_products.md)
in the direction of dense, structured products. The
[earlier coset bound](../../cofactor/reuse/transfer/reverse.md)
allows sums with bounded coefficients. Expanding these products into
such sums can produce exponentially large coefficients.

## Product model and numerical bounds

Allow arbitrary signed integer exponents in
\[
 x=\pm 2^t\prod_{a\in\mathbb F_p^\times}
          (1-2^a)^{u_a}(1+2^a)^{v_a}\pmod M.
\]
Every base is a unit because 2 has exact odd order \(p\) at each
prime divisor. This includes any free iterated square root of a
power of 2 obtained by dividing its exponent modulo \(p\).
Reduce plus factors using \(1+y=(1-y^2)/(1-y)\). Put
\[
 w_a=u_a+v_{a/2}-v_a,\quad c_a=w_a+w_{-a},\quad
 T=2t+\sum_a a w_a\bmod p,\qquad \epsilon=(-1)^{\sum_a w_a}.
\]
Since \((1-2^a)/(1-2^{-a})=-2^a\),
\[
 x^2=\epsilon 2^T\prod_{a\ne0}(1-2^a)^{c_a}\pmod M. \tag{1}
\]
Suppose \(c_a\) is constant on each coset of a subgroup \(H\)
containing \(-1\) with index \(d\). Denote its values by \(c_i\),
\(1\le i\le d\), and let \(S>0\) bound their root mean square
\((\sum_i c_i^2/d)^{1/2}\). The following are sufficient bounds
on \(d\) for **impossibility** at every \(p\ge p_0\).

| \(S\) | \(T=0\) after (1) | Every \(T\) |
|---:|---:|---:|
| 1 | 1248 | 28 |
| 2 | 624 | 20 |
| 4 | 312 | 14 |
| 8 | 156 | 10 |
| 16 | 78 | 7 |
| 32 | 39 | 5 |
| 100 | 12 | 2 |
| One nonzero \(c_i=\pm1\) | 1,497,900 | 88 |

For the last line use \(S=1/\sqrt d\). If all \(c_i\) have one
common value \(c\), use \(d=1\). A sharper calculation below gives
\(|c|\le5,867,057\) for \(T=0\) and \(|c|\le2,933,528\) for any \(T\).

For folded doubling orbits use \(H=\langle -1,2\rangle\). A plus
exponent with \(v_a+v_{-a}\) constant on each orbit cancels out
of \(c_a\) exactly, regardless of size. Such plus factors alone
only give signs and rotations after squaring. A minus exponent
assigned to one representative per pair contributes its full
weight to \(c_a\). Using the same weight on both representatives
contributes twice that value.

The [archived orbit count](grid_census_orbit.md#tests-on-actual-inputs)
is one for 1,288,688 of 2,329,806 exponents. Its maximum is
1,258,684, so the single-coset result at zero net rotation covers
every archived exponent. The bounds address the second step and
the specified multiplicative formulas. An arbitrary field expression
or a longer reverse trace requires a separate argument.

## Controlling products by a damped Fourier expansion

Write \(\zeta=\exp(2\pi i/p)\), \(K=\mathbb Q(\zeta)^H\).
Let \(F=P/Q\) be the lifted product on the right of (1), with
\(2^a\) replaced by \(\zeta^a\), omitting the sign and rotation.
Use the positive and negative parts of \(c_i\) to define the integral
products \(P,Q\). Both lie in \(K\) and are positive in all its
\(d\) real embeddings, by pairing \(a,-a\). The norm of a single
coset product is \(p\) since
\(\prod_{a\ne0}(1-\zeta^a)=p\).

Let \(L_j=\log_2|\rho_j(F)|\) for these embeddings. Its mean is
\(\mu=(\log_2 p)\sum_i c_i/d\). We claim
\[
 \left(\frac1d\sum_j(L_j-\mu)^2\right)^{1/2}
 \le S B(p),\quad
 B(p)=\sqrt p\big(\tfrac12\log_2 p+\log_2 e-1\big). \tag{2}
\]
Indeed, the vector \(L\) is the convolution of the weights
(up to index reversal) with the coset sums of
\(\log_2|1-\zeta^a|\). The nonconstant Fourier multipliers are
\(\sum_{a\ne0}\chi(a)\log_2|1-\zeta^a|\) for nontrivial characters
of the quotient. Each \(\chi\) is even. Bounding them by \(B(p)\)
proves (2) by Parseval.

For this bound first use natural logs and let \(\lambda=1-2/\sqrt p\).
Expand
\(\log|1-\lambda\zeta^a|=-\sum_{n\ge1}\lambda^n\cos(2\pi an/p)/n\).
For each \(n\) the character sum of the cosine is zero when \(p\mid n\)
and otherwise has absolute value \(\sqrt p\) by the elementary Gauss
sum identity. Indeed evenness equates the two exponential sums, and
squaring the absolute value and grouping pairs by their ratio gives
\(p-1-\sum_{a\ne0,1}\chi(a)=p\).
The damped multiplier is therefore bounded by
\(\sqrt p\log(\sqrt p/2)\).

The difference
\(\log|1-\lambda\zeta^a|-\log|1-\zeta^a|-\tfrac12\log\lambda\)
is nonnegative, since
\(|1-\lambda\zeta^a|^2=\lambda|1-\zeta^a|^2+(1-\lambda)^2\).
The constant vanishes in a nontrivial character sum. The total
nonnegative difference is exactly
\[
 \log\frac{1-\lambda^p}{p(1-\lambda)}
 -\frac{p-1}{2}\log\lambda
 \le-\log(2\sqrt p)+\frac{p-1}{\sqrt p-2}<\sqrt p .
\]
Here \(-\log(1-x)\le x/(1-x)\), and
\((p-1)/(\sqrt p-2)=\sqrt p+2+3/(\sqrt p-2)\).
Combining the two bounds and converting to bits gives (2).

## Lifting a freely rotated congruence

Set \(\delta=2\pm\sqrt2\) with either sign fixed. For an integer
\(k>0\) take \(s\equiv2Tk\bmod p\) and write \(y=s/2\),
\(s_+=\max(s,0),\ s_-=\max(-s,0)\). A successful trace would force
\[
 Z=\epsilon^k(\sqrt2)^{s_+}P^k
       -(\sqrt2)^{s_-}\delta^k Q^k
\]
to vanish under \(\zeta\mapsto2,\ \sqrt2\mapsto r\bmod M\).
This substitution is defined on \(\mathbb Z[\zeta,\sqrt2]\):
\(\Phi_p(2)=M\), \(r^2=2\), and the fields are disjoint. In fact
the automorphism with exponent \(1+4p\) on the \(8p\)-th roots
fixes \(\zeta\) and flips \(\sqrt2\). Under that flip the absolute
values of \(\delta\) change, while those of all other factors stay
fixed. Consequently \(Z\ne0\). Multiplying all conjugates in
\(K(\sqrt2)\) gives a nonzero integer norm divisible by \(M\).

The two real values of \(\log_2|\delta|\) have mean \(1/2\) and
mean absolute value \(\log_2(1+\sqrt2)<1.3\). At embedding \(j\)
and one such value \(a\), the log magnitude of \(Z\) is at most
\[
 1+s_-/2+k\log_2|\rho_j(Q)|+\max(y+kL_j,ka).
\]
Using \(2\max(u,v)=u+v+|u-v|\), summing the \(2d\) bounds and
dividing by \(d\) yields
\[
 2+|y|+k\big((\log_2 p)\sum_i|c_i|/d+1/2\big)
       +\operatorname{mean}_{j,a}|y+kL_j-ka|.
\]
The final mean is at most
\(\sqrt{y^2+(k S B(p))^2}+k(|\mu|+1.3)\) by centering and (2).
Both \(|\mu|\) and the first coefficient involving \(|c_i|\)
are at most \(S\log_2 p\). Thus
\[
 \log_2|\operatorname{Norm}Z|\le
 d\big[2+|y|+\sqrt{y^2+(k S B(p))^2}+k(2S\log_2p+1.8)\big]. \tag{3}
\]
A bound below \(p-1\) contradicts divisibility by \(M\).

## Explicit sufficient tests

Use the rational constants
\[
 w=\frac{73S}{5\cdot18226},\qquad
 C=\frac{56.62S+1.8}{p_0},\qquad R=1-\frac{1+2d}{p_0}.
\]
Then \(SB(p)\le pw\) and \(2S\log_2 p+1.8\le p C\).
The two ratios to \(p\) decrease on this range, and
\(\log_2 p_0<28.31,\ \log_2 e<1.443,\ \sqrt{p_0}>18226\).
For \(T=0\) take \(k=1,y=0\) in (3). It suffices that
\[
                   R>d(w+C).
\]

For arbitrary \(T\), use the lattice of \((k,y)=(k,Tk+np/2)\)
for integers \(k,n\). Its determinant is \(p/2\). Let
\(U=pR/(d(1+C/w))\) and assume \(R>0\). The symmetric open convex body
\[
                 |y|+\sqrt{y^2+(pw k)^2}<U
\]
has area \(4U^2/(3pw)\), by integrating
\(2U|y|<U^2-(pw k)^2\). It contains a nonzero lattice point by
Minkowski's theorem if
\[
                    R^2>\frac{3d^2(w+C)^2}{2w}.
\]
Such a point has \(k\ne0\) because \(U<p\), and its sign may be
chosen to give \(k>0\). Since \(pwk<U\), (3) is strictly below
\(2d+dU(1+C/w)\le p-1\). This proves the all-rotation test.
At \(S=1/\sqrt d\) the right sides of both tests increase with \(d\),
so it suffices to check each stated endpoint.

For \(d=1\) the variance vanishes. In (3) replace \(S B(p)\) by zero
and take \(S=|c|\). With \(K_0=56.62|c|+1.8\), the zero-rotation
test is \(K_0<p_0-3\). For arbitrary rotations use the diamond
\(2|y|+(p/p_0)K_0|k|<p-3\) of area
\((p-3)^2p_0/(pK_0)\). The same lattice argument works when
\(2p_0 K_0<(p_0-3)^2\), giving the stated constant-weight bounds.

## Checks

The [standard-library replay](grid_census_cosetroots.py) verifies
the cutoff arithmetic with rational bounds and recomputes the four
selected orbit counts directly. It checks both product transformations
on 3,564 signed weight vectors over coset partitions of index at most
six for 15 small prime exponents. It allows every rotation and both
signs of the reverse step. Matches occur eight times at \(p=5\),
14 at \(p=7\), six at \(p=13\) and zero in the other 12 cases.
For example, at \(p=5\), \((2^4(1-2^2))^2=10=2+r\bmod31\).
It also checks 571 nontrivial Fourier multipliers numerically at
\(p=127,193,257\). The analytic bound and the cutoff comparisons
are independent of the floating-point controls.
