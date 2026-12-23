# A short prime twist for every unit character

Let \(n<2^{332192839}\), let \(b\) be even with \(80\le b\le256\),
and set \(X=2^b\). Sample a prime \(p<X\) coprime to \(n\) with weight
\[
  (\log p)\,w(p/X),\qquad w(y)=y^{3/2}(1-y).
\]
For every nonprincipal character \(\eta\) of the units modulo \(n\),
including characters of higher order, assume GRH for its inducing
primitive Dirichlet character. Then
\[
 |\mathbb E\eta(p)| \le
 \frac{45}{\sqrt X}
 \left(\frac{0.70\cdot332192839+4}{3}+0.70b+1\right)
 < 2^{32-b/2}.
\]
The same bound holds for the integer sampling law below. The
[quadratic-only estimate](twist_bias.md) uses a different distribution
and weaker assumptions. Here the assumption is needed only for the
characters used in the estimate.

| Maximum bits | Upper bound rounded up | Power-of-two bound |
|---:|---:|---:|
| 80 | 0.003173 | \(2^{-8}\) |
| 96 | 0.00001240 | \(2^{-16}\) |
| 128 | \(1.891\cdot10^{-10}\) | \(2^{-32}\) |
| 256 | \(1.026\cdot10^{-29}\) | \(2^{-96}\) |

Multiplication by any independent random unit preserves this bound.
In particular, on the Proth block an independent fair choice between
\(p\) and \(3p\) balances the Jacobi sign exactly.

## A smoothed character sum

Write \(\chi\) for the primitive character, \(q\mid n\) for its
conductor and \(a\in\{0,1\}\) for its parity. We use the standard
functional equation and Hadamard factorization of primitive Dirichlet
\(L\)-functions. The completed function
\[
 C(s)=(q/\pi)^{(s+a)/2}\Gamma((s+a)/2)L(s,\chi)
\]
is entire of order one and satisfies
\(C(s)=\epsilon\overline{C(1-\overline s)}\) with \(|\epsilon|=1\).
All its zeros are \(\rho=1/2+i\gamma\) by the stated GRH. Let
\(D=C'/C\). Taking differences of logarithmic derivatives of the
Hadamard product gives
\[
  2\Re D(2)=D(2)-D(-1)
      =3\sum_\rho\frac1{9/4+\gamma^2}.
\]
This calculation allows complex characters and counts multiplicities.
At 2, \(|L'/L|\le\sum_{j\ge2}(\log j)/j^2<2\) by the integral test.
The logarithmic derivative of the gamma function at \(1\) or \(3/2\)
is below \(1<\log\pi\). Hence
\[
 \sum_\rho(9/4+\gamma^2)^{-1}\le Z,\qquad
 Z=(0.70\cdot332192839+4)/3.
\]

Let \(\alpha=3/2,\ \beta=5/2\) and
\(K(s)=X^s/((s+\alpha)(s+\beta))\).
With \(\Lambda\) the von Mangoldt function, Mellin inversion gives
\[
 \sum_{j<X}\Lambda(j)\chi(j)w(j/X)
 =\frac1{2\pi i}\int_{\Re s=2} K(s)F(s)\,ds,
 \qquad F=-L'/L.
\]
Indeed the two residues of \((X/j)^s/((s+\alpha)(s+\beta))\)
give the stated polynomial in \(\sqrt{j/X}\) for \(j<X\), and
zero at \(j=X\). For \(j>X\) close to the right. In the integral use
the Hadamard difference for the entire order-one function \(L\),
\[
 F(s)=F(2)-\sum_\lambda\left(\frac1{s-\lambda}-\frac1{2-\lambda}\right),
\]
where \(\lambda\) runs over the \(\rho\)'s and the trivial zeros
\(-a-2j,\ j\ge0\).

For clarity, this series may be integrated termwise. Up to a factor
depending only on \(X\), the absolute integral for a zero is at most
\[
 \int_{\mathbb R}\!
  \frac{|t|\,dt}{(1+t^2)|2-\lambda|\,|2+it-\lambda|}
 =O\!\left(\frac{\log(2+|\lambda|)}{1+|\lambda|^2}\right).
\]
For \(|t|<|2-\lambda|/2\) use \(|2+it-\lambda|\ge|2-\lambda|/2\).
For \(|t|>2|2-\lambda|\) use the bound \(|t|/2\). On the remaining
range integrate \((1+(t-\Im\lambda)^2)^{-1/2}\) over an interval
of length at most \(4|2-\lambda|\). The series of these bounds
converges by order one. Each resulting rational integrand times
\(X^s\) can be closed to the left.

The residues at the zeros contribute at most
\(\sqrt X\,Z+8\). Indeed
\(|(\rho+\alpha)(\rho+\beta)|\ge9/4+\gamma^2\), while at
\(-j\) the denominator has modulus at least \(1/4\), giving at most
\(4\sum_{j\ge0}X^{-j}\) for all trivial zeros. For each
\(v\in\{\alpha,\beta\}\) the sum of the absolute differences in
the Hadamard expansion at \(-v\) is at most
\[
 (2+v)\sum_\lambda\frac1{|v+\lambda||2-\lambda|}
 \le (2+v)(Z+7).
\]
Here \(|v+\rho|\ge|2-\rho|\). For trivial zeros bound each term of
\(\sum_{j\ge0}1/(|v-j|(2+j))\) by one through \(j=5\) and by
\(2/j^2\) afterwards. The constant term \(F(2)\) contributes at
most \(2(X^{-\alpha}-X^{-\beta})\). Thus the absolute smoothed sum
is bounded by
\[
 \sqrt X\,Z + 8 + X^{-3/2}(2+8(Z+7)).
\]

## Prime mass and discarded terms

Write \(\Psi(Y)=\sum_{j\le Y}\Lambda(j)\). For even \(Y\),
\[
 \Psi(Y)-\Psi(Y/2)\le\log\binom{Y}{Y/2}\le\Psi(Y).
\]
Each prime power contributes its prime's logarithm zero or one time
to the middle expression, and once if in \((Y/2,Y]\). The central
binomial coefficient lies between \(2^Y/(Y+1)\) and \(2^Y\).
Summing the upper bounds for the successive differences yields
\(\Psi(X/4)\le(X/2)\log 2\). The lower bound at \(7X/8\) then gives
\[
 \Psi(7X/8)-\Psi(X/4)\ge (3X/8)\log2-\log X.
\]
Since \(w\ge3/32\) on \([1/4,7/8]\), this bounds the full weighted
prime-power mass below after multiplication by \(3/32\).

Dropping prime powers of exponent at least two costs at most
\(\sqrt X\log X\), since each prime below \(\sqrt X\) costs at
most \(\log X\). Dropping primes dividing \(n\) costs at most
\(\log n\). On the retained primes \(\chi=\eta\).
Allow another \(3+0.70b\) for rounding the entire measure.
With \(U=0.70b,\ V=0.70\cdot332192839\), the remaining mass is at least
\[
 \frac3{32}\left(\frac{3\cdot0.69}8 X-U\right)
 -\sqrt X\,U-V-(3+U)\ \ge X/45.
\]
The absolute numerator is bounded by
\[
 \sqrt X\,(Z+U)+8+X^{-3/2}(2+8(Z+7))+V+(3+U)
 \le\sqrt X\,(Z+U+1).
\]
The [replay](twist_all.py) checks these inequalities with rational
arithmetic at every even bit size in the stated range.

## Integer sampling

Use \(I\) approximating \(X\log p\) from below within 2 and
\(J=\lfloor\sqrt{p^3/X}\rfloor\). Give \(p\) the integer weight
\[
 A_p=\left\lfloor IJ(X-p)/X^2\right\rfloor.
\]
Then \(0\le(\log p)w(p/X)-A_p/X\le(3+0.70b)/X\).
This bounds the total absolute error in either character sum or mass
by \(3+0.70b\). Since \(w(y)\le y(1-y)\le1/4\), one can propose
uniform odd integers below \(X\), retain only proven primes coprime
to \(n\), then accept with probability \(A_p/(bX/4)\).
The integer weight of 2 is zero. All proposals and acceptance draws
are independent. A nonunit prime gives a direct factor when \(p<n\).

To obtain \(I\), set \(e=\lfloor\log_2 p\rfloor\), so
\(\log p=e\log 2+2\operatorname{atanh}((p-2^e)/(p+2^e))\) and
\(\log 2=2\operatorname{atanh}(1/3)\).
For either argument \(0\le u\le1/3\), take \(b\) terms of
\(2\sum_{j\ge0}u^{2j+1}/(2j+1)\). The tail is below \(9^{-b}\).
Keep powers scaled by \(X^2\), rounding down at initialization and
after multiplication by \(u^2\). Each scaled power has error below
\(9/8\) by the geometric series. Rounding down the divisions by
\(2j+1\) as well adds a total error below \(5b/X^2\) per series.
Thus the error before scaling by \(X\) and flooring is below
\(b(9^{-b}+5b/X^2)<1/X\) for \(b\ge10\).

The replay checks integer rounding at seven values per target bit size
and at all 564 primes below 4096. On the unit groups modulo
5, 9, 15, 35 and 45 it compares direct and grouped transforms for all
66 characters, including 50 nonreal ones, and checks Parseval.

    rtk proxy nice -n 19 python3 -B twist_all.py
