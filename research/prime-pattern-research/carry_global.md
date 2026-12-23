# A global size obstruction for two carries · 2026-12-16

Let \(d\ge4\) be a power of two, \(\zeta\) a primitive \(2d\)-th root,
\(K=\mathbb Q(\zeta)\), \(x>0\), and \(t=v_2(x)\ge4\).
Consider the case

\[
 H^2=x\zeta^{-1}+\epsilon\zeta^k(1-x\zeta^{-1}),\qquad
 \epsilon=\pm1,\quad 2\le k<d,\quad k\ \text{even}.
\]

This corresponds to \(H^2-1=(x-\zeta)S\) with
\(S=\zeta^{-1}(1-\epsilon\zeta^k)\). If an integral \(H\) exists, then

\[
 \epsilon=-1,\quad k=d-2,\qquad x>Q(Q-2),\quad Q=2^{2t-3}.
\]

In particular this case supplies **zero** exclusions on either target
interval \(x=2^s r,\ 0<r<2^s\), with \(s=40\) or \(81120\).
Here \(x<2^{2t}<Q(Q-2)\). The size obstruction alone suffices.

## Proof by divisibility and archimedean size

The root of unity \(\epsilon\zeta^k\) is a square in \(K\).
Dividing the equation by it gives

\[
 Y^2=1+xA,\qquad A=\zeta^{-1}(\epsilon\zeta^{-k}-1).
\]

Let \(\sigma\) take \(\zeta\) to \(-\zeta\). Then \(\sigma A=-A\).
Split \(Y=T+W\) into even and odd powers in the integral power basis.
Thus \(T^2+W^2=1\) and \(2TW=xA\ne0\).

Normalize the valuation at the unique dyadic prime by \(v(2)=1\).
Uniqueness follows from Eisenstein after translating \(X^d+1\) by 1.
The factors \(Y-1,Y+1\) differ by 2 and their product has valuation
at least \(t\). Consequently \(Y\equiv\delta\bmod 2^{t-1}\) for
some \(\delta=\pm1\). This is divisibility in the full integer ring
since the dyadic prime is unique. Taking even and odd coefficients
preserves it, so \(T\equiv\delta,\ W\equiv0\bmod 2^{t-1}\).
Now \(v(T+\delta)=1\) and \((T-\delta)(T+\delta)=-W^2\).
Hence \(T-\delta\) is a nonzero multiple of \(Q\).
Some complex embedding has \(|T-\delta|\ge Q\), by taking the
absolute norm of the nonzero algebraic integer \((T-\delta)/Q\).

However \((2T^2-1)^2=1-x^2 A^2\), and \(|A|\le2\) at every embedding.
Thus \(2|T|^2\le1+\sqrt{1+4x^2}<2(x+1)\).
Combining \(|T|\ge Q-1\) at the indicated embedding with this
strict bound gives \(x>Q(Q-2)\).

## A second restriction valid even for very large bases

Put \(U=T+iW\), so \(U\sigma U=1\) since \(\sigma i=i\).
All conjugates of the unit \(\eta=U/\overline U\) have modulus 1,
so it is a root of unity by Kronecker's theorem. All roots of unity
of \(K\) are powers of \(\zeta\). Indeed an odd prime order would
ramify away from 2, and a primitive \(4d\)-th root has degree \(2d\).
It follows that \(\sigma\eta=\pm\eta\). But \(\sigma\eta=\eta^{-1}\),
so \(\eta^2=\pm1\). Since \(\sigma\) fixes all fourth roots, this forces
\(\eta=\pm1\). Then \(U^2-U^{-2}=2ixA\) is real.
Writing \(\rho=\epsilon\zeta^{-k}\), the relation \(A+\overline A=0\)
reduces to \((\rho-1)(1-\zeta^2/\rho)=0\). The stated range excludes
\(\rho=1\) and leaves only \(\epsilon=-1,\ k=d-2\).

## Counterexample to removing the size restriction

For \(d=4,\ \epsilon=-1,\ k=2\), take \(a=577,\ b=408\).
Here \(a^2-2b^2=1,\ x=2ab=470832,\ v_2(x)=4\).
Since \((\zeta-\zeta^{-1})^2=-2\), the element
\(H=\zeta^{-1}(a+b(\zeta-\zeta^{-1}))\) satisfies the equation.
It yields both proper factors of \(x^4+1\) by direct substitution.
This is an algebraic counterexample outside the target intervals.

```python
from math import gcd
a, b = 577, 408
x = 2 * a * b
n = x**4 + 1
h = b * (1 + x*x) - a * x**3
assert (h*h - 1) % n == 0 and x % 32 == 16
assert gcd(h - 1, n) == 221140097953
assert gcd(h + 1, n) == 222226778209
```
