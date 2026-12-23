# Moving the selector to an earlier checkpoint

On the [75-million wheel](grid_eisenstein_wheel.md), all **626,899**
checkpoints immediately preceding the final power give a selecting
gcd of 1 for every subset. This includes subsets with prime labels.
There is also a degree bound on polynomial replacements, including
some that use the coordinates and the large multiplier Z. Neither
argument gives a general lower bound on computing the
[27-bit probe](grid_eisenstein_probe.md).

[Replay](grid_eisenstein_early.py) · [Base-two proof](grid_eisenstein_monomial.md)

## The interval of empty gcds

Use \(m=70490349,\ U=3^m,\ K=A^2 F,\ Z=UK\) and
\(N=1+Z(Z+1)c\), where \(c=a^2/d\) and \(0<c<4\). Put
\[
 H=A^2 K(Z+1),\qquad X_s=2^{H3^s}\bmod L .
\]
Here L is any subset product. The common-power test takes
\(s=m-1=70490348\) and returns the product G of the prime labels as
\(\gcd(L,\Phi_3(X_s))\), with \(\Phi_3(X)=X^2+X+1\).

For an integer \(g\ge0\) write \(V=3^{m-g}\) and \(W=3^gK\), so
\(Z=VW\). If \(V>4W^2+1\), a prime \(r\equiv1\bmod V\) dividing
any label must be the entire label. To see this, assume a proper
factorization
\[
 N=(1+Vu)(1+Vv),\qquad u,v\ge1 .
\]
The complement has this form because \(N\equiv1\bmod V\). With
\(s_0=Wc,\ R=W^2c\) both integral,
\(u+v+Vuv=s_0+VR\). Since \(s_0<V\) we have \(uv\le R\). Then
\(u+v\le uv+1\le R+1<V\), so \(u+v=s_0,\ uv=R\). This contradicts
\(s_0^2-4R=W^2c(c-4)<0\).

For \(g=626899\), interval arithmetic gives
\[
 \log_2(V/(4W^2))=1.6418531692\ldots .
\]
Increasing g by one subtracts \(3\log_2 3\), leaving
\(-3.1130343329\ldots\). This is the largest g certified by the
uniform inequality. The argument for a single coordinate needs only
\(V>W^2c+1\). The position \((a,b,d)=(1,74633,4177563517)\) from
the pair \(63841,65437\) allows seven more stages. Eight more are
impossible for this inequality since \(c>1/B^2\) and \(B=65536\).

Let \(s\) range from \(m-1-g=69863449\) through \(m-1\), and
write \(t=m-1-s\). The order of \(X_s\) at every prime label p is
exactly \(3^{t+1}\). This follows since \(X_{m-1}\) is a primitive
cube root and \(X_s^{3^t}=X_{m-1}\). Every prime divisor r of a
composite label has \(v_3(r-1)<m-g\) by the preceding argument.
The order of \(X_s\) there is prime to 3 because \(s\ge m-g-1\).
This also holds modulo any power of r since \(r\ne3\).

For all positive integers j and \(\ell\) it follows that
\[
 \gcd\!\left(L,\Phi_{3^\ell}(X_s^j)\right)=
 \begin{cases}
 G &\ell+v_3(j)=t+1,\\
 1 &\text{otherwise}.
 \end{cases}
\]
Indeed the roots have order exactly \(3^\ell\) in each residue field.
A prime label divides no other label. The successful cases all use
\(X_s^{j3^{\ell-1}}\), whose exponent contains \(3^t\). In particular
\(\gcd(L,\Phi_3(X_s))=1\) for \(t>0\). Since \(X_{s+1}=X_s^3\bmod L\),
the gcd of \(X_s-1\) with L is constant from stage 69,863,449 through
70,490,348. It increases by a factor of G at the next stage.

## Polynomial tests with small coefficients

Let \(\omega^2+\omega+1=0\) and \(D=3^t\). At a prime label p
choose the embedding of the Eisenstein integers modulo p sending
\(\omega\) to \(x^D\), where \(x=X_s\bmod p\). For any polynomial
\(P\in\mathbb Z[\omega][T]\) take
\[
 R(T)=P(T)\bmod(T^D-\omega)=\sum_{i=0}^{D-1}r_i T^i .
\]
If \(P(x)=0\bmod p\) and \(R\ne0\), then
\[
 p\ \le\ \left(\sum_i\operatorname{Norm}(r_i)\right)^D .
\]
Indeed \(T^D-\omega\) is irreducible over \(\mathbb Q(\omega)\).
Each root has exact order \(3^{t+1}\) and generates an extension of
degree \(2D/2=D\). Thus the resultant with R is a nonzero Eisenstein
integer. It maps to zero at p, so p divides its positive integer norm.
That norm is the product of \(|R(\xi)|^2\) over all D roots of
\(T^D-\omega\). Their mean is \(\sum_i|r_i|^2\) by orthogonality
of the D-th roots of unity. The arithmetic-geometric mean inequality
gives the claim.

Reduction only rotates and adds coefficients, so their sum of
absolute values cannot increase. Since \(p>2^{332192806}\), the
following bounds on that sum force every successful test to have
zero remainder.

| Earlier steps t | D | Sufficient bound on coefficient sum |
|---:|---:|---:|
| 12 | 531,441 | \(2^{312}\) |
| 13 | 1,594,323 | \(2^{104}\) |
| 14 | 4,782,969 | \(2^{34}\) |
| 15 | 14,348,907 | \(2^{11}\) |
| 16 | 43,046,721 | \(2^3\) |
| 17 | 129,140,163 | \(2\) |

The squared-norm bound also works for all D remainder coefficients
of magnitude at most \(2^{93}\) when \(t=13\). At \(t=16,17\)
it permits sums of squared magnitudes of 210 and 5 respectively.
A nonzero polynomial with zero remainder has degree at least D.
For rational coefficients the conjugate factor is also required,
giving degree at least \(2D\). For example, at \(t=13\) the degree D
requires at least 21 multiplication layers in a polynomial circuit
starting from x and constants, since each layer at most doubles the
degree. Thirteen ordinary cubings use 26 products.

### Including the candidate coordinates

Choose the sign of b with \(a+b=0\bmod4\) and write
\(h=1+2\omega,\ \gamma=(a+bh)/2,\ \kappa=1+2Z\).
The [oriented test](grid_eisenstein_monomial.md#why-one-power-works)
gives the embedding above with
\[
 h=-a\kappa/b,\qquad Z=-\gamma/a,\qquad
 \kappa=-bh/a\pmod p .
\]
Thus the large coefficients Z and \(\kappa\) can have small lifts.
For example consider up to \(2^{19}\) terms
\[
 \epsilon Z^i\kappa^j(b/a)^k T^e,\qquad
 i+j+k\le5 ,
\]
with \(\epsilon\) an Eisenstein unit and arbitrary nonnegative e.
After substitution and multiplication by \(a^5\), each coefficient
has magnitude below \(2^{85}\) since \(|\gamma|=\sqrt d<B\) and
\(a,|b|,|bh|<2B\). Their sum is below \(2^{104}\), so the
13-step bound applies separately at each coordinate. Products of
several consecutive checkpoints also become powers of the earliest
one by the cubing identity.

This argument constrains a polynomial after clearing invertible
denominators and simplifying its coefficients. A symbolic identity
can reduce the entire polynomial to zero. Larger coefficient norms,
branching algorithms or information acquired outside these checkpoints
require separate arguments.

## Reduced experiments

The replay uses \(A=185910725\) and all four positions of the
pair \(7,13\). It computes every checkpoint by cubing from \(2^H\),
compares the final value with independent direct powering, and checks
the selected labels against FLINT.

| m | F | Earlier stages forced empty | Constant gcd of \(L,X_s-1\) | Prime positions by a |
|---:|---:|---:|---:|---|
| 176 | 4,819 | 29 | 236,411,797 | 1 and 11 |
| 176 | 278,677,951 | 23 | 101,617 | None |
| 282 | 1 | 70 | 1,171 | 11 |

In the first grid \(\gcd(L,\Phi_3(X_s))\) was 307 at stage 0 and
24,841 at stage 2. It was 1 at every stage from 146 through 174,
then returned the two primes at stage 175. The selected product
first differed from 1 modulo \(79^2\) **within this final interval**
at stage 175. The replay also tested the general order formula at
the start of each interval for \(j=1,2,3,9,10\) and all relevant
\(\ell\). At the three prime positions it checked integer and
Eisenstein resultants and the coordinate substitution one, two
and three steps before the endpoint.

The reduced runs and full-size parameter checks took about one CPU
second on one low-priority thread. The full-size powers were not
evaluated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_early.py
~~~
