# A level-12 modular form that detects the linear-grid primes

Set \(p=136279841,\ P=2^p-1,\ s=59633129,\ L=2^sP^2\) as in the
[linear grid](grid_record_linear.md). At all \(2^{26}\) labels
\(N_j=1+(3j+2)L\), \(0\le j<2^{26}\), both tests below are exact.
Write \(\eta_d=\eta(d\tau)\), \(q=e^{2\pi i\tau}\) and
\(\theta(q)=\sum_{x\in\mathbf Z}q^{x^2}\). Then
\[
 \boxed{\begin{aligned}
 N_j\text{ prime}
 &\Longleftrightarrow [q^{N_j}]
      \frac{\eta_1\eta_3\eta_4^2\eta_6^2}{\eta_{12}^2}=0\bmod P\\
 &\Longleftrightarrow [q^{N_j}]
      \theta(q)^3\theta(q^3)=0\bmod P .
 \end{aligned}}
\]
The second coefficient counts all integer solutions of
\(x^2+y^2+z^2+3w^2=N_j\), with signs, zeros and common factors
allowed. The first coefficient uses one fixed modular form.
Extracting a single coefficient efficiently at these indices
remains open. A sparse transfer below works at small sizes. The
shifted series it produces is transcendental over the field of
modular series modulo \(P\).

[Replay](grid_record_eta.py) · [Signed divisor criterion](grid_record_character.md) ·
[Extended range](grid_record_character_range.md)

## Choosing the even character

Use the primitive characters \(\alpha=\chi_{-3}\) modulo three and
\(\beta=\chi_{-4}\) modulo four. Their product is the even primitive
quadratic character \(\chi=\chi_{12}=(3/\cdot)\), with values
\(1,-1,-1,1\) at \(1,5,7,11\bmod12\). It is zero off the units.
Put \(S(n)=\sum_{d\mid n}\chi(d)d\).
Every \(N_j=17\bmod24\), so \(\chi(N_j)=-1\), and all divisors
are units modulo 12. The multiplier \(B=2^s(3j+2)\) satisfies
\(256B<\sqrt P\), since \(2(s+28+8)<p-1\).
The signed divisor criterion therefore gives
\(S(N_j)=0\bmod P\) exactly for primes.

## Two identities at weight two

For primitive characters \(\rho,\psi\) of conductors with product
12 and \(\rho\psi=\chi\), write
\[
 E_{\rho,\psi}=c_0+\sum_{n\ge1}
       \Big(\sum_{d\mid n}\rho(n/d)\psi(d)d\Big)q^n .
\]
By the Eisenstein series theorem these lie in
\(M_2(\Gamma_0(12),\chi)\). The constant term is zero unless
\(\rho=1\) has conductor one, when it equals
\(L(-1,\chi)/2=-1\). Indeed
\(B_{2,\chi}=(1+121-25-49)/12=4\).

Define \(F=\eta_1\eta_3\eta_4^2\eta_6^2/\eta_{12}^2\) and
\(R=\theta(q)^3\theta(q^3)\). The identities are
\[
 \begin{aligned}
 F&=-E_{1,\chi}=1-\sum_{n\ge1}S(n)q^n,\\
 R&=-E_{1,\chi}+6E_{\chi,1}+3E_{\alpha,\beta}-2E_{\beta,\alpha}.
 \end{aligned}
\]
To verify modularity use \(\theta(q)=\eta_2^5/(\eta_1^2\eta_4^2)\).
In order \(d=1,2,3,4,6,12\) the two eta-exponent rows and
Ligozat cusp orders at denominators \(c\) in that same order are

| Form | Exponents | Cusp orders |
|---|---|---|
| \(F\) | \(1,0,1,2,2,-2\) | \(1,1/2,1,1,1/2,0\) |
| \(R\) | \(-6,15,-2,-6,5,-2\) | \(0,5/2,0,0,3/2,0\) |

Each row sums to four and both \(\sum d r_d\) and
\(\sum (12/d)r_d\) are multiples of 24. The products
\(\prod d^{r_d}\) are 12 and 48, giving the same character.
The level-12 index is 24, so the Sturm bound is four. Both sides
of the first identity start \(1-q-q^2-q^3-q^4\), and both sides
of the second start \(1+6q+12q^2+10q^3+18q^4\).
For \(n=5\bmod12\), the four Eisenstein coefficients in the
second identity are \(S(n),-S(n),-S(n),S(n)\), respectively.
Thus \([q^n]R=-12S(n)\), as required.

## A transfer with two sparse denominators

For \(a=1,5\) put
\[
 T_a(q)=\sum_{z\in\mathbf Z}(-1)^z q^{6z(z-1)+az}.
\]
By the Jacobi triple product the ratio \(T_1/T_5\) equals
\(\prod_{d\ge1}(1-q^d)^{\chi(d)}\). Logarithmic differentiation
therefore gives
\[
                 F=1+q(T_1'/T_1-T_5'/T_5).
\]
Use \(U_b\sum f_n q^n=\sum f_{bn}q^n\) on Laurent series.
For \(a=1,5\) take
\[
        H_{a,0}=T_a',\qquad
        H_{a,i+1}=U_P(H_{a,i}T_a^{P-1})\pmod P .
\]
Frobenius gives \(T_a^P=T_a(q^P)\) and the latter denominator
pulls through \(U_P\) as \(T_a(q)\). The negative monomial
\(q^{-1}\) drops out, giving
\[
 G(q)=U_{P^2}(q^{-1}F)
      =H_{1,2}/T_1-H_{5,2}/T_5
      =-\sum_{b\ge0}S(1+bP^2)q^b\bmod P .
\]
Then read coefficient \(3j+2\) of \(U_{2^s}G\).
The unshifted \(U_P F=F\bmod P\) follows directly from
\(S(Pn)=S(n)\bmod P\) and reads a different residue.

This transfer restores the same two sparse denominators at each
step. Direct truncated multiplication still needs the two numerators
through huge indices. For example, the straightforward calculation
of the first projected label requires input precision through
\(1+2^{s+1}P^2\).

## Why the shifted stream leaves the modular function field

Work over \(\overline{\mathbf F}_P\) and let \(j_{\rm mod}(q)\)
be the usual modular invariant. By modular series here we mean
reductions of finite-level integral-weight modular forms or
functions with rational, \(P\)-integral Laurent expansions, and
algebraic combinations thereof. The statement below concerns these
whole infinite series, with \(P\) fixed.

Every such series is algebraic over
\(\overline{\mathbf F}_P(j_{\rm mod})\).
For a weight \(w\) form \(A\), take the weight-zero function
\(A^{P-1}/E_{P-1}^{w}\), where the normalized level-one Eisenstein
series satisfies \(E_{P-1}=1\bmod P\) by von Staudt–Clausen.
In characteristic zero the function is algebraic over the field
generated by the modular invariant, since its subgroup has finite
index. The polynomial relation can use rational coefficients by
linear dependence on the rational expansion coefficients of the
finitely many monomials. Clear denominators and make the integer
coefficients primitive. The relation survives reduction since
\(j_{\rm mod}=q^{-1}+\cdots\) is transcendental over constants.
This proves the assertion, including for integer dilations of
the series.

On the other hand, \(q\) is transcendental over
\(\overline{\mathbf F}_P(j_{\rm mod})\). Otherwise \(j_{\rm mod}\)
would also be algebraic over \(\overline{\mathbf F}_P(q)\), hence so
would the reduction of \(\Delta=q\prod_{n\ge1}(1-q^n)^{24}\).
This makes Euler's product algebraic over \(\mathbf F_P(q)\).
Christol's theorem would make its support recognizable by a finite
automaton reading base \(P\). By Euler's pentagonal theorem that
support has unbounded gaps but successive positive terms have
ratio tending to one. Unbounded gaps give arbitrarily long empty
aligned blocks \([bP^h,(b+1)P^h)\) with \(h\) unbounded and \(b>0\).
One state after reading the prefix \(b\) recurs for unbounded \(h\).
Fixing a single prefix reaching that state now gives empty blocks
of positive relative size arbitrarily far out, a contradiction.

The residue projection of \(F\) onto \(n=1\bmod P^2\) is itself
the reduction of a modular form. In characteristic zero it is a
finite Fourier combination of translates \(\tau\mapsto\tau+b/P^2\)
on a common congruence subgroup, with integral coefficients after
projection. Reduce the resulting series, so no division by \(P\)
is needed in characteristic \(P\). By Frobenius this projection is
\(qG(q)^{P^2}\). Its coefficient at \(q\) is \(-1\). Algebraicity of
\(G\) over the modular series field would therefore imply algebraicity
of \(q\), a contradiction.

The same argument applies to
\(V(q)=-\sum_{j\ge0}S(1+L(3j+2))q^j\).
The projection onto \(1+2L\bmod3L\) is
\[
                 q^{1+2L}V(q^{3\cdot2^s})^{P^2}.
\]
It is nonzero because \(N_0\) is divisible by five
(\(p=s=1\bmod4\)) and the divisor criterion applies there.
If \(V\) were algebraic, its indicated dilation would also be
algebraic by the modular equation for \(j_{\rm mod}\). This would
force \(q^{1+2L}\), hence \(q\), to be algebraic. These arguments
leave open algorithms for a finite set of coefficients and
representations using explicit powers of \(q\) outside the
modular series field.

## Checks

The replay expanded Euler products by the pentagonal theorem,
the four-square series by polynomial multiplication, and the
signed divisor series by a separate Lambert sum. The full 180,000
coefficients of \(F\) and all 15,000 relevant coefficients of \(R\)
agreed modulo \(7\cdot31\). The two sparse transfers agreed with
the shifted sections at \(P=7,31\). These small moduli check the
series identities outside the size assumptions of the prime test.

For examples inside the criterion, take \(B=16\) and sum
\(\chi(d)(d-N/d)\) over divisors \(d<\sqrt N\), enumerating the
four unit residue classes modulo 12. This pairs complementary
terms since \(\chi(N)=-1\). FLINT independently checked both
primality decisions.

| \(P\) | \(N\) | \(S(N)\bmod P\) | Primality |
|---:|---:|---:|---|
| 16,777,259 | 4,503,622,712,849,297 | 10,132,699 | Composite |
| 16,777,751 | 4,503,886,857,888,017 | 0 | Prime |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_eta.py
~~~
