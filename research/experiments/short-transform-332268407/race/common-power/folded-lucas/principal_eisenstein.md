# Predicting power residues for individual factors of cyclotomic bases

For prime \(p\ge5\) write \(M=2^p-1,\ C=(M-1)/(2p)\), and
\(H=\langle-2\rangle=\{\pm 2^j\bmod M: 0\le j<p\}\).
The [whole-base calculation](../../cofactor/reuse/transfer/cyclophase.md)
predicts \(\Phi_d(2)^C\bmod M\) assuming \(M\) is prime. We can split
the prediction into separate predictions for factors, e.g. 23 and 89
for \(\Phi_{11}(2)=2047\).

The distinction has a limit. For \(p\nmid C\), the independent check of
**any** such prediction is exactly equivalent to checking \(a^C\in H\).
The latter test simply counts the 1 bits of the reduced power and accepts
counts 1 and \(p-1\). Both require the power, and the predicted value by
itself supplies no primality test.

## The character on arbitrary Mersenne numbers

For a unit \(a\bmod M\) and each \(q^v\parallel M\), define
\[
  2^{e_q(a)}=a^{(q-1)/p}\bmod q,\qquad
  E(a)=\sum_{q^v\parallel M}v e_q(a)\bmod p,\qquad
  \chi(a)=(a/M)\,2^{E(a)/2\bmod p}\bmod M .
\]
Here \((a/M)\) is the Jacobi symbol. Since 2 has order \(p\) modulo
every \(q\), the exponents are well defined, and \(\chi\) is a
homomorphism into \(H\). For prime \(M\), Euler's criterion gives
\(\chi(a)=a^C\), since the squares agree and the \(p\)-th powers agree.

## Computing an individual factor's phase

Let \(\ell\ne p\) be an odd prime with \(d=\operatorname{ord}_\ell(2)>1\)
and \(p\nmid d\). Put \(\xi=\zeta_d,\ F=\mathbf Q(\xi)\),
\(\sigma(\xi)=\xi^p\). Suppose we have a certified generator
\[
 (\gamma)=(\ell,\xi-2)^h,\qquad h>0,\quad p\nmid h .
\]
The exponent \(h\) can be any suitable multiple of the order of the ideal
class. Compute in \(F\) at the places over \(p\)
\[
 \delta=\frac{(\sigma^{-1}\gamma)^p/\gamma-1}{p},\qquad
 \boxed{E(\ell)=h^{-1}\operatorname{Tr}_{F/\mathbf Q}
           \left(\delta\frac{2-\xi}{1-\xi}\right)\bmod p .}
\]
Both \(\gamma\) and \(1-\xi\) are units at these places, and the
numerator defining \(\delta\) vanishes modulo \(p\) by Frobenius.
In particular, the right side only needs arithmetic modulo \(p^2\).
Certified factors can be combined by additivity of \(E\).
The elementary value \(E(2)=2C\bmod p\) also follows by expanding
the product of the \(q^v\) modulo \((2p)^2\).

### Proof

Put \(\zeta=\zeta_p,\ K=\mathbf Q(\zeta),\ L=KF\) and
\(\lambda=\zeta(2-\zeta)\). Use the arithmetic Hilbert symbol
\([u,v]_w=\operatorname{rec}_w(v)(u^{1/p})/u^{1/p}\) with the
[local identity (4)](../../cofactor/reuse/transfer/cyclophase.md).
For \(\pi=\zeta-1\) and \(b,c\) integral in an unramified extension of
\(\mathbf Q_p\) with residue field \(k\), this identity reads
\[
 [1+c\pi,1-pb]_w=\zeta^{-\operatorname{Tr}_{k/\mathbf F_p}(\bar c\bar b)} .
\]
Unit pairs of depths summing to at least \(p+1\) have trivial symbol.

First apply the product formula to \([\lambda,\ell]\) over \(K\).
At \(p\), \(\lambda=1-\pi^2\), and \(\ell\) after removing its
Teichmüller part has depth at least \(p-1\), so this symbol is trivial.
The quotient by \((\lambda)\) identifies with \(\mathbf Z/M\) via
\(\zeta\mapsto2\). By alternation the places dividing \(\lambda\)
contribute \(\zeta^{-E(\ell)}\), including multiplicities. Since
\(\ell\nmid M\) by the assumption on \(d\), the remaining contribution
is the \(p\)-th power residue symbol \((\lambda/\ell)_p\) at places
above \(\ell\). Hence \((\lambda/\ell)_p=\zeta^{E(\ell)}\).
This is the relevant case of Eisenstein reciprocity.

Next set \(A=\zeta(\xi-\zeta)\in L\). This is a global unit because
\(\zeta/\xi\) has order \(pd\) divisible by two distinct primes.
In the product of \([A,\gamma]\) away from \(p\), only places dividing
\((\ell,\xi-2)\) contribute. The prime \(\ell\) splits completely in
\(F\), and \(F\) and \(K\) are linearly disjoint. For each place of
\(K\) above \(\ell\), there is one extension with \(\xi\equiv2\),
with the same completion. There \(A\equiv\lambda\) and \(\gamma\)
has valuation \(h\). The product is \(\zeta^{hE(\ell)}\).

At a place over \(p\), \(F_v\) is unramified. The expansion
\[
 A=(\xi-1)\left(1+\frac{2-\xi}{1-\xi}\pi\right)\bmod\pi^2
\]
has constant factor in \(F_v^\times\). After removing Teichmüller
parts, this factor has depth at least \(p-1\), and
\(\gamma=1-p\delta\bmod p^2\), since \((\sigma^{-1}\gamma)^p\)
agrees with the Teichmüller lift modulo \(p^2\). The local identity now
gives the negative trace of \(\delta(2-\xi)/(1-\xi)\) in the exponent,
summed over the places at \(p\). The global product formula proves
the boxed equation.

## Exact strength of the independent check

For \(s\in H\), reduction identifies \(H\) with the group of
\(2p\)-th roots of unity modulo each \(q\). The element of \(H\) given
by the sign \((s/q)\) times \(2^{e_q(s)/2\bmod p}\) is therefore
\(s^{(q-1)/(2p)}\). Their squares and \(p\)-th powers agree modulo
\(q\). Expanding \(M=\prod q^v\) modulo \((2p)^2\) gives
\[
  C\equiv\sum_{q^v\parallel M} v\frac{q-1}{2p}\pmod{2p}.
\]
Multiplying these elements of \(H\) gives \(\chi(s)=s^C\).
When \(p\nmid C\), the odd integer \(C\) is coprime to \(2p\), so
raising to \(C\) is an automorphism on \(H\). If \(s=a^C\in H\),
then \(\chi(a)^C=\chi(s)=s^C\), forcing \(\chi(a)=s\). The converse
holds because \(\chi\) takes values in \(H\).

Let \(r\) count distinct prime factors, write
\(\beta_q=q^{v-1}(q-1)/(2p)\), and let
\(D=\prod_{q\mid M}\gcd(C,\beta_q)\).
By the Chinese remainder theorem the unit group is a product of cyclic
groups of order \(2p\beta_q\). Under \(p\nmid C\), the \(C\)-power
map has kernel of size \(D\), with all \(2p\) elements of \(H\) in
its image. The following counts include every unit.

| Criterion | Number of passing bases |
| --- | ---: |
| \(a^{M-1}=1\) (Fermat) | \((2p)^rD\) |
| \(a^{pC}=\pm1\) (strong, since \(M\equiv3\bmod4\)) | \(2p^rD\) |
| \(a^C=\chi(a)\) | \(2pD\) |

For the strong test the kernel of powering by \(pC\) has size \(p^rD\),
and both global signs occur since \(pC\) is odd. Thus the endpoint check
accepts exactly a fraction \(p^{1-r}\) of the strong passes. On a fixed
composite \(M\) a uniform random unit passes with probability
\[
 (2p)^{1-r}\prod_{q\mid M}\frac{\gcd(C,\beta_q)}{\beta_q}
 \le (2p)^{1-r}.
\]
A composite \(M\) has \(r\ge2\), since even powers cannot equal
\(7\bmod8\), and \(b^t+1\) for odd \(b,t>1\) has a proper odd factor
from the quotient by \(b+1\). This counts bases at one composite. It
does not estimate discovery odds across exponents or for selected bases.

## Replay and cost

Run [principal_eisenstein.py](principal_eisenstein.py) from this directory.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B principal_eisenstein.py
~~~

The code Hensel-lifts the root 2 of \(\Phi_d\) from \(\ell\) to
\(\ell^h\), then LLL-reduces the lattice of polynomials vanishing at
the lifted root modulo \(\ell^h\). A candidate in this ideal is accepted
only when the absolute resultant with \(\Phi_d\) equals \(\ell^h\),
certifying equality of ideals by the norm. For a monic separable \(f\)
of degree \(n\), Lagrange interpolation gives
\(\operatorname{Tr}(y)=[X^{n-1}](y f'\bmod f)\), used with \(f=\Phi_d\).

| \(d\) | \(h\) | Separate bases |
| ---: | ---: | --- |
| 11 | 1 | 23, 89 |
| 28 | 1 | 29, 113 |
| 23 | 3 | 47, 178481 |
| 35 | 1 | 71, 122921 |
| 29 | 2 | 233, 1103, 2089 |
| 37 | 37 | 223, 616318177 |

All 175 direct powers on 14 prime parents agreed with the predicted
endpoints. All 105 local symbol calculations on nine composite parents
agreed with the phase formula, and all 105 direct endpoint comparisons
rejected. Another 127 sums reconstructed the whole-base phase. The
replay excluded 19 cases with \(p\mid dh\ell\). It also checked 27
constructed CRT cases on the composites. Exhaustive evaluation on
\(M_{11}=2047\) found 1,936 units, 484 Fermat passes, 242 strong passes
and 22 endpoint passes.

For the two large exponents, \(C\bmod p=(2^{p-1}-1)/p\bmod p\)
confirms the automorphism condition. Predictions for all 13 bases had
the following median CPU times over five runs after 98 ms of shared
generator setup.

| \(p\) | \(C\bmod p\) | CPU ms | Predicted \(23^C\bmod M\) if prime |
| ---: | ---: | ---: | ---: |
| 332268407 | 25449654 | 3.27 | \(2^{60473352}\) |
| 337223773 | 289589681 | 3.59 | \(-2^{336497461}\) |

Only the predictions were evaluated at those sizes. The exponent \(C\)
still has \(p-29\) bits there. Binary powering alone takes \(p-30\)
large squarings plus the multiplies. The change in false-pass rates
offers no measured reduction in search time.
