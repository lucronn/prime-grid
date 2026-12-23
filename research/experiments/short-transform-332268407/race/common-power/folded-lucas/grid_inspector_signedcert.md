# The exceptional cyclotomic index for the quartic grid

For \(N=1+F^4\), the only index \(d>1\) for which
\(\Phi_d(1+X^4)\) splits over the rationals is **six**.
In particular \(N+1\) and \(N^2+1\) yield irreducible polynomials
in F. Individual integer values can still have divisors.

Index six gives a certificate with two residues modulo N and one
modulo a roughly half-width auxiliary prime. The [replay](grid_inspector_signedcert.py)
verified three complete examples and 45 further cubic witnesses on
small primes. At the size of the [27-bit grid](grid_inspector_union.md)
verification alone still needs at least **83,048,204 steps in a
cubic algebra**, each with two products, plus a separate auxiliary
power. Obtaining the witnesses remains additional work.

## The polynomial obstruction

More generally, let \(d>1,\ k\ge1\). With \(\zeta\) primitive of
order d, put \(K=\mathbb Q(\zeta)\), \(\alpha=\zeta-1\).
If neither sign of \(\alpha\) is a square in K, then
\(X^{2^k}-\alpha\) is irreducible over K. Indeed the first
quadratic is irreducible. At each further step the previously
adjoined root has norm \(-\alpha\) down to K and therefore cannot
be a square. A root recovers \(\zeta\) by taking its \(2^k\)-th
power and adding one. Its degree over the rationals is thus
\(2^k\varphi(d)\), the degree of \(\Phi_d(1+X^{2^k})\).

* For d odd or divisible by four, if either sign were a square,
  then \(\overline\alpha/\alpha=-\zeta^{-1}\) would be a square.
  For d odd this ratio has order \(2d\), whose square root has
  order \(4d\). For four dividing d the ratio has order d and
  a square root has order \(2d\). In both cases the required root
  of unity has degree \(2\varphi(d)\) and cannot belong to K.
* For \(d=2\), neither sign of two is a rational square.
* Write \(d=2m\) with m odd and at least five. Choose a primitive
  m-th root \(\delta\) with \(\delta^2=-\zeta\). Then
  \(\alpha=-\delta(\delta+\delta^{-1})\), and \(\delta\) is a square.
  The real number \(\delta+\delta^{-1}\) has conjugates of both
  signs, by choosing exponents 1 and \((m-1)/2\) among the primitive
  m-th roots. A square in K which is real has all its conjugates of
  one weak sign. Its square root is either real or purely imaginary,
  and complex conjugation commutes with every automorphism. This
  excludes both signs of \(\alpha\).

The remaining case has
\[
 \Phi_6(1+X^{2^k})=\Phi_3(X^{2^k})
                 =\prod_{j=0}^k\Phi_{3\cdot2^j}(X).
\]
The replay also checks all 141 combinations with \(2\le d\le48\)
and \(1\le k\le3\) using rational polynomial factorization.

## Auxiliary order at index six

Take \(8\mid F,\ F>0\), choose \(H=F\) or \(-F\), and set
\(D=H^2+H+1\). Indeed
\[
 N^2-N+1=(F^2+F+1)(F^2-F+1)(F^4-F^2+1).
\]
On this grid \(F=8B V_A\), \(P=2^{82589933}-1\) is a published
prime, and \(J=F/P\) has at most 519,311 bits. In particular
\(J^2+J+1<P\). This section also works for smaller known primes P
dividing F under the same inequality.

To certify D prime, supply z and check
\[
                  z^P=1\bmod D,\qquad z\ne1\bmod D .
\]
Some prime divisor q of D then has \(P\mid q-1\). Otherwise z
would be one at every prime divisor and therefore at each prime power,
because the kernel of reduction modulo q has q-power order and
\(P\nmid D\). If q were proper, its complement would also be one
modulo P. Writing \(D=(1+aP)(1+bP)\), \(a,b>0\), gives
\[
                ab+c=J^2,\qquad a+b=\pm J+cP
\]
for an integer c. A negative c makes the sum negative. A positive c
gives a sum at least \(P-J>J^2+1\), yet \(a+b\le ab+1\).
With c zero the product demands a sum at least \(2J\).
This proves D prime. At a prime D such a z exists by cyclicity.

## Two coefficients at the main modulus

Assume D has been proved prime. Write \(C_j\) for the Dickson
polynomial with \(C_j(Z+Z^{-1})=Z^j+Z^{-j}\), using
\(C_{-j}=C_j\). Supply a,b modulo N and form
\[
 c=a^2-2b-4,\qquad f(T)=T^3-aT^2+bT-c .
\]
Require \(\gcd(f(2),N)=1\). In the ring
\((\mathbb Z/N)[u]/(f(u))\), put
\(v=C_H(u),\ w=C_{H+1}(u)\). Check
\[
 f(T)=(T-u)(T-v)(T-w),\qquad C_H(v)=w,\quad C_H(w)=u .
\]
Once v is known as a quadratic representative, substitution gives
the last two evaluations because both v and w are roots of f.

For a prime \(q\mid N\), specialize u to any root of f in an
algebraic closure of the field at q. Write \(u=t+t^{-1}\) and let
m be the order of t. The unit check excludes \(m=1\), and \(m=2\)
would give \(v=2\) since H is even. Equal traces identify elements
up to inversion. Thus
\[
 H^2=\pm(H+1)\bmod m,\qquad H(H+1)=\pm1\bmod m .
\]
If the second sign were positive, \(H^2=1-H\bmod m\). The first
relation then gives \(m\mid2H\) or \(m\mid2\), both impossible
since \(\gcd(H,m)=1\). Hence \(m\mid D\) and primality gives \(m=D\).
The Frobenius image \(u^q\) must be u, v or w. Therefore
\[
                 q\equiv\pm1,\ \pm H,\ \pm(H+1)\pmod D .
\]

If N were composite, take a prime \(q\le\sqrt N\), so \(q\le F^2\).
Also \(q=1\bmod8\) since F has order eight at q. Writing
\(q=r+jD\) with r one of the six signed representatives, we have
\(0\le j\le1\), since \(D>F+1\) and \(2D-(F+1)>F^2\).
As \(D=1\bmod8\), at j zero the possibilities are 1 and \(H+1\).
A positive \(H+1>1\) could divide N only if it divided two.
At j one the possibilities are \(D\pm H\), namely \(F^2+1\)
and \((H+1)^2\). Neither can be the proposed prime. This proves N.

Conversely if both N and D are prime, then
\(N\equiv H+1,\ N^2\equiv H,\ N^3\equiv-1\bmod D\).
Take t of order D in the field of \(N^6\) elements. The three
traces of \(t,t^H,t^{H+1}\) are permuted by Frobenius and give
the cubic. Their squared sum \(u^2+v^2+w^2=uvw+4\) gives the
formula for c. All required relations follow.

The auxiliary proof matters. At \(F=H=32\), \(N=1048577\) and
\(D=1057\) are composite. Taking \(a=-1,\ b=-2\) passes every cubic
equation, as traces of primitive seventh roots have polynomial
\(T^3+T^2-2T-1\). The resulting order is seven.

## Checks and cost

For all multiples of eight up to 5,000 and both signs with N and D
prime, the replay produced the coefficients over degree-six fields.
All 45 cubic checks passed, and increasing a by one failed every time.
The complete verifier also accepted three examples
\((\log_2(P+1),H/P)=(17,-24),(31,8112),(31,-2496)\).
Each used \(z=2^{(D-1)/P}\bmod D\), and the unit z equal to one
failed. FLINT independently proved the underlying small primes.

Checking \(z^P=1\) by \(82589933\) squarings and comparing with z
uses the Mersenne form and a unit check. For the cubic, start at
\((C_1,C_2)\) and append each remaining bit of F using
\(C_{2i}=C_i^2-2,\ C_{2i+1}=C_i C_{i+1}-u\).
For negative H use \(C_{F-1}=uC_F-C_{F+1}\).
The two endpoints require 83,048,204 and 83,109,229 steps.
Each takes a square and a multiplication in the cubic algebra.
This cost and the additional need for a prime D prevent the tested
route from delivering the required search reduction.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_signedcert.py
~~~
