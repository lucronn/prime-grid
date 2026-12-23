# One valuation for the narrow elliptic query

For the [elliptic transfer](grid_parallel_sqbranch.md), the sign class \(t=\pm1\bmod3^a\) has a single exact norm test. A quotient of two norms gives its parity in one 3-adic unit digit. At the requested \(e=218103833,\ a=109051904\), computing the two norms separately to recover that quotient requires more than \(2^{345686395}\) absolute ternary places. The quotient leaves open cancellation before either norm is formed.

A different obstruction concerns trace information. Even all polynomial moments, every separate binary residue count through \(2^{30}\), and every ternary residue count through \(3^{a-1}\) can leave the answer undetermined in the multiplicity model below. For the moments this holds through **14,636,697,782,321,125 ternary places**. The construction starts with the actual class counts and perturbs them. Additional geometric identities could distinguish the two distributions.

[Replay](grid_parallel_sqelliptic.py) · [Target strip](grid_parallel_sqchain.md) · [Earlier projection methods](grid_parallel_sqphase.md)

## Valuation and unit quotient

Use odd \(e\ge3,\ q=3^e,\ 2\le a\le e\). In \(\mathbb F_q\) let W contain exactly the w for which w and \(1-w\) are nonsquares. Write
\[
 L(w)=q^2+1-\# E_u(\mathbb F_{q^2}),\qquad
 E_u:y^2=x^3+x^2+ux,\qquad u(1-u)=w.
\]
The elliptic formula gives \(L(w)=2q-2t^2\) at a positive odd \(t<\sqrt{2q}\) coprime to three. The multiplicity of t is \(m_t=H(4n)/2\) with \(n=2q-t^2\), and \(m_t\bmod2\) equals the original two-square mark. The desired parity B therefore counts w satisfying \(3^a\mid L(w)+2\), modulo two.

Put \(c=3^{2a-1}\) and
\[
 P(s)=\prod_{w\in W}\big((L(w)+2)^2-s\big).
\]
Then
\[
 \boxed{\quad B=v_3(P(c))\bmod2,\qquad (-1)^B=P(2c)/P(c)\bmod3.\quad}
\]
If \(v_3(L+2)<a\), both factors have the same even valuation \(2v_3(L+2)\) and quotient one modulo three. Otherwise both valuations are \(2a-1\), and the quotient is two modulo three. This is also a quadratic norm from adjoining \(\sqrt c\). The quotient always has valuation zero.

## A polynomial of degree \((q+1)/4\)

In the group of \((q+1)\)-st roots of unity take the coset
\(\xi^{(q+1)/2}=-1\). Its elements are paired without fixed points by inversion, since \(q=3\bmod4\). Taking
\[
 u=\xi/(1+\xi),\quad w=\xi/(1+\xi)^2,\quad Y=\xi+\xi^{-1}
\]
gives \(u^q=1-u,\ w^{(q-1)/2}=\xi^{(q+1)/2}=-1,\ 1/w=Y+2\). The roots of \(u(1-u)=w\) are distinct conjugates, so \(1-w\) is a nonsquare. Conversely \(w\in W\) gives this pair by \(\xi=u/(1-u)\). Thus \(|W|=N=(q+1)/4\). The N distinct values of Y are the roots of the Dickson polynomial
\[
 D_N(\xi+\xi^{-1})=\xi^N+\xi^{-N},\qquad D_0=2,\quad D_1=Y,\quad
 D_{j+1}=Y D_j-D_{j-1}.
\]

Take any monic integral lift D of \(D_N\bmod3\). Choose a polynomial A giving the correct trace modulo \(3^a\) on every lifted root of D. The resultants
\[
 \operatorname{Res}_Y\big(D,(A+2)^2-i c\big),\quad i=1,2
\]
give the same valuations and unit quotient as the two products. Indeed a trace error divisible by \(3^a\) preserves both the valuation comparison and the leading unit in each factor. Such a lift exists by the Chinese remainder theorem. For each irreducible factor the desired trace is constant on its Frobenius orbit. Interpolate its balanced ternary digits modulo three. Raising a digit polynomial to \(3^k\) makes its value agree with the signed digit modulo \(3^{k+1}\).

The replay obtains the trace residues using the earlier elliptic character polynomials. If f is an irreducible Y factor of degree d, the reciprocal polynomial for the e conjugates of w is \((f(X-2)/f(-2))^{e/d}\). The replay separately counts all reduced positive forms of discriminant \(-4n\), including imprimitive forms. Their counts gave the same number of qualifying parameters, and the parity at each t agreed with direct factorization.

| e | a | N | Qualifying w | \(v_3(P(c))\) | Lift CPU | Two resultants CPU |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 7 | 3 | 23 | 0.186 ms | 0.126 ms |
| 5 | 3 | 61 | 10 | 174 | 0.359 ms | 0.502 ms |
| 7 | 4 | 547 | 35 | 1,675 | 8.105 ms | 828.011 ms |

These are exact integer resultants with the trace lifted only to the required precision. The timings describe this implementation. At the actual exponent every factor has valuation at least two since every \(L+2\) is divisible by three. Thus each product vanishes modulo \(3^{2N}\). Relative precision with a separate valuation field could bypass this specific absolute precision requirement.

## How many local signs change?

Set \(e=218103833,\ a=109051904\) for the rest of this note. Let M be the number of qualifying w before reducing modulo two. We obtain
\[
 2^{172843090}<M<2^{172843305},\qquad N>2^{345686394}.
\]

Write \(n=d s^2\) with d squarefree. Here \(d=5\bmod24\). The [class formula](grid_parallel_sqbranch.md) gives
\[
 2 m_t=\frac{2\sqrt d}{\pi} L(1,\chi_{-4d})
   \sum_{r\mid s}r\prod_{p\mid r}(1-\chi_{-4d}(p)/p).
\]
Distinct t give distinct d. Indeed \(t+s\sqrt{-d}\) has norm \(2\cdot3^e\), with two ramified and three split in \(\mathbb Q(\sqrt{-d})\). Since \(3\nmid t\), only one prime above three can divide it. The ideal is thus unique up to conjugation. The only units are the two signs, so this determines t.

Here is an elementary lower bound with at most one exceptional d. Take \(X=2^{350000000}\). Each conductor is below X. For distinct such real primitive characters \(\chi,\psi\), put \(\sigma=1+2^{-160}\). The product
\[
 \zeta(\sigma)L(\sigma,\chi)L(\sigma,\psi)L(\sigma,\chi\psi)\ge1
\]
has nonnegative Euler factors in its series expansion, as is immediate for local signs \(0,\pm1\). The zeta factor is below \(2^{161}\). The product character is nonprincipal of period at most \(X^2\), so \(L(\sigma,\chi\psi)\le2+2\log X<2^{29}\) by splitting at a full period and partial summation. Thus one of the two other L-values exceeds \(2^{-95}\). On \([1,\sigma]\) each first derivative has magnitude at most \((2+\log X)^2<2^{56}\). For period b split the series at b, bounding the initial sum by \((1+\log b)\log b\). The tail with decreasing weights \(\log n/n^\sigma\) is at most \(\log b\) by the period bound, with the same argument at every intermediate exponent. It follows that at most one d has \(L(1,\chi_{-4d})\le2^{-96}\). The same period estimate gives the universal upper bound \(L(1,\chi_{-4d})<2^{29}\).

There are fewer than \(2^{28}-1\) prime factors of s with multiplicity. Ordering the distinct primes gives \(\prod_{p\mid s}(1-1/p)^{-1}\le1+\omega(s)<2^{28}\). The \(r=s\) term gives the lower bound and \(\sum_{r\mid s}r<2^{28}s\) the upper bound
\[
 m_t<2^{85}\sqrt n,\qquad m_t>2^{-126}\sqrt n
 \quad\text{except possibly once for the lower bound}.
\]
The logarithm \(\log_2 q\) is between 345,686,396 and 345,686,397. There are fewer than \(2^{21}\) candidate t in the two sign classes. More than \(2^{19}\) satisfy \(n\ge q\) even after omitting one, by taking \(t=|1+2j3^a|\) with \(|j|\le450000\). This proves the displayed bounds on M.

Any polynomial in Y giving the local quotient sign modulo three has degree at least \(N-M>2^{345686393}\), since subtracting one vanishes at every negative case and remains nonzero somewhere. For a ratio of two integral polynomials giving the sign after local cancellations, remove the largest common scalar power of three. If the reduced polynomials differ, their difference vanishes at every negative case. If equal, the common nonzero polynomial vanishes at every positive case. Thus the maximum degree is at least \(M>2^{172843090}\) even with local cancellations.

Allow arbitrary Laurent exponents in \(\xi\) instead. Subtract one from the sign and consider the indicator on the cyclic coset of size \(2N\). Its support has size \(2M\). The span of its translates has dimension at least \(N/M\), since a basis selected from the translates must cover all coordinates. Each Laurent monomial spans one dimension under translations. Consequently the indicator requires more than \(2^{172843089}\) terms. For the three small tests, the interpolated indicator degrees were 6, 60 and 546, and the corresponding coset representatives had 12, 91 and 701 terms. These bounds concern pointwise sign evaluators. A direct norm computation need not form them.

## Perturbing the true multiplicities

Take \(b=a-8,\ K=2^{27},\ J=3^7,\ H=2^{29}\). Form the signed integer coefficients
\[
 \sum_i c_i X^i=e(1-X)^K(1-X^J)(1-X^H).
\]
Choose an offset o divisible by \(3^8\), and add \(c_i\) to the actual multiplicity at \(t_i=1+2(o+i)3^b\). Either o is zero or it is the first multiple of \(3^8\) above \(K+J+H\). Both disjoint blocks fit below \(\sqrt q\) since \(1+2(o+K+J+H)<\sqrt{3^{41}}\). Choose the block avoiding the single possible exceptional d. Then \(m_{t_i}>2^{172843072}>e\,2^{K+2}\), so every modified count stays positive. The changes are multiples of e and their sum is zero.

The J shift preserves every individual ternary residue count through \(3^{a-1}\), since t changes by \(2\cdot3^{a-1}\). The H shift preserves every binary count through \(2^{30}\). These are separate marginals. Modulo two, the first factor becomes \(1+X^K\). Of the eight subset sums of \(K,J,H\), only zero is divisible by \(3^8\), so the parity of the requested class flips.

For \(L_i=2q-2t_i^2\) write \(V_i=L_i-L_0\), with \(L_0\) the trace at the first index of the chosen block. Then \(V_i\) is an integer linear combination of \(3^b i\) and \(3^{2b}i^2\). In \(V_i^r\) each degree-j term has a factor \(3^{bj}\), with \(j\ge r\). Summing against the c coefficients kills degrees below K, and at all higher degrees supplies a factor \(K!\) by the integral finite-difference identity for powers. Thus for every \(r\ge1\)
\[
 v_3\left(\sum_i c_i V_i^r/r\right)
 \ge b\max(K,r)+v_3(K!)-\lfloor\log_3 r\rfloor
 \ge P=bK+v_3(K!)-\lfloor\log_3 K\rfloor .
\]
So both multiplicity lists give the same polynomial trace moments modulo \(3^P\). Even their complete characteristic polynomials agree at that absolute precision. Indeed the formal logarithm of \(\prod_i(1-V_i X)^{c_i}\) has every coefficient divisible by \(3^P\); exponentiation preserves that divisibility on the nonconstant terms by \(v_3(j!)<j\). Substituting \(X/(1-L_0 X)\) restores the original traces since \(\sum c_i=0\).

Here \(P=14636697782321125\). Even on the rescaled traces \((L_i-1)/3\), replacing b by \(b-1\) gives precision 14,636,697,648,103,397. In a reduced test at \(e=9,\ a=3,\ b=1,\ K=4,\ J=3,\ H=4\) with scale factor one in the perturbation, the code formed both degree-4,921 characteristic polynomials explicitly. All coefficients agreed modulo 81, the separate marginals agreed, and the requested parity differed. The second list is a formal alternative satisfying these measurements; it need not be the class-number distribution of any elliptic family.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqelliptic.py
~~~
