# A deterministic base for the quartics of Φ₅(5T²)

Let \(T\) be a nonzero integer. Write
\[
 N=f(T)=25T^4+25T^3+15T^2+5T+1,\qquad r=5T^2,\qquad E=(N-1)/10.
\]
The identity \(f(T)f(-T)=\Phi_5(r)\) forces \(r\) to have order 5 at
every prime divisor of \(N\). Indeed \(N\equiv1\bmod5\) and \(\Phi_5(1)=5\).
Also \(N\) is odd, so \(E\) is integral.

If \(N\) is prime, the following predictions hold modulo \(N\).

| \(T\bmod3\) | \(3^{(N-1)/5}\) | \(3^E\) |
|---|---|---|
| 0 | 1 | — |
| 1 | \(r^3\) | \(\chi r^4\) |
| 2 | \(r^4\) | \(\chi r^2\) |

For the last two rows \(N\equiv2\bmod3\). Quadratic reciprocity gives
\(\chi=(3/N)=-1\) when \(N\equiv1\bmod4\) and \(+1\) otherwise.
The square and fifth power of the last column equal the middle column
and \(\chi\) respectively. These determine \(3^E\) uniquely.

## When one comparison proves primality

Take \(T=\sigma W\) with \(\sigma=\pm1,\ W=2^a5^b,\ a,b\ge0\).
Let \(k=4\) for \(T\equiv1\bmod3\) and \(k=2\) for \(T\equiv2\bmod3\).
Use \(D=W/\gcd(W,2)\), which divides \(E\) since \(5W\mid N-1\).
The table above gives a deterministic witness construction.

| Case | \(N\bmod12\) | Witness \(w\bmod N\) | Required \(w^D\bmod N\) |
|---|---|---|---|
| \(a=0\) | 11 | \(3^{E/D}\) | \(r^k\) |
| \(a=1\) | 11 | \(-3^{E/D}\) | \(-r^k\) |
| \(a\ge2\) | 5 | \(3^{E/D}\) | \(-r^k\) |

The middle row uses odd \(D\). For each prime \(q\mid N\), a matching
witness has \(w^D\) of order 5 in the first row or 10 in the other rows
modulo \(q\). Every prime dividing \(D\) divides that order. Since raising
an element of order \(m\) to \(D\) gives order \(m/\gcd(m,D)\), we get
\(\operatorname{ord}_q(w)=5W\) in every row. Thus \(5W\mid q-1\).

**For every \(T=\pm2^a5^b\), \(N\) is prime if and only if
\(3^E\equiv\chi r^k\bmod N\).** The necessity follows from the
character calculation below. For sufficiency, suppose the comparison
holds. By the preceding order argument, \(5W\mid q-1\) at every prime
\(q\mid N\). For composite \(N\) the [descent for all mixtures of 2 and
5](grid_aurif_order.md) leaves only \(T=-40\) or
\[
 W=5u^3-5\sigma u^2+3u-\sigma,\qquad 0<u<W .
\]
The first case has \(11\mid N\) and \(200\nmid10\).

In the cubic case \(q=1+5Wu=f(-\sigma u)\) divides \(N\). It is prime
since \(q<(1+5W)^2\) and every prime factor is at least \(1+5W\).
Modulo \(q\), \(r'=5u^2=r^{-1}\) follows from \(5Wu\equiv-1\).
Put \(A=(N-1)/(5W)\). Let \(j\) and \(j'\) denote the exponents in the
middle column of the prediction table at \(T\) and \(-\sigma u\)
respectively, allowing exponent zero. Squaring the accepted comparison
and raising it to \(u\) gives
\[
 r^{ju}\equiv 3^{(N-1)u/5}
 =3^{(q-1)A/5}\equiv (r')^{j'A}\equiv r^{-j'A}\pmod q .
\]
Thus \(ju+j'A\equiv0\bmod5\).

* If \(3\nmid u\), the cubic gives \(W\equiv-u\bmod3\), hence
  \(j'=j\ne0\). But \(W\equiv3u-\sigma\) and \(A\equiv3W+\sigma\)
  modulo 5 imply \(u+A\equiv-2\sigma\ne0\bmod5\).
* If \(3\mid u\), then \(j'=0\) and \(j\ne0\) force \(5\mid u\).
  Now \(W\equiv-\sigma\bmod5\), so \(W\) is a power of 2. The cubic
  is odd for even \(u\) and 2 modulo 4 for odd \(u\), forcing
  \(W\le2\). This contradicts \(0<u<W\) and \(3\mid u\).

This excludes both cases. The proof uses the direct power of 3 in
the cubic step. An arbitrary supplied witness only implies the order
constraint there. For example, \(f(2)=11\cdot61\) admits an element
of order 10 at both factors, yet \(3^{67}\equiv9\bmod11\) and
\(r^2\equiv4\bmod11\).

A supplied witness takes about one quarter of the binary exponent length
of a Fermat test to check. Constructing it takes the other three quarters.
Computing \(3^E\) directly saves three or four binary squarings relative
to \(3^{N-1}\), before accounting for multiplications and the expected
residue. The benefit is a fixed base with an exact comparison. A large
search speedup would require a cheaper way to obtain the witness.

## Proof of the fifth-power prediction

Let \(\zeta\) be a primitive fifth root of unity and work in
\(K=\mathbb Q(\zeta)\). Put
\[
 s=1+2(\zeta+\zeta^{-1}),\quad s^2=5,\quad
 \alpha=1+Ts\zeta,\qquad \sigma_i(\zeta)=\zeta^i.
\]
Pairing \(\alpha\) with its complex conjugate gives
\(1+(5-s)T/2+5T^2\). Multiplying by the quadratic conjugate gives
\(\operatorname{Norm}(\alpha)=N\).

Suppose \(p=N\) is prime. At \(P=(\alpha)\), the relation
\(Ts\zeta=-1\) gives \(r=\zeta^{-2}\), hence \(\zeta=r^2\).
Let \(\eta\) be the order-five character on \(\mathbb F_p^\times\)
lifting \(x^{(p-1)/5}\) at \(P\) to fifth roots of unity. Extend it by
\(\eta(0)=0\). For a primitive \(p\)-th root \(\xi\), put
\[
 G=\sum_x\eta(x)\xi^x,\qquad
 J_u=\sum_x\eta(x)^u\eta(1-x)\quad (u=1,2,3).
\]
The Gauss and Jacobi sum product identities give \(G^5=pJ_1J_2J_3\),
using \(\eta(-1)=1\). Explicitly, multiplying \(G(\eta^u)\) by
\(G(\eta)\) gives \(J_uG(\eta^{u+1})\) for \(u=1,2,3\), then
\(G(\eta^4)G(\eta)=p\).

For \(v=1,2,3,4\), take \(P_v=\sigma_{v^{-1}}(P)\), with inverse
indices modulo 5. These ideals are distinct because \(p\equiv1\bmod5\)
splits completely. At \(P_v\), write \(m=(p-1)/5\) and let \(v_u\)
be the least positive residue of \(uv\bmod5\). Then
\[
 J_u\equiv\sum_{x\in\mathbb F_p}x^{v_um}(1-x)^{vm}\pmod{P_v}.
\]
This vanishes when \(v_u+v<5\), since all exponents lie strictly
between 0 and \(p-1\). The counts of these \(u\) are \(3,2,1,0\).
Including the factor \(p\), we conclude that
\[
 B=\prod_{v=1}^4\sigma_{v^{-1}}(\alpha)^{5-v}
 \quad\text{divides}\quad G^5\quad\text{in }\mathbb Z[\zeta].
\]
All conjugates of \(G^5\) have magnitude \(p^{5/2}\) by the absolute
value of a nontrivial Gauss sum. The same holds for \(B\) by pairing
\(v\) with \(5-v\) and using the norm of \(\alpha\). By Kronecker's
theorem the quotient is a root of unity \(\pm\zeta^i\).
Writing \(\lambda=1-\zeta\), we have \(s\equiv0\bmod\lambda^2\)
since \(s^2=5\) and \(5\) has \(\lambda\)-valuation 4.
Thus \(B\equiv1\bmod\lambda^2\). In the field containing \(\xi\),
\(G\equiv\sum_{x\ne0}\xi^x=-1\bmod\lambda\), so
\(G^5\equiv-1\bmod\lambda^2\). Only \(-1\) among the ten roots
has this residue. Therefore \(G^5=-B\).

Reduce at a prime above 3. Here \(p\ne3\), so \(G\) is a unit.
Raising the sum to 81 fixes its character values and sends
\(\xi^x\) to \(\xi^{81x}\), giving
\(G^{81}=\eta(81)^{-1}G=\eta(3)G\) in the residue field.
Since 3 has order 4 modulo 5, the residue field of \(K\) is
\(\mathbb F_{81}\), and \(\alpha^{16}\) is a fifth root of unity.
Each \(\sigma_i\) reduces to a power of Frobenius acting on this
root by raising to \(i\). Consequently
\[
 \eta(3)=G^{80}=B^{16}
 =(\alpha^{16})^{\sum_{v=1}^4v^{-1}(5-v)}
 =\alpha^{16},
\]
where the exponent sum is \(-4\equiv1\bmod5\).
Direct powering modulo \((3,\Phi_5(\zeta))\) yields \(1,\zeta^4,\zeta^2\)
for \(T\equiv0,1,2\bmod3\). Reduction is injective on the fifth roots,
so these identify \(\eta(3)\) in \(K\). Substituting \(\zeta=r^2\)
at \(P\) proves the middle column.

## Rejecting reducible parameters before exponentiation

If an odd \(d>1\) coprime to 5 divides both \(a\) and \(2b+1\), put
\[
 C=\sigma\,2^{a/d}5^{((2b+1)/d-1)/2},\quad
 u=d^{-1}\bmod5,\qquad x=Cs\zeta^u.
\]
Then \(T=5^{(d-1)/2}C^d\), \(x^d=Ts\zeta\), and
\(\sigma_u(s)=(d/5)s\), where \((d/5)\) is the Legendre symbol. Hence
\[
 f(T)=f\big((d/5)C\big)
       \operatorname{Norm}(1-x+x^2-\cdots+x^{d-1}).
\]
For every conjugate of \(x\) its magnitude \(R=\sqrt5|C|\) satisfies
\(R-1>1\) and \((R^d-1)/(R+1)>1\). Thus both factors exceed 1.
This gives a cheap exact rejection rule. For \(a=0\), surviving
parameters require \(2b+1\) to be a power of 5, including 1.

## Reproducible checks

The [single-threaded script](grid_aurif_quintic.py) uses Python 3.12
with python-flint 0.9.0. Run it with assertions enabled. FLINT's
primality test supplies the reference labels.

* Across \(0<|T|\le6000\), all 1,337 primes passed the fifth-power
  prediction and all 10,663 composites failed it. For \(3\nmid T\),
  902 primes passed the combined comparison and 7,098 composites failed.
* At the nine prime labels below 120,000 in that sweep, exact enumeration
  of the Jacobi sums gave the same \(G^5\) as the conjugate product.
* On both signs of \(0\le a\le24,\ 0\le b\le10\), all 38 prime labels
  passed and all 512 composites failed. The script checked the exact
  witness order at each prime. The binary exponent length dropped by
  three bits in 394 cases and four bits in 156.
* For \(1\le u\le512\) and both signs, 159 cubic examples with
  \(q=f(-\sigma u)\) prime and \(15\nmid u\) failed the direct fifth
  prediction modulo \(q\), including 53 with \(3\mid u\).
* Exact norm computations verified 336 algebraic splits for odd
  \(3\le d\le31,\ 5\nmid d,\ 0<|C|\le14\).

These finite samples give regression checks. The sufficiency argument
for \(T=\pm2^a5^b\) uses the descent and character identities above.
