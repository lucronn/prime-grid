# Which cyclotomic generators could certify this batch?

The [combined norm test](proth_eta_linear_norm.md) needs conductors
with least common multiple \(M>N^{1/3}\). For a prime
\(N=1+2^{332192807}(2+3t)\), \(0\le t<2^{26}\), every such collection
must include a field \(\mathbb Q(\zeta_m)\) where **no integer polynomial
of degree at most \(2^{12000000}\)** evaluated at \(\zeta_m\) has
absolute norm \(N\). This holds for arbitrary coefficient sizes.
It also excludes many higher-degree polynomials with exponents in
short arithmetic progressions as specified below. General ideal
certificates and other exponent patterns are open.
[Size checks and small relative norms](proth_eta_norm_gap.py)

Every conductor is taken coprime to \(N\). The norm condition forces
\(m\mid N-1\) at each conductor, hence \(M\mid N-1\). Its odd part
is less than \(2^{28}\). Taking a conductor with the largest power
of two gives
\[
 m=2^b u,\quad u<2^{28}\ \text{odd},\quad
 3(b+28)>332192807,\qquad b\ge110730908 .
\]
For comparison, linear generators at every conductor would give
\(M<2^{58}\) here, since their individual conductors have 2-part
at most \(2^{30}\) by the earlier degree bound.

## Taking the norm in two steps

Put \(K=2^{1000000}u,\ T=m/K,\ D=2^{12000000}\). Suppose the
exponents of an integer polynomial lie, modulo \(T\), in an arithmetic
progression of \(D+1\) terms. For even step they all have the same
parity, so after a monomial shift they give an element of
\(\mathbb Q(\zeta_{m/2})\), whose absolute norm from the larger
field is a square. For odd step, take a Galois automorphism with
exponent inverse to the step modulo \(T\) and 1 modulo \(u\).
A monomial shift now puts the exponents in \([0,D]\) modulo \(T\).
Neither operation changes the absolute norm.

Writing \(\zeta_K=\zeta_m^T\), the element is now \(P(\zeta_m)\)
where \(P\in\mathbb Z[\zeta_K][X]\) has degree at most \(D\).
Let \(H=\prod_\sigma P^\sigma\in\mathbb Z[X]\), the product over
the embeddings of the coefficient field. Its degree is at most
\(\delta=D\varphi(K)\le2^{13000028}\). Since
\(\varphi(m)=T\varphi(K)\), the relative minimal polynomial of
\(\zeta_m\) is \(X^T-\zeta_K\). Consequently the absolute norm is
\[
 R=\prod_\sigma|\operatorname{Res}(X^T-\zeta_K^\sigma,P^\sigma)|.
\]
Suppose \(R=N\). In particular all factors are nonzero.

## Bounding the distance from roots of unity

Use natural logarithms and write \(L\) for the logarithmic Mahler
measure of \(H\), the logarithm of its absolute leading coefficient
plus the sum of \(\log\max(1,|\alpha|)\) over its roots with multiplicity.
For each nonzero root \(\alpha\) of \(P^\sigma\), take
\(\beta=\alpha\) or \(\alpha^{-1}\) of modulus at most 1. Factoring
the resultants gives
\[
 \log R=TL+\sum_{\sigma,\alpha\ne0}
              \log|1-\beta^T(\zeta_K^\sigma)^{\pm1}|.
\]
For a root of unity of order \(r\), \(\varphi(r)\le\delta\) and
\(r\le2\delta^2\) by the prime-power formula for the totient.
The logarithm of each nonzero distance is then at least
\(-\log(2\delta^2 K)\).

For any other \(\beta\), the field \(\mathbb Q(\zeta_K,\beta)\)
has degree \(d\le\delta\). Apply Proposition 3.12 of Bérczes et al.
with two numbers \(\beta,\zeta_K^\sigma\), exponents \(T,\pm1\)
and the archimedean place in question. Lemma 3.8 gives
\(V(1)=\log2\) and \(V(d)=2/(d\log^3(3d))\) for \(d\ge2\).
The height product is \(h(\beta)V(d)\) since \(V\) is decreasing
and roots of unity have height zero. With \(\log^*d=\max(1,\log d)\)
one has \((\log^*d)^2V(d)\le2/d\). The absolute value at a complex
place is squared, so the ordinary modulus satisfies the following
conservative bound, allowing an extra factor \(d\).
[Bérczes et al., Lemma 3.8 and Proposition 3.12, pp. 9–11](https://arxiv.org/pdf/2310.09704#page=9)
\[
 \log|1-\beta^T(\zeta_K^\sigma)^{\pm1}|
 > -10^{15}\delta^8 h(\beta)\log T,
 \qquad 48(16e)^8/\log2<10^{15}.
\]

Factoring \(H\) into primitive irreducible polynomials shows
\(\sum h(\beta)\le L\), since inversion preserves height and
an irreducible factor of degree \(j\) contributes \(j h(\alpha)\).
If \(L>0\), either the integer content has magnitude at least two
or a nontorsion nonzero root occurs. The same height bound then
gives \(L>2^{-75}\). Hence
\[
 \log R\ge (T-10^{15}\delta^8\log T)L-\delta\log(2\delta^2K)
             >TL/2>2^{28}>\log N .
\]
Indeed \(T\ge2^{109730908}\), \(\log T<2^{28}\), and each error
is below \(TL/4\) by the replay's integer exponent comparisons.

If \(L=0\), \(H\) is a signed monomial times cyclotomic factors.
The assumed norm \(N\) gives a prime ideal above \(N\) containing
\(P(\zeta_m)\) and hence \(H(\zeta_m)\). In the residue field
\(\zeta_m\) still has order \(m\) since \(N\nmid m\). A root of
\(\Phi_r\) there has order \(r/N^{v_N(r)}\), so any contributing
factor would have \(r=mN^j\) and degree at least
\(\varphi(m)>\delta\), also impossible.

The replay compares 192 direct resultants to independent relative
norms for small \(K,T\), using \(P(X)=A(\zeta_K)+XB(\zeta_K)\)
and the relative norm \(A(\zeta_K)^T-\zeta_K B(\zeta_K)^T\)
for even \(T\). It also checks monomial shifts. The run took about
0.05 CPU seconds on one low-priority Mac process.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_norm_gap.py
~~~
