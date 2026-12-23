# Structured blocks of signed diffusion votes

On a prize-sized prime, majority over any fixed set of up to \(2^{72}\) signed addresses has **under 50.05% alignment** in either coset. Even \(2^{10{,}000{,}000}\) addresses fall short of the [65% scenario](proth_walk.md). This covers short progressions, geometric blocks, reciprocal pairs and any random mixture of fixed blocks. The votes may have arbitrarily chosen fixed signs and must use distinct addresses modulo negation. For an arbitrary decoder of up to 330 million fixed votes the advantage over chance is below \(2^{-1{,}000{,}000}\).

The [iid analysis](proth_diffusion_signed.md) assumes independent draws. Here the address list may depend on the prime, coset, prior training and shared random coins. It must be fixed before the fresh label, and only the vote vector enters the decoder. Repeated addresses can be consolidated for arbitrary decoding. Unequal weights in a large majority or new addresses selected from the label require separate arguments. The [mixed classifier](proth_mixed.md) and [oriented symbol](proth_oriented.md) bounds handle other forms of access.

## An exact inverse relation

Let \(p\equiv17\pmod{24}\) be prime, \(c=1\) or \(3\), \(t\) uniform nonzero, \(z=ct^2\), and \(R=\chi(t)\) with \(\chi\) the Legendre symbol. The alignment of a prediction \(F\) is \((1+|\mathbb E RF|)/2\), allowing either orientation independently for each coset. A vote at nonzero address \(s\) is

\[
V_s(z)=\chi(s)\chi(zs^2-1).
\]

The label-dependent reciprocal gives
\[
V_{-s}(z)=V_{1/(zs)}(z)=V_s(z)
\]
because \(\chi(-1)=1\). Thus this pairing duplicates the observation. Fixed reciprocals instead satisfy \(V_{1/s}(z)=\chi(z)V_s(1/z)\).

The first symmetry gives exactly \((p-1)/4\) orbits of nonzero terms in a complete sum. For nonsquare \(z\) all orbits have size four. For square \(z\), the two addresses with \(zs^2=1\) give zero, the two with \(zs^2=-1\) share a size-two orbit, and the others have size four. This saves up to a factor of four in distinct term evaluations if the representatives can be generated cheaply.

There is an exact exceptional address on either coset. If \(zs^2=-c\), then \(st=\pm i\) where \(i^2=-1\). Since \(p\equiv1\pmod8\), both \(i\) and \(-i\) are squares, and \(\chi(-c-1)=1\). Hence \(V_s(z)=R\). Locating such an address requires solving \(s^2=-c/z\). This is a route outside the fixed-address model.

## Low-order correlations

Write \(Y_j=\epsilon_j V_{s_j}(ct^2)\) for \(T\) addresses distinct modulo sign, with \(\epsilon_j=\pm1\). Temporarily replace any zero vote by \(+1\). Restoring the actual convention costs at most \(4T/(p-1)\) in correlation, since each address can vanish for at most two nonzero values of \(t\).

For a nonempty subset \(A\) of size \(j\le d\) and \(b=0,1\), the product \(R^b\prod_{a\in A}Y_a\) away from zeros is a fixed sign times the character of

\[
t^b\prod_{a\in A}(c s_a^2 t^2-1).
\]

All roots are simple over the algebraic closure. The multiplicative Weil bound, with at most one omitted term and \(2j\) zero replacements, gives

\[
\left|\mathbb E R^b\prod_{a\in A}Y_a\right|
\le \delta_d=\frac{2d\sqrt p+2d+1}{p-1}
\le\frac{4d+2}{\sqrt p}.
\]

Also \(\mathbb E R=0\). For any polynomial \(H\) of degree at most \(d\) on the sign cube, reduce all even powers and use its Walsh expansion. There are at most \((T+1)^d\) subsets of size at most \(d\). With \(U\) independent fair signs, Parseval and Cauchy–Schwarz therefore give

\[
\left|\mathbb E H(Y)-\mathbb E H(U)\right|,\quad
|\mathbb E R H(Y)|
\le\delta_d(T+1)^{d/2}\|H(U)\|_2. \tag{1}
\]

For arbitrary bounded decoding take \(d=T\) and use the exact count \(2^T\) instead. This costs at most \(2^{T/2}\delta_T+4T/(p-1)\) in correlation. For \(T\le330{,}000{,}000\) and \(\sqrt p\ge2^{166096376}\) it is below \(2^{-1{,}000{,}000}\).

## A polynomial envelope for majority

For a positive integer \(m\) take \(T\ge2m+1\). Smaller blocks in the table below are covered by arbitrary decoding. Write \(X=\sum U_j\). The degree-\(j\) elementary symmetric polynomial of \(U\) depends only on \(X\). Denote it by \(K_j(X)\). Its generating function is

\[
\sum K_j(x)u^j=(1+u)^{(T+x)/2}(1-u)^{(T-x)/2}.
\]

By orthogonality of the Walsh monomials, \(\mathbb E K_j(X)K_k(X)=[j=k]\binom Tj\). Form the even polynomial

\[
D=\sum_{j=0}^{2m} K_j(0)^2/\binom Tj,
\qquad Q(x^2)=D^{-1}\sum_{j=0}^{2m} K_j(0)K_j(x)/\binom Tj .
\]

It satisfies \(Q(0)=1\), \(\mathbb E Q(X^2)^2=1/D\), and \(\mathbb E Q(X^2)h(X)=h(0)/D\) for any polynomial of degree at most \(2m\). Thus \(xQ(x^2)\) is orthogonal to every polynomial of degree below \(2m+1\). For degree at most \(2m-1\) apply reproduction to \(xh(x)\), and for \(x^{2m}\) use symmetry. Consequently \(xQ(x^2)\) is proportional to \(K_{2m+1}(x)\), whose zeros are simple and real by orthogonality. Indeed, if the number of sign changes in the open support interval were smaller, multiplying by the polynomial vanishing simply at those sign changes would give a fixed-sign product with positive absolute mean. It follows that all \(m\) roots of \(Q\) are positive. Hence \(Q(-u^2)\ge1\) for real \(u\).

Since \(K_{2j}(0)=(-1)^j\binom{T/2}{j}\), including generalized binomial coefficients for odd \(T\),

\[
\frac{\binom{T/2}{j}^2}{\binom T{2j}}
=\frac{\binom{2j}j}{4^j}\prod_{a=0}^{j-1}\frac{T-2a}{T-2a-1}
\ge\frac{\binom{2j}j}{4^j}.
\]

Summing gives \(D\ge(2m+1)\binom{2m}m/4^m\). Also \(\binom{2m}m/4^m\ge1/(2\sqrt m)\) by induction.

An explicit odd polynomial of degree at most \(4m-1\) is

\[
P(x)=\frac2\pi\int_0^\infty \frac{x}{x^2+u^2}
\left(1-\frac{Q(x^2)^2}{Q(-u^2)^2}\right)\,du .
\]

The bracket cancels the denominator \(x^2+u^2\) as a polynomial in \(x^2\). Coefficient integrability follows by interpolation at finitely many fixed nonzero \(x\), since there the integrand is bounded near zero and \(O(u^{-2})\) at infinity. The integral without the bracket equals \(\operatorname{sign}(x)\) for nonzero \(x\). As \(Q(-u^2)\ge1\), this gives the pointwise sandwich

\[
|\operatorname{sign}(x)-P(x)|\le Q(x^2)^2 .
\]

At zero it holds for either tie choice.

For a degree-\(k\) polynomial \(f\) on fair signs, \(\mathbb E f^4\le9^k(\mathbb E f^2)^2\). Split \(f=g+U_j h\) and induct on the number of variables. Writing \(G=\mathbb E g^2,H=\mathbb E h^2\), Cauchy–Schwarz on \(6\mathbb E g^2h^2\) bounds the fourth moment by \(9^k(G^2+2GH+H^2/9)\). Thus \(\|Q(X^2)^2\|_2\le3^{2m}/D\) and \(\|P(X)\|_2\le1+3^{2m}/D\).

Apply (1) to \(P\) with the target and to \(Q^2\) without it, using \(d=4m\). For majority \(F\) of the original votes,

\[
|\mathbb E RF|\le
\frac1D+\delta_{4m}(T+1)^{2m}(1+2\cdot3^{2m}/D)
+\frac{4T}{p-1}.
\]

The last two terms sum to less than \(2^{-4{,}000{,}000}\) in each row. The exponent checks use \(\sqrt p\ge2^{166096376}\). The alignment column rounds each upper bound upward.

| \(m\) | Maximum address count | Alignment below |
| ---: | ---: | ---: |
| 1,000,000 | \(2^{72}\) | 50.05% |
| 20 | \(2^{4{,}000{,}000}\) | 59.728% |
| 9 | \(2^{9{,}000{,}000}\) | 64.189% |
| 8 | \(2^{10{,}000{,}000}\) | 64.977% |

## Exhaustive small checks

Use all labels in each coset, count ties as half correct and choose the better orientation separately. The blocks are addresses 1 through 127, address 1 plus the first 63 disjoint reciprocal pairs modulo negation, and a random set of 127 representatives without replacement using seed 20261222. Each cell lists square and nonsquare coset alignment in percent.

| Prime | Consecutive | Reciprocal | Random |
| ---: | ---: | ---: | ---: |
| 353 | 98.01 / 83.52 | 97.16 / 85.23 | 98.58 / 81.82 |
| 641 | 88.28 / 56.56 | 88.13 / 59.38 | 87.81 / 55.63 |
| 11,777 | 52.42 / 58.25 | 52.31 / 56.96 | 52.96 / 58.08 |
| 40,961 | 50.73 / 54.84 | 51.08 / 54.83 | 50.76 / 54.50 |
| 59,393 | 52.06 / 53.25 | 51.81 / 53.05 | 52.05 / 53.16 |
| 163,841 | 50.12 / 52.26 | 50.24 / 52.29 | 50.17 / 52.30 |

The replay verified 493 exact rational kernel identities on seven signed-sum grids, the second moments, 40,640 inverse identities and all exceptional address signs for five primes. Runtime was 0.292 CPU seconds on one low-priority Apple M4 thread with NumPy 2.5.1. No Colab resources were used.

~~~sh
rtk proxy nice -n 19 python3 -B proth_diffusion_blocks.py
~~~
