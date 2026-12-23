# One index modulo the candidate product

For any nonempty subset \(I\) of the [26-bit sieve survivors](proth_cm58wrapfirst.md)
define
\[
 \begin{gathered}
 N=2^{26},\quad 0\le i<N,\quad M=332192807,\quad Z_0=2^M,\quad c=29Z_0,\\
 s(X)=3073+6X,\quad k(X)=29s(X)^2,\quad F(X)=1+cs(X)^2,\\
 s_i=s(i),\quad k_i=k(i),\quad n_i=F(i),\quad
 r=|I|,\quad G(X)=\prod_{i\in I}(X-i),\quad H=\prod_{i\in I}n_i.
 \end{gathered}
\]
Each prime factor of each \(n_i\) exceeds \(N\). This lets us
compute the algebra of the two simultaneous equations \(F=G=0\)
exactly, even at repeated prime factors. With pairwise coprime
labels there is one common root \(J\bmod H\), and the Jacobi
signs of both derivatives there are fixed. A height bound below
also covers probes involving the large known power of two.
[Integer replay](proth_cm58wrapindex.py)

## The common roots and the denominator check

Write \(R=\mathbf Z/H\mathbf Z\). Every difference of two
distinct indices is a unit in \(R\). Thus evaluation at the
indices gives \(R[X]/G\simeq R^r\) by CRT. Imposing \(F=0\)
gives
\[
         R[X]/(F,G)\ \simeq\ \prod_{i\in I}\mathbf Z/n_i\mathbf Z.       \tag{1}
\]
This also explains why a polynomial identity at one index
modulo its full label holds at each proper prime divisor of
that label. The ability to choose a different index in a
different component depends on which labels share a prime.

Form the integer pair \(A,B\) by multiplying in the quadratic
ring with \(w^2=-c\),
\[
 \prod_{i\in I}(1+s_iw)=B+Aw,\qquad B^2+cA^2=H.                         \tag{2}
\]
For each \(i\), both \(w=\pm1/s_i\bmod n_i\) are valid
substitutions since \(cs_i^2=-1\bmod n_i\). They give
\[
          A\equiv s_i B,\qquad
          B\equiv\prod_{j\ne i}(1+s_j/s_i)\pmod{n_i}.                    \tag{3}
\]
Consequently \(B\) is a unit modulo \(H\) exactly when the
labels are pairwise coprime. Indeed, a shared prime \(p\)
divides \(s_i^2-s_j^2\) but cannot divide \(6(i-j)\), so it
divides \(s_i+s_j\). Conversely a prime of \(n_i\) dividing
that sum also divides \(n_j\). This test includes overlaps
above the sieve bound. Their [known support](proth_diffusion_fareysharing.md)
lies in \(N<p\le402656248\), using
\((s_i+s_j)/2=3073+3(i+j)\).

When \(B\) is a unit, set
\[
                J=(A/B-3073)/6\bmod H .
\]
It satisfies \(J=i\bmod n_i\) for every \(i\), hence is the
unique common root by (1) and ordinary CRT. As an ideal in
\(R[X]\) one has \((F,G)=(X-J)\). For a direct check work
modulo \(F\) and put \(w=cs(X)\), so \(w^2=-c,\ s(X)w=-1\).
Then
\[
                (-6w)^r G(X)=B+Aw=w(A-Bs(X)).
\]
Both \(w\) and 6 are units. The right side is a unit times
\(X-J\) precisely in the unit-denominator case.

The exact rational lift \(j_*=(A/B-3073)/6\) satisfies
\[
                 F(j_*)=H/B^2 .
\]
This follows from (2) over the rationals regardless of
coprimality, since \(B\equiv1\bmod c\) is nonzero. Dividing
by \(H\) gives a reciprocal square. Its reduction modulo
\(H\) requires \(B\) to be a unit. An arbitrary integer
representative of \(J\) need not give the same quotient.

## Shared factors and cancellation of content

The content \(g=\gcd(A,B)\) accounts for the nonunit denominator through
\[
 g=\prod_{i<j,\ i,j\in I}\gcd(n_i,n_j),\quad A'=A/g,\quad B'=B/g,
 \quad H'=H/g^2=B'^2+cA'^2.
\]
Each shared \(p>N\) occurs in at most two labels, since
\(F\) has two roots modulo \(p\) and the index range is
shorter than \(p\). Its pair has \(p\mid(s_i+s_j)/2<p^2\),
so \(\nu_p(n_i-n_j)=1\). The pair factor in (2) has
coordinates \(1-cs_i s_j,\ s_i+s_j\), both divisible by
\(p\), the second exactly once. Every other factor has norm
prime to \(p\), so multiplication by it preserves this
content valuation. By (3) no other prime can divide the
content. In particular \(g\) is squarefree.

The reduced labels \(n_i'=n_i/\gcd(n_i,g)\) are pairwise
coprime with product \(H'\). Equation (3) implies
\(A'\equiv s_i B'\bmod n_i'\). Since \(\gcd(A',B')=1\)
and \(\gcd(c,H')=1\), the denominator \(B'\) is a unit
modulo \(H'\). Thus the reduced quotient packs the indices
modulo the reduced labels. The original equations \(F=G=0\)
can still have several common roots modulo \(H'\).
When \(p^2\mid n_i,\ p\parallel n_j\), a factor \(p\)
remains in \(H'\) and both original indices are roots modulo
\(p\). One may discard both known composite labels in each
overlap before forming a new product.

## Jacobi cancellation

Use parentheses for Jacobi symbols. For pairwise coprime labels,
\[
 \left(\frac{A}{H}\right)=\left(\frac{B}{H}\right)
 =\left(\frac{G'(J)}H\right)=1,\qquad
 \left(\frac{F'(J)}H\right)=(-1)^r.                                    \tag{4}
\]
Indeed \(n_i\equiv1\bmod8\), so sign and powers of two in a
numerator have no effect. Quadratic reciprocity gives
\((s_i/n_i)=(c/n_i)=1\), as \(n_i\) is one modulo both
\(s_i\) and 29. In (3) each pair contributes
\(((s_i+s_j)/(n_i n_j))=1\) since \(n_i\equiv n_j\bmod s_i+s_j\)
and these residues are units there. For \(G'(i)\) the two
opposite differences similarly contribute one. Finally
\(F'(i)=12cs_i\) and \((3/n_i)=-1\) since \(n_i=17\bmod24\).
The derivative products over the individual labels have the
same signs even with overlaps.

The signs of the reduced coordinates are
\[
 \left(\frac{A'}{H'}\right)=1,\qquad
 \left(\frac{B'}{H'}\right)=\left(\frac{-1}{g}\right).
\]
Here \(H'\equiv1\bmod8\) since \(g\) is odd. Reducing \(H'\)
modulo the odd part of \(A'\) gives a unit square. Reducing
modulo \(|B'|\) gives \(c\) times a unit square. Because
\(gB'=B\equiv1\bmod 8\cdot29\), reciprocity gives
\((c/|B'|)=(c/g)\), using \(c=29\cdot2^M\). Each prime of
\(g\) sees \(-c\) as a square, giving the last identity.
The trivial modulus one has symbol one.

## Pooled reciprocity for every offset

Extend \(n_t=F(t)\) to all integer \(t\). For the original
pairwise coprime labels one has
\[
 \boxed{\quad
 \left(\frac{J-t}{H}\right)=\left(\frac{G(t)}{n_t}\right),
 \qquad \gcd(H,J-t)=\gcd(n_t,G(t)).\quad}                              \tag{5}
\]
In the two left sides one may instead use the products of
\(((i-t)/n_i)\) and \(\gcd(n_i,i-t)\), respectively. Those
product versions are valid with overlaps too.

For the sign, \(n_i\equiv n_t\bmod i-t\), and both are one
modulo eight. Thus the local symbol is \(((t-i)/n_t)\)
by reciprocity, including a zero when \(t=i\). This removes
the sign \((-1)^r\) between the two product conventions.
The same congruence gives the local GCD identity. A prime
dividing \(n_t\) and some \(i-t\) divides \(n_i\), hence
exceeds \(N\) and cannot divide a second difference. Therefore
the GCDs multiply as in (5). A short offset can reveal only
prime factors of the index differences, except at \(t=i\)
where the whole known label divides the probe.

## Small-height probes and exact powers of a label

Consider a polynomial in the offset and the known large power,
\[
 P(X,Z)=\sum_{\substack{0\le u<N\\0\le v\le d}}
        a_{uv}\binom Xu Z^v,\qquad
 a_{uv}\in\mathbf Z,\quad C=\sum |a_{uv}|.
\]
All denominator factorials are units at the selected labels.
For one row let
\[
 Q_i=k_i^d P(i,-1/k_i)=
 \sum_{u,v}a_{uv}\binom iu(-1)^v k_i^{d-v}\in\mathbf Z .
\]
Since \(k_iZ_0\equiv-1\bmod n_i\), the local GCD and Jacobi
symbol for \(P(i,Z_0)\) are exactly those for \(Q_i\).
This uses \((k_i/n_i)=1\). The ordinary size bound is
\[
                 |Q_i|\le 2^{N-1+63d} C .
\]
It uses \(\binom iu\le2^i,\ k_i<2^{63}\). At
\(d\le4200000,\ C\le2^{480000}\) the bound is at most
\(2^{332188863}<2^{M+28}<n_i\). Thus the following statements
are equivalent under those bounds.

* The row value \(P(i,Z_0)\) is zero modulo \(n_i\).
* The integer \(Q_i\) vanishes.
* The polynomial \(P(i,Z)\) has \(1+k_i Z\) as a factor in
  \(\mathbf Z[Z]\), by primitivity and the rational root theorem.

For a nonzero row the largest \(h\) with
\(n_i^h\mid P(i,Z_0)\) is exactly the multiplicity of
\(1+k_iZ\) in the row polynomial. Indeed removing one such
factor decreases the coefficient absolute sum by a factor
of at least \(k_i-1\), by
\(\|(1+k_iZ)W\|_1\ge(k_i-1)\|W\|_1\).
Thus the remaining row satisfies the same height estimate.
Also, if more than \(\deg_X P+2d\) different rows are full
zeros, \(k(X)^d P(X,-1/k(X))\) vanishes identically by
degree. Then \(1+k(X)Z\) divides \(P(X,Z)\) over \(\mathbf Q[X,Z]\).

This range forces full-label zeros to come from ordinary
polynomial identities. It leaves open selective identities,
large-height operations and GCDs with a nonzero \(Q_i\) that
expose a proper divisor. For example at \(M=295,\ i=185\)
the probe \(1+k(X)Z+X+6\) has GCD 191 with \(n_i\).

## Integer checks

At \(M=9,35,127\), all 378 four-element subsets of the first
nine indices met the denominator conditions and matched (2)–(4),
the polynomial reduction modulo \(F\), an independent CRT
reconstruction and 1,890 tests of (5).
Three odd-size subsets checked the negative derivative sign.

| \(M\) | Indices | \(g\) | \(\gcd(g,H')\) |
| --- | --- | ---: | ---: |
| 7 | 15, 55 | 67 | 1 |
| 7 | 15, 55, 62 | \(67\cdot107\) | 1 |
| 25 | 14, 39 | 101 | 101 |

These three controls used \(N=64\) and checked coprimality
with \(64!\). The last has \(101^2\parallel n_{14}\) and
\(101\parallel n_{39}\). At \(M=511\), 27 Newton rows with
planted multiplicities zero, one and two verified the integer
residues and exact powers. The final replay took 0.156851 internal
CPU seconds, 0.21 seconds elapsed and 16,121,856 peak resident
bytes on one low-priority thread. Earlier checks were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_cm58wrapindex.py
~~~
