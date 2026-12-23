# Signs of inverse pairs in intervals

The ordered image of an interval under inversion loses the internal
pair parity by cancellation. A reciprocal resultant recovers it exactly.
There is a precision barrier to reading the answer solely from low
2-adic bits of its expanded coefficients. The example below uses
an [archived factor](proth_eta_erasure.md) in the
[binary screen](proth_eta_binary.md). [Replay](proth_eta_sign.py)

## What cancels in the permutation

Write \(W=2^m\) with \(m\ge3\), and let \(\iota(x)\) be the positive
inverse modulo \(W\). For an interval \(S\) of consecutive odd units,
write \(B=S\cap\iota(S)\), \(C=S\setminus B\). Let \(P\) count
transpositions inside \(B\), \(F\) be the set of fixed points there
and \(l\) count images of \(C\) below \(\min S\).

Let \(I(S)\) be the inversion count of the image sequence in increasing
input order. Its parity gives the sign of the bijection from the
ordered set \(S\) to the ordered set \(\iota(S)\). With zero-based
indices \(\rho_S\), one has
\[
 I(S)\equiv I(C)+\sum_{x\in F}\rho_S(x)
            +\binom{|F|}{2}+|F|l\pmod2 .
\]
Indeed \(I(B)=P\). A mixed pair \(x\in B,c\in C\) contributes
\([c<x]+[\iota(c)<\iota(x)]\bmod2\). These terms sum to
\(\sum_{x\in B}\rho_S(x)-\binom{|B|}{2}+|B|l\).
In each transposition the two inputs are equal modulo four, so their
indices have the same parity. Since \(|B|=2P+|F|\), the binomial term
cancels \(P\).

At \(W=64\), the intervals \(3,5,7,9,11\) and \(5,7,9,11,13\)
both have positive image sign. Only the second contains the inverse
pair \((5,13)\). The replay checks the identity on all 2,790
intervals at \(3\le m\le7\).

## A sign that does recover the parity

For an interval rectangle take
\[
 F(z)=\prod_{a,b}(z+1-ab)
     =\operatorname{Res}_u\left(\prod_a(u-a),\prod_b(z+1-ub)\right).
\]
For internal unordered pairs use the product over \(a<b\). With
\(\lambda=2^{2m-1}\), the answer for \(K\) pairs satisfying
\(ab=1\bmod W\) is
\[
 (-1)^K\equiv
 \frac{F(\sqrt\lambda)F(-\sqrt\lambda)}
      {F(\sqrt{-\lambda})F(-\sqrt{-\lambda})}\pmod4 .
\]
For each root \(x=ab-1\), the ratio
\((x^2-\lambda)/(x^2+\lambda)\) is a 2-adic unit. It is \(1\bmod4\)
for \(v_2(x)<m\) and \(-1\bmod4\) otherwise, by dividing out the
smaller power of two. Equivalently, if \(F=\sum c_jz^j\), then
\[
 K=\operatorname*{argmin}_j\big(2v_2(c_j)+(2m-1)j\big).
\]
Each linear factor has one strictly cheaper term at this weighting.
The product of those terms is uniquely cheapest and cannot cancel.
This also proves both identities for monic polynomials split over
\(\mathbf Z_2\), counting roots divisible by \(W\).

## Two adjacent intervals in the same binary bins

For \(m=332192807\), take the verified edge \(a=1073743397\),
\(t=40543234\), \(h=2+3t\), \(b_*=(Wh+1)/a\). Let \(s=m-41\),
\(n=2^s\), and
\[
 b_j=b_*-6(n-1-j),\quad x_j=ab_j-1,\quad 0\le j<n .
\]
The first interval contains exactly one hit, at its last point.
The adjacent interval \(b_j-6n\) contains none. Both consist of odd
integers equal to 1 modulo 3 and have the same log codes. Indeed
\[
 h/a-6/2^{40}< b/W < h/a+2^{-128}
\]
throughout their union. At scales \(2^{26},2^{27}\), the scaled binary
logs of these ratios are inside the upper half of the bins starting
at \(-210861538,-421723075\), respectively. The interval checks
include the margin for the normalized 63-bit squarings.

Write \(d=6a,\ F_k(z)=\prod_{j<k}(z-x_j)\), \(F=F_n\). At each
root \(v_2(F'(x_j))=V=2n-2-s\), since \(\binom{n-1}j\) is odd.
The two quadratic norms of \(F\) have valuation \(2V+2m-1=4n+77\).

The following monic integer polynomial \(G\) agrees with \(F\) in
the low **\(2^{332192728}+77\) bits of every coefficient**. Its
2-adic roots reduce modulo \(W\) to the roots of the adjacent interval,
so the two signs differ. The precision statement concerns an oracle
given only absolute coefficient residues of a split input. Exact
integer factors, interval endpoints and symbolic translations supply
additional information.

## A truncated translation

The falling-factorial binomial identity gives
\[
 F(z+dn)=\sum_{r=0}^{n}c_r F_{n-r}(z),\qquad
 c_r=\binom nr d^r\frac{n!}{(n-r)!}.
\]
Set \(B=2^{2s+2-m}=2^{332192727}\). Form \(G\) by keeping just
the terms with \(B\mid r\), including \(r=0\). For \(r>0\),
\[
 v_2(c_r)=2(s-v_2(r))+r+v_2(r!).
\]
At \(r=B\) this equals \(2B+77\), and for \(r\ge2B\) it is at least
\(4B-1\). These are the claimed common low bits, with equality in
the leading coefficient of \(G-F\).

To see why the shifted roots survive, let \(y_j=x_j-dn\). The
valuation of \(F_{n-r}(y_j)\) is at least
\(n-r+v_2((n-r)!)\), by taking a product of consecutive integers
times \(d\). Thus the omitted terms satisfy
\[
 v_2(c_r F_{n-r}(y_j))\ge V+2s+1-v_2(r)\ge V+m .
\]
For the first inequality use \(v_2\binom{n-1}{r-1}=0\). The second
uses \(B\nmid r\). Each difference \(y_j-x_i\) has valuation at most
\(s+1<m\), so replacing \(y_j\) by \(y_j+Wu\) multiplies each such
product by a polynomial congruent to 1 modulo 2.
Consequently \(G(y_j+Wu)/2^{V+m}\) has coefficients in \(\mathbf Z_2\)
and reduces to \(u+\text{constant}\) modulo 2. Its linear term
comes from the full translation \(F(x_j+Wu)\). Hensel lifting gives
one root in each of the \(n\) distinct classes \(y_j\bmod W\).

The replay compares exact norm ratios, minimizing indices and the
root shifts at \((m,s)=(9,5),(11,6),(13,7),(15,8)\). In these
examples the common precisions are 19, 21, 23 and 25 bits.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_sign.py
~~~
