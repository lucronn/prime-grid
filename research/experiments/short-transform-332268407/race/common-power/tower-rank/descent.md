# A lower bound for descending one weighted parity through the tower

Use the series \(Y_i,V_i\) from the [tower rank proof](proof.md)
and the [Lambert equations](../tower.md).
Let \(m=332192808\), \(T=2^m\), \(I=m+26\),
\(B(t)=\sum_{a\ge1}t^{4^a}\), and \(U\) be any nonempty subset of
the odd integers \(1\le u<2^{28}\). Consider the single bit
\[
  \bigoplus_{u\in U}[t^{Tu}]V_I(t) B(t).
\]

Expanding one layer at a time by the recurrence below and merging
identical coefficient requests by XOR leaves at least
\[
  |U|\,2^{m-2-i}
\]
distinct requests at every layer \(3\le i\le m-2\).
At \(i=m/2\) this is at least **\(2^{166096402}\)**, including
when \(U\) has just one element. This rules out literal enumeration of
the merged requests. A symbolic sum, an extra identity between different
requests or early evaluation of whole groups could still bypass it.

## Why these weights apply

Let \(F(q)=\Delta(q)B(\Delta(q))\), the generating function for
positive odd/even two-square representations modulo two. Using the
Lambert description \(x_I(q)=\sum_{b>0,\ b\equiv\pm1\bmod 2^{I+2}}
q^b/(1+q^b)^2\), the term \(b=1\) gives
\[
 V_I(\Delta(q))=\Delta(q)/x_I(q)
   \equiv \Delta(q)(q^{-1}+q)\pmod{q^{2^{I+2}-2}}.
\]
Multiplication by \(B(\Delta)\) brings the precision to \(2^{I+2}+2\).
The extra term \(q\Delta B(\Delta)\) is supported on exponents 2
or 6 modulo 8 and drops out at multiples of \(T\). For any positive
\(n\), all exponents of \(\Delta^n\) have 2-adic valuation \(v_2(n)\),
by Frobenius and the odd support of \(\Delta\). Also
\(\Delta(q)^T=\Delta(q^T)\). Thus for the odd positions \(u<2^{28}\),
\[
 [q^{Tu+1}]F(q)=
 \sum_{\substack{1\le v\le u\\v\text{ odd}}}
 ([q^u]\Delta(q)^v) ([t^{Tv}]V_I(t)B(t)).
\]
The change of basis is unit triangular since \(\Delta=q+\cdots\).
Every nonempty XOR of original positions therefore gives a nonempty
set \(U\) of transformed positions. The sets can have different sizes.

## One step and its surviving paths

A request \((p,n)\) at layer \(j\) means \([t^n]Y_j^p\).
Initially \(p=1\) and \(n=2^{m-1}u-2^{2a-1}\ge0\) for all \(u\in U\)
and \(a\ge1\) within range, because \(V_I=Y_I^2\).
Writing \(d_j=2^j-1\), the identity \(Y_j=Y_{j-1}(1+t^{d_j}Y_j^2)\)
gives \(Y_j=Y_{j-1}C(t^{d_j}Y_{j-1}^2)\) where \(C=1+zC^2\).
Over the integers the Catalan coefficient formula is
\[
 [z^r]C^p=\frac{p}{p+2r}\binom{p+2r}{r}.
\]
All powers \(p\) encountered are odd. By Lucas' theorem the coefficient
is odd exactly when the binary expansions of \(r\) and \(p+r\) have
no common 1. Each such \(0\le r\le n/d_j\) generates
\((p+2r,n-rd_j)\) at layer \(j-1\).

Fix \(u\) and choose \(a=2\). For each subset
\(S\subseteq\{i+1,\ldots,m-2\}\), take \(r_j=1\) at its members and
zero at every other layer. Both choices pass the bit condition,
and the total cost is at most \(2^{m-1}-2^{i+1}\le n\). With
\(X=\sum_{j\in S}2^j\), the resulting request is
\[
 (1+2|S|,\ 2^{m-1}u-8-X+|S|).
\]
Any other path to the same request from \(u',a'\) must have
\(\sum r'_j=|S|\). Its weighted sum \(X'=\sum 2^j r'_j\) is divisible
by \(2^{i+1}\), as is \(X\). Equality of the second coordinates
therefore requires \(2^{2a'-1}\equiv8\bmod 2^{i+1}\), forcing
\(a'=2\) for \(i\ge3\). Now \(X'=X+2^{m-1}(u'-u)\).
Since \(0\le X<2^{m-1}\), a smaller \(u'\) gives \(X'<0\), and a
larger one gives more than \(|S|\) one-bits. Both are impossible for a
sum of \(|S|\) powers of two. Hence \(u'=u\) and \(X'=X\). Binary
addition of \(|S|\) powers to a value with \(|S|\) one-bits has no
carries, so the path is unique. Every displayed request survives XOR.

[Small replay](descent.py) · [Recorded state counts](descent.json)

Run `python3 -B descent.py` for 28 nonempty subset checks at
\(m=8,9,10,11\). The program verifies explicit witness membership
after all merges, compares bit tests with integer Catalan coefficients,
and evaluates the 12 individual parity bits against direct two-square
counts. Here \(u\in\{1,3,5\}\), where the triangular change is the identity
because \(\Delta=q+O(q^9)\).
