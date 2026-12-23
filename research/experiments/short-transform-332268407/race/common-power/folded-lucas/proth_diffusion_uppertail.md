# Pruning the upper branches at multiplier 29

For \(1+29\cdot 2^{332192807}\) the top two levels of the
[scalar calculation](proth_diffusion_scalar.md) expand into eleven
monomials. **Three suffice** once eighteen auxiliary indices are
certified zero. A six-term choice works on this input and on all
four matched controls. At one level deeper the shortest verified
choice already needs 29 terms under the stated factor checks.
The lower coefficient at prize size remains open.
[Replay](proth_diffusion_uppertail.py)

## The reduced numerator

Work in characteristic two with odd \(m\), \(b=m-3\), \(D=2^b\).
Use \(k=b/2,\ R=2^k,\ Z=32D\), so \(k=166096402\) at prize size.
Write \(t=\Delta(q)=\sum_{x>0\ {\rm odd}}q^{x^2}\),
\(S(t)=\sum_{j\ge0}t^{2\cdot4^j}\) and \(J(q)=tS(t)^8\).
Let \(G_k\) be the [same rational function](proth_diffusion_scalar.md)
at depth \(k\). For a chosen set \(P\), form
\[
 L_P(t)=S(t)[z^Z]\left(G_k(z,t)
       \sum_{(a,s)\in P}t^{2R^2a-Rs}z^{2Rs}\right).
\]
The required output is
\[
 [q^{29D}]L_P(\Delta(q)) =
      \bigoplus_{u=5,21,29}[t^{uD}]L_P(t).
\]
Indeed \(\Delta\) has only odd exponents, so a contributing power
of it must be divisible by \(D\). The three indices follow by
expanding through degree 29.

The choices are
\[
 P_3=\{(0,0),(1,1),(3,3)\},\qquad
 P_6=P_3\cup\{(4,2),(5,3),(7,7)\}.
\]
Thus the shorter multiplier is \(1+x+x^3\) with
\(x=t^{R(2R-1)}z^{2R}\). For the actual prize exponent both
choices give \([q^{1+29\cdot 2^m}]J(q)\), the raw positive
two-square parity. Every prime here gives one. A final
[Proth proof](proth_diffusion_filter.md) handles composite passes.

## How to evaluate the effect of deleting any subset

Starting at depth \(k+2\), apply the
[scalar power-sum recurrence](proth_diffusion_scalar.md) twice.
If the two digits in descending order are \(r_2,r_1\), the result
has \(a=4r_2+r_1,\ s=2r_2+r_1\). For \(a\le14\) the admitted pairs
are
\[
 (0,0),(1,1),(3,3),(4,2),(5,3),(7,5),(7,7),(8,6),(9,7),
 (12,6),(13,7).
\]
The test at a current column \(n\) is
\(r\,\&\,2(n-r-1)=0\). Only low bits matter here since \(r\le14\)
and the starting column \(Z/(4R)=8R\) is a large power of two.
For any digits \(s\le a\), so \(a\ge15\) gives
\(2R^2 a-Rs\ge15(2R^2-R)>29D\) when \(R\ge16\).

Use the [theta and Lambert coordinates](proth_eta_split.md)
\[
 Q=q^{2R^2},\quad y=q^R,\quad f(y)=y/(1+y)^2,\quad
 X=f(y)+\sum_{l\ge1}(f(Q^{2l}y)+f(Q^{2l}/y)),\qquad
 \Theta=\sum_{j\in\mathbb Z} Q^{j^2}y^j .
\]
For each retained pair the real lower column has the following
response, with multiplicities reduced modulo two,
\[
 B_{a,s}(Q,y)=\frac{\Delta(Q)^a X^{-s}}{\Theta},\qquad
 \bigoplus_{(i,v)\in{\rm supp}(B_{a,s})}
 [q^{N_{i,v}}]J(q),\qquad
 N_{i,v}=1+8R((29-2i)R-v).                                    \tag{1}
\]

To see this, the [partial fractions](proth_diffusion_scalar.md)
at \(Z-2Rs\) have all noncentral terms of order at least
\(Z-2Rs-1>29D\). The central root \(w\) satisfies
\(w^Z=1+O(t^Z)\) and \((tw^2)^R=X\). Also \(t^{2R^2}=\Delta(Q)\).
The central weight is
\((t/Y_1)^{1/8}=(t/q)^{1/8}/\Theta\) by expanding
\(Y_1=\sum_j q^{(1+4Rj)^2}\). Multiplication by \(S(t)\) leaves
\((J(q)/q)^{1/8}B_{a,s}\), proving (1).

The expansion is finite at the required height. Invert \(X\)
by multiplying it by \(y+y^{-1}\) to give constant coefficient
one in \(Q\). Its positive \(Q\)-degree terms have absolute
\(y\) degree at most the \(Q\) degree. The same property holds
for \(\Theta\) and for the inverses of these units. The
\(s\) extra factors \(y+y^{-1}\) are covered by the starting
\(Q\) order \(a\ge s\). Thus \(|v|\le i\) and \(i\ge15\)
cannot contribute for \(R\ge16\). All eleven responses together
give one through \(Q^{14}\). The individual responses reach 106
auxiliary positions beyond the desired \((0,0)\).

## Verified cancellations and a failed control

A prime \(p\) dividing \(N_{i,v}\) exactly once, with \(N_{i,v}/p\)
nonsquare, forces zero by the two-square formula. The replay
tests the first condition modulo \(p^2\) and uses a quadratic
nonresidue of \(pN_{i,v}\) for the second. It verifies the
factors again with the expression
\(1+(29-2i)2^m-8vR\).

For \(P_3\) the auxiliary terms surviving the XOR are as follows.
Within each row the primes match the \(v\) list in order.

| \(i\) | \(v\) | First-power prime divisors at the prize exponent |
|---:|---|---|
| 4 | −2, 2 | 302261, 3 |
| 7 | −7, −5, −3, −1, 1, 3, 5, 7 | 5, 37, 691, 3, 13, 5693, 3, 83 |
| 8 | −8, −4, 4, 8 | 28687, 11, 51691, 751 |
| 12 | −10, −2, 2, 10 | 31, 3, 67, 3 |

At \(m=27\), \((8,4)\) instead gives the prime 1,744,699,393.
Direct factorization shows that the other 17 auxiliary bits vanish.
The shorter choice therefore loses the prime 3,892,314,113.

For \(P_6\) only \(i=7,\ v=-5,-3,3,5\) and
\(i=12,\ v=-10,-2,2,10\) survive. The witnesses in this order are

| \(m\) | Factors at \(i=7\) | Factors at \(i=12\) | Raw target |
|---:|---|---|---:|
| 27 | 7, 23, 29, 7211 | 31, 3, 5, 3 | 1 |
| 93 | 7, 23, 71, 101 | 3, 277223, 3, 11 | 1 |
| 1175 | 4201, 29, 5, 3 | 41, 3, 25321, 3 | 1 |
| 1191 | 7, 173, 5, 379 | 13, 3, 1031, 3 | 0 |
| 332192807 | 37, 691, 5693, 3 | 31, 3, 67, 3 | Open |

The control bits follow from base-three Proth proofs or the
first-power factor 82,889 and a nonsquare cofactor at 1191.
The \(P_6\) formula gives the same bits by the witness identities.
At \(m=11\) a separate polynomial division of \(G_4\) through
\(z^{8192}\) compared all eleven individual columns to the
integer factorizations in (1). All agreed, and the full XOR was one.

### Minimum support with the available witnesses

Search odd primes through 302,261 and nonsquare witnesses at odd
primes through 47. At the prize exponent 13 of the 106 auxiliary
positions lack a certificate by this rule. Over the five inputs
43 positions lack one on at least one input. Form a binary matrix
with those positions as rows and the eleven responses as columns.
Require a zero vector there and a one at the central position.
Exhausting masks by increasing size gives \(P_3\) as the unique
minimum for the prize input and \(P_6\) as the unique common
minimum. This optimality is conditional on the given certificates
and on requiring every uncertified auxiliary weight to vanish.

## One more level

Take \(k=b/2-1,\ D=4R^2\) on the prize input. Now replace 29 by
116 inside \(N_{i,v}\) and retain \(i\le58\). At \(i=58\) only
\(v<0\) gives a relevant integer. The same order bounds apply
with \(R\ge32\). Each prior pair yields \((4a+r,2s+r)\) for
\(0\le r\le58-4a\) satisfying the power-sum condition at
\(n=32\sqrt D-2s\). The 104 paths merge to 96 columns modulo two.

Use all odd primes through 8,191 plus the eighteen prior factor
witnesses for \(P_3\), with the same cofactor rule. There are
292 positive auxiliary positions still requiring cancellation.
Exact binary elimination gives nullity eight. Testing every
kernel vector with the central bit set gives **one minimum of
29 monomials**, precisely the literal expansion of \(P_3\) one
level down. Its eighteen auxiliary positions are the earlier
ones under \((i,v)\mapsto(4i,2v)\). The pruning gain therefore
fails to repeat at this next step under these witnesses.
A method using additional relations among uncertified raw
coefficients could change the calculation.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_uppertail.py
~~~

One low-priority Apple M4 thread used 3.1589 internal CPU seconds,
6.89 elapsed seconds and 64,913,408 bytes peak resident memory.
GPU and Colab usage was zero.
