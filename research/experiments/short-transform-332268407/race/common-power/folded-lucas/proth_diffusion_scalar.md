# A single bivariate coefficient for every adaptive interval

I reduced each query of the [interval decoder](proth_diffusion_filter.md)
to one coefficient of the same rational function times an
endpoint-dependent polynomial. Two implementations agree on all
220 small intervals tested against direct sums of squares.
One scaled search selected 40,961, which passed both Proth's test
and a FLINT primality check. A second selected 2,561, which failed
both. The current expansion grows exponentially. A rank calculation
below explains the cost of keeping a recurrence for the whole range.

For \(1+29\cdot 2^{332192807}\) two other weights isolate the
single raw bit after removing known zero terms. One can remove
a further level using a cubic correction and four small factors.
The desired coefficient at full size is still unknown.
[Replay](proth_diffusion_scalar.py)

## The two polynomials

Use characteristic two. Put \(b=m-3,\ D=2^b,\ R=2^B\), with
\(B\) a freely chosen depth. Write
\[
 t=\Delta(q)=\sum_{x>0,\ x\ {\rm odd}}q^{x^2},\qquad
 A(t)=(t/Q(t))^{1/8},\quad S(t)=\sum_{j\ge0}t^{2\cdot4^j}
\]
where \(Q\) inverts \(\Delta\). For \(J(q)=t S(t)^8\) the bit
\([q^n]J\), at \(n=1\bmod8\), counts positive square pairs
with the odd coordinate first. Indeed \(S(t)^8=\sum_{y>0}q^{16y^2}\).
A prime in the progression requires a one. The
[final Proth test](proth_diffusion_filter.md) resolves composite passes.

Start at \(U_B=1,\ V_B=z\). For \(j=B,B-1,\ldots,1\) put
\[
 U_{j-1}=U_j^2+t^{2^j-1}V_j^2,\qquad V_{j-1}=U_j V_j,\qquad
 F=U_0+V_0,\quad G_B=\frac{V_0^2}{F}.
\]
The last two definitions refer to the completed recurrence.
The constant in \(z\) of \(F\) is 1. At a power of two \(Z\),
one can replace \(1/F\) by \(F^{Z-1}\) for extraction at \(z^Z\)
in \(G_B\), since \(F^Z=1\bmod z^Z\) and \(V_0^2\) starts at
\(z^2\). The same works with any larger power of two.

### Why this gives a weighted sum

Use the [quadratic theta tower](proth_eta_paths.md) and its
[Lambert representation](../tower.md). Write \(Y_a=\sum_{x\in
\mathbb Z,\ x=a\bmod4R}q^{x^2}\). For \(a=1,3,\ldots,2R-1\)
let \(W_{j,a}\) be the conjugate with index \(a\) of the
constant-one root at depth \(j\). The identities we need are
\[
 W_{0,a}=1,\qquad W_{j-1,a}=W_{j,a}+t^{2^j-1}/W_{j,a},\qquad
 W_{B,a}^2=\frac1t\sum_{r\in\mathbb Z} f(q^{a+4Rr}),\quad
 f(q)=\frac{q}{(1+q)^2}.
\]
For the last equality, the complementary Lambert progressions
at every lift satisfy the same quadratic by the telescoping
argument in the linked construction, which works for any odd
offset. Their leading orders after dividing by \(t\) are the
two distinct doubled orders of the theta roots, namely
\(a-1\) for the lower representative and \(4R-a-1\) for its
complement at the next lift. Equivalently the order at depth
\(j\) for the representative \(1\le a<2^{j+1}\) is
\((a-1)/2\) in \(W\). This follows by induction from the
theta ratios, since the new order increments by the difference
of the leading square exponents divided by \(2^{j+2}\).

Write \(w=W_{B,a}\). Starting the same recurrence homogeneously
at \((X,1)\) gives a monic polynomial
\(X^R F(1/X)\) with all \(R\) distinct roots \(w\), since the
ratio of the coordinates follows the map displayed above.
Hence \(F(z)=\prod_a(1+wz)\). The even and odd parts in \(z\)
are \(U_0,V_0\), so \(zF'=V_0\). If
\(C_a=\prod_{j=1}^B W_{j,a}^{2^{j-1}}\), the homogeneous
denominator at \(X=w\) is \(C_a\) by successive squaring.
Thus \(V_0(1/w)=C_a/w^R\). The ratio identity
\((W_{j,a}/W_{j-1,a})^{2^{j+2}}=Y_{j+2,a}/Y_{j+1,a}\),
using the modulus subscript from the
[theta field](proth_eta_field.md), gives
\[
                  C_a/w^R=(t/Y_a)^{1/8}.
\]
The coefficient of \(1/(1+wz)\) in \(G_B\) is exactly
\(V_0(1/w)\) by differentiation. The polynomial part has
degree at most \(R-2\), since \(\deg_z V_0=R-1\). Consequently
\[
 \boxed{g_n(t)=[z^n]G_B=\sum_a W_{B,a}^n (t/Y_a)^{1/8},
                      \qquad n\ge R-1.}                       \tag{1}
\]

For an independent recurrence let \(P_{B,e}=g_{eR}\), \(e>0\).
Take \(P_{0,e}=1\) at the start of the tower. Group siblings in
(1) using \(C_a w^{(e-1)R}\). For two roots \(x,y\) with
sum \(p\) and product \(s\), the odd power sum
\(x^{2e-1}+y^{2e-1}\) has coefficient
\(\binom{2e-2-l}{l}\bmod2\) on \(s^l p^{2e-1-2l}\), by the
quadratic recurrence for power sums. Lucas' criterion gives
\[
 P_{B,e}=\sum_{\substack{0\le l<e\\l\,\mathbin{\&}\,2(e-l-1)=0}}
       t^{(R/2)(R-1)l}P_{B-1,2(e-l)}.                         \tag{2}
\]

## All multipliers from the same coefficient problem

For the full progression take \(H=201326591,\ E=2^{28}\),
\(Z=ED,\ B=166096416\). For \(a=2i+1\) the order of its term
in (1) at \(n=Z\) is \(iZ-i(i+1)/2\). This is increasing up
to \(i=R-1\), so all noncentral terms start at \(Z-1>HD\).
Also \(W_{B,1}^Z=1+O(t^Z)\), and
\((t/Y_1)^{1/8}=A(t)+O(t^{2R^2-R})\). Since \(2R^2-R>HD\),
\[
                     g_Z=A(t)\pmod{t^{HD+1}}.
\]
Thus the series \(L(t)=C_0^b(S(t)g_Z(t))\), with \(C_0\)
keeping the even coefficients and halving their indices, gives
\([q^h]L(\Delta(q))=[q^{1+8Dh}]J\) for \(0\le h\le H\).
Indeed \(J/q=(AS)^8\), and \(C_0\) commutes with substitution
of the odd series \(\Delta\).

For any interval of labels \([l,r)\), let \(h=3r-1\) and
\[
 M_{l,r}(t)=(t/Q(t))^h\frac{1+Q(t)^{3(r-l)}}{1+Q(t)^3}
                          \pmod {t^{h+1}} .
\]
Then the raw XOR is exactly
\[
 \boxed{[z^Z t^{hD}]\,G_B(z,t) S(t) M_{l,r}(t)^D.}            \tag{3}
\]
In \(q\) the geometric quotient selects precisely the exponents
\(2+3j\) for \(l\le j<r\) at the requested coefficient \(h\).
Change variables using \(dt/t=dq/q\), which holds since every
square in \(\Delta\) is odd. This gives the displayed weight
against \(L\), then pulling it past \(C_0^b\) raises it to \(D\).

The weight admits a short expression at the much smaller height
\(h\). At depth 26 the Lambert sum \(tW_{26,1}^2\) differs
from \(f(Q)\) only from degree \(2^{28}-1\) on. Each ratio
\(W_{j,1}/W_{j-1,1}=1+x\) uses
\(x+x^2=t^{2^j-1}/W_{j-1,1}^2\), solvable by summing repeated
squares below the precision. Recover \(Q\) from \(f\) by
\(Q=\sum_{i\ge1} f^{2^i-1}\), since \(Q=f(1+Q^2)\).
The check through 255 agrees with direct inverse paths.
The large extraction in (3) is the open cost.

## One input at smaller depth

For the matched odd exponents let \(H=29,\ B=b/2+2\) and
\(e=24\) or 30. Set \(Z=eD\). In (1) terms from \(a\ge5\)
have order at least \(2Z-3>29D\). For the remaining terms
the leading Lambert summand suffices after powering because
the relative correction in \(W_{B,a}^2\) has order \(4R-2a\).
The relative correction in \((t/Y_a)^{1/8}\) has order
\(2R^2-aR\), beyond the needed precision in each term.
Let \(J(a,k)=[q^{a^2+8Dk}]J\). On changing \(t\) to \(q\),
the multiplier on the \(a\)-th series is the \(D\)-th power of
\[
 (q/t)^{29+e/2}\,q^{e(a-1)/2}(1+q^a)^{-e}.
\]
The remaining series is \((J/q^{a^2})^{1/8}\).
For \(a=1,3\) the possible negative exponent for \(a=3\) is
absent because \(J\) starts at 17. Using \(t/q=1+q^8+q^{24}
+O(q^{48})\) now gives
\[
 \begin{aligned}
 [t^{29D}]S g_{24D}&=J(1,29)+J(1,5)+J(3,5),\\
 [t^{29D}]S g_{30D}&=J(1,29)+J(1,27).
 \end{aligned}                                                \tag{4}
\]
Each auxiliary integer in (4) has a prime divisor \(p\) of
multiplicity one and a nonsquare cofactor, forcing zero by the
two-square formula. Here are the factors in the same order.

| \(m\) | \(1+5\cdot2^m\) | \(9+5\cdot2^m\) | \(1+27\cdot2^m\) | Raw target |
|---:|---:|---:|---:|---:|
| 27 | 23 | 7 | 7 | 1 |
| 93 | 13 | 7 | 5 | 1 |
| 1175 | 7 | 557 | 29 | 1 |
| 1191 | 419 | 7 | 7 | 0 |
| 332192807 | 7 | 11 | 32713 | Open |

The controls use base-three Proth proofs for the primes. At
1191 a first power of 82,889 has nonsquare cofactor. The table
uses the exact transformation to the known controls. The replay
also checks the polynomial procedure directly at small depths.

### A correction needed at one fewer level

Use \(B=b/2+1,\ R=2^B,\ R^2=4D\). Reducing the depth in (4)
adds terms from \(Y_1\). With \(s=q^{8D},\ y=q^R\), the extra
factor through the required degree is
\((1+s(y+y^{-1}))^{-1}\). This follows by writing the squares
\((1+4Rj)^2\) and dropping \(|j|\ge2\). It affects only the
\(k=29\) term. Powers \(s,s^2,s^3\) give eight extra indices
\(1+k2^m+8vR\), where \((k,v)\) run through
\((21,\pm1),(13,\pm2),(5,\pm1),(5,\pm3)\).
At \(m=27\) exactly one extra term survives, the prime
1,744,699,393. The shortcut of dropping the correction would
discard a prime.

For the prize exponent use the modified numerator
\[
                     V_0^2(1+t^{3R(2R-1)} z^{6R}).
\]
Indeed the second term reduces the requested \(z\) degree by
\(6R\). In (1) it multiplies each term by
\((t^{2R^2}/(tW_{B,a}^2)^R)^3\). For \(a=1\) this equals
\(s^3(y+y^{-1})^3\) through degree \(29D\), since
\(t^{2R^2}=s+O(s^9)\) and \(1/f(q^R)=y+y^{-1}\).
For \(a\ge3\) the initial order is too high to contribute.
This cancels the four offsets at \(k=5\) together. The four
remaining terms have the following independent witnesses at
the prize exponent. The last column gives a modulus where
\(p(1+k2^m+8vR)\) is a nonsquare.

| \(k\) | \(v\) | Factor \(p\) | Cofactor mod \(p\) | Witness modulus |
|---:|---:|---:|---:|---:|
| 21 | −1 | 3 | 1 | 7 |
| 21 | 1 | 302261 | 47822 | 5 |
| 13 | −2 | 51691 | 1595 | 5 |
| 13 | 2 | 11 | 6 | 5 |

The cubic adjustment is input dependent. At small \(m=7,9,11\)
it flips the answer relative to the deeper formula, exactly as
predicted by the remaining four offsets. The higher-depth
formulas (4) work on the full matched control set. A preliminary
trial scan on one shifted input used 4.14 user CPU seconds.
The cancellation above supersedes the scan.

## Exact size of a recurrence for a range

The denominator has one visible leading term in every \(z\)
degree \(0\le k\le R\). Indeed the order of \(W_{B,2i+1}\)
is \(i\) and the unique cheapest subset of \(k\) roots has
orders \(0,\ldots,k-1\). Thus
\[
                 \operatorname{ord}_t [z^k]F=k(k-1)/2.
\]
At the full interval height, more than \(2^{166096415}\) columns
already appear below the required precision. At depth 166096404
even the single label has all columns in range.

There is a sharper statement for a monic linear recurrence of
\(g_n\) with coefficients in \(\mathbf F_2[[t]]\), valid on
the whole tail \(n\ge N\ge R\) modulo \(t^L\).
Its **minimum order** is
\[
 \boxed{\#\{0\le k<R:\quad kN+k(k-3)/2<L\}.}                 \tag{5}
\]
To prove this consider the infinite Hankel matrix
\((g_{N+i+j})_{i,j\ge0}\). By (1) it is a Vandermonde matrix
times a diagonal matrix times the transpose. The diagonal
valuations are \(a_k=kN-k(k+1)/2\), strictly increasing.
Each minor of order \(s\) has valuation at least
\[
            d_s=\sum_{k<s}a_k+2\binom s3 .
\]
In fact in its Cauchy–Binet expansion each of the two determinants
is divisible by the corresponding Vandermonde product. The
difference of roots of distinct orders has the smaller order, so
each product costs at least \(\binom s3\). The leading principal
minor attains this bound uniquely on the first \(s\) roots.
The consecutive pivot valuations \(d_{k+1}-d_k\) are those in
(5).

For a monic recurrence of order \(s<R\), append its linear
combination as the last column by adding multiples of the first
\(s\) columns of the leading block of size \(s+1\). Expansion along
that column gives \(d_{s+1}\ge L+d_s\). Conversely solve the
first \(s\) recurrence equations exactly over the fraction field.
All coefficients are integral by the minor bound and Cramer's rule.
At every later row the error is a bordered minor divided by the
leading size-\(s\) determinant, with valuation at least
\(d_{s+1}-d_s\). At \(s=R\) use the polynomial with the \(R\)
roots. This proves both directions, including the zero-order
case when all entries vanish at the specified precision.

Take \(N=R,\ L=HD+1\). For all labels (5) exceeds \(R/2\)
and is about \(0.58114R\). For \(H=29,\ B=166096404\) it
equals \(R\). Starting the recurrence much later changes the
conclusion. At \(N=2^{28}D\) in the full problem it has order
one, but its initial value already contains the desired inverse
series. The bounds address explicit expansions and recurrences
over a full range. They allow a shortcut for the isolated
coefficient in (3).

## An alternative description of the denominator

In the limit over increasing \(B\), each \(z\) column stabilizes
\(t\)-adically. The first new layer changes \(U_B\) by
\(t^{2R-1}z^2\), giving agreement through \(t^{2R-2}\).
The product over roots has limit
\[
 F_\infty=\prod_{i\ge0}
 \frac{1+(q/t)^{1/2}zq^i+q^{2i+1}}{1+q^{2i+1}} .
\]
The Lambert formula gives each fixed factor and the increasing
orders make the product locally finite. Introduce
\(\xi+\xi^{-1}=z/\sqrt t\). By Jacobi's triple product and
\(\prod_{j>0}(1+q^j)\prod_{j>0,\ j\ {\rm odd}}(1+q^j)=1\)
in this characteristic,
\[
             F_\infty=\sum_{j\in\mathbb Z}\xi^j q^{j^2/2}.
\]
The coefficient of \(X^k\) in \(\xi^n+\xi^{-n}\) at
\(X=\xi+\xi^{-1}\), \(n=k+2l,\ k>0\), is
\(\binom{k+l-1}l\bmod2\) by the quadratic power sum recurrence.
Hence
\[
 [z^k]F_\infty=t^{-k/2}
      \sum_{l\ge0,\ l\,\mathbin{\&}\,(k-1)=0}q^{(k+2l)^2/2}.
\]
At \(k\) a power of two this is exactly \(t^{k(k-1)/2}\).
This describes a whole family of columns using only their leading
term. How to make the same simplification survive the division
by \(F\) in (3) remains open.

## Measurements

The first algorithm repeatedly multiplies the numerator by
\(F\) and keeps the even degrees in each variable, dividing both
indices by two. The denominator after sectioning is again \(F\)
because \(F^2=F(z^2,t^2)\). The second uses (2) and sections
only in \(t\). Both yield the same \(L(t)\) through height 29.
The final checks used direct integer square enumeration.

| \(m\) | \(B\) | Peak retained numerator terms | First method CPU seconds | Raw labels in increasing order |
|---:|---:|---:|---:|---|
| 8 | 5 | 437 | 0.00235 | 0001001000 |
| 9 | 6 | 1,588 | 0.01517 | 1000000110 |
| 10 | 6 | 2,949 | 0.03100 | 0100000100 |
| 11 | 7 | 11,979 | 0.46527 | 0000001001 |

The 55 nonempty intervals in each of the four rows agreed.
The [adaptive decoder](proth_diffusion_filter.py) used 19
queries across eight two-finalist runs. In the two odd-exponent
rows a separate test sieved by 5 and 7, then used at most
three queries and one finalist in each direction. Starting
from the left gave a composite at \(m=9\) because 1,025 has
raw parity one despite the factor \(5^2\). The next eligible
integer was 2,561. At \(m=11\) it selected 40,961 at label 6
and verified it. Starting from the right returned no finalist
in both rows. These are small arithmetic controls, with no
statistical inference at prize size.

Further checks passed on 518 denominator orders, 90 Hankel
pivots, 128 Jacobi columns through precision 255, and the
inverse substitution for the interval mask. The final replay
on one low-priority local thread took 1.4258 internal CPU seconds,
1.56 elapsed seconds and 50,511,872 bytes peak resident memory.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_scalar.py
~~~
