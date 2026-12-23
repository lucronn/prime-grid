# One exact additive statistic for the full product

A 3,225-bit residue would recover the prime count and, for one or two
hits, all the labels. It can be written as a ratio of two counts on
the original product with one input variable. It has no auxiliary
randomness, label variables or prescribed power tests.

I tested an evaluation shortcut using additive functions of the residues
already available. **64 known composite labels, measured relative to
label zero, generate the entire relevant group** at all powers of the
trial primes absent from the product and at the encoding prime.
Consequently an additive rule of this type that vanishes on the known
composites vanishes on every candidate. A fast evaluation of the ratio
remains open. [Replay and rank certificate](proth_divisor_derivative.py)

## The projection

Use the [family](proth_divisor_order.md) with \(m=332192816\),
\(B=2^m\), \(w=\prod_{i=0}^{25}p_i\), \(N=2^{26}\),
\(n_j=1+Bh_j\), \(P=\prod_j n_j\), and \(q=134217773\).
For a positive integer \(D\) put
\[
 A(D)=\sum_{r\mid D,\ r\ {\rm prime}}\frac1{r-1},\qquad
 L(D)=\sum_{r\mid D,\ r\ {\rm prime}}\frac{v_r(D)}{r-1}.
\]
The second is completely additive, meaning \(L(xy)=L(x)+L(y)\)
even when the factors overlap. In the 2-adic integers,
\[
 Bw L(P)\equiv Bw A(P)\equiv
 S=\sum_{j:\,n_j\ {\rm prime}}\frac{w}{h_j}
                    \pmod {2^{166094796}}.                        \tag{1}
\]
Cancel powers of two in any fraction before inverting its odd denominator.

For a proof take \(s=166098021\). Every input is below
\(2^{332196041}<2^{2s}\). A divisor \(r>1\) congruent to 1 modulo
\(2^s\) has cofactor also 1 modulo \(2^s\). If both exceed one the
product is too large. Every prime divisor of a composite therefore
has \(v_2(r-1)\le s-1\), contributing a multiple of \(2^{m-s+1}\).
A prime label occurs just once in \(P\), since it exceeds every
nonzero multiplier difference. Its contribution is \(w/h_j\).
This proves (1) with just a size argument. The
[descent](suffix.md) gives more precision than needed.

The exact maximum possible sum is bounded by
\(\sum_{h\mid w}w/h=\prod_i(1+p_i)<2^{3225}\), checked by integer
multiplication. The low 3,225 bits in (1) therefore give the ordinary
integer \(S\). In particular \(S=0\) detects an empty family.

## Recovering positions

The complementary label is \(x=N-1-j\). Its multiplier is
\(w/h_j\equiv(1+q)^x\bmod q^3\). Hence
\[
 S\equiv a+q\sum x+q^2\sum\binom{x}{2}\pmod{q^3}.
\]
The count \(a=S\bmod q\) is exact since \(N<q\). For at most two
hits the next digit is their exact sum \(s_1<q\). In the two-hit
case let \(s_2\) be the third digit. Then the two complementary
labels are the distinct roots modulo \(q\) of
\[
 X^2-s_1X+\binom{s_1}{2}-s_2.
\]
Subtract each from \(N-1\). For more hits apply the count to a
subfamily. Every candidate returned still needs the Proth test
and independent confirmation.

## A version with no explicit prime divisors in the input

For uniform residues \(0\le x<P\), let \(U\) count the units and
\(V\) count those with \(\gcd(x,P)\) a positive power of one prime,
excluding 1. Then
\[
                      A(P)=V/U .
\]
Indeed at \(r^a\parallel P\), there are \(r^{a-1}\) nonunits and
\(r^{a-1}(r-1)\) units. For exactly one nonunit component, the ratio
of counts is the sum of these local ratios. Equivalently define
\[
 F(z)=\sum_{x=0}^{P-1}z^{\omega(\gcd(x,P))}
     =\prod_{r^a\parallel P}r^{a-1}(r-1+z).
\]
Here \(\omega\) counts distinct prime divisors. Then
\(A(P)=F'(0)/F(0)\). Repeated factors cause no correction.

This ratio requires cancellation of a large common power of two.
The [lcm bound](proth_divisor_eliminate.md) gives at least 62,142,257
distinct prime divisors, so \(v_2(U)\ge62142257\). Forming two
ordinary low 3,225-bit residues of \(U,V\) gives two zeros, since
every summand in \(V\) still has all but one of these even factors.
At a squarefree semiprime \(D=ab\) with \(a,b\) prime, \(F(z)\)
equals \((a-1+z)(b-1+z)\). In particular even \(F'(0)\) is
\(a+b-2\), which together with \(D\) determines both factors.

A full average over cyclic orders also loses the signal. For every
positive \(k\), writing \(J_k\) for the Jordan totient,
\[
 \frac1{P^k}\sum_{d\mid P}J_k(d)A(d)
   =\sum_{r^a\parallel P}\frac{1-r^{-ak}}{r-1}.
\]
Use \(\sum_{d\mid t}J_k(d)=t^k\) to count the terms containing each
\(r\). Each summand on the right is a sum of inverse powers of an odd
prime, integral at two. Multiplication by \(Bw\) kills the entire
average at the required precision. In fact \((r-1)\mid J_k(d)\)
whenever \(r\mid d\), so arbitrary additional 2-adically integral
weights on the orders also vanish. Recovering the normalized
primitive term calls for a different calculation.

## Which residue shortcuts fail on this particular family

Let \(M'\) be any finite product of powers of the 401
[trial primes](proth_divisor_idempotent.md) and \(q\), at arbitrary
precision. Allow a function on the multiplicative semigroup generated
by the actual candidate residues modulo \(M'\), with values in any
additive group. Suppose its value on a product is the sum of its
values on the factors. If its value is zero on every known composite
label, it is zero on every label.

This rules out implementing the completely additive projection in
(1) by such a map when there is a prime to find. It applies even
if the output is a vector of arbitrary length. The claim assumes
additivity on the generated semigroup. It leaves open computations
using the exact input structure, other moduli or nonlinear processing
that only needs to work on the specified product.

### First the binary digits, wheel and encoding prime

The candidate \(n_0\) has factor 65,537, and \(n_5\) has factor 193.
Both are units at \(2,3,5,7,11,q\). Consider ratios \(n_j/n_0\).
They lie in \(1+2^{m+1}\mathbb Z_2\) and in \(1+p\mathbb Z_p\)
at the five odd primes. Since \(h_5-1=p_0 p_2-1\) has valuation
exactly one at all six primes, the ratio \(n_5/n_0\) generates each
of these groups at every finite precision. This follows by lifting
powers, as the order grows by a factor \(p\) at each additional digit.
The six orders are pairwise coprime, so the same ratio generates
their product. An additive map killing \(n_0,n_5\) therefore kills
all labels on these channels alone.

### Extending to the complete trial table

The trial replay found 333 primes dividing at least one label.
For any finite choice of powers of those primes, form a product of
known composite labels divisible by every chosen power, using
repetitions. Multiplication by this product sets all these channels
to zero and adds zero to the proposed answer. It suffices to handle
the remaining unit channels.

The other 68 primes are \(2,3,5,7,11\) and a set \(T\) of 63 primes.
On the first five and \(q\) use the ratio groups above. At each
\(r\in T\) use the full unit group. For an odd \(r\), its principal
part modulo \(r^a\) is cyclic of order \(r^{a-1}\) and its remaining
part cyclic of order \(r-1\). To prove generation at all finite
precisions it suffices to generate the quotient by \(p\)-th powers
for every prime \(p\) in the group orders. Indeed a proper subgroup
of a finite abelian group lies in a subgroup of prime index.

For each such \(p\) the replay uses one row per cyclic factor of
order divisible by \(p\), and one column per known composite ratio.
For \(u=n_j/n_0\) the coordinates are

* \((h_j-1)/2\bmod2\) on the binary principal part,
* \((u^{p-1}-1)/p\bmod p\) on the odd principal part at \(p\),
* the log of \(u^{(r-1)/p}\bmod r\) in the order-\(p\) subgroup
  when \(r\in T,\ p\mid r-1\).

The principal row uses \(u\bmod p^2\). The binary formula follows
from \((u-1)/2^{m+1}=(h_j-1)/(2n_0)\). For \(p\le1093\) a table
computes each log using any nonidentity value in the row as generator.
For larger \(p\) there is at most one such row. With no principal
row one nonidentity value suffices. For a principal row \(a_i\)
and group elements \(y_i\), choose \(a_j\ne0\). The rank is two
exactly when \(y_i^{a_j}\ne y_j^{a_i}\) for some \(i\).

Among the first 256 labels, 153 have a factor from 13 through 1,619.
Take the first independent columns at \(p=2\) in increasing label
order. These **64** columns attain full rank for all 188 primes.
The ranks sum to 415, including the following largest ones.

| Prime | 2 | 3 | 5 | 7 | 11 | 17 | 13 | 23 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Rank | 64 | 36 | 24 | 20 | 15 | 10 | 9 | 6 |

The binary rank proves minimality for generating this whole ratio
group. An independent implementation found the same basis, including
the final label 110, and verified all ranks. The SHA-256 of the
comma-separated decimal indices without spaces or newline is

    d6a8e7eb85be9137be872bf73f21274d904e6a36559fffc5b5760c49468a3cf3

Every ratio \(n_j/n_0\) thus equals a product of the 64 composite
ratios at the chosen finite precisions. Choose nonnegative exponents
using their finite orders and clear the denominators by multiplying
by powers of \(n_0\). After applying the common product that zeroes
the nonunit channels, both sides involve only candidate residues.
All labels except possibly \(j\) are known composite. This proves
the stated obstruction.

## Checks

The replay compared both sums with grouped Proth tests in 1,041
small cases, including 680 repeated prime components. It counted gcd
classes directly for 31 products and checked 1,030 synthetic sets
at the actual label width, including the sum of all complements.
An independent calculation agreed on 110 small families. One
low-priority CPU replay including the rank computation took about
three seconds. The 3,225-bit value for the actual product is unknown.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_derivative.py
