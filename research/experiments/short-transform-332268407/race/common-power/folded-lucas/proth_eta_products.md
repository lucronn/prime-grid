# A known 32-byte term and an exact reduction to proper cofactor pairs

The [twelve parity tables](proth_eta_histogram.md) now have a verified
contribution from **1,180,591,620,717,717,809,100** distinct large
factor pairs. Almost all are from one known composite. Computing the
entire contribution there required only one parity bit. The remaining
sum can be restricted to **5,825,802 labels** and to factor pairs
with equal small-prime parts on the two sides. On the 5,262,516
eligible labels this still requires the unknown proper divisor counts.

[Replay](proth_eta_products.py) · [Native prime-power sieve](proth_eta.cpp)

## Grouping all smooth divisors

Set \(n_t=1+2^{332192807}(2+3t)\), \(T=2^{26}\), \(L=3T\), and
\(Z=2^{28}\). Factor \(n_t=S_tR_t\) where \(S_t\) contains every
prime power at primes through \(Z\). Then \(S_t\) is the smooth part.
The native sieve computes \(\tau(S_t)=\prod_{p\mid S_t}(1+v_p(n_t))\)
from the [lifted trial progressions](proth_eta.md). Each divisor of
\(S_t\) contributes once as the smaller side of a pair.

The size check matters here. Each prime power fits within 125 bits
by the checked higher-lift limit. Until the divisor count exceeds
65,535 there can be at most 15 distinct primes, since each contributes
a factor of at least two to that count. The smooth part therefore
fits within 1,875 bits on these labels. Only two labels exceeded the
two-byte counter. For them the replay continues with exact integer
multipliers, checking the remaining prime powers modulo \(p^{e+1}\).
The resulting size bound for all labels is **2,376 bits**. This is
much smaller than either candidate square-root bit length or the
5,170-bit width used in the [Pfaffian bound](proth_eta_pfaffian.md).

| Contribution | Pairs |
|---|---:|
| Labels with counts at most 65,535 | 773,283,911 |
| Label 682 | 1,048,576 |
| Label 174,762 | 137,438,953,472 |
| All smooth divisors | 138,213,285,959 |
| Already present in the small prefix | 468,424,548 |
| Additional pairs with smaller side above \(L\) | 137,744,861,411 |

All smaller sides below \(L\) are included since \(L<Z\), and \(L\)
is even. The original parity bitmap for square \(S_t\) matched the
count modulo two at every position. The original trial survivor
bitmap matched \(\tau(S_t)=1\). The rebuilt totals and both checksums
agreed twice. The low-priority native runs took 30.61 and 68.47 seconds
elapsed under different system loads.

## Disjoint further contributions

1. The [30-bit](proth_eta_band.md) and [31-bit](proth_eta_band31.md)
   records are on labels with \(S_t=1\). Across both archives,
   548,008 labels have one recorded prime, 15,856 have two, 292 have
   three, and seven have four. Use all \(2^j-1\) nonempty subset
   products at a label with \(j\) records. This adds 597,725 pairs.
   The parity is one per label. Direct folding and bitmap reduction
   agreed on all rows.
2. Ten remaining [smooth-order factors](proth_eta_smooth.md) and
   two algebraic pairs supply one contribution each on twelve more
   labels with \(S_t=1\). The two algebraic pairs have smaller operands
   above the 5,170-bit cutoff.
3. At label 174,762 the [70-factor calculation](proth_eta_bundle.md)
   includes the entire \(2^{37}\)-divisor smooth family. Subtract this
   overlap. Each nonempty optional group adds \(2^{37}\) pairs, an
   even number, so the new rows are zero. With the certified
   5,170-bit selection the increment is 9,227,086,599,450,263,552.
   With all products it is \(2^{70}-2^{37}\).

Thus **9,227,086,737,195,722,698** distinct large pairs are certified
inside the 5,170-bit slice. Without that cap the disjoint subtotal is
the number at the top. Each large smaller operand identifies a unique
label via \(h=-2^{-m}\bmod a\), since \(h<L<a\). Counting the
products requires no expansion of the represented pairs.

## Which labels still matter?

On the 6,389,977 labels with square \(S_t\), the rough cofactor \(R_t\)
is nonsquare since \(n_t=2\bmod3\). Thus
\[
 \tau(n_t)/2\equiv\tau(R_t)/2\pmod2.
\]
Every other label already has zero raw parity by the
[small-prime exclusions](proth_eta.md). The 564,163 labels in the
two archives and the twelve additional labels also have zero raw
parity. A valuation-one prime would need a square complementary factor
for odd parity. The checks rule this out, including at all 42 special
cases with an archived prime.

The two remaining algebraic cases have two coprime nonsquare sides.
At label 1,568,424 use \(x=133\cdot2^{(m+1)/3}\) and the factors
\(x+1,x^2-x+1\). Their gcd divides 3 and \(x=1\bmod3\). Their residues
10 and 7 modulo 11 are nonsquares. At label 47,601,666 the
[quartic factors](proth_eta_quartic.md) differ by \(4v\) and are odd
units modulo \(v\). Their residues 5 and 6 modulo 7 are nonsquares.
Divisor counts multiply for coprime factors, so both raw parities
are even. This resolves the last two of the 44 removed special cases.

Subtracting those 564,175 labels leaves **5,825,802**, of which
5,262,516 are eligible and 563,286 are other potential raw hits.
The combined known rows, including the prefix, are exactly the
residue histograms of this set. On it the endpoint pair of \(R_t\)
supplies the one known bit per label.

The only missing sum is one occurrence of label \(t\) for each
\(1<d<e,\ de=R_t\) in this set. Equivalently, in the original pair
graph keep pairs for which both operands have **identical valuations
at every prime through \(Z\)** and both have a factor above \(Z\).
Indeed \(a=\sqrt{S_t}d,\ b=\sqrt{S_t}e\) is a bijection.
The replay compares these two predicates and direct divisor parity
on 119 small examples. Arithmetic on unknown \(R_t\) is the open step.

## File format

The [histogram layout](proth_eta_histogram.md) packs 256 bits in
ascending modulus order. The known large contribution alone is

~~~
c3420ed43ab7d0cba1d3c42af67df71e6916d02ab62944c78bd04134fe2ce73e
~~~

Including the small prefix gives

~~~
d47b8fba73713e86184a9e3be8cbc882c9ba697e66b14b63ccb34933097ad278
~~~

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_products.py
~~~

Add --rebuild to regenerate the smooth counts. Use --residual PATH
for a 32-byte file of the missing proper cofactor rows. The replay
XORs it with the second value, decodes under the two-hit assumption
and applies the eligibility mask. A synthetic file decoded labels
9 and 149, retaining only 9 as expected. The original histogram
program still accepts the entire large contribution via --tail PATH.
