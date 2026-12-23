# Reading a third hit from the same 32 bytes

The [twelve parity tables](proth_eta_histogram.md) can recover most
three-hit patterns as well as every pattern of size at most two. This
lets the [conditional discovery calculation](proth_eta_band31.md)
use just the first **55/64** of the original label interval. The prefix
has 4,521,892 eligible labels and 483,810 other possible hits, reducing
the number of labels needing proper cofactor counts by **820,100**.

| Input to the decoder | One or two hits alone, after allowances | Including three eligible hits |
|---|---:|---:|
| Original 67,108,864 labels | 50.6232% | 54.3152% |
| First 57,671,680 labels | 47.8020% | 50.0873% |

These are lower estimates under the specified prime-density, dependence
and square-factor assumptions **if the correct parity tables are supplied**.
The change saves 14.08% of the positions in the remaining sum. Its effect
on runtime depends on how that sum is computed. Computing it at prize
width still exceeds every demonstrated method's budget.

[Decoder](proth_eta_histogram.py) · [Reproduction and bounds](proth_eta_triples.py)
· [Class counts](proth_eta_classes.cpp) · [Ambiguity proof](proth_eta_alias.md)

## Decoding

Write \(T\) for the chosen interval length, \(L\) for the eligible count.
Each row at modulus \(q\) records the residues of the raw hit positions
modulo two. The file omits bin \(-1\). Restoring that bit so the row
has even parity adds one virtual position \(-1\) to every odd-size
support. First apply the [existing two-hit decoder](proth_eta_histogram.md).
A row containing four set bits rules out a support of size at most two.

Assume there are three distinct eligible hits \(x,y,z\), with no other
raw hits. Toggle the virtual bin in every restored row. A row with
three set bits supplies all three residues and their sum modulo \(q\).
Use Chinese remaindering if the product of these moduli exceeds
\(3(T-1)\). This determines the integer \(S=x+y+z\). A row with one
set bit \(r\) has two more entries at
\[
                         (S-r)/2\bmod q
\]
since every modulus is odd. This also covers a triple collision.
The complete multiset of residues is now known at each row.

List the three possible residues of one position at each of the
largest moduli, retaining only the distinct values. Combine by CRT
until the modulus exceeds \(T-1\). The largest five have product
58,642,669, enough for the prefix. The full interval uses six.
At most 243 or 729 labels require further checking. Filter them by
the remaining rows and the eligibility mask. Given two retained labels
the third is their complement in \(S\). Require all three to be
distinct and check every multiset. Return the triple only if unique.
For example, the following two triples have the same sum and rows
before applying the eligibility mask.
\[
 (0,5195899,5412237),\qquad(1492309,2056560,7059267).
\]
A support of size four or more can also produce a plausible answer.
Every proposed discovery requires a separate primality test.

## Deterministic counts

For each product \(d\) of a subset of the twelve moduli let \(M(d)\)
bound the largest number of eligible positions in any residue class.
Use \(M(1)=L\), and \(M(d)=\lceil T/d\rceil\) for \(d>65536\).
For the other products the [native replay](proth_eta_classes.cpp)
computes every bin population on the [actual masks](proth_eta_band31.md).
For all 475 products through 65,536 in each interval it verifies
\[
 M(d)=\left\lfloor\frac{c L}{\prod_{q\mid d}R_q}\right\rfloor,\qquad
 R_9=9,\quad R_q=q-1\ (q\ne9)
\]
is an upper bound, with \(c=1.01,1.06,1.18,1.48\) for successive
bands ending at 100, 2,000, 12,000 and 65,536. The product uses only
row moduli. No equidistribution assumption enters the counts.

Bound the lost **ordered** triples in three ways, counting overlap
against the method.

1. If the sum is unresolved, some inclusion-minimal set of colliding
   rows leaves a product at most \(3(T-1)\) on its complement. For
   each such set assign every row to one of the three pairs with
   equal residues. Write \(a,b,c\) for their respective products.
   Fix the first label, then the second agreeing with it modulo \(a\),
   then the third agreeing with the first two modulo \(b,c\). This
   gives at most \(L(M(a)-1)M(bc)\) choices by CRT. Take the minimum
   over the three choices of first pair before summing assignments.
2. If no row has four set bits, each of the largest six rows has
   some equality among \(-1,x,y,z\). Assign that row to the later
   member in this order. Let \(a,b,c\) be the products assigned to
   \(x,y,z\), with group sizes \(i,j,k\). Since \(a\mid x+1\), skip
   \(a>T\). The number of choices is at most
   \(2^j3^k M(a)M(b)M(c)\), by choosing the earlier endpoints and
   applying CRT in order. Sum over the \(3^6\) assignments.
3. The [lattice count](proth_eta_alias.md) bounds disjoint triples
   matching every residue multiset. There are at most 600 difference
   matrices on average over \(6^{12}\) assignments and at most \(L\)
   translations. Each ordered true triple with a rival gives at
   least six orderings of that rival. Thus at most
   \(600\cdot6^{12}L/6\) ordered true triples are ambiguous. The
   proof uses the full interval length to bound matrix sizes and
   remains valid on the shorter interval.

| Fraction of eligible triples lost, rounded up | Prefix | Full interval |
|---|---:|---:|
| Insufficient product | 9.0140% | 9.6543% |
| Missing four-bit row | 0.0439% | 0.0421% |
| Possible rival | 1.0646% | 0.7861% |
| Guaranteed recoverable unordered triples | 13,850,334,980,436,707,170 | 21,743,919,894,725,266,800 |

## Discovery model

Retain the [updated per-label probabilities](proth_eta_histogram.md)
and [joint assumptions through thirteen labels](proth_eta.md).
Let \(W=L+B\) be the number of possible raw hits, with \(B\) outside
eligibility, \(l=165/10^9,\ h=167/10^9,\ Z=2^{28}\). The independent
comparison for exactly three eligible hits and no other hits contributes
at least
\[
                G l^3(1-h)^{W-3}
\]
for the guaranteed number \(G\) in the table. This lower bound applies
to each qualifying triple independently of its location. It requires
no uniform-triple assumption. Add it to the independent one- and
two-hit comparison.

For each qualifying triple truncate inclusion-exclusion for all other
labels after the negative term with nine extra positions. The first
omitted term bounds the independent truncation loss. On the positive
terms charge the [joint probability deficit](proth_eta.md). In total
the extra loss is bounded by
\[
  \frac{(Wh)^{13}}{3!\,10!}
 +\sum_{k=0,2,\ldots,8}\frac{(Wh)^{3+k}\binom{3+k}2}
                         {3!\,k!\,(Z-4-k)} .
\]
Use the previous one- and two-hit losses as well. Subtract the
square-divisibility allowance \(L/(7\cdot2^{31})+B/(7Z)\) once.

For the prefix the independent terms are 0.47446338004 and
0.02696887651. The combined truncation and joint loss is below
0.00000001566 and the square allowance is below 0.000558287.
A separate decimal calculation reproduced the final 0.50087395480.
The margin above 50% is small compared with uncertainty in the
density assumptions. With the [binary proof reserve](mixed_suffix.md)
the remaining 28,715,011 seconds would allow about 5.74 seconds per
position across all 5,005,702 labels, including the 483,810 other
possible hits and before unpriced overhead.

## The missing file and controls

For the prefix use exactly the [proper cofactor pairs](proth_eta_products.md)
on those labels with \(0\le t<57671680\). Equivalently tighten the
original product cutoff to \(ab<3\cdot57671680\cdot2^{332192807}\).
The prefix needs its own 32-byte result. An aggregate for the whole
interval cannot be cropped after decoding. Its known endpoint
contribution was computed as
~~~
fe8410c8d42dc81fa7dc03c5e4d85a4ef206b52fcbdc130b84cee30358892fe0
~~~
The decoder combines it with the supplied residual by XOR. The
prefix mask of possible raw hits has SHA-256
5364f246ec0e97e3be1f1c3d2153e14f10e45ac11bd07533acb63c1de0662e0d.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_triples.py --rebuild
~~~

This reruns the small-prime power sieve, verifies both intervals,
the 950 occupancy bounds and the known bytes. Add --residual PATH
for the prefix. The [original entry point](proth_eta_products.py)
accepts a full-interval residual and now tries three eligible hits
when the two-hit decoder fails.

Seven small progressions selected to have three hits each ran through
the entire calculation. At \(m=19,21\) the replay enumerated proper
divisor pairs by trial division. At \(m=59,61,63,75,85\) it generated
the pairs using complete factorizations. The raw outputs recovered
all 21 primes, which passed the [independent certificate checks](mixed_suffix.md)
and FLINT. These controls test arithmetic on chosen inputs. The
discovery model uses the combinatorial bounds above.

The decoder matched exhaustive enumeration on all 1,140 triples
from the first 20 labels. It reported both explanations of the
explicit collision. On 1,000 planted triples in each real eligibility
mask, 993 prefix and 990 full-interval cases returned a unique correct
triple. These trials took about 0.08 and 0.11 seconds on one
low-priority CPU thread with the masks in memory. Both command-line
paths recovered a synthetic triple through the residual file interface.
The timing covers decoding from supplied bytes.
