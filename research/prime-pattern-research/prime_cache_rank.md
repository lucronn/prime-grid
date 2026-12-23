# Paying for several products at a shorter period

## Protocol · 2026-12-19

The [one-product filter](prime_cache_period.md) uses
separate projections. Can a sum of several products
do better when charged for all their dense positions?
Keep one full clipped rectangle, the common physical
period \(U=32L\), the entire wheel through \(2^{20}\)
and the same conditional prime and proof model.
Use the broad displacement certificate \(|F-N|<X\).
Allow arbitrary functions of each unary's own CRT
residues with coefficients in the binary field. Require
the sum of the weights to equal one on every local
match and zero on every formal alias in range. Consider
only residue-based, termwise guarantees in this test.

For the set \(A=\prod_p A_p(n_p)\) of possible first
exponents, compare the mean number of elements in an
orbit window of length \(\lceil X/U\rceil\) with the
rank of the weight matrix. Check sharpness by matching
each exponent separately, including periods that are
nonunits modulo the wheel. Derive a uniform density
bound over every legal choice of unit residues. Compute
the minimum local channel counts keeping one at three
and two at five. Test the candidate cost at the physical
height using short products only. Include the original
and best independent choices, account for the dyadic
mask and all calls. No claim based solely on length.

Verify every unit class at primes through 109 with
direct projections. Enumerate small CRT windows at
unit and nonunit periods, check the lower bound and
the full matching construction and test an intentionally
incorrect grouping of channels. Check whether a hard
cap of \(2^{74}\) products can ever make the dense
work affordable. Examine any improvement using ranks
jointly with the earlier finite cover. If all variants
still need exponentially many positions, carry the
strongest exact structural rule forward to a reader
which does not list them. No GPU, Colab or production
test.

### Bounded number of exact matches

For a second construction match a subset of wheel
primes exactly and require their product to exceed
the lag range after normalization by the period.
Maximize the resulting guaranteed length ratio
\(\prod p/|A_p|\) at product count
\(\prod |A_p|\le2^{74}\). This is already too
many separate products on any ordinary hardware.
Keep an exact Pareto frontier over the initial
primes. Stop when the prefix contains enough
primes equal to one modulo twelve to replace
any later prime, using that those earlier primes
have strictly higher gain per prime and lower or
equal channel count. Check the pruning on smaller
instances against exhaustive subsets. Compare with
the full-wheel optimum and a dyadic implementation.

### Combining the bounded result with larger-prime projections

The bounded optimum matches every odd prime through
97 exactly. Let their product be \(V\). Remaining
formal lags must be \(Vj\). Assign the remaining
inert primes \(p_i\), in order, to \(j=i\) for
\(1\le i\le R\). Every \(p_i>i\), so the sign
prescription is valid. Check the resulting first
guaranteed gap \(V(R+1)\), the least certified
dyadic length and the total dense cost against
the one-product lower bound. Use direct small
analogs including an omitted matching channel
and missing projection as negative controls.

## Rank and the achievable length

Write \(\delta=|A|/W\). Index the rows and columns by
possible first exponents and complemented second exponents,
respectively. Choose one representative of each if roots
are visible to the weights. Each product is the outer
product of two vectors. Correctness puts ones on the
diagonal and zeros on all nonzero differences \(hU\bmod W\)
for \(0<|h|<X/U\).

Take \(M=\lceil X/U\rceil\) and any starting residue \(r\).
Select the members of \(A\) in the orbit segment
\(r+iU,\ 0\le i<M\). If an admitted residue repeats,
the required diagonal value is simultaneously zero and
one. Otherwise the submatrix on the selected residues is
the identity. Averaging over \(r\), including for
nonunit steps, proves
\[
             q\ge\lceil\delta M\rceil,\qquad
             qL\ge \delta X/32 .                              \tag{1}
\]
The [independent mixed-period proof](prime_cache_rank_review.md)
extends this to sums of unrelated cyclic kernels, even
with cancellations. It also gives a triangular minor
for two geometric target extrema and one for a single
aggregate mask on all formally admissible positions.
The formal positions need only satisfy the local tests.
An algorithm acting directly on the much sparser actual
squares is outside the bound.

For an upper bound split the first and complemented
second exponents into \(|A|\) disjoint pairs of
matching classes modulo \(W\). Then every accepted
displacement is divisible by \(W\). Choose
\(L\ge X/(32W)\) coprime to \(W\). The simultaneous
condition modulo \(32L\) forces equality. Taking
\(L=1\bmod 2W\) adds less than \(2W\) to the threshold.
For this arbitrary period use the actual unscaled
shifts. The simple dyadic alternative is
\(L=2^{330681877}\), since \(W\) has 1,510,927 bits.
It retains all mask corrections and the low section.
The total count is within a factor two of (1).
Each unary term appears in one matched class. Even
streaming the products requires the separate reads
or a method for implicitly summing them.

At \(p=3\) there is just one matched exponent. At
larger primes sum the points on the conic, allowing
for axes with only two lifts, to obtain
\[
 |A_p|=(p-\chi(-3)+2+\chi(n_p)+\chi(n_p/3))/4.
\]
If \(\chi(3)=1\), choose a nonsquare \(n_p\). The two
character terms then sum to minus two. Otherwise
their sum is zero, including the prescribed target
two at five. This minimizes each factor simultaneously.
The original assignment has one at the other odd primes.

| Assignment | Bits in \(|A|\) | Floor log₂ of (1) for \(qL\) | Floor log₂ of dyadic \(qL\) |
|---|---:|---:|---:|
| Original | 1,346,887 | 332,028,763 | 332,028,763 |
| Local minimum | 1,346,883 | 332,028,758 | 332,028,759 |

These are integer comparisons on balanced products.
More generally let \(w,c\) be the bit lengths of \(W,|A|\)
and compare \(2^{w-c}|A|\) with \(W\) to obtain
\(s=\lfloor\log_2(W/|A|)\rfloor\). The floor for the
lower bound is \(H-6-s\), since \(W\) is odd and
\(1< W/|A|\). A near-threshold non-dyadic construction
can save less than one further bit over the dyadic one.
The aggregate-only lower bound for any assignment
already exceeds \(2^{332028753}\) positions on the
physical grid, by the independent calculation.

## A limit of \(2^{74}\) separate products

For a subset of matched primes let \(V\) be their
product and \(q=\prod_{p\mid V}|A_p|\). Maximize
\(V/q\) before dyadic rounding. The local minima
are nondecreasing with prime size. At most 24 odd
primes can be selected, by multiplying the cheapest
25. The 24th prime equal to one modulo twelve is
601. Such a prime \(p\) has gain \(4p/(p-1)\). Any
larger prime has strictly smaller gain and no smaller
cost. Thus a set using any later prime could improve
by replacing it with an unused one of these 24.

For each successive odd prime through 601 retain
pairs \((q,V)\) in increasing cost order only when
\(V/q\) is strictly higher than all previous ratios.
Every future multiplication preserves dominance.
The maximum frontier size is 603. The winning subset
is all odd primes through 97, with
\[
 q=18166686140974694400000,\qquad
 V=1152783981972759212376551073665878035 .
\]
This gives \(V/q>6.34559\cdot10^{13}\) and dyadic
cost with floor log₂ 332,192,757. Optimality here
concerns the stated ratio for exact subset matching.

Now add the projections in the protocol. There are
41,026 inert primes beyond 97. The \(i\)-th excludes
both formal lags \(\pm Vi\), since \(p_i>i\),
\(p_i\nmid V\), and \(U\) is dyadic. For 101 and
107 the same two exclusions apply by the direct
inert-prime argument. All smaller positive lags
than \(41027V\) are excluded by either the matched
channels or one projection. Since
\[
             2^{135}<41027V<2^{136},
\]
take \(U=X/2^{135}\). The **total** dense cost
\(qX/2^{140}\) lies between \(2^{332192741}\)
and \(2^{332192742}\) positions. This is over
66 times smaller than even the [uniform lower
bound](prime_cache_compat.md) for the independent
one-product projection rules on the broad band.
The extra nonzero rank is essential for that gain.
The product count alone exceeds \(1.8\cdot10^{22}\).
It could consume almost the entire optimistic annual
visit allowance before processing even two entries
per product.

All constructions retain the original \(2^{23}\)
slots, three and five conditions and signed proof
model. The dyadic periods are divisible by \(2D\),
so [the short offsets](prime_cache_odd.md) apply.
The counts above are per dense evaluation, before
source generation, fill, storage, products, shifts,
reads and checks. They exceed the entire one-year
allowance on the first arm, even if every subsequent
read and the two proof paths were free.

## Replay

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_cache_rank.py
~~~

The [integer replay](prime_cache_rank.py) compared
1,446 local choices and 1,236 binary ranks. It found
210 contradictory orbit lengths and 120 failed
merges. The frontier agreed with exhaustive comparison
on 52,416 small subsets across nine panels. Of 528
small hybrid lag checks, merging channels exposed
26 aliases and dropping the final projection exposed
eight. The two timed runs took .54 CPU seconds and
.67 wall seconds, with peak RSS 39,288,832 bytes.




