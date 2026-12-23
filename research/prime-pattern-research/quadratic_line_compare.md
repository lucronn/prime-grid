# Comparing local scores on the two offset words

## Protocol · 2026-12-18

Use the [rectangle selector](quadratic_line_rectangle.md)
on the original quadratic line. Condition on the
nonconstant coefficients, relative offsets and
independent coins. The remaining uniform offset
has 41,694,290 row bits and 41,694,318 column bits.
Test the probability of returning a prime when
selection can use arbitrary adaptive comparisons
of one real score per side. Allow ties, exact sums
and Boolean combinations of many results. The output
slot must be fixed by the transcript. The target is a
bound below one half without assuming a prime density.

1. For exact signed 64-bit partial sums of up to
   \(2^{21}\) terms, price transmitting a local sum.
   For unbounded precision replace the two functions
   by finite order and insertion ranks. Test binary
   search with fresh public equality fingerprints
   at each step, including a small public seed made
   from a polynomial fingerprint and binary masks.
   Charge every possible comparison along one path.
2. Compare with exact median splits on the **current**
   transcript rectangle, stopping at a fixed bit
   budget. Aim to cover 1,347,500 comparisons with
   5,399,976 bits, and 3,246,000 with the
   [banded selector](quadratic_line_threshold.md)
   at 12,999,872 bits. Test a separate 23-answer
   bound. Include rank-two sign factorizations and
   zero vectors. Charge truncation in prime probability.
3. On all small ternary score tables test ties,
   median splitting and insertion ranks. Check all
   words on four bits for prefix-fingerprint error.
   Use 64 seeded depth-three adaptive trees on
   16-by-4 offsets, every round budget through four,
   and verify the full stopping law and rectangular
   transcript property. Use seed 20261218. Require
   counterexamples to ignoring the current rectangle,
   the sign orientation, and sum overflow. Check
   vector entries from \(-2\) through 2.

Use a single low-priority CPU thread, small integer
examples and analytic bounds. No new prediction labels,
target words, GPU or cloud. Count bit exchange apart
from the local arithmetic and the original search cost.

### Refinement after the first replay

Sign messages can leave an odd number of possible rows.
Append private dummy bits to keep every median split
balanced even after such filters. Check all nonempty
subsets of four rows, conditioning on another row flag
between rounds. Require a failure for unpadded odd
fibers. As a control outside the comparison model,
test the normalized inner-product sign on rectangular
blocks with one extra column bit and check its
orthogonality against the information budget.

## Adaptive real comparisons

After the conditioning in the protocol write the two
offset words as \(x,y\). Grant arbitrary local work.
At each node allow a test \(A(x)<B(y)\) or
\(A(x)\le B(y)\), using functions chosen from the
public history. Nonadaptive lists and arbitrary
Boolean combinations of the resulting answers are
included. Apply the [rectangle sieve](quadratic_line_rectangle.md)
or [banded version](quadratic_line_threshold.md) to
the whole selection. For a simulation communicating
at most \(C\) bits and failing with probability at
most \(\delta\), the original selector has prime
probability at most \(U(C)+\delta\), where \(U\)
is the corresponding protocol bound. Indeed outside
the failure event it selects the same translated
index. On failure return a fixed fallback. This
charges even errors that would still find a prime.

**With the banded sieve, 3,246,000 arbitrary-precision
comparisons give success below .493222.** This includes
one comparison at every slot of the first 1,951,424
positions and another 1,294,576 adaptive comparisons.
There is no need to estimate the true prime density.

### Median simulation on rectangles

Given the current bit transcript the remaining
inputs are uniform and independent on a rectangle.
Sort its rows by \(A(x)\), breaking ties by row ID.
For a given column let \(k\) be the number of rows
passing the test. It is the insertion position before
equal scores for a strict test and after them for a
weak one. The answer is \(r<k\) for the zero-based
sorted row rank \(r\).

In a round with \(2m\) rows Alice sends \([r\ge m]\).
Bob sends whether it differs from \([k\ge m]\).
On a difference both know the answer, namely one
exactly on Alice's lower half. Otherwise recurse
on the current rectangle, with the **same** test.
On resolution start the next test on the new
rectangle, allowing a new order. The resolution
probability is exactly one half given all preceding
bits, even for a constant comparison. The insertion
cut can be 0 or \(2m\).

Pure comparisons start with a power-of-two row count
and every round halves it. Additional sign messages
can leave odd row counts. For a budget of \(K\)
rounds append \(K\) independent private fair bits
to the row, ordering copies of the same row together.
After \(j\) splits each surviving row multiplicity
is divisible by \(2^{K-j}\), since cutting the total
in half can split only one group. Local sign filters
keep whole remaining groups. Bob knows the conditional
extents from the transcript. For the stopping law
average over the private bits. To apply the
communication bound fix them and then average,
since the output selector ignores the padding.

For a maximum of \(T\) tests and \(s\) extra bits
per test take \(K=\lfloor(C-sT)/2\rfloor\). After
an early finish use fictitious fair flips. The chance
of needing longer is bounded by
\[
 \Pr\{\operatorname{Bin}(K,1/2)<T\}
 \le \exp[-2(K/2-T+1)^2/K],\qquad T\le K/2 .
\]
The simulation never assumes a product law after
conditioning merely on high-level answers. It uses
the full bit transcript, including unresolved rounds.

### Rank-two signs

For a score \(ac+bd\) with row vector \((a,b)\)
and column vector \((c,d)\), choose a fixed integer
\(t\) making \(a+tb\) and \(d-tc\) nonzero for all
nonzero input vectors. Each forbids at most one
integer on a finite domain. Use
\[
 ac+bd=(a+tb)(d-tc)
      \left(\frac{b}{a+tb}+\frac{c}{d-tc}\right).
\]
Two sign bits determine the direction of a single
comparison, including any fixed rule for ties.
In particular strict sign rank at most two suffices,
without a numerical margin. If zero vectors are
allowed encode each local sign including zero
in two bits and resolve a zero directly. Dummy
comparisons or earlier resolution only improve
the stopping bound.

| Cap \(C\) | Sieve upper \(U(C)\) | Extra bits \(s\) | Tests \(T\) | Rounds \(K\) | Prime probability below |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 296 | .000028645 | 0 | 23 | 148 | .000028646 |
| 296 | .000028645 | 2 | 23 | 125 | .000028646 |
| 296 | .000028645 | 4 | 23 | 102 | .000028714 |
| 5,399,976 | .483478 | 0 | 1,347,500 | 2,699,988 | .493419 |
| 5,399,976 | .483478 | 2 | 898,000 | 1,801,988 | .483526 |
| 5,399,976 | .483478 | 4 | 674,000 | 1,351,988 | .486252 |
| 12,999,872 | .48537 | 0 | 3,246,000 | 6,499,936 | .493222 |
| 12,999,872 | .48537 | 2 | 2,164,000 | 4,335,936 | .486069 |
| 12,999,872 | .48537 | 4 | 1,623,000 | 3,253,936 | .485433 |

## Exact partial sums and a pointwise protocol

For up to \(2^{21}\) local signed 64-bit terms
on a common grid, the row sum fits in 85 signed
bits. Send it and one return bit for the comparison
with the other sum or a fixed threshold. This gives
62,790 and 151,161 tests at the two larger caps.
For 23 tests use 1,978 bits. At \(b=1024\) omitted
bits the original sieve permits 2,024 bits with
success below .000183357.

For arbitrary finite real tables one can instead
simulate a comparison with a pointwise error bound.
The row rank and the column insertion position in
the full order each fit \(L=41694291\) bits,
including the rightmost sentinel. Binary search
the first unequal bit, keeping \(L+1\) as the
equal-word sentinel. At most 26 prefix checks
suffice. Alice sends \(h\) fingerprint bits and
Bob one equality bit at each step. A final bit
from Alice gives the order at the first mismatch.

Encode a prefix as \(\lceil L/60\rceil\) or fewer
base-\(2^{60}\) digits, read as coefficients modulo
the prime \(2^{61}-1\). Evaluate at a uniform
61-bit integer reduced into the field. For unequal
prefixes the nonzero difference polynomial has at
most one fewer roots than the digit count. Zero
has two preimages in the sampling range. The
collision bound is therefore \(\lceil L/60\rceil/2^{61}\).
Compress the field value by \(h\) fresh independent
public random binary dot products. Distinct values
collide with probability \(2^{-h}\). Fresh coins
give total error at most
\[
    26T\left(2^{-h}+\lceil L/60\rceil\,2^{-61}\right)
\]
by the first wrong answer on the actual adaptive
path. Each test uses at most \(26(h+1)+1\) exchanged
bits and \(26\cdot61(h+1)\) independent public bits.

| Tests | \(h\) | Exchanged bits | Public bits | Prime probability below |
| ---: | ---: | ---: | ---: | ---: |
| 8,000 | 24 | 5,208,000 | 317,200,000 | .495876 |
| 18,000 | 26 | 12,654,000 | 770,796,000 | .492344 |

Both comparison simulations grant free local sorting
and evaluation of the scores. A literal order table
could require visiting \(2^{41694290}\) rows. Already
encoded integer words can use the prefix protocol
directly. These prices measure information exchange.
The proof does not require actually constructing
orders on target-size inputs.

## A full-word operation outside the comparison bound

Take the parity of the bitwise AND of the row
and the equally long low part of the column. Its
sign matrix has orthogonal rows of normalized
length one, hence operator norm \(2^{-41694290/2}\).
A \(C\)-bit protocol predicting this sign has absolute
correlation at most \(2^{(C-41694290)/2}\) by summing
over transcript rectangles and applying Cauchy.
Even at the banded cap this is \(2^{-14347209}\).
The joint AND and parity use just a linear scan of
the two words when both are available locally.
Their relevance to prime yield still needs a test.

## Replay and price

Run [the checks](quadratic_line_compare.py) in the
[one-core environment](quadratic_line_supply.md).
All 209,952 order tests agreed. Ignoring ties
changed 34,992 and narrow accumulation changed
1,352 of 4,096 signs. The 49,152 adaptive inputs
gave 11,713 transcript rectangles and the exact
binomial stopping law, including 28,928 timeouts.
At cut zero, repeatedly using the stale original
median left eight of 16 unresolved instead of one.
All 1,920 padded splits were balanced. There were
128 initially odd cases without padding. Missing
orientation changed 496 of 1,250 rank-two tests.
For all 256 four-bit input pairs, each prefix
used the law of 512 seed triples at modulus seven.
The worst complete comparison error was \(7/16\)
within the toy first-error bound. The inner-product
control checked 4,096 rectangles.

The final M4 replay took .54 CPU seconds, .57 wall
seconds and 59,768,832 bytes peak RSS. The first
pass used .59 CPU seconds. The [six-million schedule](quadratic_line_affine_moments.md)
allows 8.914–10.369 days per answer after paying
for 75 reserve days, 1 ms per position and two
deterministic proof paths. The comparison ceilings
already include arbitrary local computation. A
route using other joint operations still needs to
pay for all 23 answers, recovery and verification.
