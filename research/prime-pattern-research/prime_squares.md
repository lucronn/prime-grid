# Where the 35-prime square ranks

## Plan before counting unrestricted squares · December 22, 2026

The [previous census](prime_thirteen.md) used thirteen primes
in the center column as an entry condition. The broader question
is whether the same 35 primes win **without** that condition.
Fix the size at thirteen by thirteen, the step at the saved
30,030 and the range at 1 through 536,838,145. Include overlapping
placements. Count all 169 positions, including the prime 2.

* First count every ordinary start a such that the last entry
  \(a+12\cdot30030+12\) fits. Include horizontal wraps for
  this arithmetic count only. Count how many tie or exceed 35,
  with a separate comparison for a prime central pixel. Repeat
  at the default width 32,767 as a control.
* Then enforce the exact viewer coordinates in both directions,
  excluding blank pixels and row wraps. Count the upper and
  lower copies separately, the union of distinct ordinary
  squares and the placements crossing 1. Test whether folding
  changes the record. Check counts by two sieves and opposite
  summation orders, then verify leaders directly. Report the
  number of center-column primes and whole-square count.
* Check the neighborhood of the saved square and the structure
  of its eligible columns. For the 22 surrounding primes use
  the prior divisor cuts 13 and 719 and the same numerical
  interval spanned by the saved square. Condition on known
  central primes of the 596 lines. Treat the local shuffles
  as descriptive references. The line, crop and small-divisor
  diagnostics were selected after inspection. No assumption of
  independent placements or discovery-time credit.

One low-priority thread with offline libraries. Keep reserved
candidate data sealed.

## One more comparison before sliding the line sideways

Allow the full line to occupy **any** of the thirteen columns
at each of the 596 progressions. Count the 13 placements per
line whose expanded interval fits. Track the winning density,
the best offset of the saved square, distinct winners and the
number exceeding or tying its 35. Check all resulting counts
with separate prime tests. A line step can exceed the maximum
width of the display, so this is an arithmetic comparison.

## The record depends on the entry condition

**The saved square is the unique winner among 7,748 squares
containing a full vertical prime line. The unrestricted
record at width 30,030 is 40 primes.** The saved line goes
from 14,933,623 to 15,293,983, centered on 15,113,803. The
unrestricted winner has center 440,177. Both centers are prime.

[Compare the 69 leaders](https://lucronn.github.io/prime-grid/patterns/#squares)
or [inspect all 596 lines](https://lucronn.github.io/prime-grid/patterns/#lines).

| Population | Count | Largest | Second largest |
| --- | ---: | ---: | ---: |
| Complete middle column, all steps | 596 | 35 | 32 |
| Complete column anywhere, all steps | 7,748 | 35 | 34 |
| Distinct unwrapped squares visible on either side, width 30,030 | 536,281,258 | 40 | 39 |

The first two rows range over any positive integer step,
with 13 consecutive integers per row. Each full column
corresponds to one of the 596 [known progressions](prime_thirteen.csv).
Each allows all 13 sideways placements. All 7,748 pairs
of first integer and step were distinct. The runner-up
has smallest integer 4,931, step 60,060 and the column
beginning at 4,943 on one edge. Moving the saved line
six positions either way gives counts 23, 23, 23, 23, 30,
30, **35**, 30, 30, 30, 30, 25, 25. The list runs from
the smallest left endpoint to the largest in increasing
integer orientation.

The last row uses ordinary arithmetic squares
\(a+i\cdot30030+j,\ 0\le i,j\le12\). Sort by the
number of prime cells, counting one copy of each a.
Exactly **34 beat the saved square and 35 including it tie**
for 35th. The 69 squares with at least 35 represent one
in 7.77 million placements. They occupy only 26 distinct
starting residues. Fifteen overlap at the winning residue
alone. This fraction describes the grid, with no independence
assumption. All 34 higher counts begin at or below 1,906,601.
The last tie starts at 29,649,281. Larger numbers have fewer
primes on average.

### What remains fixed when the density changes?

Read the five columns in increasing integer order.

| Square center | Offsets from its own center | Counts | Total |
| ---: | --- | --- | ---: |
| 15,113,803 | −6, −2, 0, +4, +6 | 5, 5, 13, 7, 5 | 35 |
| 489,193 | −6, −2, 0, +4, +6 | 9, 6, 3, 9, 8 | 35 |
| 440,177 | −6, −4, 0, +2, +6 | 9, 7, 10, 7, 7 | 40 |

The first two centers are exactly 487 rows apart and share
the same column modulo 30,030. They tie for the highest
count in 17,865 placements there. The third has the mirrored
pattern of eligible columns. At the small-prime cut of 13
mirroring it aligns **all 65** eligible cells with the saved
square. At the original orientation, 15 actual prime pixels
match, ten in the middle and five to the sides.

With entries above 13, every column is either wholly divisible
by one of 2, 3, 5, 7, 11, 13 or wholly free of them. At most
five columns survive. With only six odds, two are lost to 3.
With seven odds, at least two are lost and preserving five
forces the two patterns above. In each pattern the five
desired positions occupy respectively 1, 2, 4, 5, 5, 5
distinct residues modulo those six primes. By the Chinese
remainder theorem there are
\(1\cdot1\cdot1\cdot2\cdot6\cdot8=96\) starting residues
for each orientation.

Exactly 3,394,299 distinct placements keep all five columns.
All 69 high scores came from these, 32 with the saved
orientation and 37 with its reflection. This retrospective
filter would examine **158 times fewer placements** at that
threshold. It cannot rule out 35 primes in four columns by
divisibility alone. The count ratio gives no measured wall-time
saving and no new single-prime predictor.

### Why the saved line loses so few cells

Start with 65 eligible cells. For a prime \(p=17,19,23\)
the thirteen center values forbid thirteen different start
residues, leaving 4, 6 and 10 possibilities. Of the 240
triples, counts of distinct eliminated cells 7, 8, 9, 10, 11
have frequencies 4, 26, 76, 77, 57. The saved residues
\((7,3,22)\) attain the minimum. Nine divisibility hits
remove just seven cells. Two hits land together twice.

* At the third center, offset −6 gives \(14,993,677=17\cdot23\cdot38,347\).
* At the sixth center, offset +4 gives \(15,083,777=17\cdot19\cdot46,699\).

These rows are counted from the smallest center upward.
This local optimum was identified after inspecting the square.
Four of 240 describes residue classes and is not a probability
for the discovery after searching many lines.

For any positive start, **58 with a complete center line and
60 unrestricted** are the sharp ceilings from local
divisibility at this width. With fewer than five eligible
columns the upper bound is 52, apart from small-prime
exceptions. With five, either orientation gives the same
minimum by reversing both coordinates. Even without a full
center, 17 and 19 alone remove at least five of 65 cells over
all 323 start pairs. The maximum for starts 1 through 23
is only 23 by division. The [residue check](prime_square_local.py)
exhibits a 58-cell mask containing the full center and a
60-cell mask that each miss at least one residue modulo
every prime. Primes above the mask size satisfy this by
cardinality. Local admissibility leaves simultaneous primality
of those masks open. The observed record remains 40.

### How unusual are the 22 surrounding primes?

After preserving the central line and first five-column
pattern, 52 side sites remain. For each prime from 17
through 719 choose the starting residue uniformly among
those preserving the center, independently across primes.
A site or pair of sites survives p with probability
\(1-u/(p-13)\), where u counts distinct residues newly
forbidden by the site or pair. Products over primes and
sums over sites and pairs give the two moments of the
survivor count. The reference mean is 21.415 and standard
deviation 3.002. The saved square has **26 survivors**,
about 1.53 reference deviations higher.

Next compare those survivors with integers in the same
14,933,617 through 15,293,989 interval. Hold fixed the 17
distinct central primes from the line census in this band.
None is one of the 52 side sites. Of 30,609 other numbers
passing the 719 screen, 21,778 are prime. Drawing 26 without
replacement gives an expectation of 18.50 and an exact
hypergeometric upper tail of **9.20%** for 22 or more.
The four surviving composites have least factors 1,493,
1,987, 2,269 and 2,971. At the earlier cut of 13 the
corresponding comparison is 22 successes in 52 draws,
16.39 expected, upper tail 6.58%.

These local calculations assume exchangeability of labels
after the stated cuts. They describe a preselected square
under that model. A maximum across many squares can exceed
22 neighbors at least as often as this one does under the
same marginal model. The choice of width, radius and line
also came from the data. This offers insufficient evidence
to raise the modeled success rate in the prize search.

## Viewer geometry and verification

The [viewer](https://github.com/lucronn/prime-grid/blob/19dd7e1/Explore%20Prime%20Grid.html)
at width 30,030 uses the value
\(1+|30030(y-17877)+x-15015|\).
Exclude values exceeding 536,838,145 and require all 169
pixels to fit. Both copies of the saved square have top-left
coordinates (6,297, 17,368) and (23,721, 18,374), zero based.

| Counting rule | Placements | Exactly 35 | Above 35 | Maximum |
| --- | ---: | ---: | ---: | ---: |
| Integer starts allowing row wraps | 536,477,773 | 36 | 35 | 40 |
| Each separate half | 536,263,393 | 35 | 34 | 40 |
| Union of the halves by integer start | 536,281,258 | 35 | 34 | 40 |
| Crossing the fold | 360,227 | 58 | 64 | 39 |
| All complete display placements | 1,072,887,013 | 128 | 132 | 40 |

The displayed count includes both copies. At even widths the
outer column on each side does not reflect to the same row,
so the union has more placements than one half. The folds
count prime pixels. None has thirteen primes in its middle
column. The original default width of 32,767 gives a maximum
of 27 on either separate half and 28 across the fold. A
different width changes the integers in each square.

The [C++ census](prime_squares.cpp) marks odd composites,
then slides vertical sums and combines columns. The
[independent replay](prime_squares.py) starts with the
registered prime bitmap digest, restores the six omitted
small primes and draws exact viewer rows in both directions.
Horizontal followed by vertical prefix differences reproduce
the entire 41-bin histogram. FLINT checked every ordinary
and folded placement with 35 or more, plus the maxima.
FLINT and GMP checked the shifted-column comparison.

Run in the [offline Python environment](gfn_discovery_prefix42.md#reproduction)
with clang++ available.

~~~sh
python -B prime_squares.py --viewer
python -B prime_square_local.py
~~~

The first census used 8.86 M4 CPU seconds and 35.1 MB peak
resident memory. The separate full display replay and direct
checks used 11.81 CPU seconds and 253 MB. Additional geometry,
sideways and local checks took under two CPU seconds in
separate runs. One low-priority thread. Zero GPU and Colab use.
