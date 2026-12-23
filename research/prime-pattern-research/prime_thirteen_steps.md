# Does changing the row spacing keep the two squares apart?

**There are only four possible values for the largest overlap
allowed by divisibility. They are 0, 27, 54 and 169 cells.**
Use all 13 centers and these five neighbors. A placement
may flip independently in either axis. Two different orientations
at the same center count as two placements.

[Try the spacing map](prime_thirteen_repeats.html#spacing) ·
[Test as a prime predictor](prime_thirteen_predict.md) ·
[Original 13-prime line](prime_thirteen_repeats.md)

| Mark | Row from 1 | Column | Prime in original square |
| --- | ---: | ---: | ---: |
| A | 1 | −2 | 14,933,621 |
| B | 7 | +4 | 15,113,807 |
| C | 8 | +4 | 15,143,837 |
| D | 9 | +4 | 15,173,867 |
| E | 9 | +6 | 15,173,869 |

Across the [596 prime lines](prime_thirteen.csv), **only the line
starting at 14,933,623** has the five marks prime in any orientation.
Fifteen lines have a step that would force disjointness if all five
marks were present as drawn. The geometric classification below
covers any positive multiple of 30,030, including unobserved steps.

## Why those four overlap sizes?

Write the step as s = 30,030m. Put the middle of a frame at c.
Its cells are c + rs + x with −6 ≤ r,x ≤ 6. Two frames can
share an integer only at a center difference h = us + v with
|u|, |v| ≤ 12. The intersection then has (13 − |u|)(13 − |v|)
cells. A list of required sites passes the local test if their
offsets miss a residue modulo each prime. At most 36 marks occur
in a pair, so only primes through 31 matter.

**No exception from a prime equal to the screening divisor.**
If a required site were ≤31, the first center a would be ≤37.
It exceeds 13 since otherwise the next center is divisible by a.
The four columns force a ≡ 13 or 17 modulo 30 by testing 2, 3
and 5. Only 17 remains and it requires reversed columns. Then
three later sites in column −4 are larger multiples of 13.

**Case 1. If m is neither 1 nor −1 modulo 17, a top–bottom flip
can share all 169 cells.** Keep the centers at the same location.
The union requires only 22 sites. In zero-based rows it has the
13 centers, column −2 on rows 0 and 12, column +4 on rows 4…8,
and column +6 on rows 4 and 8. Primes through 13 see only the
columns. For p = 17, 19 and p not dividing s, put t = 1/s mod p.
The extra residues after division by s are

```text
{0,12} − 2t     {4,5,6,7,8} + 4t     {4,8} + 6t
```

Testing t = 1…p−1, the only ways to cover the gap 13…p−1 are
t = 2 or −2 at 17 and none at 19. If p divides s there are
only four columns. Since 30,030 ≡ 8 modulo 17, precisely
m ≡ ±1 are exceptional.

**Case 2. If m ≡ 1 modulo 17, there are only two possible
overlaps.** The [original proof](prime_thirteen_repeats.md)
through 17 applies verbatim because s has the same residues
through 17. Single reflections are impossible. Two placements
in equal orientations require u = v = 0, an identical placement.
Subtract the original center from the half-turned center.
The only possibilities are h = 7s + 4 and h = −10s + 4.
They give 6 × 9 = **54** or 3 × 9 = **27** shared cells.
If both fail the remaining tests the maximum is **zero**.

**Case 3. If m ≡ −1 modulo 17**, the original itself hits every
residue at 17. The two single reflections can be treated as
case 2 after replacing m by −m. The sign reverses the direction
of the rows. We count these spacings separately when requiring
the original to be possible.

### Exact rule

For case 2, rule out a column of the table if m modulo any
listed prime is one of the entries. To reproduce a row let S
be the 18 offsets from the middle in the original orientation.
Test whether S together with h − S covers every residue at that
prime for each possible m. The empty entries allow every residue.

| Prime | Blocks 7s + 4 | Blocks −10s + 4 |
| ---: | --- | --- |
| 19 | 1, 2, 4, 8, 9, 11, 12, 13, 14, 16 | 1, 2, 3, 4, 8, 9, 10, 11, 12, 13, 14, 15, 16 |
| 23 | 10, 11, 16, 17, 18, 19, 20, 21 | 4, 6, 9, 10, 12, 15 |
| 29 | — | 5, 12 |
| 31 | — | 9, 10 |

The period is **17 × 19 × 23 × 29 × 31 = 6,678,671**.
It is minimal for the event that the original orientation is
admissible and all overlaps are blocked. Each prime can change the
answer with all other residues fixed. To vary 19 or 23, set m ≡ 1
at 17 and zero at the other three primes. To vary 29 or 31 also
set m ≡ 11 at 23. To vary 17 set m ≡ 1 at 19 and zero elsewhere.
Any period missing one prime would allow changing that coordinate
alone by a multiple of the period, contradicting these examples.

Of the 392,863 classes in case 2, the two shifts pass in 121,365
and 79,866 respectively, with 46,980 in common. Thus
**238,612 classes** (3.573% of all m) force disjointness while
admitting the original. Each count multiplies the number of
allowed residues independently at the four primes.

| Condition | Full period | Grid steps | Observed lines |
| --- | ---: | ---: | ---: |
| Original ruled out | 392,863 | 87 | 33 |
| Two original copies can overlap | 5,261,847 | 1,175 | 501 |
| Only with flips, original admissible | 785,349 | 169 | 47 |
| Disjoint, original admissible | 238,612 | 58 | 15 |

Within the grid, 88 spacings have m ≡ 1 modulo 17. Of those,
58 allow no overlap, seven allow at most 27 cells, and 23
allow at most 54. At the original step m = 1, 19 blocks
both possible shifts.

## What happens when a neighbor goes missing?

**Every one of the five is necessary in every one of the
238,612 classes.** The maximum allowed intersection after
removing A, B, C or D is constant across the entire family.
Only E changes with the step.

| Removed | Largest intersection | Example with the second frame flipped vertically |
| --- | ---: | --- |
| A | 143 | Move two rows up |
| B | 169 | Same center |
| C | 169 | Same center |
| D | 156 | Move one row down |

With E removed the maximum is 156 cells for 217,935 classes,
65 for 16,492, 63 for 2,294, 55 for 961 and only 18 for 930.
In the viewer select **Drop E** and try multipliers **1, 35 and
1,327**. At the last, with step 39,849,810, a half-turn can
share a strip just two rows by nine columns. These maxima describe
local divisibility. A simultaneous occurrence in primes would
need independent primality checks at all required sites.

## Verification

The [Python calculation](prime_thirteen_steps.py) intersects
permitted differences of middle residues, merging equal sets
of surviving placements as each prime is added. The [C++ check](prime_thirteen_steps_check.cpp)
rotates the occupied residues of a second copy and tests unions.
Both gave identical grid rows and full-period maximum overlap
histograms for the exceptional class and all five erasures.
All 596 lines and the unique hit were also rechecked with FLINT.

```sh
clang++ -O2 -std=c++17 prime_thirteen_steps_check.cpp -o /tmp/check-steps
/tmp/check-steps > /tmp/steps.csv
python -B prime_thirteen_steps.py --check /tmp/steps.csv
```

Final checks on one low-priority M4 thread took 0.17 and 0.38
CPU seconds respectively with a peak of 53,919,744 resident bytes.
The FLINT replay used another 0.08 seconds. Chromium verified
all 528 map values across six choices, the original viewer,
the spacing controls and eight screen widths in 1.18 CPU seconds.
Compilation, pilots and earlier runs add work. No GPU or Colab.

## Plan before the calculation · December 23, 2026

Keep the [five marked neighbors](prime_thirteen_repeats.md)
and all thirteen center primes. Change the common row step to
30,030m for each positive m. The original grid ends at 536,838,145.
Study both the complete range of steps fitting in this grid and
the exact periodic classification over all positive m.

At each step check the original and a single-axis reflection for
local admissibility separately. If the original is admissible,
count all distinct pairs of placements whose frames share an integer
and whose combined required sites pass all prime-divisor tests.
Count original-only and all four axis choices, with the convention
of the [viewer](prime_thirteen_repeats.html). Repeat the unrestricted
count after each single erasure. Determine how often five marks
are sufficient and each is necessary for this particular set.
Join the step classification to all 596 recorded center lines.
Check for actual occurrences of the five marks, including reversals.

Use differences of allowed residues and intersection of displacement
sets for the primary calculation. Check the grid step by step with a
separate direct calculation. For the unbounded family use the Chinese
remainder theorem and check any simple classification against a full
period. Look for a short proof where possible. A local obstruction
is valid for actual primes above the screening divisors. Check
possible exceptions from small primes in the finite grid. Passing
a screen alone proves no occurrence. The grid was used to select
these marks. This is a geometry study with no inference about prize
odds. Use one offline low-priority host thread and existing data.

### Follow-up to the 58 finite step results

All 58 qualifying steps had m ≡ 1 modulo 17, at which only
two relative displacements survive the tests through 17. Each
deletion allowed an overlap. Test both conclusions for every
positive m, counting the exceptions if any. When both reflections
are feasible, test whether two admissible copies can always share
twelve rows. For a disjoint step test the same twelve-row claim
after each deletion. Record explicit witnesses or counterexamples.
Independently count the all-step classes using unions of occupied
rows. Compare the resulting period with the full prime product.
