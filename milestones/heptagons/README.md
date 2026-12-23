# Heptagon findings · December 23, 2026

The scan checked all **1,073,086,553** complete 37-cell neighborhoods within the two halves of the default grid. That is 536,543,277 upper placements and 536,543,276 lower placements. Each half displays the integers through 536,838,145. The halves reuse prime values, and neighboring patches overlap.

Open a finding, select a pattern or location, then choose a copy. Each location has a permanent address built from its study, half and center number. **Download JSON** exports that location, its cells and the other centers in the group. Select a cell for its value and a prime or factor check. [Explore the findings](https://lucronn.github.io/prime-grid/milestones/#heptagon-ten)

## Heptagon ten

**Ten primes** was the maximum in 37 cells. There were 84 upper and 79 lower placements at that maximum. Grouping by fixed orientation within each half gives 126 patterns. Of those, 96 occurred once, 24 twice, five three times and one four times. Every repeated group had disjoint prime values across its copies. Different groups can reuse primes.

The four copies have identical prime offsets of −65,536, −32,770, −32,768, −2, +32,764, +32,768, +32,770, +65,534, +98,300 and +98,302. All four centers have remainder 159 modulo 210. The scan selected this arrangement after observing the data, so its frequency is descriptive. [23,632,089](https://lucronn.github.io/prime-grid/milestones/#heptagon-ten/U23632089) · [52,116,699](https://lucronn.github.io/prime-grid/milestones/#heptagon-ten/U52116699) · [85,741,689](https://lucronn.github.io/prime-grid/milestones/#heptagon-ten/U85741689) · [229,874,769](https://lucronn.github.io/prime-grid/milestones/#heptagon-ten/U229874769) · [All 163 placements](ten.js)

## Heptagon nine

Exactly nine cells were prime in 4,344 placements, split into 2,011 patterns. There were 620 groups with at least three copies. Four reached eight copies with 72 distinct primes per group. [View all nine-prime groups](https://lucronn.github.io/prime-grid/milestones/#heptagon-nine) · [All 4,344 placements](nine.js)

| Copies within one half | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Nine-prime patterns | 775 | 616 | 316 | 183 | 84 | 26 | 7 | 4 |
| Ten-prime patterns | 96 | 24 | 5 | 1 | 0 | 0 | 0 | 0 |

## Heptagon empty

The largest complete prime-free neighborhoods had radius 10. The center and ten rings contain **331 composite integers** per patch. Counts of placements at that radius were six lower and five upper, representing eight different center numbers. Ten placements cluster near 403.7 million. The eleventh is around 452,222,701. Each placement has at least one prime in ring 11. [Explore the empty patches](https://lucronn.github.io/prime-grid/milestones/#heptagon-empty) · [All 11 placements](empty.js)

## Heptagon isolated

Eleven different primes had nine complete rings of composites around them. That leaves **270 composites** around the prime in each patch. Seven placements are in the lower half and eight are in the upper half. Four primes qualify in both halves. All 15 placements have another prime in ring 10. [Explore the isolated primes](https://lucronn.github.io/prime-grid/milestones/#heptagon-isolated) · [All 15 placements](isolated.js)

## Heptagon exceptions

For each ten-prime pattern, take its ten signed numerical offsets and try all 210 possible remainders for the center modulo 2 × 3 × 5 × 7. Retain a remainder if adding each offset gives a value coprime to 210. This is a necessary check when the ten primes exceed 7, as they do in these examples.

Of 126 patterns, 124 permit exactly one remainder. The lower patch at 149,405,818 permits 58 or 178 and the one at 267,748,472 permits 32 or 152. Division by 7 leaves two choices for the first patch (2 or 3) and two for the second (4 or 5). Division by 2, 3 and 5 each leaves one choice per patch. These are two of the 163 ten-prime placements already counted. Each occurs once. The second allowed remainder alone does not predict another occurrence. [Compare both exceptions](https://lucronn.github.io/prime-grid/milestones/#heptagon-exceptions) · [Both records](exceptions.js)

## Search and verification

The viewer draws seven-sided cells on staggered columns. Six centers are one step away. Each step can move vertically or diagonally to one of those neighbors. A radius r patch has 1 + 3r(r + 1) cells. The scan works from exact integers at width 32,767. It excludes 1, incomplete patches, wraparound and crossings between the two mirrored halves. The wide overview only changes the drawing.

The sieve keeps a moving bit column for each grid column. For every eligible center it counts primes in three rings and the center. The archive keeps all placements with at least nine primes, including single occurrences. Equal prime and composite positions in screen order define a pattern. The scan groups upper and lower patterns separately and does not rotate or flip them. Empty and isolated patches grow until a prime or the grid boundary stops them. Each catalog includes a frequency table. The first bin is zero primes for the density studies and three steps for the empty and isolated studies.

An independent row-based calculation using a segmented sieve and bit sets reproduced both density histograms and every saved location. A further check walks neighbor by neighbor from each center, tests each integer by trial division, checks the next ring at the two extrema, and verifies the signed offsets of each repeat.

From the repository root, run the following with a C++17 compiler and Python 3.10 or later.

```sh
c++ -O3 -std=c++17 tests/scan_heptagons.cpp -o /tmp/scan-heptagons
/tmp/scan-heptagons | python3 tests/archive_heptagons.py
```

The command checks the stored catalogs. Add the Python flag `--write` to regenerate them. The files contain JSON objects assigned to JavaScript constants so the tracker can also load them offline. [Scan source](../../tests/scan_heptagons.cpp) · [Independent cell checks](../../tests/archive_heptagons.py)
