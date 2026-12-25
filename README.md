# Prime Grid and the search for a 100-million-digit prime

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [13 primes](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes) · [100M digits](https://lucronn.github.io/prime-grid/digits/) · [Main search tracker](research/README.md) · [Live dashboard](https://lucronn.github.io/prime-grid/) · [Experiment log](PROGRESS.md) · [Commit history](https://github.com/lucronn/prime-grid/commits/main/) · [Dashboard checks](https://github.com/lucronn/prime-grid/actions/workflows/pages.yml)

Can we identify promising prime candidates cheaply enough to save more computation than we spend ranking them? The search tests that question against conventional sieving, measures the cost of each method and accounts for the work of proving a discovery.

## Three grids, one divisor scan

At three positions, all three 100-million-digit copies have known divisors. The two outer grids lost 172 candidates and a five-million list lost 180,749. The tenth entry of the original line of 13 appears in both counts. Two programs agreed on all **180,920 distinct composites**. [Replay the scan](https://lucronn.github.io/prime-grid/shared/#sieve) · [Inspect the tenth entry](https://lucronn.github.io/prime-grid/shared/#sieve-9) · [Reproduce the results](research/prime-pattern-research/prime_thirteen_tail.md)

## One step, 4,732 patterns

The remainders shared 183,587,145 consecutive bits. One step later, two adjacent strips of 21 bits each identified every row. At 130 digits we also proved two prime pairs. One pair breaks at 100 million digits, where the first number has a factor of 197,013,743. [Move the divider](https://lucronn.github.io/prime-grid/shared/) · [See the last two ties](https://lucronn.github.io/prime-grid/shared/#ties) · [Verify the four primes](https://lucronn.github.io/prime-grid/shared/#twins) · [Compare the same seed](https://lucronn.github.io/prime-grid/shared/#sieve-1009)

## 100 million digits at every grid point

All 2,366 numbers in one copy clear every prime divisor through 100 million. Replace each N with 2N − 1 and every entry is divisible by 3. Repeat the move and every entry clears the same sieve again. All three copies have exactly 100 million digits per number. The deeper scan leaves 4,560 outer numbers unresolved. In the 130-digit control we proved **53 primes** on the first board and **67** on the last. [Inspect the three copies](https://lucronn.github.io/prime-grid/junction/#lift) · [Reproduce the checks](research/prime-pattern-research/prime_thirteen_shared_power.md)

## Two ways to reach 15 primes

The nine-prime box can grow into 64 distinct convex shapes, including the original, with every enclosed grid point prime. The two largest share 14 primes and add one tip each. Joining the tips forces a composite exactly halfway between them. With symmetry around a prime required, the largest three-dimensional all-prime shape anywhere on this grid contains 11 sites. [Rotate the shapes and merge the tips](https://lucronn.github.io/prime-grid/junction/#fifteen) · [Proof and replay](research/prime-pattern-research/prime_thirteen_hulls.md)

## Nine grid points, nine primes

The three lines define a 13 × 14 × 13 grid with 385 primes. Among 179 parallelepipeds with eight prime corners and a prime center, one contains only primes. It has the smallest possible volume, two grid cells. Its gold diagonal follows the first three terms of the grid’s five-prime run. Compare all 179 by volume, or filter down to the 13 that share this diagonal and center. [Explore the boxes](https://lucronn.github.io/prime-grid/junction/#nine)

## 35 prime pairs share one midpoint

The eighth prime in our line of 13 starts two other prime lines. Use the three steps as axes and move six steps along each. You reach **4,854,021,634,600,843**, a prime at the midpoint of 35 distinct prime pairs. It is also the second prime on the grid’s only five-prime diagonal. In a shuffle that preserves the original lines, the center and the small-divisor screen, this fixed point reaches 35 pairs or more 15.81% of the time. We chose it after seeing the grid. [Rotate the 35 pairs](https://lucronn.github.io/prime-grid/junction/#star) · [Follow the diagonal](https://lucronn.github.io/prime-grid/junction/#five) · [Eight prime corners](https://lucronn.github.io/prime-grid/junction/#box) · [Overlay the grids](https://lucronn.github.io/prime-grid/junction/#overlay) · [Reproduce the counts](research/prime-pattern-research/prime_thirteen_junction.py)

## Thirteen settings share one pair of pivots

We found 632 ways for three output rows to use four multiplications each while two rows share a starting value. Only 13 of these settings cut the full five-row calculation from 30 products to 23 with two shared starting values. All 13 use **2105 and 2102**. Just one of 182 changes to that pair costs a single extra product. The cost of preparing the inputs still keeps this design below the modeled threshold for a faster test. [Compare all 15 pairs](https://lucronn.github.io/prime-grid/pell/#pivots) · [See the only 24](https://lucronn.github.io/prime-grid/pell/#pivots-1-2102-2097) · [Proof and reproduction](research/prime-pattern-research/gfn_family_four_sign_pell24_output_cones.md)

## One ratio in all 42 settings

In the input stage of a giant-number calculation, exactly 42 scale settings up to common multiples let three of the six rows each use three wide multiplications. All 42 have **B to C in the ratio 5 to 8**. Change B or C by one and the bright band in row 2097 disappears in all 168 trials. Change D by one and it survives all 84 trials. The full input stage needs at least 22 wide multiplications under this model. Four examples use 23. [Try the 42 settings](https://lucronn.github.io/prime-grid/pell/#ratio) · [Watch a saving move](https://lucronn.github.io/prime-grid/pell/#ratio-27-e-plus) · [Proof and reproduction](research/prime-pattern-research/gfn_family_four_sign_pell24_output_bridge_triple.md)

## How 30 multiplications became 23

We found 193 ways to cut seven wide multiplications from the five output rows of a carry calculation. Changing one multiplier by one breaks the grouping. At setting 39, moving F from 32 to 33 to 34 takes the count from **27 to 23 to 26**. The extra cost of preparing the groups still matters for total test time. [Try all 193 settings](https://lucronn.github.io/prime-grid/pell/#savings-23) · [See the exception](https://lucronn.github.io/prime-grid/pell/#savings-23-39) · [Earlier 19×19 map](https://lucronn.github.io/prime-grid/pell/#savings-19) · [Proof and checks](research/prime-pattern-research/gfn_family_four_sign_pell24_output_global.md)

## Two mirrors inside a pair of 100,002,636-digit numbers

At digit **74,836,812**, a 1 sits above a 2. To its left, 12,582,911 pairs of digits match. To its right, 12,582,911 pairs add to nine. A short calculation predicts this pattern in 202 pairs of numbers. In the 92 pairs where only one number passes the divisor screen, each row wins exactly 46 times. [See the transition](https://lucronn.github.io/prime-grid/pell/#mirror-bridge) · [Proof and counts](research/prime-pattern-research/gfn_family_four_sign_pell24_digits.md#two-runs-of-the-same-length)

In group 96,010, two 100,192,927-digit candidates share their last **12,582,912 digits**. The first division in a base-three Euler test forced at least 865,465 differences in that window. Exact arithmetic found **951,791**. One exponent bit later, the longest consecutive match fell from **11,525,188 digits to six**. A second pair went from **12,557,611 to seven**. All four candidates still have unknown primality. [First division](https://lucronn.github.io/prime-grid/pell/#reduction) · [Compare the grids](https://lucronn.github.io/prime-grid/pell/#echo) · [Find the seven](https://lucronn.github.io/prime-grid/pell/#echo-188806-run) · [Reproduce the results](research/prime-pattern-research/gfn_family_four_sign_pell24_echo.md)

Jump to any digit in either number. Across all **100,002,636 columns**, the four longest runs of pairs adding to nine span **12,582,911**, **242,582**, **7** and **7** columns. The shorter of the two big runs begins at digit 49,670,989. At its other end, a 9 and a 2 send a carry through every column in the run. [Explore the short mirror](https://lucronn.github.io/prime-grid/pell/#mirror-short) · [Follow the carry](https://lucronn.github.io/prime-grid/pell/#mirror-eleven) · [Digit 100,000,000](https://lucronn.github.io/prime-grid/pell/#mirror-100000000) · [Full scan and proof](research/prime-pattern-research/gfn_family_four_sign_pell24_digits.md#the-short-mirror)

In **all 18 pairs** on two more boards, the numbers share 8,388,609 final digits. One member of each pair has a divisor and the other passes all 628 checks. At the first difference, the digit offsets repeat **6, 6, 8**. Switch signs to get **4, 4, 2**. [All 18 reversed](https://lucronn.github.io/prime-grid/pell/#opposites) · [Proof and counts](research/prime-pattern-research/gfn_family_four_sign_pell24_opposites.md)

In two other groups, every one of 18 corresponding pairs shares exactly **10,485,798 final digits**. In seven pairs only one number passes the 628 divisor checks. Move one shift to the right to see the same 23-digit increment on both rows. All 24,638 groups with a 5 + 5 carry share that increment. [Compare matching tails](https://lucronn.github.io/prime-grid/pell/#twins) · [Proof and counts](research/prime-pattern-research/gfn_family_four_sign_pell24_census.md#one-step-across-24638-groups)

The two numbers share the first **24,956,785** digits and the last **12,582,912**. Immediately before the matching tail, the digits add to nine in **12,582,911 consecutive columns**. Jump to any one of them. The positive sign has two known prime divisors. The negative sign passed all 628 checks and remains unproven. [Explore the mirror](https://lucronn.github.io/prime-grid/pell/#mirror) · [Jump to digit 80,000,000](https://lucronn.github.io/prime-grid/pell/#mirror-80000000) · [Find the carry](https://lucronn.github.io/prime-grid/pell/#mirror-carry) · [Proof and reproduction](research/prime-pattern-research/gfn_family_four_sign_pell24_digits.md)

Across 625 groups, **every third shift** extends the matching tail. The blue-green circles and crosses show the sieve outcomes, while the numbers underneath give the extra digits. [See the three-column pattern](https://lucronn.github.io/prime-grid/pell/#23458) · [Five extra digits](https://lucronn.github.io/prime-grid/pell/#94887) · [Derivation and counts](research/prime-pattern-research/gfn_family_four_sign_pell24_census.md)

In **221,742 pairs**, two identical fives start a carry. Group 697 has two 100,184,779-digit numbers where the fives send a carry through **10,485,792 consecutive pairs** adding to nine. Select a shift to see the actual digits. The first extra digit repeats every two shifts, the second every four and the third every eight. [Find the hidden 5 + 5](https://lucronn.github.io/prime-grid/pell/#697) · [See 13 extra digits](https://lucronn.github.io/prime-grid/pell/#104786) · [Expanded census](research/prime-pattern-research/gfn_family_four_sign_pell24_census.md#when-the-carry-is-part-of-the-matching-tail)

## A magic square with 100 million digits per number

Explore one million boards. A deeper sieve proved **627,643 of 41 million numbers composite**. Only one board lost five positions on the original line of 13. The longest run with all 41 positions clear lasted 21 consecutive shifts. [Browse every board](https://lucronn.github.io/prime-grid/magic/#scan) · [Five hits on the line](https://lucronn.github.io/prime-grid/magic/#scan-88941) · [Start of the streak](https://lucronn.github.io/prime-grid/magic/#scan-777608) · [Evidence and cost](research/prime-pattern-research/prime_thirteen_magic_scan.md)

The 35 marked grid positions and six additional magic-square positions have no prime divisor through **115,000,000**. Assign the next 41 primes to any subset of the positions while preserving each number’s first and last 15,000 digits. Passing the sieve leaves primality open. [Keep only the 13](https://lucronn.github.io/prime-grid/magic/#only13) · [Try the switches](https://lucronn.github.io/prime-grid/magic/#wheel) · [Shift 184,432](https://lucronn.github.io/prime-grid/magic/#100m) · [Watch the twins split](https://lucronn.github.io/prime-grid/magic/#collapse) · [Reproduce the calculation](research/prime-pattern-research/prime_thirteen_magic_wheel.md)

On 393,216 smaller examples, the first divisors of a number’s twelve neighbors helped predict which centers were prime. With 98,304 selections, the rule found **4,213 proved primes**. Checking the same small divisors on the center directly found **5,881**. [Compare the results](https://lucronn.github.io/prime-grid/magic/#prediction)

## One divisor, ten hits

Compare two boards whose 36 numbers all share their first **18,332,081 digits**. Switch from one divisor to all 628 to see a single additional cell fall. The two boards in the second example stay perfect inverses. [One exception](https://lucronn.github.io/prime-grid/pell/#stripes) · [Perfect inverse](https://lucronn.github.io/prime-grid/pell/#inverse)

The prime **167,772,161** divides ten numbers in each of 752 groups. Select a cell to see which other numbers share its smallest divisor. The browser checks every possible prime divisor below 2³⁸ for your group. Across all 311,037 groups, 1,818,107 numbers are confirmed composite and 3,780,559 still need primality tests. [Alternating columns](https://lucronn.github.io/prime-grid/pell/#4751) · [All 18 open](https://lucronn.github.io/prime-grid/pell/#298) · [Two left](https://lucronn.github.io/prime-grid/pell/#264284)

## Full research project

[Download the complete project · primetime-patterns.zip](https://github.com/lucronn/prime-grid/releases/download/primetime-patterns-2026-12-23/primetime-patterns.zip) (758 MB). The December 23, 2026 release contains 14,058 files, including both research projects, the offline viewers, the 13-prime study, maps, journals and experiment data. Extract the entire archive so the relative links and shared source files work.

[Browse the matching snapshot](https://github.com/lucronn/prime-grid/tree/38cee3c2ad74e7f5323088d204809c2b9f848d83) · [Release notes and SHA-256 checksum](https://github.com/lucronn/prime-grid/releases/tag/primetime-patterns-2026-12-23) · [Download the latest work on main](https://github.com/lucronn/prime-grid/archive/refs/heads/main.zip)

| Start here | Contents |
| --- | --- |
| [Pattern research](research/prime-pattern-research/README.md) · [Full ledger](research/prime-pattern-research/LEDGER.md) | Candidate selection, number theory, GPU implementations and experimental results |
| [Mersenne search](research/eff-prime-search/README.md) | Candidate comparisons, screening and verification tools |
| [13-prime study](research/prime-pattern-research/prime_line_13.md) · [Interactive source](patterns/prime-thirteen.canvas.tsx) | The original line, its spacing and the grid visualization |
| [Experiments](research/experiments/) · [Figures](research/figures/) | Supporting reports, datasets, benchmarks and plots |
| [Full grid](research/figures/Prime%20Grid.png) · [Right and down](research/figures/Prime%20Grid%20-%20Right%20and%20Down.png) · [Both directions](research/figures/Prime%20Grid%20-%20Both%20Directions.png) | Original 32,767 × 32,767 pixel maps |
| [Candidate census](research/experiments/even-census/) · [Replay instructions](research/prime-pattern-research/gfn_family_four_even_census.md#replay) | 4,093,353 surviving candidates and two independent rank samples |

The research folders are a snapshot. The [activity tracker](research/README.md) updates separately. Open large journals locally or use GitHub’s **Raw** button. References marked “local file” point to machine-specific logs, account records or saved runs.

## Main search milestones

The timeline follows the initial Mersenne shortlist, tests of prediction models and GPU benchmarks at 100 million digits. Select a milestone to see the comparison and its assumptions. The daily activity chart reads the public ledger on page load. The timeline highlights selected results from both research journals. [Open the interactive timeline](https://lucronn.github.io/prime-grid/milestones/)

[![Search timeline and the 13 × 13 square with 13 primes down the middle and 22 more in the other columns.](docs/milestones.png)](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes)

Switch between the **13-prime line** and the **40-prime record**. The counts below each square show the five columns containing primes. Their positions mirror each other. The first square wins among all 596 with a full prime center column across all spacings. The second wins across all 536,281,258 distinct squares at width 30,030. [View both squares](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes)

The December 24 search model projects **91,888 T4-years** for a 50% chance of finding and proving a 100-million-digit prime. This assumes sufficient supply, the modeled prime yield and dependence between candidates, sustained GPU throughput and the generalized Riemann hypothesis for the fields used. A full search has yet to demonstrate the projected saving. [Current estimate](https://lucronn.github.io/prime-grid/milestones/#current-cost) · [Costs and assumptions](research/prime-pattern-research/prime_thirteen_magic_wheel.md#search-cost) · [Latest activity](research/README.md) · [Research index](research/INDEX.md)

Against the December 23 estimate of **93,491 T4-years**, sharing a final check across four spans could save **288.85 T4-years**. All 171 interrupted CPU tests recovered. The projected saving still needs a GPU trial. [December 23 estimate](https://lucronn.github.io/prime-grid/milestones/#dec-23-cost) · [Shared checks](https://lucronn.github.io/prime-grid/milestones/#shared-check) · [Recovery tests](https://lucronn.github.io/prime-grid/milestones/#recovery-check) · [GPU trials](https://lucronn.github.io/prime-grid/milestones/#middle-transform) · [Timings and assumptions](PROGRESS.md#current-search-estimate)

Change all 13 primes while keeping the sum, sum of squares and sum of cubes. Compare 13 straight columns with 66 mixed paths on a board of 169 distinct primes. Open any total to see where the digits differ. [Try the four sums](https://lucronn.github.io/prime-grid/milestones/#prime-paths) · [Construction and counts](PROGRESS.md#four-sums-of-thirteen-primes)

Two larger lines let you replace six primes while keeping the first four power sums. Toggle the three pairs and watch the spacing change. On the original line the closest swap misses by one composite, 15,135,253. [Try both lines](https://lucronn.github.io/prime-grid/milestones/#four-sum-swaps) · [Proof and census](PROGRESS.md#the-first-four-sum-swaps)

## Explore the grid

Open **Pattern map** to see all 1,073,676,289 cells at width 32,767. Each color counts every prime in a 151 × 151 tile. Select a white dot to highlight a pattern in gold and inspect its copies. **Keep center across layouts** follows the same number as you switch layouts. **Shape** changes the outline and cell symbols independently. [Whole-grid map](https://lucronn.github.io/prime-grid/map/)

| Layout | Dense patches | Patterns with 3+ copies | Most primes in a patch |
| --- | --- | ---: | ---: |
| [Staggered](https://lucronn.github.io/prime-grid/map/#layout=staggered) | 9+ in 37 cells | 626 | 10 |
| [Rows](https://lucronn.github.io/prime-grid/map/#layout=rows&shape=square) | 10+ in 49 cells | 212 | 12 |
| [Two-arm spiral](https://lucronn.github.io/prime-grid/map/#layout=spiral&shape=hexagon) | 10+ in 49 cells | 9 | 14 |

Rows and the spiral use complete 7 × 7 squares on a single arm. A copy must match every prime position in the same orientation. The opposite arm rotates these patches by 180° and repeats their numbers, so the map counts each pattern once and plots both locations. Staggered columns use six nearest neighbors and the existing heptagon catalogs for each half. The different patch sizes and thresholds affect the counts.

The December 23 heptagon scan checked every complete 37-cell patch in each half at width 32,767. One arrangement of ten primes has four copies using 40 distinct primes. Each stored placement has an interactive grid, a link and a JSON download. [Ten-prime repeats](https://lucronn.github.io/prime-grid/milestones/#heptagon-ten) · [Nine-prime repeats](https://lucronn.github.io/prime-grid/milestones/#heptagon-nine) · [Empty patches](https://lucronn.github.io/prime-grid/milestones/#heptagon-empty) · [Isolated primes](https://lucronn.github.io/prime-grid/milestones/#heptagon-isolated) · [Two exceptions](https://lucronn.github.io/prime-grid/milestones/#heptagon-exceptions) · [Counts and method](milestones/heptagons/README.md)

Each heptagon represents one integer. Clicking a gap selects the nearest cell. Alternate columns sit half a cell apart vertically, so a step down a column still adds or subtracts the grid width. Pick **Full grid** to see the seven-sided overview, then click a sample to zoom to its number.

Select **Trace 13 primes** below the grid or in **Grid width** to highlight the line from 14,933,623 to 15,293,983. Each row adds 30,030. Click any prime in the list to zoom in, then choose **Fit run** to see all thirteen. [Trace the line on the grid](https://lucronn.github.io/prime-grid/?example=thirteen)

Compare the **35-prime square** centered on 15,113,803 with the **40-prime square** centered on 440,177. Switch the sieve to 13 and mirror the comparison to align all 65 eligible positions. [Compare the squares](https://lucronn.github.io/prime-grid/patterns/#squares) · [Explore 596 prime lines](https://lucronn.github.io/prime-grid/patterns/#lines) · [Mersenne pilot](https://lucronn.github.io/prime-grid/patterns/#mersenne) · [TSX sources](patterns/)

Select **100M digits** to explore the decimal expansion of the unverified Mersenne candidate $2^{332268407}-1$. Its 100,022,758 digits run left to right in 10,000 columns. Scroll or pinch to zoom, drag to pan, and double-click to read a digit. **Fit all** shows the entire range. Below one device pixel per cell, the viewer samples the upper-left digit of each block. **Go to digit** uses positions starting at 1. [Full number](https://lucronn.github.io/prime-grid/digits/) · [Digit 100,000,000](https://lucronn.github.io/prime-grid/digits/?digit=100000000)

### Prime patterns

**Find patterns** groups lines, twin pairs, squares and Astra suggestions by their exact spacing. Each rule needs at least three copies with disjoint prime values in the scan. **Next copy** visits the examples. With **Through pin** enabled, one example must contain the selected prime.

For each rule, the finder uses the smaller primes to predict the largest member. It checks every matching start in a separate range of 200,000 target numbers and compares the hit rate with the prime rate among odd targets that fit the same grid shape. The results include misses. Select a test to see its numbers on the grid. The list ranks rules by copies in the original scan, so the test results stay separate from selection.

What happens to a straight line of primes when a grid gets one column wider? In the example below, the line flips direction. The same six primes still appear in the same order.

[![The dashboard traces six primes across a 32,767-column grid. The panel shows their common step and an independent check of the prime rate.](docs/grid.png)](https://lucronn.github.io/prime-grid/)

## Reproduce the example

1. Open **Grid width**. Enter `332268407` in **Go to number** and press Enter.
2. Click **Scan widths** with **All presets + current** selected. Open **Shared runs**.
3. Scroll to the group starting at **332,727,203**. Switch between **32,767** and **32,768** columns.

Going down eight rows, the line moves four cells right on one grid and four left on the other. Both movements give the same distance in the integer sequence.

```text
8 × 32,767 + 4 = 262,140
8 × 32,768 − 4 = 262,140
```

This scan finds **405 recurring prime sequences** across eight layouts. The longest run in this window contains nine primes. In a separate interval, its step produced a 59.97% prime rate among eligible endpoints, compared with a 61.17% baseline. The visual pattern gave no measurable advantage in that check. [See the counts and method](PROGRESS.md#checking-a-pattern-on-new-numbers)

## How it works

- **Rendering.** The default layout spans 32,767 × 32,767 cells. Two mirrored sequences meet at 1 and extend to 536,838,145. A segmented sieve computes the visible cells. Below one device pixel per cell, each block shows the color of a reproducible sample. Selecting the block reveals its sampled integer.
- **Interaction.** Pin a number, change the width, or drag bands to compare rows, columns and diagonals. Pink lines connect consecutive composites and stop at each prime or 1.
- **Search.** A Web Worker scans a 180 × 120 window at each width and groups matches by their actual prime values. The band scanner packs primality into bits and counts overlapping positions with word operations.
- **Verification.** A browser test drives the same controls as a visitor. Python independently checks the primes, spacing and endpoint counts. GitHub Pages publishes the viewer after the checks pass. [Test source](tests/check_dashboard.py) · [Workflow](.github/workflows/pages.yml)

## Run locally

For the latest pattern map, open `map/index.html` from the current repository with the `milestones/heptagons` folder alongside `map` under the repository root. The saved counts load offline. A C++17 compiler can reproduce the row and spiral catalogs and check them against the saved data.

```sh
c++ -O3 -std=c++17 tests/scan_map.cpp -o /tmp/scan-prime-map
/tmp/scan-prime-map | cmp - map/counts.js
```

Extract the [full research project](#full-research-project) and open any of these files directly in a browser. The ZIP includes the compiled studies and all 154 decimal tiles.

| File | Offline view |
| --- | --- |
| `Explore Prime Grid.html` | Interactive grid and both scanners |
| `patterns/index.html` | Prime squares, the 596 lines of 13 primes and the Mersenne comparison |
| `digits/index.html` | All 100,022,758 digits of the candidate at five zoom levels |
| `milestones/index.html` | Timeline and a saved snapshot of ledger activity |

To rebuild the interactive studies from TSX, install Node.js with npm and run these commands from the project root. The bundled app uses [Preact](patterns/preact-LICENSE.txt).

```sh
npm --prefix patterns ci
npm --prefix patterns run build
```

To regenerate the decimal tiles, use a C compiler and the GMP development library. On Apple Silicon with Homebrew, add `-I/opt/homebrew/include -L/opt/homebrew/lib` to the compiler flags.

```sh
cc -O2 -std=c11 digits/build.c -lgmp -o /tmp/prime-grid-tiles
/tmp/prime-grid-tiles digits/tiles
```

**Scan with Astra** opens the current view in a local tab and starts one review with Astra 6.3 Max. Further scans run in that tab. The viewer sends up to 180 prime coordinates and 12 candidate patterns, then checks suggested shapes against the sieve. The **Astra** results show the completion time, the selected rule and any verified shapes. Choose a finding to highlight it in gold on the grid.

**Scan history** reopens completed scans, including scans with zero findings, without another model call. The launcher saves a timestamped JSON file for each scan in **Astra Scans** beside the launcher. These files stay on your Mac. A finding records repeated spacing in the scanned area. The prediction panel measures how often that rule held in a separate range.

On macOS, start **Prime Grid with Astra.command** with Python 3 and a signed-in `codex-astra` CLI at `~/.local/bin/codex-astra`. Keep the launcher running while using Astra. The GitHub Pages button connects to the local dashboard at `127.0.0.1:49367`. If the port is busy, use the tab opened by the launcher.

To run the checks in a Python virtual environment, use

```sh
python3 -m pip install playwright==1.59.0
python3 -m playwright install chromium --only-shell
python3 tests/check_dashboard.py
python3 tests/check_digits.py
python3 tests/check_patterns.py
```

The embedded Inter and IBM Plex fonts include their SIL Open Font License notices in the viewer.
