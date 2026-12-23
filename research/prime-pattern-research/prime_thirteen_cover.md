# Finding the 13-prime line while every term is hidden

Three different sets of **34 prime pixels** force the same eight
remainders as all 105 known primes while using **zero** of the
original 13. The remainders give three possible locations inside
the original grid. A check for multiples of seven eliminates two.
The survivor places the eighth prime at **15,143,833**.

![Three grids with 34 selected marks and the original line hidden, followed by the next placement that passes small-prime checks](prime_thirteen_cover.png)

The picture shows the only minimum set using just ten of the 38
line primes. It takes eight neighbors in the original square,
twelve clues in A and fourteen in B. Of those, three are on the
vertical line in A and seven on the vertical line in B. It omits
the shared pivot. All three hidden-line solutions share 30 clues.

## How to recover the location from the picture

Let P stand for the missing eighth prime. Put D = 30,030,
A = 363,836,195,652,930 and B = 445,167,407,594,910. For a row r
and labeled column c the entry is P + z. The offset z equals

* (r − 8)D + c in the original square, using signed column labels,
* (c − 8)D + (r − 1)A or (c − 8)D + (r − 1)B in the other grids.

Every colored clue excludes P ≡ −z modulo q when the number
would be a proper multiple of q. Use only those offsets, ignoring
the dots, the hidden line and the blank cells. The picture yields

| q | 2 | 3 | 5 | 17 | 19 | 23 | 29 | 31 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Only possible remainder of P | 1 | 1 | 3 | 12 | 16 | 12 | 4 | 23 |

The Chinese remainder theorem gives **P ≡ 15,143,833 modulo
200,360,130**. In the original range 210,217 to 536,687,989
there are 536,477,773 possible placements. The congruence leaves
15,143,833, 215,503,963 and 415,864,093. Their remainders
modulo seven are 5, 3 and 1. The clues allow only 4, 5 and 6.
At the lower boundary we directly checked all 31 starts where a
clue could equal the small divisor itself.

**The first subsequent placement passing all tests through 31**
for the pictured set has P = **616,224,223**. Only eight of
the 34 clues are prime there. The original line has seven primes
in positions 5, 6, 7, 8, 10, 12 and 13. A has four of fourteen
and B has three of thirteen. This is a repeat of the divisibility
test. The [nine-clue experiment](prime_thirteen_hidden.md) required
actual primes on nine other selected sites and first repeated
at 616,908,199.

## Why another 13 appears when the lines are given

Start with the first thirteen primes of each line, hiding the
fourteenth on A. That gives 37 distinct primes, since all three
share one pivot. Among the 67 other observed prime sites, how
many must we add to force all eight remainders?

![The 13 extra primes, with the one mark covering both 29 and 31 highlighted in gold](prime_thirteen_side.png)

| Divisor | Alternative pivot remainders still to exclude |
| ---: | --- |
| 2, 17 | None |
| 3 | 2 |
| 5 | 1, 2, 4 |
| 19 | 4 |
| 23 | 2, 19 |
| 29 | 5, 7, 8, 10, 11, 20, 21, 23, 24, 26 |
| 31 | 3, 19, 20, 24 |

Each new mark can cover at most one alternative per divisor.
Ten are needed at 29, four at 31. Only one side prime covers
an alternative in **both** rows. It is **15,173,869**, in row 9
at +6 in the original square. Its offset 30,036 excludes 8 at
29, 3 at 31, 2 at 23 and 4 at 5. The minimum is at least
10 + 4 − 1 = **13**.

With that prime selected, the nine remaining alternatives at
29 give 36 combinations. For the three at 31, the choice
covering 19 must cover 4 at modulus 19 too. That leaves 2 × 5 × 4
choices. Each combination already covers every other duty except
possibly the alternative 2 at modulus 5. Exactly 18 × 2 × 4 × 3
miss it. Thus **36 × 2 × 5 × 4 − 18 × 2 × 4 × 3 = 1,008**
different sets reach the minimum. Six primes occur in all of them.

If 15,173,869 is hidden, the 14 duties at 29 and 31 require
separate sites. None of those sites rules out 2 modulo 23.
A fifteenth mark is necessary, and 6,912 sets of fifteen work.
If the extra prime on A is given, the minimum stays thirteen
and there are 1,728 ways to reach it.

To force just the two breaks P + 6D and P + 14A to be divisible
by **589 = 19 × 31**, four side sites suffice. There are 80
such minimum sets with the three 13s. No site appears in all 80.

## Why 34 is the minimum with no lines given

This minimum concerns forcing all eight remainders by local
divisibility. [Nine clues](prime_thirteen_hidden.md) can identify
one placement when actual primality and a bounded grid are used.

Translate the known placement by t. For each modulus q, ruling
out all t other than zero requires the selected original values
to cover all q − 1 nonzero residues. Across the eight moduli
there are **121** requirements. Missing one leaves an alternative
residue at that prime. By CRT it can be combined with the original
ones at every other prime in any finite screen and made arbitrarily
large. This is a statement about local tests.

The [integer proof](prime_thirteen_cover.py) weights the requirements
in three cases. Each covering set must hit at least the total
weight. A mark's load is the sum of weights hit by that mark.
Let X = 15,113,803 and Y = 445,167,422,888,893. Each named
required mark has zero load in its case.

| Case | Maximum load per remaining mark | Weight possible with 33 | Weight needed |
| --- | ---: | ---: | ---: |
| Include X | 7 | 32 × 7 = 224 | 225 |
| Omit X, include Y | 5 | 32 × 5 = 160 | 161 |
| Omit both | 2 | 33 × 2 = 66 | 67 |

The checker sums the integer weights and verifies the load on
every allowed prime. The picture attains 34. A separate
[exhaustive enumeration](prime_thirteen_cover.cpp) found **5,415**
minimum sets, ten primes common to all and 95 used at least once.
Exactly three leave the original line entirely hidden. The full
count was repeated in reverse site order, and a Python search
independently recovered the same three with the line masked.

## Reproduction and limits

Run [the checker](prime_thirteen_cover.py) and [figure script](prime_thirteen_cover_plot.py)
in the [radial search environment](prime_thirteen_radial.md#reproduction)
with clang++ and Matplotlib 3.11.2. The final checker and two-figure run used
1.59 and 1.16 CPU seconds, 1.81 and 1.27 wall seconds and peak
resident sizes of 86,786,048 and 175,374,336 bytes respectively
on a single low-priority M4 thread. Exploratory and independent
checks were additional. The grid analysis ran offline.

The steps and clues come from an observed example. The number
13 in the second count follows from the 29 and 31 alternatives
for these specific offsets. The next placement shows the limits
of using the remainders to predict new prime runs. No prize-search
saving has been assigned.

## Follow-up fixed before opening more placements

Use the one pictured 34-site set with the fewest marked line
positions. Put P = 15,143,833 + j × 200,360,130. Exclude all
observed positions through j = 3. For j from 4 through 100,003
keep all placements passing the 34-site screen through 31.

Predict richer hidden lines by requiring the same 34 sites to
avoid divisors 37, 41 and 43. Compare the mean number of true
primes in the hidden 13 positions with the whole pool and with
directly checking those positions for 37, 41 and 43. Within
the direct survivors, compare the extra effect of requiring the
34 clues. Count full lines and check every prime in two libraries.
For a second comparison compute the exact finite-screen fractions
by CRT through 43 and through 719. Use all three thresholds as
specified, without tuning to the results. The extra filter would
have to beat the direct control on prime yield, have enough
candidates and recover its additional cost before considering a
larger follow-up.

## Prediction test on 100,000 later placements

The [independent test](prime_thirteen_cover_check.py) kept
**18,881** placements. All their original positions already
avoid divisors through 31. The fixed remainders enforce this
at the eight listed primes. For 7, 11 and 13, the step 30,030
is divisible by each, and a tested position on A or B has the
same residue as all thirteen hidden positions.

| Additional tests at 37, 41 and 43 | Placements | Actual primes on hidden lines | Mean per line | Best line |
| --- | ---: | ---: | ---: | ---: |
| None | 18,881 | 54,239 | 2.873 | 10 |
| Test 34 clues | 1,135 | 3,298 | 2.906 | 7 |
| Test 13 directly | 5,839 | 18,130 | 3.105 | 10 |
| Require both | 457 | 1,416 | 3.098 | 7 |
| Pass direct, fail clues | 5,382 | 16,714 | 3.106 | 10 |

Testing the clues alone improved mean yield by 1.15% over the
whole pool. Testing the line directly improved it by 8.09%.
Among the direct survivors, adding the clues retained 7.83%
of placements. The mean difference between those retained and
those dropped was −0.0071 primes per line, with both signs across
the ten consecutive blocks. No line reached thirteen. This sample
measures individual hits and cannot estimate the frequency of
complete prime lines.

The dependence has an exact local explanation. For each prime q
above 31 let a set of offsets occupy v different residues. As j
runs over a complete period, the fraction avoiding q is 1 − v/q.
Multiply those fractions and use the union of the two sets for
the joint screen. The additional primes 37, 41 and 43 leave
30.906% of whole lines free of those divisors. Among placements
passing the clues this rises to 40.336%. Direct screening gives
that guarantee on every line it keeps. Extending through 719
retains 0.02724% of the lines directly. Adding the clue condition
would keep just 2.51 in a billion of those qualifying placements
over a complete period.

Two sieve implementations agreed on each decision. FLINT and GMP
agreed on all 245,453 distinct hidden positions. One low-priority
M4 run took 0.61 CPU / 0.68 wall seconds, with 78,348,288 peak
resident bytes. Screening the clues and the line took about
0.10 and 0.09 ms respectively using precomputed residue masks,
too brief for a timing claim. Retire this clue filter for predicting
new lines.
