# Three prime lines meet at 15,143,833

The **eighth prime** on the original line starts two other lines.
One reaches **14 primes**. The other reaches **13**. The three
lines share exactly one number and contain **38 distinct primes**.
The first new step is the smallest possible for another 13-term
prime progression that shares any of the original thirteen.

![Two grids with a unique eighth starting position and four extra matches after overlay.](prime_thirteen_junction.png)

[Why the eighth prime](#why-the-eighth-prime)
· [The shared break](#two-lines-stop-on-the-same-two-divisors)
· [The original square](#which-of-the-original-blanks-can-ever-fill)
· [Search and checks](#how-the-minimum-was-verified)

## The two closest spacings

Let P = 15,143,833 and D = 30,030. Each row gives a complete run,
read from the smaller number to the larger. The original starts
seven steps before P. Both other lines start at P.

| Line | Step | First prime | Last prime | Terms |
| --- | ---: | ---: | ---: | ---: |
| Original | 30,030 | 14,933,623 | 15,293,983 | 13 |
| A | 363,836,195,652,930 | 15,143,833 | 4,729,870,558,631,923 | 14 |
| B | 445,167,407,594,910 | 15,143,833 | 5,342,008,906,282,753 | 13 |

The two spacings are D times 12,115,757,431 and 14,824,089,497.
These are the only other progressions of length 13 sharing any
original prime with step up to **600,600,000,000,000**, counting
an increasing progression once. The second 13-term window inside A
drops P and shares no number with the original.

### Why the eighth prime

For a prime line of length 13 starting above 17 and a step s
nonzero modulo 17, the first prime must have one of the residues
**s, 2s, 3s, 4s** modulo 17. The thirteen forbidden starts are
0, −s, −2s, …, −12s. Each puts a multiple of 17 on the line.

| Step | Remainder of step mod 17 | Possible first residues | Positions that pass on the original line |
| --- | ---: | --- | --- |
| A | 12 | 2, 7, 12, 14 | 1, 4, **8**, 11 |
| B | 4 | 4, 8, 12, 16 | 7, **8** |

Only position 8 passes both checks. The calculation uses just the
first 13 terms of A. It applies once the spacings are given.

**A rule for other pairs of lines.** Suppose their steps are
nonzero modulo 17 and the first is three times the second modulo 17.
Divide the starting residues by the second step modulo 17.
The permitted sets become {3, 6, 9, 12} and {1, 2, 3, 4}.
Their common start must have scaled residue 3. The preceding term
on the first line and the fifteenth term on the second are
multiples of 17. More generally, of the 16 nonzero step ratios,
**8, 11, 14, 15 and 16** prohibit any common start above 17.
Each makes the sets disjoint. This rule filters pairs of lines.

### Two lines stop on the same two divisors

The next number after the original line and the next after A
have greatest common divisor **589 = 19 × 31**.

| Break | Value | Factorization with a verified divisor |
| --- | ---: | --- |
| Before the original | 14,903,593 | 29 × 513,917 |
| After the original | 15,324,013 | 589 × 26,017 |
| After A | 5,093,706,754,284,853 | 589 × 8,648,059,005,577 |
| After B | 5,787,176,313,877,663 | 1,201 × 4,818,631,402,063 |

For A = uD the index difference between the two breaks is
14u − 6 = 169,620,604,028 = 589 × 287,980,652. Thus the
two positions always agree modulo 589 when the pattern moves.

**The prime positions force the divisor 19.** Translate all three
lines by the same amount, keeping the steps fixed. Write each
position as P + rD. The original primes occupy r = −7 through 5.
Modulo 19 they leave six positions open, 6 through 11. The following
five marks fill five of those positions. Count the shared prime
as term 1 on each new line.

| Term | Index r | r mod 19 |
| --- | ---: | ---: |
| A, 11th | 10u | 7 |
| A, 7th | 6u | 8 |
| A, 3rd | 2u | 9 |
| B, 12th | 11 × 14,824,089,497 | 10 |
| A, 14th | 13u | 11 |

One residue class of r must give a multiple of 19. Only **6**
remains, so both the original and A must stop on a multiple of
19. The [exact enumeration](prime_thirteen_junction.py) finds
eight ways to choose the five marks. The last two in the table
are essential. Removing either one allows both additional positions
to pass every local divisibility test. The divisor 31 is specific
to this example.

### How long could translated copies be?

The 38 marks force the common prime P to be **12 modulo 17** and
**16 modulo 19**, hence **301 modulo 323**. For 17 the two long
lines alone suffice. For 19 we used all three. Any small prime
exception would have to occur at the very first original mark.
Direct tests exclude each such prime through 41 as the start.

| Line | First forced break to the left | First forced break to the right | Maximum terms |
| --- | --- | --- | ---: |
| Original | P − 10D, divisible by 17 | P + 6D, divisible by 19 | 15 |
| A | P − A, divisible by 17 | P + 14A, divisible by 19 | 14 |
| B | P − B, divisible by 19 | P + 14B, divisible by 17 | 14 |

At each left break, setting the term equal to its divisor conflicts
with P ≡ 301 modulo 323. The right breaks exceed the divisors.
Consequently **A must be exactly 14 terms long in every copy**.

All three maxima together would require 41 primes. This shape
passes every finite divisibility screen after a suitable translation.
For primes through 41, one permitted P is 96,499,709,055,751 modulo
304,250,263,527,210. Every larger prime misses a residue because
there are only 41 marks. The Chinese remainder theorem lets us
combine any finite list of these choices. Finding an actual
41-prime example remains open here.

## Four extra matches after overlay

The [picture](prime_thirteen_junction.png) turns the original line
across the top. Columns add 30,030. Rows add the full spacing A
or B. A pixel match means that both **positions** contain primes.
Their integer values differ below the first row.

The two 13 × 13 crops contain 48 and 47 primes. Their top rows
and eighth columns supply 25 guaranteed matches. The four others
are at **(column, row) = (9, 2), (9, 11), (13, 2), (13, 9)**.
Two occur in the second row, so the same triple of offsets
0, 30,030, 150,150 from the shared column gives primes on the
top row, one A-step down and one B-step down.

Outside the guaranteed lines, 70 and 61 positions survive
trial division through 719. Exactly 28 are available on both
grids. Choosing 23 of 70 and 22 of 61 independently and uniformly
gives 28 × (23/70) × (22/61) = **3.318 expected matches**.
The exact chance of four or more is **43.27%** under this shuffle.
The [calculation](prime_thirteen_junction.py) checks the entire
distribution by conditioning on the first draw and separately
by counting all common subsets of each size. This comparison is
retrospective. The extra coincidences are ordinary under this model.

## Which of the original blanks can ever fill?

![Prime pixels, least divisors and alternative positions in the original 13 by 13 square.](prime_thirteen_compatibility.png)

Return to the original orientation. A row adds D and a column
adds one. Preserve all 35 actual prime positions while changing
the starting integer. Of the 134 blank sites, **108 must stay
composite**. The other 26 can each pass local screens with the
35. At most 23 can do so together.

The [compatibility check](prime_thirteen_compatibility.py) finds
that divisors 2, 3 and 5 force five eligible columns, at offsets
−6, −2, 0, +4, +6. Modulo 17 four more positions drop out, leaving
61. The two possible center residues at 19 and two at 23 give
four maximal layouts of **56, 56, 57 and 58**. Either choice
at 19 already takes care of 29, the only other prime covering
all 61 sites. Each maximal layout misses at least one residue
at every prime. Small starts are excluded by direct tests.

There are ten incompatible pairs among eight contested sites.
All other 18 additions are free of these conflicts. Checking
the 256 subsets of the eight sites gives 49 feasible choices,
each compatible with every subset of the 18 others. This gives
**12,845,056** locally possible subsets including the empty one.

The unique largest layout is exactly the set of pixels in the
original square surviving division through 23. It also gives the
[maximum 15 opposite pairs](prime_thirteen_rotation.md#sharp-local-limits-for-half-turn-matches).
In any translation realizing all 58, the middle prime must equal
105,563,225,623 modulo 303,946,317,210. The three center positions
immediately above the line would be divisible, from top to bottom,
by 17 × 23, 31 × 37 and 41. The two immediately below would have
divisors 19 × 29 and 17. The original has 35 actual primes.

## How the minimum was verified

Suppose a second increasing line shares a prime with the original.
If its step is at most 13, even its smallest term exceeds 13.
Every prime through 13 must divide the step, an impossibility.
For a larger step, any prime q ≤ 13 missing from the step forces
a multiple of q somewhere on the line. It must be q itself and
therefore first. If q ≤ 11 the term q steps later is composite.
Starting at 13 would require 7 to divide the step, so all terms
would be 6 modulo 7. All thirteen original primes are 5 modulo 7.
This proves that every eligible step has the form **30,030k**.

For a shared prime p at zero-based position j ≥ 1, positivity
requires k ≤ (p−2)/(30,030j). Testing all **20,233** placements
left only the original line. With the shared prime first, k = 1
also gives only the original. The two independent sieves then tested
every k from 2 through 20 billion for each starting prime, or
**259,999,999,987** start and step pairs. The positive control at
k = 1 passed both screens.

| Multiplier interval | Pairs surviving through 719 | Complete new lines |
| --- | ---: | ---: |
| 2 through 10 billion | 1,302,041 | 0 |
| Above 10 through 20 billion | 1,303,384 | 2 |

The [first sieve](prime_thirteen_radial.cpp) uses the period
17 × 19 × 23 × 29 × 31 and screens 64 multipliers at once.
The [second](prime_thirteen_radial_check.cpp) uses 17 × 19 × 23 × 37,
direct term divisibility and shifted cycles. They agreed on all
2,605,425 surviving pairs. FLINT checked the new terms in increasing
order and GMP checked them in reverse. Direct trial division through
the square roots verified both reported lines and A's 14th prime.
The minimum is also first by final term. Each increase of one in k
adds 12D to that endpoint, while the winning start lies only 7D
above the first possible start.

### What the expectation meant

For fixed starting prime p the 12 new terms are p + jDk with
1 ≤ j ≤ 12. Modulo q the number of forbidden k values is zero
for q dividing D, one for q = p, and twelve otherwise. The
Hardy–Littlewood estimate multiplies the integral of the reciprocal
product of the twelve logarithms by the local factor

    (30,030 / 5,760)¹² × (p−1)/(p−12) × ∏ (1−12/q)/(1−1/q)¹²

where the product runs over primes q ≥ 17. The [replay](prime_thirteen_radial.py)
truncates at one million and integrates from 12.5 to K + 0.5.
All k from 2 through 12 fail directly. Expanding the logarithm
bounds the omitted generic correction by 66/(1,000,000−12) in
absolute log units. The prime-tuple heuristic itself is conjectural.

At the first fixed cap the expected count was about 4.28 and
the actual count was zero. For the 130,091 survivors through
k = 10⁹, the follow-up model predicted about 181, 20 and 1
with exactly 10, 11 and 12 new primes. The observed counts
were 199, 16 and 0. The second 10-billion batch was selected
after the empty first one. The minimum follows from exhaustive
coverage and primality checks, independently of either model.

### Reproduction

Run the linked scripts with assertions enabled in the [offline
environment](gfn_discovery_prefix42.md#reproduction), clang++ and
Matplotlib 3.11.2. The two C++ programs build in a temporary
directory. Times cover single-threaded low-priority M4 runs.

| Script | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| [Census](prime_thirteen_radial.py) | 23.19 | 27.45 | 210,452,480 |
| [Endpoints, divisibility and overlap](prime_thirteen_junction.py) | 0.74 | 0.81 | 202,424,320 |
| [Original layout](prime_thirteen_compatibility.py) | 0.11 | 0.20 | 21,151,744 |
| [Both figures](prime_thirteen_junction_plot.py) | 1.37 | 1.57 | 176,095,232 |

The initial tranche, pilots and development checks were additional.
This ordinary-prime search used no GPU or Colab time. No change to
the 93,490.705158 conditional T4-year estimate for the prize search.

## Before the search · December 23, 2026

The original line has primes P(i) = 14,933,623 + 30,030i for i from
0 to 12. The [grid census](prime_thirteen.md#what-the-original-width-hides)
found that the 494 maximal progressions with at least 13 terms
in the first 536,838,145 numbers have disjoint sets of primes.
Look beyond the grid for the smallest positive integer spacing of
another 13-term arithmetic progression of primes sharing a term
with the original. Count the same line in reverse only once.
Check the minimum by last term as well.

* Test all thirteen possible shared primes, including every possible
  position within a new line. For lines starting at the shared prime,
  scan all spacings 30,030k through k = 10¹⁰. Record every match
  through this cap. For an intersection later in the new line, bound
  all spacings by positivity. Cover the small-prime exception to
  the divisibility rule separately.
* Require exact agreement on all survivors after screening through
  719 in two different sieves, plus independent primality checks on
  all surviving progressions. Verify reported positive results by
  trial division. For each hit, count the prime sites in the 13 × 13
  grid with row stride 30,030k and column stride 30,030, starting at
  14,933,623. Check whether either end of the long line extends.
* The local density heuristic, calculated before the search, predicts
  about 0.257, 1.014 and 4.282 additional lines across the thirteen
  starts through k = 10⁸, 10⁹ and 10¹⁰. These are expectations for
  ordinary primes. The position of the first occurrence is unknown.
  This is an exact pattern search, with no test of prize candidates.

Use one low-priority CPU thread, no GPU and no remote runtime.
Check costs on the first small tranche before the full enumeration.

## Follow-up after the first 10¹⁰ multipliers

The first search returned zero hits from 1,302,041 survivors.
Both sieves returned identical lists. The first full pass took
12.26 CPU / 14.44 wall seconds with peak resident memory 108,281,856 B.
As a check count how many of the 12 new terms are prime for each
surviving multiplier through 10⁹. Compare the distribution to
independent probabilities 1 / (log(n) × ∏(1 − 1/q)), using primes
q ≤ 719. Include very small k separately if a probability is above
one. Feed the known original line through both screens as a positive
control. Check the next contiguous tranches of 10¹⁰ multipliers
through at most 5 × 10¹⁰, stopping after the first tranche with
at least one second line. Do not include an adaptive stopping
range in a fixed-range significance claim.
