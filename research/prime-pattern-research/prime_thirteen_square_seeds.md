# Reconstructing all 35 primes in the original square

**Three starting primes suffice to rebuild all 35 primes in the
13 × 13 square, including the line of thirteen.** Start with
**3, 18,485,251 and 28,540,931**. Each round keeps the earlier
primes and adds prime averages of distinct earlier pairs. Every
one of the 35 is present after 15 rounds. Take away any one of
these inputs and the other two reach **zero** of the 35.

[Replay all 35 cells](prime_thirteen_square_seeds.html#three)
· [Four local inputs](prime_thirteen_square_seeds.html#four)
· [Start within the square](prime_thirteen_square_seeds.html#inside)

| Starting rule | Fewest inputs | Minimum extension | Rounds |
| --- | ---: | ---: | ---: |
| Outside the square's numerical interval | 3 | 14,933,614 | 15 |
| Outside, every input greater than 3 | 4 | 288,460 | 17 |
| Only the square's prime cells may be used | 16 | 0 | 2 |

Minimize the number of starting primes first, the larger extension
past either end second, and rounds third. The 15-round optimum
applies at the minimum extension. The first two rules allow prime
intermediates anywhere between the starting numbers. The third
counts supplied cells as already filled. The 35 cells are the
targets. Many other primes can appear along the way.

## Watch 3 switch the colors

The 13 centers are 14,933,623 + 30,030r for r from 0 to 12.
The square extends six integers to either side of each center.
Its numerical interval is [14,933,617, 15,293,989]. Of the 35
primes, **23** have remainder one modulo three (blue), including
the whole center line. The remaining **12** have remainder two
(green). The average of a blue and a green prime is a proper
multiple of three. Two primes of the same color keep that color
whenever their average is prime.

Averaging with 3 changes the color. In round 1 the two new primes are

    (3 + 18,485,251) / 2 =  9,242,627
    (3 + 28,540,931) / 2 = 14,270,467

Each of those pairs alone stalls right there. Together the two
averages can use the *other* large input. In round 2,

    (14,270,467 + 18,485,251) / 2 = 16,377,859
    ( 9,242,627 + 28,540,931) / 2 = 18,891,779

The first two square cells in the saved proof appear in round 12.
They are 14,963,657 and 15,203,891. The proof adds two more
in round 13, seventeen in round 14 and fourteen in round 15.
For example, these two pairs give the middle prime and the
[eighth prime where three long lines meet](prime_thirteen_radial.md).

    (15,090,307 + 15,137,299) / 2 = 15,113,803
    (15,121,573 + 15,166,093) / 2 = 15,143,833

The [construction](prime_thirteen_square_seeds.py) used both
large primes congruent to 3 modulo 4,096. This allows repeated
halving of displacements while preserving oddness. In the pilot
I favored pairs that grew quickly in both colors. Once the pool
grew large, I kept a sample of parents near the upper end, near
the square and spread across the pool, then looked for reflected
partners around each target. The run visited 344,636 primes.
Following only the parents actually used leaves **610 primes,
607 exact averages**. The displayed rounds for this triple give
one schedule. An individual prime may have a shorter derivation.

## Why three is the minimum

An input of 2 cannot make an integral average with any other
prime. Without 3 each color must start with at least two inputs
to generate a new prime of that color. So a solution with at most
three inputs must include 3.

Suppose only 3 and q are available. Every descendant has the form
3 + j(q−3)/2ʳ at round r, by induction. The odd part of q−3 must
divide every target difference. Two targets are 14,933,621 and
14,933,623, so q = 3 + 2ᵏ. Necessarily q exceeds the entire square.
The first new value must be 3 + 2^(k−1). It and q have an average
divisible by 3. Thus the next new value must be 3 + 2^(k−2).
One of the three exponents is 2 modulo 3, giving a proper multiple
of 7 because the powers of 2 cycle through 1, 2 and 4 modulo 7.
The pair can never reach the whole square.

Three inputs therefore require 3, which extends 14,933,614 below
the first cell. The successful triple meets that bound. Its two
large primes are both smaller than the resulting upper cap of
30,227,603.

## Why fourteen rounds cannot suffice at this distance

At that cap, averaging any prime with 3 gives at most
**15,113,803**, exactly the middle of the line. Both colors
have targets above the middle. To reach them, each color must
already have a starting prime above the middle, since same-color
averaging never increases its maximum. Outside inputs must
therefore include a blue x and a green y, both above 15,293,989.

### A finite set of possible coefficients

Write X = (x−3)/2, Y = (y−3)/2 and U = (t−3)/2 for a target t.
At round r put N = 2ʳ. A reachable t has a representation by
nonnegative integers i and j with

    N U = i X + j Y
    blue target     i + 2j ≤ N
    green target   2i +  j ≤ N

At round zero the two large inputs have coefficients (1,0)
and (0,1). For a retained value double both coefficients.
For same-color parents add their coefficients. Averaging with 3
keeps the other parent's coefficients and doubles N, so the
opposite color's inequality holds as well. This proves the
bounds by induction, using the fact that different nonzero
colors cannot produce a prime together.

Set N = 16,384. The targets whose U values differ by one imply
that d = gcd(X,Y) divides N. Put P = X/d and Q = Y/d. For a
blue target the least nonnegative j solving jQ ≡ (N/d)U modulo P
is the best possible. Increasing j by P reduces i by Q, so
i + 2j increases by 2P − Q, positive across this seed interval.
A negative i at the first solution can only get smaller. Exchange
P and Q for green targets.

For the winning triple alone, take green t = 15,173,867. The
equation for the own-color and opposite-color coefficients is

    6968 a + 4513 b = 4(15,173,867 − 3).

The smallest b is 5,936, giving a = 4,866. The cost a + 2b is
16,738, already above 16,384. The same obstruction occurs for
15,263,957. This verifies a lower bound for this triple without
a search over competing triples.

### How to cover all other triples

For d ≤ 128, P exceeds N. The blue opposite-color coefficient j
lies in [0,N/2]. Any two equal U differences force equal changes
in j, since these changes agree modulo P and their difference
has absolute value at most N. On the three blue primes at offsets
−6, 0, 6 in the first row let k be the change for a U increment of
3. Down the thirteen centers let w be the change for an increment
of 15,015. Then

    |k| ≤ N/4,     |w| ≤ N/24,     5005k − w ≡ 0 mod P.

Neither k nor the multiple of P can vanish. Otherwise
kQ ≡ 3N/d modulo P contradicts P > 3N/d, or 5005|k| exceeds
the bound for w. Each positive multiple of P through
5005N/4 + N/24 leaves at most one candidate for |k| by rounding
to the nearest multiple of 5,005. Check both signs. Solve
kQ ≡ 3N/d modulo P, including all solutions for even P. The
[primary census](prime_thirteen_square_depth.cpp) checks those
prime pairs, and directly checks the shorter lists at d ≥ 256.

The [second census](prime_thirteen_square_depth_check.cpp) instead
fixes the green input. For d ≤ 64 it recovers the first coefficient
from the horizontal change a by 3i ≡ aU modulo Q, where Q > 3N.
It uses both end rows and recovers P by integer division. It tests
all larger d directly. Both implementations produced exactly the
same **16,466 distinct triples** passing the coefficient bounds.

| d | 1, 2, 4, 8 | 16 | 32 | 64 | 128 | 256 | 512 | 1,024 | 2,048 | 4,096 | 8,192 | 16,384 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Triples | 0 | 1 | 2 | 0 | 3 | 4 | 27 | 135 | 7,734 | 6,461 | 1,617 | 482 |

The [exact average search](prime_thirteen_square_depth.py) and
independent C++ replay both carried these triples through round
13 or until they stalled. A target t is present by round 14 if
already known or if some known p has 2t − p known. Only 77 triples
were still growing after round 13. Of these, 75 reached zero targets,
one reached a single target, and one reached three. Stalled triples
were checked for full coverage too. **No triple at the minimum
extension finishes in 14 rounds.** This proves the 15-round minimum
in conjunction with the explicit construction.

## Four closer starting primes

With all inputs above three, both colors need a pair. The unique
closest four consist of the following two independent pairs.

| Color | Lower input | Upper input | Square primes produced | Round of last arrival |
| --- | ---: | ---: | ---: | ---: |
| Blue | 14,769,847 | 15,556,279 | 23 | 17 |
| Green | 14,796,017 | 15,582,449 | 12 | 17 |

The blue pair alone generates all thirteen center primes and ten
other cells. Both pairs are **786,432 apart**. The two colors together
have 38,310 known primes through round 17. The viewer needs only
301 to show where every target came from.

For each color, target differences have gcd six. The odd part of
the seed gap divides six and is divisible by three. Each pair
must span the square because both its inputs are outside and
its targets inside. Thus its gap is 6 × 2ˢ and s ≥ 16. At s = 16
all 334 prime pairs fail, even without a round limit. At s = 17
the search through the winning extension of 288,460 checks 1,442
prime pairs. Only the two above succeed. Every larger gap already
forces a greater extension.

Some target difference in each color is six times an odd number.
After r rounds every difference must be a multiple of the gap
divided by 2ʳ. Hence r ≥ s and **17 rounds is fastest even allowing
a larger extension for four inputs above three**. Of the 35 cells,
32 arrive at their individual earliest dyadic round. The exceptions
are 14,933,623, 14,993,681 and 15,263,959, delayed three, two and
one rounds respectively. One implementation squares packed integer
polynomials to find all averages. The [independent checker](prime_thirteen_square_seeds_check.py)
shifts and unions bit sets, splitting each index by parity.

## If you stay inside the square

Sixteen primes are not the average of any two other primes in
the square. All sixteen are necessary. They suffice, producing
15 more in the first round and the remaining four in the second.
Here are the positions of those required inputs, counting rows from one.

| Offset from center | Required rows |
| ---: | --- |
| −6 | 1, 5, 11, 13 |
| −2 | 1, 3, 7, 8, 10 |
| +4 | 2, 4, 9, 12 |
| +6 | 1, 9, 13 |

All thirteen center cells come from the sides. The
[inside search](prime_thirteen_square_inside.py) checks the 596
windows by column and by direct integer equations. The saved square
alone generates **19 additional prime cells** from a smallest
starting set. In proportional terms 401 windows do better than
19/35. These are comparisons within the saved census, with overlapping
windows counted separately.

## Reproduction

Use Python 3.12 with gmpy2 2.3.2, python-flint 0.9.0 and NumPy
2.5.5. Use Clang C++17 and leave assertions enabled. Run these
commands from the project with a fresh temporary working directory
for the two compiled programs and their output.

~~~sh
clang++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=undefined prime_thirteen_square_depth.cpp -o "$work/depth"
clang++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=undefined prime_thirteen_square_depth_check.cpp -o "$work/check"
nice -n 19 "$work/depth" > "$work/depth.txt"
nice -n 19 "$work/check" > "$work/check.txt"
nice -n 19 python -B prime_thirteen_square_depth.py "$work/depth.txt"
nice -n 19 python -B prime_thirteen_square_inside.py
nice -n 19 python -B prime_thirteen_square_seeds.py
nice -n 19 python -B prime_thirteen_square_seeds_check.py "$work/depth.txt" "$work/check.txt"
~~~

Set `work` to the fresh directory before running. The generator
compares the embedded proof tables by default. Use `--write` to
regenerate those tables. Their SHA-256 is
`6cc932c89d5f0e44a257d24fb4169db46cd44eaf55025e3f586149bf50d6a949`.

The independent checker tested every saved prime by trial division
and replayed all 923 equations, including each complete chain of
parents. Chromium tests exercised every square cell in all three
modes at 320, 375, 850 and 1,360 pixels, including navigation to
parents, the round controls and replay. Six final computations used
5.70 CPU seconds on a single low-priority M4 thread, with peak
resident memory 163,790,848 bytes. Development, compilation, pilots
and browser checks were additional. No GPU, Colab or reserved
outcomes were used.

Every new value still needs a primality test. The construction
explains how the square can be generated. It gives no additional
evidence for ranking 100-million-digit candidates.

## Protocol before searching · December 23, 2026

The saved square has row centers 14,933,623 + 30,030i for i = 0,…,12
and offsets −6 through 6. Require all 35 primes, including the 22
side primes, to be produced as new values. Start from distinct prime
inputs strictly outside the closed interval [14,933,617, 15,293,989].
In each round add every prime that is the exact mean of two distinct
known primes. Allow other primes anywhere between the inputs, and
keep all earlier values. Minimize the number of inputs. For the
minimum number of inputs try minimizing the largest extension past
either end of the square. Report actual rounds and counts. Also
compare the easiest case where any prime cell of the square may be
supplied and only cells of the square may be generated.

Try two pairs, one for each nonzero residue modulo three. If every
input is above three, these classes evolve independently, since
a cross-class average is a proper multiple of three. Handle 2 and 3
explicitly before claiming a global result. Within each class the
odd part of a two-prime gap divides all target differences, and
every displacement is even. Try the smallest admissible spans first,
working outwards from the middle, then the next spans if affordable.
Stop if single-thread costs grow excessive. Verify any reported
optimum independently with distinct arithmetic and propagation
methods, and save checkable pairs for successful reconstructions.
Use ordinary integer primes, a low-priority Mac CPU thread, no GPU or
cloud. This experiment is about geometry. Every accepted average
requires a primality check.

## After checking the two residue classes

The 23 primes equal to 1 modulo three and the 12 equal to 2
each have gcd of differences six. For starts above three,
a pair for either class therefore needs gap 6 times a power
of two. The pilot at gap 393,216 stops short. At 786,432 both
classes have at least one pair that produces more than 100
primes. Count every pair at both gaps up to the first
successful radius in each class and all ties at the joint
optimum. Test the two classes using exact prime averages only.

Input 3 is special. A two-input solution including 3 would
require a gap that is a power of two. Three consecutive large
values of the form 3 + 2^k cannot all be prime by reduction
modulo seven, so only three total primes can appear.
Try three inputs including 3. Aim for a witness with every
other seed at most 30,227,603, making the lower radius bound
14,933,614 sharp. Try two primes above the square first. Look
for a small proof by retaining a subset of generated values
when the pool grows, then retaining only ancestors of the
targets. Any such construction is an upper bound on rounds.
Check each retained equation and primality independently.
Also test whether 3 and either seed alone can grow, and whether
one single pair from the successful four suffices to recover
the 13-prime column plus other cells of its class.

## Depth follow-up

A preliminary three-input search with 3, 21,616,643 and 23,812,099
has a 17-round witness. Try shortening the three-input construction.
Screen pairs above the square through the radius cap with opposite
residues modulo three and with both numbers congruent to 3 modulo
a high power of two. Favor early growth across both classes, then
look for exact reflected partners for missing cells. A construction
in 13 rounds or fewer would match or beat the line length.
Check the dyadic denominator and integer representability constraints
to bound the round count from below. Distinguish a minimum for a
particular triple from a bound valid across every possible triple.
For the four-input result, compare every arrival to its individual
denominator bound and test global optimality in rounds for inputs
above three.

## Exhaustion before the short-round census

The pilot pair 18,485,251 and 28,540,931 with 3 reaches all targets
in 15 rounds using a wider sample. The class-dependent coefficient
bounds exclude 14 rounds for that triple. Test *every* triple at
the minimum radius for completion in at most 14. Fix 3 as the low
input, and require x and y in (15,293,989, 30,227,603], with x equal
to one and y equal to two modulo three. Write X=(x−3)/2 and
Y=(y−3)/2. Their gcd d must divide N=2^14. For d up through 64,
derive the opposite coefficient change on the three first-row
primes at offsets −6,0,6 and the row change down the center.
Use 5005 horizontal half-gaps per vertical step to enumerate the
possible inverses modulo X/d. For larger d use the small seed lists
directly. Require every target to fit the triangle for its residue
and test actual prime averages for the survivors. Verify all exclusions
independently, including class assignment, exceptional input 2 or 3,
bounds for both classes, complete census and the winning derivation.
If the exhaustive check is too expensive give the narrower result.
