# The eighth prime at 100 million digits

**Every entry in the 13 × 13 grid and the magic square has
exactly 100,000,000 digits.** Each begins and ends with its
original eight-digit seed. On the linked starting board all 13
middle-column numbers, 22 other grid positions and six further
square entries pass the sieve through 2,000,000. Extending the
sieve through 100,000,000 leaves 28 of those 41 positions,
including seven in the line. **Shift 184,432** is the first
positive shift with all 41 clear at the deeper cutoff. Their
primality remains open. All eight magic sums begin and end with
45431499.

[Open the 100M sieve](https://lucronn.github.io/prime-grid/magic/#100m)
· [Try all 512 patterns](https://lucronn.github.io/prime-grid/magic/#explore)
· [Switch all 41 positions at 115M](https://lucronn.github.io/prime-grid/magic/#wheel)
· [Verification code](prime_thirteen_magic_lift.py)
· [Original prime square](prime_thirteen_magic_plot.png)

Compare [Twin A and Twin B](https://lucronn.github.io/prime-grid/magic/#twins).
Every corresponding pair has the same first and last 24 digits.
Both grids have the same spacing and the same 41 distinct
survivors through two million. The next prime, **2,000,003**,
divides every entry on B. On A every entry leaves remainder one.

In **Explore**, press **Give the center a factor**. Only the
center of the magic square changes from passing to failing.
Its divisor is 1,000,003.
It is also the eighth entry in the grid's middle column. Every
entry changes, including its interior digits. The eight magic
sums still agree. Uncheck the linked view to replay the original
square separately.

| Center | First eight digits | Last 24 digits | Remainder mod 1,000,003 |
| --- | ---: | ---: | ---: |
| Linked initial | 15143833 | 962996173806231015143833 | 143,788 |
| Linked center switch | 15143833 | 922306543885393015143833 | 0 |
| Square alone | 15143833 | 434417196400846015143833 | 143,788 |
| Square alone, center switch | 15143833 | 842285407150315015143833 | 0 |

For the fixed family below, a small apparent advantage from
eight neighbors on 131,072 squares reverses on the first
$10^{50}$ shifts. The [finite counting argument](#finite-interval-proof)
puts the relative decrease in center survival between **0.245
and 0.353 parts per million** at the same two-million cutoff.

## Extension protocol · December 24, 2026

Can the **same** square and full 13 × 13 grid keep their original
prime positions simultaneously at the two-million cutoff? For
each of the two masks (all pass and center only struck), search
increasing k from 1 through 128, using the same control period
and switch residue as the square. Take the first successful k.
Require every original prime site except the switched site to
pass, every original composite to retain its least divisor, and
the switched site to have its assigned least divisor. Check by
direct residues and independently by GCD with a primorial. Test
the spacing and magic sums and check the digits with interval
arithmetic. These deliberately selected illustrations are
excluded from all prediction estimates.

For a live linked display extend this search to all 512 masks
before viewing results. Require the same least-divisor pattern
on every mask and no unintended new strike between the last
control and two million, even on switched sites. Independently
check all selected shifts by residue replay, with product GCDs
for the two original test cases.

### Matched grids at the next prime · fixed before computation

Use the next prime q above two million. Put $B=10^{16}$ and
adjust the slope to $A'=A+MBu$ with $0\le u<q$ so that q divides
the slope. Keep it fixed in both examples. For target remainders
1 and 0, choose $k=6+B(v+qj)$ with $0\le v<q$ and search
$0\le j<128$ in increasing order. Require both examples to
preserve all 41 sites through two million, every spacing, all
eight equal line sums within each board and the first and last
24 digits of every corresponding entry and sum. Verify the
actual numbers modulo each additional prime and independently
by a product GCD, with directed digit bounds. The two boards
are constructed controls for interpreting a visual pattern.

## Protocol fixed before the screen · December 24, 2026

Use the [original magic square](prime_thirteen_magic.md), the 13
centers and their six nearest integers on either side. Map each
eight-digit seed n to the same increasing affine function of n.
Require exactly 100,000,000 digits, the original eight digits at
both ends, the same eight line sums up to the affine change, and
the same divisibility by every prime through one million. Check
the digit bounds with directed arithmetic. Keep a known prime
power greater than the square root in each predecessor so a
single Pocklington witness can certify a successful candidate.

1. Test the direct multiplier n times a power of two plus one
   first. For the affine construction, use the next 41 primes
   after one million as separate controls. Can we force an
   arbitrary subset of the surviving sites to fail while the
   rest pass? Check all 512 masks of the nine-cell square and
   the individual switches on the extended grid. Use the
   Chinese remainder theorem and a separate direct evaluation.
2. For the prediction test turn every switch off. Use the first
   two consecutive panels of 65,536 nonnegative shifts by the
   entire control modulus, including zero. On each panel, hide
   the center and select exactly the squares whose eight other
   cells survive the additional primes through 2,000,000.
   Compare the selected center survival rate with that of all
   centers on the same panel. Require higher survival on both
   panels and savings over computing the center sieve directly
   before proceeding. Count the field operations for that
   comparison. Verify all strikes independently. This endpoint
   measures survival at a finite cutoff. It cannot measure the
   yield of actual primes. Keep the campaign and its reserves
   separate from these synthetic numbers.

Use one low-priority CPU thread, with no large modular primality
tests or device time. Record the actual bounds and any failures.

### Viewer extension after the two panels

For each of the 512 switch settings, try offsets k from 1 through
32 in increasing order. Keep the first for which none of the
nine cells has an additional prime divisor above the last switch
prime and at most 2,000,000. Check the chosen offsets again
independently. This deliberately selects examples for a display
and is separate from both unselected panels.

### Finite-interval bound after the screen

The two panels show a small positive difference, while counting
over a full period of all the extra primes suggests a small loss.
Test which sign holds on the explicit finite interval
$0\le k<10^{50}$, with all switches off. Verify the decimal
prefix and the predecessor bound throughout this interval first.
For the center, its neighbors and all nine entries, bracket the
fraction surviving through two million with inclusion-exclusion
through orders seven and eight. Bound the incomplete residue
classes for each intersection. Check the sign using exact
rational inequalities and independently check the counting
argument on small periods and a short final block.

## Construction

The direct map $n\mapsto n2^e+1$ has three exponents giving
all nine entries precisely the desired length. At 332,192,783
and 332,192,785 every entry is divisible by three. At
332,192,784 three entries are divisible by five.

Instead take $F=10000019^{14223720}$, $T=10^{99999992}$ and
$W=10^8\prod_{p\le 1000000}p$ over primes. Let U be the product
of the next 41 primes, from 1,000,003 to 1,000,537, and $M=WU$.
Let r be the least positive inverse of F modulo M. Set

$$
L=\frac{T}{FM},\qquad s=\lfloor L\rfloor+1,\qquad A=sM+r,
\qquad N(n,t)=1+F(An-r+Wt).
$$

The integer s is
**123310520960715451138458397920634358983097629531797**.
Use $t=6U$ for the linked starting board and $t=U$ for the
square alone. Every visible cell uses the same t.
The line sum is $3N(15143833,t)$ because the same affine map
acts on a magic square.

For $0\le t\le 10^{50}U$,

$$
0<\frac{N-nT}{FM}
=n(s-L)+(n-1)r/M+t/U+1/(FM)
<2n+10^{50}+1<L .
$$

Thus $nT<N<(n+1)T$. There is also room to triple the center
without changing the first eight digits of the line sum at the
viewer offsets $t<129U$, since $3(2n+130)<L$. Every entry is
congruent to n modulo W, which fixes the last eight digits
and every small-prime test through one million. This preserves
the exact 35 marked sites of the original 13×13 grid at that
cutoff. The old adjacent columns are now separated by FA.
The nine magic-square seeds share three sites with the grid, so
there are 41 distinct surviving seeds in the union.

### Selecting the composite cells

Assign the 41 extra primes to the center, the eight remaining
magic entries in row order, then the remaining grid primes in
increasing order. At an assigned prime p we have
$N(n,t)\equiv n+FWt\pmod p$. Set $FWt\equiv-n_j$ at the prime
for a selected site j and zero at every other assigned prime.
The seeds are distinct primes larger than the assigned primes
and span less than one million. No two share a residue at any
assigned prime. Thus one congruence hits only its selected
site. CRT gives a unique shift $t_0$ in $[0,U)$.

This proves controllability of all $2^{41}$ patterns through
1,000,537. The script exercises all 512 settings of the nine
switches, 32 more single switches and the fully marked grid.
For the nine-cell viewer write $t=t_0+kU$. Choose the first
positive k that avoids all remaining primes through two million
on all nine entries. The counts for k from 1 through 8 are
329, 111, 36, 29, 5, 0, 1 and 1. The implementation reduces the
actual selected shifts modulo all 70,394 additional primes
and checks them against all nine forbidden residues. Every
marked cell has its indicated divisor, and every unmarked cell
passes through two million. The next section uses a fixed
population independent of these display choices.

### One common shift on the grid and the square

For the linked view take the union of the 35 grid sites and
nine square sites. Rows 5, 8 and 11 in the middle column
coincide with the lower-left, center and upper-right entries
of the square. The 13 middle entries have exactly equal spacing
$30030FA$. The 134 composite seeds retain their least prime
divisors since each divides W and all smaller primes also
divide W.

Among the 41 distinct original prime sites, the first shift
with every site passing is $6U$ when searching positive
multiples of U. With just the center targeted, the first
successful positive offset is $k=16$. The direct primorial
GCDs for these two cases give 81 ones and one 1,000,003.
Across the 512 masks the largest first offset is 55. The
solver checks each selected t against the forbidden shifts
for all 41 sites and all 70,394 additional primes. These
offsets encode deliberately selected examples.

## Two consecutive panels

Turn the switches off and set $t=kU$. All entries survive through
1,000,537. For each additional prime p, cell n fails exactly when
$k\equiv(F^{-1}-r+An)(-M^{-1})\pmod p$. Since p exceeds the
number of sampled shifts, at most one shift per cell can fail
at p. Two implementations agreed on 58,087 cell/prime strikes.
Separate gcds against the product of all 148,933 primes through
two million found only 1,482,541 in the top left at k = 0 and
all nine gcds equal to one at k = 1.

| Starting k | Centers passing | Eight neighbors pass | All nine pass | Conditional / overall |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 62,471 / 65,536 | 44,092 | 42,038 | 1.000192791 |
| 65,536 | 62,368 / 65,536 | 44,244 | 42,127 | 1.000516516 |
| Combined | 124,839 / 131,072 | 88,336 | 84,165 | 1.000353378 |

The aggregate rates are 95.2783% selected versus 95.2446%
overall. After shared setup, the eight-neighbor filter computes
563,152 cell/prime strike positions. Computing all center strikes
directly costs 70,394 and identifies every center passing this
screen. These are operation counts for this implementation.

## Finite interval proof

Keep $t=kU$, choosing k uniformly from $0$ to $K-1$ with
$K=10^{50}$. Let $P_m$ be the surviving fraction for a chosen
set of m cells, specifically the center, its eight neighbors or
all nine. The script verifies $\gcd(A,\prod p)=1$ over the
70,394 additional primes. Differences of seeds have absolute
value smaller than p. Thus each p excludes exactly m distinct
residue classes of k. In a complete CRT period the fraction is
$b_m=\prod_p(1-m/p)$. For just one p, conditioning on eight
successful neighbors leaves one forbidden center residue among
only $p-8$ classes. Over a full period the effect is

$$
\frac{b_9}{b_8 b_1}
=\prod_p\left(1-\frac{8}{(p-1)(p-8)}\right).
$$

That period is longer than the interval. For any j distinct
primes the joint failure event occupies exactly $m^j$ residue
classes by CRT. Each such class differs from its expected
count in the interval by less than one. Hence the absolute
discrepancy in the first h inclusion-exclusion terms is bounded by

$$
D_h(m)=K^{-1}\sum_{j=1}^h {70394\choose j}m^j .
$$

Use the odd and even Bonferroni bounds on the interval and
compare each truncation to its complete-period counterpart.
The j-th complete-period term is at most $(m/20)^j/j!$
because the script bounds $\sum_p 1/p<1/20$ by rounding each
reciprocal up. This gives

$$
b_m-\frac{(m/20)^8}{8!}-D_7(m)\le P_m\le
b_m+\frac{(m/20)^9}{9!}+D_8(m).
$$

The product tree brackets each $b_m$ between adjacent multiples
of $10^{-24}$. With rational arithmetic the resulting endpoints
give

$$
0.245 < 10^6\left(1-\frac{P_9}{P_8P_1}\right)<0.353 .
$$

This is a bound on passing a finite sieve within this affine
family. The first 131,072 shifts are a deterministic prefix.
Their frequencies do not establish the prime yield beyond this
cutoff. The short checks exhaust complete and partial periods
for three primes, then compare eight truncation orders for nine
primes on a short interval.

### All 2,199,023,255,552 patterns are possible at two million

Fix **any** subset of the 41 sites and choose its control
residue $t_0$ as above. For $t=t_0+kU$, adding $t_0$ translates
all forbidden residues at any extra prime by the same amount.
They stay distinct. The preceding bound for $m=41$ therefore
applies uniformly to every choice of $t_0$. Over the first
$10^{50}$ values of k it gives

$$
0.12680470 < P_{41} < 0.13749628 .
$$

This bounds the fraction of shifts avoiding **all extra
strikes** after the 41 controls. Even the lower bound gives
more than $1.26\times10^{49}$ realizations per pattern with
the required digit length, spacing and equal sums. This is
an existence proof for every mask. The browser exposes the
512 masks that switch the square's nine entries. Each
survivor needs a separate primality test.

## What changes between the twins

Both boards use the same new slope $A'=A+MBu$, where
$B=10^{16}$ and $u=1748629$. The number at seed n is

$$
N'_n(x)=1+F(A'n-r+M(6+Bx)).
$$

At $q=2000003$, $A'\equiv0$. For **every** n the residue is
$217285+1150898x\bmod q$. Solve for remainder 1 and remainder
0 separately. Write $x=v+qj$ with $0\le v<q$. Increasing j
avoids unintended factors on the 41 sites without changing the
remainder at q.

| Board | v | First working j | x | Sites passing through 2,000,000 | Through 2,000,003 |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 471,879 | 4 | 8,471,891 | 41 | 41 |
| B | 783,391 | 11 | 22,783,424 | 41 | 0 |

For each board, the product of its 41 candidates has GCD one
with the primorial through two million. The other 134 grid
entries already have small factors. Every entry on each board
was checked directly modulo q. In particular q is the **least**
prime divisor of each of the 41 candidates on B. The two boards
have identical spacings because only the constant term changed.
Each magic line still sums to three times its own center.

The difference from the linked starting value at each seed is
$FMB(un+x)$, a multiple of $10^{24}$. The digit bound above
extends by replacing its upper numerator with
$H=2\max(n)+1+Bu\max(n)+6+128Bq$. The script checks
$3HB<L$, so the leading 24 digits are the original eight
followed by sixteen zeroes, including for the common sum.
Independent Arb enclosures check both boards at every seed.

This gives a cheap shared sieve for a specific condition. When
a prime divides the progression step, one remainder applies to
the whole progression. Here the step was chosen to force that
condition. This experiment measures the ambiguity of the visual
pattern. It supplies no estimate of enrichment on a prime search.

## A proof path for a surviving number

The prime $q=10000019$ is verified by trial division. Here
$F=q^{14223720}>\sqrt{N}$ since $q>10^7$ and
$14\cdot14223720>100000000$. Given a base b, compute
$x=b^{(N-1)/q}\bmod N$. If $x^q\equiv1\pmod N$ and
$\gcd(x-1,N)=1$, then for every prime divisor of N the order
of b contains the whole q-power in $N-1$. Every such divisor
therefore exceeds $\sqrt N$, proving primality. This is the
single-prime-power case of Pocklington's criterion. The large
exponentiation and independent proof verification remain open.
The [EFF rules](https://www.eff.org/awards/coop/rules) require
discovery priority, open publication and peer review.

## Sieve to 100 million · protocol before computation

Keep the existing 100-million-digit numbers fixed first. For the
linked starting board and Twin A, record every new strike through
100,000,000 and the least factor at each affected site. The 41 sites
on Twin B already have their least factor. Include the center, all
13 positions in the line and all nine sites of the square in the
counts, deduplicating the three shared positions.

Then search the first one million **positive** shifts $t=kU$ of the
original slope for the first board with all 41 positions clear through
100,000,000. Repeat the paired construction at the first prime above
that cutoff, taking the first successful $j$ in $[0,10^6)$ for each
target. Count the full supply within each search range. All three
searches use one scan of the prime list. Each prime above the controls
is larger than the number of shifts, so mark at most one index per
site in each search. At $p=10000019$ all numbers equal 1 modulo p.

Require an independent direct residue check of each selected example,
the complete prime list against a primorial, the existing directed
digit bounds and the paired next-prime test. Reject a search if it
has no passing example. These constructed examples test the reach of
the visualization. They are excluded from prime yield estimates.
Use one low-priority CPU thread and no cloud or device time.

### Results at 100,000,000

[Interactive comparison](https://lucronn.github.io/prime-grid/magic/#100m)
· [Shared sieve and independent replay](prime_thirteen_magic_deep.py)

| Board | Grid | Line | Square | Distinct passing |
| --- | ---: | ---: | ---: | ---: |
| Starting board, k = 6 | 23 | 7 | 8 | 28 |
| Original Twin A | 24 | 10 | 5 | 28 |
| Original Twin B | 0 | 0 | 0 | 0 |
| k = 184,432 | 35 | 13 | 9 | 41 |
| 100M Twin A | 35 | 13 | 9 | 41 |
| 100M Twin B | 35 | 13 | 9 | 41 |

On the starting board, the first factors along the middle line
are 14,893,199 in row 1, 35,876,531 in row 2, 2,490,239 in
row 3, 2,401,279 in row 6, 29,425,673 in row 10 and 5,557,379
in row 13. The eighth entry survives. On the original Twin A
it falls at **22,980,409**. Inspect a marked position to see
additional factors. The starting board has 19 strikes on 13
sites and the original Twin A has 15 on 13 sites.

For each prime p above 1,000,537 except 10,000,019, the starting
family has a forbidden shift

$$
K_p(n)=(Fr-1-FAn)(FM)^{-1}\pmod p.
$$

The least positive representative marks a single position if
it lies in the search interval. When the slope changes by $MBu$
and $k=6+B(v+qj)$, the forbidden j becomes
$(K_p(n)-6-B(un+v))(Bq)^{-1}\bmod p$. This also works when
the adjusted slope vanishes modulo p. At the exceptional base
prime F vanishes and N always has remainder 1. All other
primes up to 1,000,537 are covered by $N\equiv n\bmod M$.

Of the first million positive shifts, exactly **nine** clear
all 41 sites. They are 184432, 207615, 399132, 406700, 456858,
690693, 715521, 881469 and 944942. The first is the display
example. All shifted entries are different integers from the
originals. No prime yield follows from this count.

For the 100M twins take $q=100000007$, $B=10^{16}$ and
$u=18593725$. At q the common residue is
$98520119+15894891x$ with $x=v+qj$. The search and direct
checks gave the following results.

| Board | v | First j | Passing j out of a million | x | Passing through q |
| --- | ---: | ---: | ---: | ---: | ---: |
| 100M Twin A | 85,069,479 | 198,795 | 5 | 19,879,586,461,044 | 41 |
| 100M Twin B | 48,624,118 | 175,723 | 7 | 17,572,349,854,179 | 0 |

Every marked entry on 100M Twin B has **least prime divisor
100,000,007**. On 100M Twin A every entry has remainder 1
at that prime. The step and the first and last 24 digits are
identical across the pair. This was deliberately constructed.
The deeper screen gives another example of the same limitation
on pattern prediction.

The direct check rebuilt M from the primorial and r by negative
exponentiation. It used a separate remainder routine and scalar
modular powers to evaluate
$1+F[((s+Bu)n+k)M+(n-1)r]$ at all 5,682,916 primes above
the controls through 100 million, including the base prime.
The product of these primes times the earlier primorial matched
the primorial through 100 million. All strikes agreed for the
two original samples and the first successful board in each
of the three searches. Directed Arb enclosures checked the
prefixes at every grid and square entry. The paired slope and
shift differences preserve the suffixes and the affine map
preserves all eight sums. The search took 17.52 M4 CPU seconds
after setup. The full run including the independent check took
47.95 CPU / 48.48 elapsed seconds with 450,707,456 bytes peak RSS.
The viewer replay checked both sets of 15 cutoff positions,
the paired next prime, all 512 earlier masks with and without
the grid, and layouts between 320 and 1,440 pixels wide.

## Reproduction

Run the following from the repository with the cached packages.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --python 3.12 --with gmpy2==2.3.2 \
  --with python-flint==0.9.0 --with numpy==2.5.5 python -B prime_thirteen_magic_lift.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --python 3.12 --with gmpy2==2.3.2 \
  --with python-flint==0.9.0 --with numpy==2.5.5 python -B prime_thirteen_magic_deep.py
~~~

An initial calculation took a floor outside the 384-bit
context, losing precision and changing the leading digits.
All figures here come from the corrected run. Both directed
MPFR floors agree, and independent Arb intervals verify the
two extreme shifts for every seed. The final M4 replay including
both twins used 35.93 CPU seconds, 36.22 elapsed and 155,271,168
bytes peak RSS. A separate direct check of the HTML constants
and shifts took 6.62 CPU seconds. The browser replay checked
the linked line, grid and square counts for all 512 masks,
the two center examples, keyboard navigation, the original
square reset and both twins at both cutoffs. This study used
local CPU time only and earns no campaign time credit.
