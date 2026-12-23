# What makes the 13 primes in the saved column special?

## Questions fixed before the endpoint census · December 22, 2026

The [saved grid](<../../PROGRESS.md#L100>)
records \(14,933,623+30,030i\), \(0\le i\le12\), centered on
15,113,803. The [earlier check](<../experiments/short-transform-332268407/race/common-power/folded-lucas/grid_scan_sanity.md>)
found one such window in 536,838,145 numbers at that spacing.
Its single-number follow-up found a 0.028 percentage point
difference with a 0.462 point reference standard error.

1. Check whether the recorded column attains the least positive
   common difference among **all** 13-term prime progressions.
   Include every exceptional smaller spacing starting at 13.
   Verify both neighbors, every member and the gap restrictions.
2. At every positive step find every increasing 13-term prime
   progression ending at or below this column's last term.
   Include overlapping windows, omit reversals and mirrored copies,
   and ignore display width. Compare two algorithms, a packed
   sieve and a direct start-by-start check. Determine the earliest
   last term and the rank of this example by last term.
3. Check why the step changes when going from twelve terms to
   thirteen. Test the endpoint rule at width 2,310 and compare
   against the saved column at 30,030. Determine the consequences
   for the candidate population \(C^{2^{21}}+1\) and its sieve.
   Charge zero gain for any divisibility already covered by the
   candidate family. Use one low-priority thread and no new
   campaign labels.

For the divisor question, count all 13-term lines among possible
prime sieve moduli below \(2^{42}\), the already screened range.
Use their exact congruence class to bound the possible steps.
Independently verify any hits. These are candidate divisors,
with no test of divisibility of any reserved candidate.

## Comparison fixed before a search at width 2,310

Check whether the lower bound \(2,310\) for twelve terms is
attained. Look for the first example at this width through the
grid's original limit of 536,838,145. Restrict to starts above
13 that avoid the twelve forbidden residues modulo 13, and
check the smaller starts separately. Check all terms by trial
division and confirm the first hit by a second search. If this
succeeds, the transition in the *attained* minimum spacing
from twelve to thirteen terms is exactly a factor of 13.

The first screen at width 2,310 exhausted that range with zero
hits. Extend just the twelve-term comparison through \(10^{11}\)
by combining small-modulus residues. Use a separate segmented
sieve of start positions in the necessary class modulo 13 for
the first-hit check. Stop on the first verified hit or that bound.

The extended search also found zero hits. For one final comparison
increase the limit tenfold to \(10^{12}\). Keep the negative
results at both earlier limits and the same verification criteria.

## Additional question before testing the full base grid

Can a 13-term line connect different products of five field primes
in the [selected grid](gfn_discovery_parity_grid.md)? A separate
subset calculation suggests every such line must use a fixed
product and increase d by six. Recheck the number-theoretic
conditions and count all surviving forms in the unscreened
5,801,814 distinct bases. Count windows and distinct bases covered,
with a second count from the original, potentially duplicated
presentations. Compare with the required primary count. Use only
the geometry, with no tags or candidate primality information.

## The minimum jumps by a factor of 13

[The saved column](<../figures/13 primes at a step of 30030.png>)
is the **first 13-term progression at the smallest possible
positive step**. It runs from 14,933,623 to 15,293,983 in
twelve jumps of 30,030, spanning just 360,360. FLINT and trial
division agree on all thirteen primes. The two neighbors are
\(14,903,593=29\cdot513,917\) and
\(15,324,013=19\cdot31\cdot26,017\).

![Two verified runs at the minimum steps](prime_line_13.png)

For \(a+id\), \(0\le i<n\), a positive step and all prime
entries, \(a\ge n\). Otherwise entry \(i=a\) equals \(a(1+d)\).
Every prime \(p<n\) divides d. A step nonzero modulo p visits
zero once in p steps, forcing a composite since every term is
greater than p.

* For twelve terms this forces \(2,310=2\cdot3\cdot5\cdot7\cdot11\)
  to divide the step. The first example at that step starts at
  **147,692,845,283** and ends at 147,692,870,693. It visits each
  nonzero residue modulo 13 once. Both neighboring terms,
  147,692,842,973 and 147,692,873,003, are multiples of 13.
* For thirteen terms starting above 13, the same argument now
  requires 13 to divide the step too. The minimum jumps to
  \(13\cdot2,310=30,030\). Every term in the saved run leaves
  **remainder 3** modulo 13. Moving three pixels left in the
  diagram puts every value in the column of multiples of 13.
* For the exceptional start \(a=13\), check \(d=2,310m\)
  with \(m=1,\ldots,12\). In order, the following pairs
  \((i,p)\) give a proper divisor p of \(13+id\).
  \((1,23),(1,41),(1,53),(1,19),(1,31),(4,23),
  (6,19),(3,23),(1,71),(1,29),(5,61),(2,23)\).
  This closes the smaller-step exception.

The next obstruction at the saved width is 17. Every 17 rows
include a multiple of 17. A run of 17 would have to start at
17 itself, and its fifth term \(120,137=19\cdot6,323\) is
composite. Thus 16 is an upper bound at this width. The saved
line reaches a multiple of 19 one row before the next multiple
of 17. The [sixteen-prime diagonal](<../figures/16 equally spaced primes.png>)
uses a larger step, 9,699,690.

## Every 13-term line ending by 15,293,983

Two [exhaustive searches](prime_line_13.py) gave the following
complete list in order of final term. The count includes every
positive spacing, regardless of whether a given screen width can
display the line.

| First term | Step | Last term |
| ---: | ---: | ---: |
| 4,943 | 60,060 | 725,663 |
| 5,275,451 | 120,120 | 6,716,891 |
| 766,439 | 510,510 | 6,892,559 |
| 3,974,053 | 570,570 | 10,820,893 |
| 96,461 | 930,930 | 11,267,621 |
| 2,280,917 | 870,870 | 12,731,357 |
| **14,933,623** | **30,030** | **15,293,983** |

The earliest to finish takes every **other** row at width 30,030.
Starting at 4,943, rows 9 and 13 are multiples of 17 and 19
respectively. Its 13 primes occupy rows 0, 2, …, 24 and the
next even row, 26, is a multiple of 17. The saved line takes
every row instead.

One algorithm packs a full odd-prime sieve and intersects
two eight-term windows displaced by five positions. The second
strikes forbidden start residues for each prime through 251
and proves surviving terms with FLINT. Both handle the start
13 separately when 13 does not divide d. Direct trial division
checked all 91 entries. For twelve terms at 2,310, the first
method combined admissible residues through 23, screened
through 251 and applied FLINT. An independent segmented sieve
struck term multiples through 113 in the necessary start class
\(9\bmod 26\) and used GMP. Direct division verified the twelve
members. Small starts through 251 were checked separately.

## Can the pattern reduce the prize search?

The [earlier single-prime comparison](<../experiments/short-transform-332268407/race/common-power/folded-lucas/grid_scan_sanity.md>)
gave 5,877/12,530 prime starts versus 46,988/100,240 matched
controls. The difference of 0.028 percentage points was small
compared with the 0.462 point reference standard error.

For even C every prime divisor q of \(C^{2^{21}}+1\) satisfies
\(q=1+2^{22}k\), since C has order exactly \(2^{22}\) modulo q.
The six prime divisors of 30,030 are already excluded. Also,
subtracting one from four equally spaced outputs would give
four distinct integer squares in arithmetic progression,
impossible by Fermat's four-squares-in-progression theorem.

Among **possible prime divisors** a thirteen-term line requires
a k step divisible by 15,015. Its q step is at least 62,977,474,560,
so its span is at least 755,729,694,720. Only five step sizes
fit below \(2^{42}\). An exact [progression sieve](structure.py)
and GMP agreed on all 74,910 prime moduli. Across these five
steps there was one seven-term window and none of eight or
more. This test concerns the moduli themselves.

### All 13-term lines of bases in the selected grid

Among the **5,801,814 distinct unscreened bases** there are
**57,288** thirteen-term windows. They occupy 451,380 bases
(7.7800%) in 32,841 maximal runs of length 13 through 15.
Every such line has the form
\[
 C_i=(d+6i)S,\qquad 0\le i\le12,
\]
up to reversal, with the **same** five field primes in S.
No line connects different five-prime products. Only 18
starting multipliers survive the size and carry conditions.
Even before sieving, using only these lines would supply
28.37% of the modeled 1,591,069 primary tests.

**Proof for the selected geometry.** Write \(R=2^{19}\),
\(C_i=d_i S_i\), where \(458\le d_i\le638\), even and prime
to 3. Each \(S_i\) uses five distinct primes from the 58
[variable fields](gfn_discovery_parity_grid.py), each of
form \(1+Rk,\ 1545\le k\le2070\). Reducing the progression
modulo R forces the d values into an exact progression since
their second differences have absolute value below R. Its
step e is 0, 6 or 12 after possible reversal. Any step prime
to 3 would hit zero modulo 3.

A field repeated in two positions divides the step and every
base, since the positions differ by at most 12 and the field
exceeds all multipliers. There are 65 field occurrences from
only 58 choices, so at least one field is common. Cancel all
common fields. The reduced terms \(d_i Q_i\) are in progression,
where the \(Q_i\) have pairwise disjoint sets of \(s\le4\)
fields. Suppose \(s>0\).

Let \(A_i\) be the sum of the k labels in \(Q_i\). Since
\(Q_i\equiv1+RA_i\bmod R^2\), the second differences of
\((d_i/2)A_i\) vanish modulo R. They also vanish over the
integers. To see this, the [base strip](gfn_aligned_supply.py)
has ratio below 1.4. Hence
\[
 |\log(Q_{i+1}/Q_i)|\le 0.4/12 +12/458 < 0.06.
\]
Pair the s terms in neighboring products arbitrarily. For
\(u=k+1/R\) the absolute derivative of \(u-1800\log u\)
is below \(1/5\) on \([1545,2071]\). Summing differences
gives \(|A_{i+1}-A_i|<1800(0.06)+4(525)/5=528\).
Linearity of d now bounds the absolute second differences by
\(2\cdot319\cdot528<R\).

For \(e>0\), write \(d_i A_i=\alpha+\beta i\).
Each \(d_i\) divides
\(e\alpha-d_0\beta=d_0d_1(A_0-A_1)\).
The least common multiple of the thirteen multipliers is at
least 211,356,939,822,760,814,162,080 across all 50 patterns.
The right hand side has magnitude below \(638^2\cdot528\),
so \(A_i\) is constant.

Let \(P=3\cdot5\cdot7\cdot11\cdot13\). For each prime
\(\ell\mid P\), the two progressions \(d_i Q_i\) and
\(d_i\) have exactly the same zeros modulo \(\ell\), since
the fields exceed 13. When the d step is nonzero modulo
\(\ell\) the two linear functions are proportional by their
shared root. When the d step vanishes, both are constant and
nonzero modulo \(\ell\). Thus the \(Q_i\) agree modulo P at
all positions with d coprime to P. Every changing d pattern
has at least six such positions.

An [exhaustive subset check](prime_line_bases.py) groups
the 456,837 subsets of sizes 1 through 4 by \((Q\bmod P,A)\).
Maximum group sizes are 1, 1, 2 and 6 respectively. The
only group of six repeats a field, contradicting disjointness.
For \(e=0\), cancel d. The \(Q_i\) form a progression of
units modulo P, so all have one residue. Their sums \(A_i\)
form an exact progression. No residue contains thirteen
subsets of one sum or thirteen distinct sums in progression.
The second check tries each pair of possible first sums in
increasing order and tests the eleven required successors.
This excludes every \(s>0\).

For fixed S the [carry requirement](gfn_discovery_parity_grid.md)
and lower strip bound imply
\((d+12e)^2/d\le T/(5450\,\mathrm{LOW})<664\).
This eliminates step 12 and restricts step 6 to the 18 even
starts prime to 3 between 458 and 508 inclusive. We counted
windows by intersecting shifted bit masks at each unordered
field rank, then independently using exact products across all
6,324,871 raw presentations. Both totals agreed. Membership
in a line is a geometric condition. Prime yield has yet to show
an advantage from this condition.

## Reproduction

Use the [offline Python environment](gfn_discovery_prefix42.md#reproduction).
For the image add matplotlib 3.11.2. Run each command separately.

~~~sh
python -B prime_line_13.py
python -B prime_line_bases.py
python -B prime_line_plot.py
~~~

The full census with the extended twelve-term check took
24.93 CPU seconds and 75,104,256 peak resident bytes. The
two unfiltered base counts together took 4.60 CPU seconds and
316,211,200 peak bytes. The plot took 1.09 CPU seconds. These
are individual low-priority M4 runs. No GPU, Colab or new
candidate outcomes. No discovery-time credit.
