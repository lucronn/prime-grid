# Minimum field-line requests for the fixed carry-chain schedule

## Independent protocol · December 24, 2026

Keep the logical lane assignments, vector widths, column jobs and 128 carry
phases of the [lane-local chain](gfn_family_chain.md). Compare its field
image to the [paired layout](gfn_family_chain_duplex.md) by counting each
aligned 128-byte line touched once per issuing group, before caches. Test
both full middle warps and aligned groups of eight vector lanes. Hold the
auxiliary arrays and the ordinary opening and closing kernels fixed.

I predict that exchanging phase bit 0 with slot bit 4 attains the minimum
field-line count among permutations of whole aligned eight-word sectors.
Reject on any broken word or packet, increase in sector count, failure to
save lines over 1,584 middle passes including both layout moves and all
seed reads, or cheaper counterexample. Check the four middle masks, both
column row pairings, the cyclic predecessor seam and natural-order moves.
As a negative control exchange phase bit 4 instead. This should preserve
the full-warp middle count but lose the eight-lane reduction. Use one
low-priority local thread and less than one CPU second. No candidate
labels enter this deterministic calculation.

## Bound for one regular step

In fact the argument allows any static permutation of the field **words**
into full lines, even if some sectors split. Keep the same sets of
logical words issued together. For a line of 32 words count the distinct
groups it meets in each of four partitions. Write $(f,r,t)$ for field,
row and phase and $k=\lfloor\mathrm{owner}/8\rfloor$.

* A carry group fixes $(f,r,t)$ and contains all 32 owners. Call its
  contact count A.
* A middle group fixes $(f,r,k)$ and a set of phases. It reads all eight
  owners of that sector at each of those phases. Call its count B. The
  masks merely permute k. The argument works with either 32 lanes or
  eight lanes, since lane bit 1 selects the two packets of one sector.
* A column group fixes $(f,t,\lfloor k/2\rfloor)$ and one pair of rows.
  The two ports pair rows by XOR with 1 and 16 respectively. Write D
  and E for their counts. Each port occurs twice across the inverse and
  forward columns.

Each carry and middle intersection contains at most eight words.
Thus $AB\ge4$ and $A+B\ge4$. If D and E are both at least two,
the sum $S=A+B+D+E$ is at least eight. If either column count is one,
the whole line is one column group. Its two rows give A=2 and B=4,
and the two distinct row pairings give at least two contacts at the
other port. This costs at least nine.

Equality at eight requires A=B=D=E=2. All four carry and middle
intersections are full eight-word sectors. This forces one field and
row, two phases and two sector indices forming a complete rectangle.
Both indices must lie in the same half since each column port sees at
least one group per phase and half. Swapping phase bit 0 with slot
bit 4 implements this rectangle. Every middle group includes both
phases because lane bit 0 toggles the phase low bit.

## Bound with both boundaries and the predecessor reads

The paired span has 1,583 regular steps costing $2S$ contacts per
line each, one extra two-direction middle pass and two moves. Every
minimum rectangle has 16 owners. Thus at least 16 natural-order warps
touch its resident side per move, with equality for adjacent phase
pairs. A different line could save at most 15 per move and two on the
extra middle pass. The ordinary side of each move is fixed.

For each field word at phase 126 or 127 assign a charge of 1/16, plus
one if its owner is 31. Other words cost zero. The sum is layout
independent. For each seeded phase in a minimum rectangle the 16 owners
in the low half meet one seed group, and the high half meets two.
Owner 31 belongs to the next row's group, including the wrap from row
511 to row zero. This exactly pays the assigned charge.

Consider any other line with q seeded words of which m have owner 31.
Those m words meet m distinct successor groups. The possible saving
against the charge is at most $q/16\le2$. When S=9 it is at most one.
For $q\le16$ this follows immediately. For $q>16$ consider two cases.

* If either column count is one, the line contains a whole two-row
  column group. Both rows include ordinary seed owners. If m is
  positive, the two source rows cannot be invariant under adding one
  modulo 512. There is at least one contact beyond the m successors.
* Otherwise $A+B\le5$. Splitting these five or fewer group labels
  across two or more distinct field-row pairs gives at most three
  nonempty carry and middle intersections, enough for only 24 words.
  Thus the line has one field and row. At least one seeded owner is
  below 31 and touches a group distinct from every successor.

For each line with $S>8$, the excess over the paired layout's
per-line minimum plus its assigned seed charge therefore costs at least

$$
1583\left(2(S-8)-\min(2,S-8)\right)-30-2 > 0.
$$

Summing proves the full-span minimum. This is a bound on field-line
contacts under fixed issue groups. A different lane schedule, replicated
data or a different charging model would need a separate argument.

## Independent counts

Run `nice -n 19 python3 -B gfn_family_chain_duplex_bound.py`. The
[checker](gfn_family_chain_duplex_bound.py) reconstructs middle lanes from
phase bits and packet parity. It checks all phases and owners for one
field-row, all masks, every row pairing and all cyclic seed reads.
Translation by the row and field origin preserves line alignment.

Let $N=11\cdot512\cdot128$ and $R=11\cdot512$. The original
chain costs $1583(18N+4R)+8N+66N$ lines. Pairing costs
$1583(16N+6R)+4N+34N$. The common sector cost is
$1583(32N+10R)+8N+72N$. The last terms include both sides of both
moves. The check returned 36,664,534,016 sectors either way and
20,630,218,752 versus 18,339,740,672 line contacts, a reduction of
2,290,478,080 or 11.10253899%. Swapping phase bit 4 ties the full-warp
count but takes four lines per eight middle lanes versus two for bit 0,
both with four sectors. No statistical sampling enters these counts.

One M4 thread used 0.10 user and 0.01 system seconds, 0.14 wall seconds
and 15,646,720 bytes peak RSS. Cache traffic, instruction overhead and
elapsed GPU savings still require measurement. No change to prime yield,
proof costs or the campaign estimate follows from this bound.
