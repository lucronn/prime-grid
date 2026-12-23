# Counting return transitions by short words of the exponent

## Protocol · December 21, 2026

A repeated use under the [cache bound](gfn_discovery_batch_pauses.md#counting-admissions-into-a-persistent-cache)
must occur on the same lane with the same two physical
residencies. Seek a necessary tag of 24 source bits or
25 transition bits using the shift-four grid, including
composite and unclassified inputs. Check whether one
additional bit follows at all reduced levels and whether
the inventory of 199 slots can hold 398 distinct returning
directed tags at a cut.

* Check true powers at \(B=16d\), odd primitive d coprime
  to three in [5,65), [65,125), [125,185) respectively
  for \(L=4,8,16\). Use trial screening at every possible
  prime through 255. Use the reduced mixed exponent
  \(d^L/\mathrm{rad}(d)\). Compare direct and iterative
  powers, count actual repeated states and edges, and
  verify every required tag. Predict zero actual repeated
  edges in these short paths. Any miss rejects this
  prediction. Check separately a constructed true modular
  collision at \(B=80,L=2\) with a different supplied
  exponent. Preserve it as a control against overclaiming.
* Exhaust small affine graphs and all short binary words
  in a two- to four-slot cache. Verify both block bounds,
  including eviction, positive and zero weights, and a
  mutation that omits the boundary term. Seek a strict
  improvement on 398 from a ten- or eleven-step walk.
  Reject any incorrect upper bound. Test an invalid
  extension past the walk's injective length.
* For the current two quotas report the sufficient duplicate
  ceilings that would rule out one T4-year at the borrowed
  rate per admission even with variable in-place exchanges.
  No new full exponents, labels, GPU, cloud or training.
  One priority-19 M4 thread. These are inequalities and
  toy counterexamples, with the physical counts delegated
  to a distinct experiment.

### Extension after the first check

The [separate row-block protocol](gfn_discovery_batch_blocks.md)
also permits signed digits. Extend the directed crossing
bound to any consecutive pair of digits and hence to
the alphabets from −K to K with K = 1, 2. Check by
enumeration on the same finite subsets. Save both the
original and the refined capacities. No extra sampling.

## A 24-bit restriction before any primality decision

On the [physical grid](gfn_shift_four.md#inventory-and-the-shared-calculation)
take \(B=16xy,\ L=2^{23},\ N=B^L+1\). The argument
first works for any positive power of two \(L\ge2\) with
\(4\mid B,\ 3\nmid B\). Write \(2L=2^a\).
Then \(N=5\bmod12\), so \((3/N)=-1\) by quadratic
reciprocity. There exists a prime divisor p of N at which
three is a nonsquare. At every prime divisor the order
of B is exactly \(2L\), since \(B^L=-1\) and \(2L\)
is a power of two. In particular \(2L\mid p-1\).
Euler's criterion at the chosen p gives
\(3^{(p-1)/2}=-1\). The order of three there contains
the entire two-part of \(p-1\), so
\[
       3^u=3^v\bmod N\quad\Longrightarrow\quad
       u=v\bmod 2^a .
\]
This implication holds for negative exponents as well.
It needs no assumptions about the later sieve or the
relative frequency of primes. The proof uses existence
alone. No unknown divisor or order is needed by the
tag calculation.

For physical \(a=24\), take the current binary exponent
prefix u, including its leading one. The source tag
is \(u\bmod 2^{24}\), using leading zeros for short
prefixes. A transition appending b gives the directed
tag \(2u+b\bmod2^{25}\). If two transitions on one lane
share both endpoint values, the bits agree. Indeed their
source is a unit and the possible multipliers 1 and 3 are
distinct modulo N. Both tags therefore agree.

A multiple-precision residue need only be represented by
one valid integral pair on a using lane. Any two integral
representatives of a globally equal fraction with unit
denominators on that lane have the same local value, by
cross multiplication. This is why a cache residency for
one projective value determines at most one source tag
for each lane on which it represents a power of three.

### Why one more bit needs information beyond these tests

The small case \(B=80,\ L=2,\ N=6401=37\cdot173\)
has a primitive odd core five and survives trial screening
through 32. Both prime predecessors divide
\(4\cdot9\cdot43=1548\). Thus prefixes 1 and 1549 give
the same power of three, yet differ modulo eight. In
the artificial positive exponent 3099 both are followed
by bit one. This gives a repeated directed transition
and disproves a universal extra bit at every reduced
level. This artificial exponent is a counterexample to
the arithmetic implication for arbitrary prefixes.

There is a separate local obstruction even at
\(L=2^{23}\). Prescribe two distinct primes p and q
larger than \(2^{79}\), both \(1+2^{24}\bmod2^{25}\),
with p equal to one and q equal to two modulo three.
One can also impose \(pq=1+2^{4L}\bmod2^{4L+1}\).
Choose p first, then prescribe the class of q at two
by that last relation. The class reduces to the required
one modulo \(2^{25}\). Dirichlet's theorem gives the
two primes in the indicated coprime progression classes.
Cyclicity supplies a residue of order \(2L\) at each.
By CRT and Dirichlet one can take \(B=16d\) attaining
these two residues, with d an odd prime greater than
three. Then \(pq\mid B^L+1\), the Jacobi symbol of three
at pq is negative, and the order of three at pq has
two-part exactly \(2^{24}\). This shows the limitation of
using just these local facts. The construction neither
imposes the physical interval for d nor guarantees that
pq is the entire number. An unconditional 25th source
bit on the actual list remains open.

## Duplicates within a block and across its entrance

For each lane partition its update indices into consecutive
blocks. Keep the charge of any marked update, at most eight
by [last-defect counting](gfn_discovery_batch_pauses.md#how-much-can-a-single-use-carry).
Take the earliest positive charge for each ordered pair
of particular cache residencies on this lane, discarding
later ones. This only increases the discarded mass compared
with retaining the largest charge. The endpoint
residencies of a discarded use both extend back to the
earlier use. In an in-place replacement the disappearing
and newly entering slots meet at most once. A repeated
use with those same uninterrupted residencies must have
the relevant values present at any intervening block cut.
The argument permits arbitrary stalls, interleaved lanes
and repeated storage of one value in separate slots.

For a block let \(U_a\) be its update count minus the
number of distinct source tags. At most \(U_a\)
discarded uses fail to have the first occurrence of
their source tag in the block. Each remaining discarded
use needs a different source tag at the block entrance
because its earlier use preceded this block. There are
at most C such tags when at most C values are resident.
The first block of the entire lane needs no crossing
term. For k blocks on a lane this proves the bound
\[
           D_{\rm lane}\le8\left(\sum U_a+C(k-1)\right).
\]
For a block taken in isolation include C even at its first
position. One can count any earlier tag in the block,
including an update that received no mark. False matches
give a conservative allowance.

### Directed tags and missing edges

Using \(U_{a+1}\) for the analogous directed count gives
a first crossing allowance \(2C\), one for each possible
bit per source. A stronger allowance follows from the
two endpoint tags being resident together at the cut.
Let S be the set of source or target state tags then
present on the lane. Enlarge to size C if necessary
for \(C\le2^a\). Each first directed tag among crossings
is a distinct internal edge in the graph
\[
                 z\longmapsto 2z+b\bmod 2^a,\qquad b=0,1.
\]
Its indegrees and outdegrees are all two. Let E count
the internal edges, and use \(1\le h\le a\). From each
vertex the \(2^h\) bit words have distinct endpoints,
since the word value is in \([0,2^h)\). Of the \(C2^h\)
walks starting in S at most \(C^2\) end there.

A walk ending outside S exits at some step. At each of
h possible positions for an exit, fix one of the
\(2C-E\) outgoing boundary edges. The number of possible
walks through it is at most \(2^{h-1}\) by counting
predecessors and successors, even allowing all starting
vertices. Thus
\[
 C2^h-C^2\le h(2C-E)2^{h-1},\qquad
 E\le 2C-\left\lceil
           \frac{2C(2^h-C)}{h2^h}
           \right\rceil .
\]
At C=199 and h=10 this gives **365**, reducing the
directed crossing allowance from 398. Replace \(U_a\)
and C in the preceding block bound by \(U_{a+1}\) and
365. Both bounds are valid, so one may take their
minimum on each block.

The same walk proof holds for any consecutive pair of
signed digits. Its word values fill an interval of
length \(2^h\) and indegrees stay two. For the alphabet
from −K through K partition into K successive pairs and
a singleton. The directed crossing allowance is at most
\(365K+199\), giving **564 and 929** at K=1 and 2.
Equal endpoints force equal digits since the difference
of any two digits has magnitude at most four and a
nonzero difference cannot be divisible by \(2^{24}\).
For a recoding of the same integer with leading signed
zeros allowed, the signed prefix differs from the ordinary
binary prefix by an integer in \([1-K,K]\), as follows
by bounding the signed suffix through the remaining place
values. Ordinary directed words of repeated signed uses
are thus within cyclic distance \(2K-1\) modulo
\(2^{25}\). For this claim the directed tag is that of
the signed source and digit, and distance is measured
between the corresponding ordinary words. Count any
earlier ordinary word within this distance as a possible
duplicate. Two remaining first occurrences cannot be the
same signed edge. This justifies the refined crossing
allowance for that near-neighbor rule. The analogous
ordinary source-only test modulo \(2^{24}\) requires only
C crossing slots at either K. These refinements apply to
the counting of repeats. Admissibility of signed paths
and their capacities need separate checks.

## Reduced checks and cost gates

The [driver](gfn_discovery_batch_returns.py) used odd primitive
cores as specified above, screening with every eligible
progression prime through 255. Direct trial remainders at
the full prime list agreed with that screening. At each
mixed bit, independently taking a modular power of three
at the next prefix agreed with the update of the current
residue. The counts include all updates, whether marked
or not, and use one block per input.

| L | Primitive cores | Survived | Updates | Repeated sources | Repeated edges | Duplicate source tags | Duplicate edge tags |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 18 | 9 | 115 | 0 | 0 | 56 | 31 |
| 8 | 19 | 9 | 405 | 0 | 0 | 276 | 198 |
| 16 | 18 | 13 | 1,405 | 0 | 0 | 1,002 | 718 |

The artificial exponent 3099 gave one genuine repeated
edge. In 15,272 nonempty subsets of affine graphs of
sizes 4, 5, 7, 8, 9, 11, 12 and 13, the walk bound
passed. A graph of size four on the entire vertex set
has eight edges, violating the result if one uses h=3
beyond the injective length. All 30,544 signed subset
checks passed. The FIFO simulation used the 1,024 ten-bit
words after the leading one at depths 2,3,4 with as many
slots as depth, testing block sizes 2,3,5,10 and both tag
types. Of 3,072 traces with synthetic weights 0 through 8,
1,466 had positive discarded mass. All 24,576 block checks
passed. Omitting the crossing term failed 3,180 of them.

For a separate full-lane sensitivity use the [bit strip](gfn_shift_four.md#inventory-and-the-shared-calculation).
There are at most \(333192839-4L=299638407\) mixed
updates since \(H=d^L/W\) and \(B=2^s d,\ s\ge4\).
Take blocks of 65,536 updates including a possible short
last block, hence at most 4,572 internal cuts. Suppose
there are R rows simultaneously satisfying the old
\(T=183520000\) activity gate and the indicated duplicate
gate. For F admissions the [variable in-place inequality](gfn_discovery_batch_pauses.md#in-place-replacement-across-a-boundary)
gives \(RT\le7740 F+D\). At the borrowed
6.48008869930816857 ms per admission one T4-year allows
4,869,933,339 admissions. To force more, let
\[
 Z=\left\lfloor\frac{RT-7740\cdot4869933339-1}{8R}\right\rfloor .
\]
It suffices that each row's duplicate total plus its
crossing allowance be at most Z.

| Jobs | R | Z | Source duplicate ceiling | Directed duplicate ceiling |
| ---: | ---: | ---: | ---: | ---: |
| 1,562,424 | 437,986 | 12,182,440 | 11,272,612 | 10,513,660 |
| 1,578,221 | 453,783 | 12,556,930 | 11,647,102 | 10,888,150 |

The original sampling event certified only activity.
These hypothetical full-lane duplicate gates require
new joint evidence. The [row-block approach](gfn_discovery_batch_blocks.md)
uses its own sizes, confidence gate and allowances. The
arithmetic comparison here makes every other operation
free and transfers an unmeasured cache price. The [full
campaign](gfn_skip_weave.md#campaign-sensitivity)
keeps 112,524.879600 / 113,642.206628 T4-years at
50.008836246% / 50.008867697% modeled discovery and
proof odds. Screening, setup, transport, retries, recovery,
proof, independent replay and audit remain charged.
The 3,129,803 actual survivors through 46 bits come from
3.6 million measured inputs. The later supply, conditional
hazard and hardware rates remain assumed. No new credited
saving, 0% and 1×. No tested candidate was excluded by
a repeat count.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_batch_returns.py
~~~

The first pass took .12 M4 CPU / .14 elapsed seconds.
The signed extension took .18 / .20, for a total .30 CPU /
.34 elapsed seconds, peak 20,316,160 bytes. No target
power tests or new prime labels, no GPU or cloud. The
next check is whether ordinary words are sufficiently
distinct on the physical blocks after allowing the
recoding and boundary allowances.
