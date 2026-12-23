# Rescaling nine consecutive layers of the prime-test square

## Protocol before full-width arithmetic · December 21, 2026

The [length-16 solution](gfn_skip_twiddle_cut.md) removes one of
32 nontrivial scalar products with both endpoint phases fixed.
An exploratory connected-tree search on length 512 found a cost
of 2,141 against 2,304. Try the phases on both consecutive halves
of the 18 external layers of the [parity grid](gfn_discovery_parity_grid.md).
Keep the same number of exponent steps, field sizes, terminal
octets and negacyclic wrap. The potential saving recurs in the
mixed phase and during the trailing plain squares.

* Reconstruct the zero-cost constraints separately at both
  block positions, using signs for free. Check all stages in
  both directions, count nonunit factors and both-zero and
  both-weighted pairs. Verify the full length at the d = 484
  benchmark in all eleven fields with an independent convolution
  oracle. Perturb a scale, inverse, wrap or input and require
  detection. Run low-priority single-core host tests only.
* Compare the new network to the unscaled schedule under the
  same reduction policy. Enclose rounded root products using the
  actual reciprocal residual. Charge three product operations for
  a nonunit weight and two for a centered fold of a unit. Include
  every additional fold, both directions and the signed input
  limits. Compare separately to the production alternating
  corrections. Test any saving against duplication across warp
  lanes. Treat a loss after corrections or lane grouping as a
  reason to redesign the implementation before a device trial.
* Keep the earlier conditional campaign and proof reserves. A
  reduction in scalar products alone earns zero timing credit.

## Full-size result

Both new schedules computed the correct square. The better
schedule removed **7.074653%** of the external root products.
Extra corrections narrowed its scalar advantage over the
alternating parity implementation to **0.196080%**. With the
same lane ownership and free reordering within each register
run, it required **5.135158% more** modeled product and
correction work. Retire both literal schedules for this layout.

The [tree search](gfn_discovery_phase_search.cpp) translates
connected branches of satisfied edge constraints. A [second
pass](gfn_discovery_phase_search.py) changes one label at a time
to reduce the number of different roots. At length 512 the
counts of pairs with zero, one and two weighted inputs are
530 / 1,407 / 367 and 544 / 1,379 / 381. Each gives 2,141
products against 2,304. The [phase lower bound](gfn_discovery_phase_floor.md)
allows at most a 20.18% cut in a natural length-512 network.
The optimum for these fixed endpoints remains open.

### Transferring a witness to every pair

Put \(M=2^{18}\), \(N=8M\). Choose a primitive root u of
order \(2M\) in each field. At level \(l=0,\ldots,17\) use
stride \(s=M/2^{l+1}\). Pair indices \(2gs+t,2gs+t+s\)
use root exponent \(e=s(1+2\operatorname{rev}_l(g))\), where
rev reverses the indicated number of bits. Given source
labels p and r, and common destination label z, the result is

\[
 A x\pm B y,\qquad A=u^{z-p},\quad B=u^{z+e-r}.
\]

Induction gives the ordinary output times \(u^z\). The reverse
uses the sum and difference followed by reciprocal multipliers.
Labels are zero at both ends of each nine-layer run. Classes
are modulo M when costing roots and modulo \(2M\) for signed
arithmetic.

At local level \(d=l\bmod 9\), look up the saved label \(z_0\)
at local group \(g\bmod 2^d\) and offset \(t_0=\lfloor t/512\rfloor\)
in the first half, \(t_0=t\) in the second. The last label is
zero. Set \(a=(t_0-z_0)\bmod 1024\) and
\(b=(z_0-t_0+a)/1024\). Check \(a<512\). For the first half use
\(z=512(t_0-a+2b)\bmod M\). In the second half use
\(v=1+2\operatorname{rev}_9(g\mathbin{\gg}d)\) and
\(z=v(t_0-a)+1024b\bmod M\). This follows by splitting the
root exponent into the odd prefix times the local stride and a
multiple of \(M/2^d\). The latter term is independent of v.
The [wire replay](gfn_discovery_phase_square.cpp) checks the counts
in each of the 512 blocks per half. Summing distinct nonunit
labels modulo signs within each stage gives 262,143 / 210,794 /
207,391 for natural / searched / polished. This statistic permits
sharing across the whole stage. Actual loads require a separate measurement.

### Signed arithmetic and independent square

Use the [generated d = 484 arithmetic](gfn_discovery_parity_kernel.py)
and its two signed terminal octets unchanged. For radius B,
centered root w, \(R=2^{32}\) and \(t=\operatorname{round}(Rw/q)\),
the rounded product has radius at most

\[
 \left\lfloor\frac{qR/2+B|Rw-qt|}{R}\right\rfloor .
\]

For a unit correction \(t=4\) in all eleven fields. The generic
bound initially failed an exit-cap assertion. Checking endpoints
of the occupied bins of \(x-q\lfloor x/2^{30}+1/2\rfloor\)
gives a tighter bound including both half-way signs. Before a
forward sum, correct the larger available unweighted input if
the radii would overflow, then the other if necessary. Before
an inverse sum both inputs are available. Charge extra corrections
to enter the terminal below \(3\cdot2^{29}\) and meet each
[carry input cap](gfn_discovery_parity_check.py) on exit.
All choices depend on bounds and roots, independently of data.

The input has coefficients \(17^i\) with additions of 3, 11 and
29 at \(0,17,N-1\). Apply the physical field scale and randomly
choose signed representatives. The geometric term of the
negacyclic square is
\((i+1-(N-1-i)17^N)17^i\). Add the three signed shifted cross
terms and all nine ordered perturbation products. The independent
scale from the carry denominator and target equals \(M\sigma^2/R\)
modulo q for input scale \(\sigma\). All 23,068,672 words per
schedule agreed under Clang undefined-behavior checks. Both
wrong-scale and cyclic-wrap controls disagreed in more than half
the positions in every field, 66 rejections across three schedules.
This checks one square in each field. Carry, repeated steps and
device timings are separate tests.

### What the scalar count misses

Charge three operations per nonunit product and two per unit
correction. The production reference uses 36 products and
9 + 10 corrections per 36 paired splits and joins across
\(11\cdot2^{20}\) positions. Common additions, terminal work,
orientation changes, table accesses, memory and control are
outside this arithmetic proxy. The natural row applies the
same new correction policy with zero phases. It costs more than
the existing biased alternating policy.

| External arithmetic | Scalar products | Corrections | Scalar price | Warp price by layer | Warp price by run |
| --- | ---: | ---: | ---: | ---: | ---: |
| Existing alternating parity | 415,236,096 | 219,152,384 | 1,684,013,056 | 52,625,408 | 52,625,408 |
| Natural, new policy | 415,236,096 | 249,350,360 | 1,744,409,008 | 55,596,894 | 55,337,692 |
| Searched | 385,859,584 | 261,566,144 | 1,680,711,040 | 59,711,417 | 55,327,806 |
| Polished | 385,859,584 | 263,398,848 | 1,684,376,448 | 60,774,997 | 55,962,295 |

Grouping just four adjacent pairs by eight coefficients and
charging independent maxima for products, internal and boundary
folds gives prices of 1,791,268,992 / 2,228,787,648 /
2,270,097,920 in scalar-equivalent units. That preliminary
layout overstates the penalty. The table uses the [actual lane
assignment](gfn_discovery_phase_lanes.md) and charges only the
maximum combined price of any lane in each warp per layer or per
uninterrupted register run. The run model allows arbitrary mixing
across up to four dependent layers. The C++ and Python maps
agree on all six layer and run product totals. Even with that
freedom the searched layout exceeds the production price by
2,702,398 warp units. The generic natural control and searched
layout differ by only 9,886 units in that model. These are
arithmetic counts, with zero elapsed-time credit.

## Can a fixed staggered mask alone save work?

The [natural tree](gfn_discovery_phase_folds.md) can reduce
forward corrections to 904 + 1,196 per two 512-wire blocks,
and a warp-uniform variant uses 992 + 1,280. In the generated
parity transform each unrolled site has one compile-time choice
shared by every warp. With the existing orientations and generic
signed recurrence, **72 forward correction sites are necessary
and sufficient**. This equals the existing 3,244,032 forward
warp folds. Warp-dependent choices and root-specific bounds
fall outside this result.

The [site checker](gfn_discovery_phase_sites.py) uses the mandatory
field \(q=1,103,626,241\). At each 16-register subtree enumerate
the first level of mask choices. Use the right arm as plain
exactly when the local group has bit 1 set (mask 2). Both
children get identical radius vectors and may choose different
instructions. Combine child costs by addition and output radii
by maximum. Keep nondominated (radius, cost) pairs. Both envelope
updates are monotone. For the very first split enumerate 256
masks and keep only the lower half of the XOR-16 exchange, which
duplicates each of the eight input radii. Ignoring the upper
constraints gives a lower bound.

One worst register suffices at each run boundary. The first
transpose sends lower-half output j to every register of lanes
\(16j+t\) for \(0\le t<16\). Their output k fills all input
registers of the middle row at physical index \(32k+j\). Its
first transpose maps output h to all registers of lanes
\(16h+t\), and their output r fills terminal lane \(16h+r\).
Entry masks only permute equal input bounds. Thus the largest
retained radius is presented on every input in some lane of
the next run. A fixed instruction sequence must cover that lane.

| Layers completed | Frontier length | Minimum sites | Radius at minimum |
| ---: | ---: | ---: | ---: |
| 5 | 11 | 16 | 2,134,198,277 |
| 9 | 19 | 32 | 2,141,281,608 |
| 13 | 22 | 48 | 2,141,430,505 |
| 17 | 18 | 64 | 2,141,433,635 |

The last split requires all eight corrections because even
skipping from two inputs bounded by q exceeds the terminal cap
in this recurrence. The existing alternating schedule attains
72 and satisfies the upper-half constraints as well. A second
integer replay independently reproduced all four frontiers'
sizes, minimum costs and radii.

## Reproduction and decision

With the [low-priority Python environment](gfn_discovery_survival.md#reproduction-and-resources)
run these scripts separately from the project directory.

~~~text
gfn_discovery_phase_square.py
gfn_discovery_phase_sites.py
gfn_discovery_phase_folds.py
gfn_discovery_phase_floor.py
gfn_discovery_phase_lanes.py --generated
~~~

The [full driver](gfn_discovery_phase_square.py) regenerates both
witnesses and compares lane counts against Python. The final
driver used 14.92 CPU / 15.14 elapsed seconds and peak RSS
149,815,296 bytes on a low-priority M4 core. The fixed-site check
used 1.46 CPU / 1.47 elapsed seconds, peak 98,877,440 bytes.
Exploratory and earlier diagnostic runs are separate. A source
hash check caught the ungrouped layout template during setup.
Both final checks use the pinned grouped header. No device
allocation was requested for these experiments.

Keep the [conditional discovery budgets](gfn_discovery_survival.md#joint-support-and-revised-50-price).
For this branch, the next discriminating test is to optimize
the maximum combined lane price within the real register runs,
including both directions. Require an improvement over 52,625,408
before pricing the table loads and a native build. The already
prepared [parity versus incumbent comparison](gfn_discovery_match.md)
remains independent of these experimental schedules.
