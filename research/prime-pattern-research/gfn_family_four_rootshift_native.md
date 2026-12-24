# Does the upper fourth root save work in native T4 instructions?

## Protocol · December 23, 2026

The [host replay and virtual prices](gfn_family_four_rootshift.md)
gave a narrow busiest-block saving which vanished when every
64-bit comparison cost an extra unit. Native Turing instructions
can answer whether the loop actually became cheaper. Test on the
already excluded 100,042,392-digit input with $z=596303557241$.
Use the pinned linked sm_75 build and two dispatch slots.

* First reproduce the [published inverse decoder](gfn_family_join_bias.md),
  then compare the [three-pair basis with ordinary exit](gfn_family_four_carry_gaps.md),
  signed tile decoding alone, and signed decoding plus a 64-bit
  epoch. For the latter two also build the preweighted upper
  half with the recovery split and index guard. Every comparison
  on the new basis uses the same three-pair recovery constants.
* Require zero spills, zero local stack, the existing block
  residency, the launch and dispatch layout, and agreement of
  cuobjdump, nvdisasm and embedded instruction bytes. Check
  both multipliers, both halves, all carry jobs including the
  seed and idle paths, every epoch, preload, synchronization
  with one successful poll, standalone edges and middle. Audit
  the two mixed intervals, their original public counterparts
  and all four corners of the 1,584-step workload.
* Count warp instructions, encoded issue spacing and wait
  sites. For the resident part also charge 40 times the busiest
  block per epoch. Hold standalone charges fixed between these
  two accounting methods. Inspect traffic and static footprint.
  Compare with both the published and the three-pair controls.
  Require reduced visits and spacing under both methods and
  no increase in aggregate wait sites, memory traffic or
  synchronization to advance to timing. Test the best dispatch
  and weighted arms at the two endpoints and original public
  radix if they clear these criteria. Prefer the largest
  minimum fractional improvement in spacing, then aggregate
  visits. Preserve failures and the marginal contribution
  of each change.
* Use a single low-priority host thread and a temporary
  one-core Debian 13 ARM64 compiler with 1 GiB RAM. Reuse
  verified CUDA archives, no GPU or cloud session. Leave
  new candidate outcomes sealed. Device time and discovery
  odds require independent support.

### Independent follow-up on the inverse path

Most expensive epochs include an inverse column and a carry.
On the six fixed fields the last inverse sum uses the identity
as its stored multiplier. The other arm still needs the fourth
root. Try a cheaper two-bit quotient for the sum on the resident
path. Check ordinary and preweighted emission separately.
Use the actual recovery coefficients to bound the larger raw
sum. Require signed safety, the original six projection caps
and parity, residues through an actual pitched inverse and
carry, and unchanged ordinary boundaries. Compare with the
corresponding signed dispatch and long epoch counter without
this fold. Count the extra field test and all branches. Apply
the original native gates. Establish a ceiling as well by
giving every fixed-field inverse a free last root product
while retaining the additions and stores. Retire if that
optimistic change cannot help the busiest epochs.

### Schedule sensitivity

The first checks on the six fixed fields show no peak gain
even at zero inverse cost. With frozen instruction weights
on the published path and the new three-pair control, ask
what happens if the final sum product disappears on each
group alone or on both together. Also test both products,
then the entire inverse column. Charge no selection overhead.
Compare aggregate and independently maximized block costs.
Include the number of epochs which improve. Check whether
even a free product can cross the
[1% system target](gfn_family_four_carry_gaps.md) under
proportional spacing. This is a local best case for these
specific sites on the present schedule. It does not bound
compiler rescheduling or elapsed time. Keep the eight builds
fixed.

### Which fields actually matter?

After observing the two-group sensitivity and field counts,
enumerate all 2,048 subsets of the eleven fields for each
idealized deletion on the three-pair control. Report the
best peak spacing improvement at each cardinality and
the smallest subset crossing 1.2031% on both aggregate and
peak spacing. Verify the two-group endpoints against the
block calculation. These are deterministic scheduling
diagnostics, with the same pricing assumptions.

### Can one multiply serve both outputs?

The all-field cost test makes a shortcut on the variable
fields necessary for this particular target. Test a direct
two-input inverse butterfly with at most one multiplication
by an arbitrary field constant. After cutting that result,
allow each output either a signed binary addition network
of depth five, or in a separate test a signed power of two
times one input or their sum or difference (shift 0 through
31). Use a necessary rank condition on the difference
matrix. Check all eight degrees, the five variable fields
and four published radices. Require a construction on every
degree to pursue either model. Check the six fixed fields
as positive controls. This local test fixes the data coming
into and leaving the butterfly.

## What survived compilation

The [driver](gfn_family_four_rootshift_native.py) regenerated
the staged sources and checked all seven kernels in each of
eight builds. They met the allocation limits, with zero
spills or local stack. The published control reproduced its
prior kernel digests, constants and aggregate costs. The
three-pair control and the six changes to it have identical
standalone and middle kernels including constants. The
dispatch table and both timed multipliers agree with the
compiled images. No tested variant met all the timing gates,
so the native comparison stopped on this fixture.

The table gives the least saving across eight 1,584-step
intervals relative to the published version. Positive means
less work. Visits count issued warp instruction sites.
Spacing sums encoded issue delays. Waits count sites with
nonempty wait masks. Each is a static indicator. Actual
stall lengths, overlap, cache effects and GPU time are open.

| Change | Aggregate visits | Aggregate spacing | Aggregate waits | Peak visits | Peak spacing | Bytes per resident kernel |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Published | 0 | 0 | 0 | 0 | 0 | 41,088 |
| Three pairs | −.00008% | +.18449% | −1.35507% | −.00008% | +.17917% | 40,960 |
| Signed tile | −.04384% | +.54847% | −2.76385% | +.02328% | +.54153% | 41,088 |
| Signed and long epoch | −.42536% | +.53204% | −1.65580% | −.33904% | +.54117% | 41,088 |
| Preweight and signed | +.38164% | +1.75752% | −3.33121% | −.07685% | +.92817% | 45,824 |
| Preweight, signed and long epoch | +.00008% | +1.35256% | −1.00336% | −.43922% | +.41460% | 45,824 |
| Inverse fold, signed and long epoch | −.63980% | −.17786% | −2.46194% | −.87361% | −1.37971% | 42,240 |
| Preweight and inverse fold, signed and long epoch | −.21436% | +.78226% | +.10077% | −.97379% | −1.50317% | 46,976 |

The 32-bit preweighted version comes closest on spacing.
Against signed decoding alone it saves .42529% of visits and
1.21572% of spacing, but raises peak visits .10015% and
aggregate waits .55210%. The 64-bit counter adds a second
word to the loop test and extra increment work. Widening it
on the signed path increases aggregate visits .38135%.
The original virtual-instruction ranking reversed here.

Each resident square uses 142 epochs on 40 blocks. The audit
decodes field ownership both from plane number and from the
selected preload bank. It checks 45,056 forward and 45,056
inverse warps and 65,536 carry warps, including 32 seeds.
The seven wrap negations issue under predicates. The price
includes the mixed seed path, both half guards where present,
the idle paths, trip tests, block barriers and one successful
grid poll. The peak price uses 40 times the most expensive
block in each epoch, maximizing each metric separately. It
also uses two active preload banks for every block (80 total
versus 78 actual) and holds standalone prices fixed. The
original controls also agree with the previous path counter.

Preweighting removes 45,056 shared 128-bit warp loads and
360,448 constant operands per resident square. The fold narrows
24,576 loads by 64 bits and removes 196,608 constant operands.
The field fork adds 45,056 BSYNC sites. Counts here concern
issued instruction widths and references. Physical transfers
depend on hardware. Compared with its matched long-counter
version, the fold adds .71369% aggregate spacing and 1.93134%
peak spacing. With preweighting it adds .57812% and 1.92576%.

## Exact inverse fold

In the six fixed fields each last inverse pair has weights
$(1,\beta)$ with $\beta^2=-1\bmod q$. The sum uses the
identity weight. For the same signed sum $x$ allowed by the
existing [inverse range checks](gfn_discovery_rotated_wings.py),
write $x=dK+r$ with $K=2^{30}$, $0\le r<K$ and
$d\in\{-2,-1,0,1\}$. The arithmetic shift gives $d$. Then

$$
x-dq=r+d(K-q)\in[K-q,2q-K-1].
$$

Unsigned word operations followed by a signed conversion
give this exact representative. The other side of the pair
keeps the original product. This replaces $6\cdot2^{20}$
generic modular products per internal square with shifts
and multiply-subtracts. The [earlier preweight](gfn_family_four_rootshift.md)
can simultaneously remove $11\cdot2^{20}$ forward products.

The recovery matrix reads only the five variable residues.
On each fixed row bound its dot by $\sum_i U_i|w_i|$ with
the [existing limits](gfn_family_four_carry_gaps.py).
Adding $2^{31}q$ and dividing down by $2^{32}$ bounds the
recovered word. Adding the new high endpoint gives a maximum
transfer magnitude 2,007,960,948, safe even at the negative
wrap. Repeating the bound with the actual transfer gives
maximum projected magnitude 660,517,962. All six rows
meet their previous caps. Parity comes from the previous
bit array independently of the new representative.

The [pitched host inverse](gfn_family_four_rootshift_native.h)
and [driver](gfn_family_four_rootshift_replay.py) ran the
[carry interface](gfn_family_four_rootshift_replay.h) on
the eliminated 100,042,392-digit fixture under undefined
behavior checks. Across multipliers 3 and 1 the fold changed
6,292,989 representatives among 46,137,344 words in each
version. Every residue agreed. Variable and upper words
matched exactly. After the carry and forward stage the
unweighted case matched directly. With preweighting 48
and 36 representatives differed as expected. In each version
all 46,137,344 subsequent **ordinary** inverse words matched.
Independent rational checks, parity, restarts and 295 fault
controls passed in each version. These checks exercise one
folded inverse at a time.

## Where a joint change could help

Hold all other instruction weights fixed. Even making the
entire inverse role free on the six fixed fields improves
zero of the 142 epoch maxima for spacing, on the published,
three-pair, signed long and weighted signed long schedules.
The same effect persists on most epochs for the five variable
fields in isolation. The slowest block can switch fields.

For each subset the separate field calculation takes the
maximum per field and per epoch before applying a discount
and recomputing the overall maximum. It reproduces the
per-block results on the two groups and their union. The
following are the **best** peak spacing savings over all
2,048 subsets on the three-pair control. The discounts remove
the encoded costs of the actual three-instruction products
on each of eight pairs, or the entire inverse path. Only the
selected fields receive credit.

| Number of fields | Example best field indices | Sum product free | Both products free | Whole inverse free |
| --- | --- | ---: | ---: | ---: |
| 0 | Empty | 0 | 0 | 0 |
| 1 to 8 | First k starting at 0 | .12717% | .12717% | .12717% |
| 9 | 2 through 10 | .52986% | .52986% | .52986% |
| 10 | 1 through 10 | .67822% | .67822% | .67822% |
| 11 | 0 through 10 | 1.50558% | 1.67317% | 3.70389% |

All eleven together improve 140 epoch maxima. Their
aggregate spacing savings for these three deletions are
.89992%, 1.78532% and 17.60642%. Only the last two on all
eleven cross the [nominal 1.2031% mixed-step threshold](gfn_family_four_carry_gaps.md)
on **both** measures. That threshold corresponds to a 1%
system saving in a separate scenario assuming proportional
timing, fixed delivery odds and all other charges retained.

For a uniform improvement in every inverse warp, the
aggregate denominator in the most expensive interval is
491,386,657,646. There are $1583\cdot45056$ such warps.
A net saving of 82 encoded spacing units per warp cuts
aggregate and peak costs by 1.19021% and 1.56052%.
At 83 units the cuts are 1.20473% and 1.56327%. The
two products together have 123 units, leaving at most
40 for replacement work at those sites under that uniform
model. Changes elsewhere or a different schedule require
a fresh calculation.

## A local limit on sharing a multiplication

At degree $i$ the inverse pair map has rows $(u,u)$ and
$(-v,v)$ where $u=(B^2 C^i)^{-1}$ in the field and
$v=\beta u$. Here $B$ and $C$ are the stored base and step
for that field. Cutting the single scalar multiplication
from a linear circuit leaves a matrix $D$ with integer rows
$(a,b)$ and $(c,d)$. Restoring the cut wire adds at most a
rank-one matrix since both corrections depend on one scalar.
The following determinant must therefore vanish modulo $q$.

$$
2uv+(c-d)u-(a+b)v+ad-bc.
$$

With free signs and binary additions of depth at most five
after the cut, each row has absolute coefficient sum at
most 32 by induction. Hence $|ad-bc|\le1024$. A loose
scan allows $c-d$ and $-(a+b)$ from −64 through 64.
It leaves four of 160 variable cases within 1,024 of zero
modulo $q$. Enforcing the two row sums and exact determinant
leaves one case, public radix, $q=1083703297$, degree 5.
Its two residual matrices have rows $(-20,10),(-18,-11)$
and $(10,-20),(11,18)$. A zero determinant is only a
necessary condition for a bounded circuit. All 40 cases
on the timing fixture are excluded.

In the separate shift model each row can be zero or a signed
power of two times $(1,0),(0,1),(1,1)$ or $(1,-1)$ for
exponents 0 through 31. All 160 cases fail even allowing
all $257^2$ pairs. An independent comparison of projective
directions checks both scans. The fixed fields pass both
controls by taking $(1,1)$ as the first row. The tests
concern one butterfly with fixed input and output scales.
Rescaling interfaces or combining multiple stages could
change the rank condition. Prioritize a common change across
all fields before spending more time on specialized folds.

## Reproduction

Use the [one-thread host prefix](gfn_family_four_flags.md#reproduction)
and fresh output paths.

~~~sh
probe gfn_family_four_rootshift_native.py rank
probe gfn_family_four_rootshift_native.py replay
probe gfn_family_four_rootshift_replay.py
probe gfn_family_four_rootshift_native.py stage pilot fold
~~~

Transfer both directories and [link driver](gfn_fourth_link.py)
to the [Debian ARM64 compiler](gfn_family_join_residue.md#reproduction).
Use g++ 13.3.0, NVCC 13.0.88 and cuobjdump and nvdisasm
13.0.85 with the verified NVIDIA Linux SBSA archives.

~~~sh
env LIBRARY_PATH="$toolkit/lib" nice -n 19 python3 -B -u gfn_fourth_link.py build pilot --toolkit "$toolkit"
env LIBRARY_PATH="$toolkit/lib" nice -n 19 python3 -B -u gfn_fourth_link.py build fold --toolkit "$toolkit"
~~~

Return both compiled directories to the host and run the audit
against them. The executable serves as a link check only.

~~~sh
probe gfn_family_four_rootshift_native.py audit pilot fold
~~~

| One low-priority thread | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| M4 rank checks | 1.67 | 1.72 | 91,815,936 |
| M4 dense folds | 36.47 | 37.40 | 344,506,368 |
| M4 ordinary replay | 20.61 | 21.38 | 345,882,624 |
| M4 native audit | 3.17 | 3.19 | 110,166,016 |
| Linux compiler children, six builds | 24.49 | 25.03 | 344,809,472 |
| Linux compiler children, two builds | 8.14 | 8.35 | 344,813,568 |

Compiler peak is the largest child. Guest setup, recovery
from a disk-space interruption, pilots and repeats are extra.
All device costs are modeled. No GPU time, new candidate
outcomes or adjustment to the reference estimate.
