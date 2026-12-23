# A fixed square schedule after the strided GFN mask

## Protocol · December 21, 2026

The [mask count](gfn_strided_mask.md) saved atomic
updates, but the current Euler check branches on
the bits of k. Strides can disperse the bits within
a warp. An independent pilot finds 1.32% to 2.67%
more warp products on three 105-wheel windows.
Test a second idea on the same masks. Use an inverse
power of two with a six-bit ceiling prefix, and
fuse each remaining binary digit into a Montgomery
square. Remove all intermediate conditional
subtractions only in the priced 73–84 bit bands.
Preserve the direct confirmations in the join.

* Reproduce the pilot on complete intervals of
  \(105\cdot8192\) positions starting at
  \(2^{48}+37\), \(5\cdot2^{57}-105\cdot8192-13\)
  and \(2^{54}+\lfloor2^{54}/3\rfloor+111\).
  Take fresh windows of the same length at
  \(3\cdot2^{50}+8191\), \(11\cdot2^{52}+239\)
  and \(17\cdot2^{55}+257\). For both layouts compare
  all survivor identities against an independent
  linear sieve. Demand matched calls on contiguous
  and strided layouts after per-warp rounding,
  with fewer than 1% extra warp groups for the
  stride and at least a 15% pooled reduction in
  the Euler product count under ascending compaction.
  Report block loads, warp groups and rounds of
  256 together. Include a reverse order of 32-bit
  words to test sensitivity to compaction.
* For wheels 15,015 and 255,255 check a sample of
  64 full blocks per wheel at each of the three
  fresh starts, plus clipped lengths around word,
  warp and block endpoints. Keep the interval
  in one bit length. Compare every packed first
  strike to direct arithmetic, and test one full
  width of tail lengths by checking the visible
  prefix and absence of any live bit past the end.
  Test the clipped layout against the original
  mask. No full 2.09 billion-position sweep.
* Check the inverse gate against positive-exponent
  modular powers on all survivors in the six
  complete intervals, every six-bit prefix with
  extreme suffixes for every supported height,
  plus the composite \(2^{80}-2^{40}+1\).
  Require positive and negative controls, agreement
  of full inverse residues at boundary inputs,
  and rejection of an explicit 64-bit wraparound
  counterexample. Test signed-overflow and shift
  safety under UBSan. Independent pilots exercised
  a diagonal REDC and a distinct halving method.
* Compare host arithmetic on the fresh windows
  with the original Euler function, alternating
  order over six passes of the same sample. Include
  the original position setup. Require equal results
  and at least 5% lower aggregate CPU time before
  treating this as a host performance lead. Inspect
  virtual SM75 instructions if available. Report
  the operation threshold for a .1% campaign saving,
  with full joins, retries, proof and replay charged.
  No GPU or cloud work, no accelerator credit from
  counts or host timings.

## Extension after the host replay

The fresh windows pass the nominal operation threshold,
but each starts near a binary multiple. Test a lower
bound on the product saving over **all** priced high
positions independently of warp order. Use aligned
single-bit-length bands and complete the final partial
wheel block with an exact clip. Filter by a subset
of mask primes and truncate inclusion-exclusion on
the remaining primes through three terms. Use this
deterministic lower bound on supply to charge each
old lane at least its true exponent weight, then
charge an entire last warp per new block. Require
15% or more fewer Euler warp products uniformly for
the 255,255 wheel, assuming fixed-width scheduling
within each band. Count GPU instructions separately
from the wall-time threshold.

## Inverse power with no table or seed conversion

For \(q=1+2^{24}k,\ 2^{48}\le k<2^{60}\),
the prime-position gate requires
\(2^{k2^{23}}=1\bmod q\). It is necessary for
prime q since \(q=1\bmod8\). Its inverse equals
one exactly on the same positions, including
composites, since q is odd. A pass retains a
position for further checks. Only a confirmed
divisor of the candidate establishes an exclusion.

Use \(R=2^{87}\), \(b=\operatorname{bitlength}(k)\),
\(d=b-6\), \(P=1+\lfloor(k-1)/2^d\rfloor\) and
\(v=(-k)\bmod2^d\). Then \(32\le P\le64\) and
\(-k=-P2^d+v\). Start at the literal integer
\(2^{87-P}\), already the Montgomery representative
of \(2^{-P}\). For each bit e of v, high first,
replace x by \({\rm REDC}(2^e x^2)\).
Append 23 plain squares. This makes the full path
exactly \(b+17\) square reductions. The [original](gfn_progression_gate.cuh)
takes one encoding, 18 squares and
\(b-1+\operatorname{popcount}(k)-1\) products with
a branch on each bit.

The [implementation](gfn_inverse_gate.cuh) expands
the square in base \(B=2^{29}\). For limbs a,b,c,
the five coefficients are
\((a^2,2ab,b^2+2ac,2bc,c^2)\).
Shift them by e and add three reduction rows,
each canceling the next low limb using
\(-q^{-1}=q-2\bmod B\) since \(B\mid(q-1)^2\).
The maximum starting coefficient is below \(6B^2\).
At most three reduction products and a carry give
a bound \(9B^2+10B<2^{62}\) by induction.
As \(q<R/8\), for \(x<2q\)
\[
 0\le {\rm REDC}(2^e x^2)<q+8q^2/R<2q .
\]
No canonicalization is needed inside the loop.

For the final representative z, test
\(z+tq=R\). The true t would satisfy
\(0<t<R/q<2^{64-b}\). Hence it must be
\(t=(-z)\bmod2^{24}\). Reject t at or above
that bound. Now the product \(tk\) fits 64 bits,
and equality is equivalent to
\[
 tk=2^{63}-(z+t)/2^{24}.
\]
The divisibility in the second term follows from
the definition of t. This eliminates the position
scale setup. The width check matters. At odd
\(k=2^{48}+1\), take
\(z=2^{72}-98303(2^{24}+1)\). Here \(z+tq=3R\)
with \(t=98303\). A wrapped 64-bit product would
accept the wrong representative. The [host test](gfn_inverse_gate.cpp)
rejects it. This is a test of the comparator alone.
The specialization has an explicit high-band domain.

## Matched controls and measurements

For every strided row, the C++ check verifies
the packed reciprocal first strike j is in its
assigned split \(ip\le j<(i+1)p\) and hits the
required congruence. It replays the bit mask and
checks all 8,193 possible tail lengths at every
word. The [Python reference](gfn_inverse_gate.py)
uses unsplit whole progressions with exact inverses.

All six complete intervals agreed on **642,376**
survivors out of 5,160,960 positions. The two
C++ Euler results and GMP positive powers agreed
at every survivor, with 189,797 passes. All 1,537
additional edge inputs matched direct inverse
residues. They included 22 noncanonical final values
and 55 passes. The designated composite divisible
by 97 passes Euler, as intended. The three pilot
fingerprints matched the independent bytearray
sieve exactly. Additional independent controls
verified the diagonal recurrence on 277 positions
and checked 5,888 extreme suffixes using modular
halving.

| Panel | Original survivors per block | Wheel 105 per block | Warp groups, original / new | 256-lane rounds, original / new | Original warp products | New warp products |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| Pilot 1 | 978–1,073 | 2,182–2,279 | 3,393 / 3,368 | 457 / 432 | 276,821 | 222,288 |
| Pilot 2 | 986–1,064 | 2,193–2,287 | 3,394 / 3,369 | 458 / 432 | 442,235 | 259,413 |
| Pilot 3 | 978–1,059 | 2,194–2,278 | 3,394 / 3,363 | 458 / 432 | 356,544 | 242,136 |
| Fresh 1 | 973–1,071 | 2,171–2,300 | 3,395 / 3,371 | 458 / 432 | 290,657 | 232,599 |
| Fresh 2 | 958–1,071 | 2,170–2,278 | 3,403 / 3,378 | 465 / 432 | 308,152 | 246,594 |
| Fresh 3 | 970–1,064 | 2,160–2,287 | 3,393 / 3,367 | 457 / 432 | 317,488 | 259,259 |

Charge one warp product whenever an active lane
requests it. The old conditional multiplies cost
the popcount of the bitwise OR of the suffixes.
On the fresh data striding alone raised this work
2.372484%. The combined schedule cut it 19.409100%
in ascending order and 19.425895% reversing the
order of 32-slot words. Pilot reductions were
32.703886% and 32.719712%. Warp scheduling on an
actual device can differ. Larger wheel controls
across 384 full sampled blocks and 90 clipped
blocks all matched. Full 15,015-wheel blocks held
2,590–2,710 survivors and 255,255-wheel blocks
2,753–2,882. More work per block may reduce the
available block parallelism.

After warm-up the host comparison used every
seventh survivor of each fresh interval, 45,909
positions per pass. Across six alternating pairs,
CPU elapsed time fell from .302803334 to .178085416
seconds, **41.187762% less time, 1.700326×**.
The inverse version won six pairs. These repeat
the same positions on the M4. The timing includes
individual Euler setup and output, excluding mask,
compaction, joins and transfer. The [offline compiler
check](gfn_gate_bound.py) gave 527 and 164 static
virtual instructions for isolated SM75 kernels,
with no calls or explicit local accesses. Loop
counts and conditional paths differ. Neither the
static ratio nor the host ratio is a device timing.

## Uniform bound over the full high screen

Take an aligned band \([2^j,2^j+K)\) with
\(48\le j\le59\), \(K=2^j\) through j=58 and
\(K=2^{57}\) in the last band. Write S for the
number of survivors and \(w=255255\). Use the
wheel exactly and truncate inclusion-exclusion on
the 1,021 remaining mask primes at order three.
If \(e_i\) is their elementary symmetric sum of
reciprocals, then
\[
 S\ge K\frac{92160}{w}(1-e_1+e_2-e_3)
  -64\sum_{i=0}^3\binom{1021}{i}.
\]
The wheel expands into 64 terms. Each intersection
is a single residue with absolute rounding error
below one. The coefficient is .109949851484 and
the error allowance is 11,352,931,968. The
order-two upper bound on any interval of size
\(2^{31}\) gives at most 417,303,494 survivors.

For a lower bound \(F(S)\) on suffix popcount
sum, let \(a=\log_2 K\). For each fixed prefix
of \(a-31\) bits take the lightest 417,303,494
suffixes of length 31, then add its prefix weight.
Combine the histograms with the binomial multiplicities
of the prefix weights. Take the S lightest resulting
items. This relaxes all other residue constraints.
At 73 bits the minimum supply is 30,936,778,953,880,
giving \(F\ge569248434423929\).

In an old warp with n active positions, let m
be the popcount of their bitwise OR after removing
the common leading bit. Every position except the
OR itself and its one-bit deletions differs in at
least two bits. Old 8,192-slot blocks are aligned,
so only the low 13 bits can differ. For the OR
value u, let \(C(x)\) be the wheel survival
indicator. Exhausting u modulo w gives
\[
 2C(u)+\sum_{i=0}^{12} C(u-2^i)\le13.
\]
This upper bound allows deletions even from absent
bits. Thus \(32m\ge\sum\operatorname{popcount}
+2n-13\) using the suffix counts of actual lanes.
Summing, and using at least \(S/32\) old groups,
the old and new warp product counts satisfy
\[
 32A\ge (19+j)S+F(S)+(2-13/32)S,\qquad
 32B\le (18+j)(S+31D),
\quad D=92160\left\lceil\frac K{8192w}\right\rceil .
\]
The 31 term covers a partial warp per new block.
The per-band ratio bound is worst at minimum
supply because \(F(S)/S\) is nondecreasing.
For the sum of all bands, start each at its minimum.
Any extra survivor increases the numerator relative
to the denominator by at most .739566, below the
initial ratio .758732. Thus **at least 23.1897%
fewer warp products per band and 24.1268% fewer
overall** follow under this issue model, regardless
of within-block compaction order. The independent
integer check used the looser allowance 15 with
no wheel test, giving 23.1344% and 24.0796%.
This is a bound on the Euler stage alone.

## Price relevance and reproduction

The [revised T4 receipt](gfn_progression.md#t4-receipts)
has 40,731,239 masked positions and 11,510,749
full joins of 21,746 scalar products each. At
that mix and equal per-product prices, the largest
possible count saving from the inverse recurrence
at b up to 60 is .955038% of these two stages
combined. This uses the extremal old count
\(19+2(b-1)\) and saves at most b calls per lane.
If the [entire high-band bill](gfn_group_seeds.md)
of 1,894.998724 years scaled with that mix, the
saving would be 18.098 T4-years or .014374% of
the [slower nominal campaign](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check).
This sensitivity uses a receipt with audit bands
and does not bound hardware time. The joins
dominate the count, motivating the [ladder test](gfn_diagonal_join.md).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_inverse_gate.py --time
~~~

Also run gfn_gate_bound.py with the same prefix.
Six M4 runs including virtual compiler diagnostics
used 7.04 CPU / 8.37 wall seconds, peak RSS
115,687,424 bytes. Separate diagonal, mask,
halving and bound checks used .10, .40 and .24
CPU seconds. No GPU allocation, cloud work,
physical prime labels or credited campaign saving.
