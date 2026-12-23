# An exact 96-bit folded join for the scale grid

## Protocol before the packed replay · December 21, 2026

The prime-researcher counted 1,494 rational and
634 Gaussian internal slots including seeds in
the [scale plan](gfn_gaussian_scale.md#why-the-screen-can-share-powers).
A 31-bit fingerprint and 12-bit predecessor fit
with separate heads but require rechecking tag hits.
Try keeping the full 84-bit residue with its 12-bit
predecessor, using 2,048 two-byte heads and reusing
rational scratch for the final chained records.
Fold signs for lookup only, retain the actual value
and compare against both signs. Count 256 temporary
slots of 12 bytes plus 3,072 bytes for other scratch.
Require at most 48 KiB, including these allowances.

* Compile the rational plan in depth order, then
  emit terminal batches of 32. Keep all products
  in a batch live until its last read. Relabel
  terminal slots to equal row IDs. Retain the
  rational records while computing the Gaussian
  side and probing its outputs directly. Charge
  static graph storage separately, count every
  bucket visit and require exact recovery, including
  duplicates, without a second power at a key hit.
* Reproduce the [32- and 36-bit checkpoints](gfn_gaussian_scale_screen.md#actual-split-and-inert-positions)
  including all incidences, survivors and first-hit
  hashes. Reject on any discrepancy. Use small
  prime reciprocity to choose a nonresidue, check
  the root explicitly, and fall back to Jacobi
  search without a finite exclusion cutoff.
* An independent pilot in the [six earlier windows](gfn_anchor_screen.md#matched-host-benchmark)
  reported 1,841 passes at shift 24 and a CRT
  composite with two inequivalent root pairs.
  Replicate the root gate in all six windows. For
  the first and last pass of each window and the
  prime needing base 41, require matching all scalar
  keys against independent GMP powers and a direct
  dictionary join. Exercise both CRT pairs on that
  composite. Require direct norm divisibility for
  all returned labels and test the reported
  single-pair omission at D=3,990,308, column
  2,357. Force duplicate keys, one bucket of length
  2,400, both signs, an overflow and complete replay,
  nonunit, square, and out-of-range controls.
* Report operation and scratch counts, conditional
  screen sensitivity and any implementation gaps.
  No GPU timing extrapolation from the CPU replay.
  Retain the earlier price until independently
  measured.

## Keeping the complete residue

For every position in this campaign \(q<2^{84}\).
A retained rational value x and the previous index r
fit exactly in \(x+2^{84}r\) for \(0\le r<4096\).
Use 4095 for the null index. Index the chains by a
hash of \(\min(x,q-x)\). A streamed Gaussian value y
then needs just one probe. Equality with y emits its
own column, equality with \(q-y\) emits the adjacent
conjugate. The full comparison distinguishes both
signs even when their folded keys agree. No separate
sign bit or reconstruction power is required.
The [interpreter](gfn_gaussian_scale_join.py) mixes
the top limb into the low 64 bits, multiplies by
a fixed odd 64-bit constant and extracts bits 53–63.
Every bucket collision reaches the full comparison.

The compiled graph uses one slot per live value.
First consume internal layers in dependency order.
All 2,400 outputs on each side are distinct leaves
and have no product users. Emit them last, allocating
all destinations in a batch before recycling any
of its inputs. The rational leaf destinations are
distinct and simultaneously live. Permuting their
physical names to the row numbers and extending
that to a permutation of the remaining slots
preserves the schedule. This eliminates an index
array. Link the complete rows, then run the second
graph above those 2,400 slots. A terminal of the
second graph immediately queries the table.

| Plan | Seeds | Products | Layers | Batches of at most 32 | Peak slots including table | Encoded program bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rational | 30 | 3,864 | 17 | 132 | 2,606 | 23,436 |
| Gaussian | 42 | 2,992 | 3 | 95 | 2,968 | 18,215 |

The declared slot budget reserves all 634 Gaussian
internals simultaneously on top of the retained
table. Add 256 temporary records, 2,048 two-byte
heads and the stated 3,072 other bytes. The buffer is
**46,648 bytes**, leaving 2,504 of 49,152. In
particular the first side can reuse the same area
without flushing any internal values off chip.
The independent preliminary estimate of 41,864
bytes for a fingerprint table counted 1,494 live
rational internals, 2,048 four-byte heads and 2,400
four-byte links. The exact table spends an additional
4,784 bytes to remove false tag confirmations.

The separate 41,651-byte graph estimate uses four
bytes per signed seed ID and slot together, six per
product with a high destination flag for streaming,
and one per batch. It excludes alignment, seed
constants, masks, instructions and global output.
The host uses a fixed-size byte buffer for records
and heads, Python bookkeeping for the program,
and a separate output and oracle. A device version
needs race-free insertion, for example packed head
updates with compare-and-swap and a barrier before
any probe. The scratch count gives no occupancy
or throughput guarantee.

## Root selection and coverage

Mask odd prime divisors through 8,192. Every split
prime is larger than the mask and every axis factor
is smaller. At \(q=1+4mk\), take the first small odd
prime p making q a nonsquare modulo p. Reciprocity
gives Jacobi symbol \((p/q)=-1\). On a table miss
discard a square position, otherwise search integer
bases until the symbol is −1 or a proper gcd appears.
A nonsquare odd modulus has a nonprincipal Jacobi
character. For a prime q a suitable base always
exists and \(j=p^{(q-1)/4}\) gives \(j^2=-1\bmod q\).
Check this identity in the gate. It covers all prime
positions and can also admit composites.

For any admitted q, matching one projection suffices
for divisibility of the integer norm, by multiplication
by the other projection in the residue ring. At a
prime, a zero product forces one projection to vanish.
A composite can have its two components vanish at
different primes. For
\(q=167772161\cdot469762049=78812994116517889\)
the roots 13,389,686,892,275,265 and
3,154,046,265,014,573 gave 2,596 and 2,661 hits.
All 5,257 occurrences passed direct norm evaluation.
At D=3,990,308 the first root pair finds columns
1,324 and 2,088. The second finds 2,357. The
prime-researcher independently checked the omission
by evaluating both coordinates on four full rows.
Only prime positions are needed for the supply model.

## Measurements and controls

| Checkpoint | Strikes | Unresolved | Chain visits | Longest chain probed | Most strikes at one q |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 primes | 883,464 | 4,936,349 | 945,823 | 135 | 288,059 |
| 313 primes | 1,495,964 | 4,438,595 | 2,373,130 | 135 | 288,059 |

Both complete [first-hit hashes](gfn_gaussian_scale_screen.md#actual-split-and-inert-positions)
matched. The 313 accepted positions needed 604
small-symbol trials and 11,846 binary modular
products including the root squares. A forced
chain of 2,400 records alternated the two signs at
the edge of the 84-bit range. Capacity 2,399 gave
an overflow and discarded output. The full replay
recovered all 2,400 rows. The masked modulus,
perfect square, forced fallback and out-of-range
controls passed.

For the original six 8,192-position windows at
73, 79, 84, 74, 80 and 83 bits, Python 3.12
Random(20261221562) gave 6,064 unmasked positions.
The gate agreed with FLINT on all, with 342, 303,
290, 320, 308 and 278 passes respectively. The
12,190 small-character probes included at most 13
at any q. The base-41 prime has k=685409733129975.
It and the twelve endpoints gave 62,400 scalar
key matches against GMP powers, 36,386 chain visits,
maximum chain seven, and zero true hits, agreeing
with the independent two-sign dictionary. These
high positions alone could not test positive output.

The independent root count of 629,534 binary
products was reproduced. It is 341.9522 per
accepted q before conversion, including rejected
positions. As a stress on the
[linear proxy](gfn_gaussian_scale_price.md#transferred-costs-and-break-even-tests),
replace 164 of the 192 products by
\((629534+6064)/1841\), allowing a conversion per
unmasked position. This adds 26.732 T4-years,
giving nominal totals of 111,928.176 / 125,395.285.
The root chain can replace an existing Euler gate.
The [prior measured screen price](gfn_quarter_band.md#cost-at-matched-probability)
also pays for masking, gating, lookup and other work.
An actual transfer needs a matched timing of the
entire screen. No change to the working discovery
estimate, supply, proof or replay assumptions.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_scale_join.py
~~~

The M4 replay took 8.13 CPU / 11.07 wall seconds,
peak RSS 98,451,456 bytes. The preliminary graph
inventory took 1.35 CPU / 1.97 wall seconds,
peak 79,446,016 bytes. Independent root and CRT
controls used 3.77 CPU / 12.58 wall seconds, peak
68,009,984 bytes. All checks ran locally without
GPU, cloud or full-width primality work. Next
test the cost of a Gaussian carry in the existing
signed transform.
