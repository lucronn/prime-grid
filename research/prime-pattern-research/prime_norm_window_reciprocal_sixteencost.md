# Comparing 16M and 18M reciprocal squares

On the same [ten-limb progression](prime_norm_window_reciprocal_ten.md)
a 16M schedule cuts full modular product count through reconstruction
by **14.18%** and logical buffer traffic by **11.36%**. A complete
square below **6.5969052 ms** would improve the 137,362-year conditional
comparison at 50% discovery odds. No such timing has been established.
The [price replay](prime_norm_window_reciprocal_sixteencost.py)
uses the same sieve, candidate supply, independent verification and
assumed prime law at both widths.

## Matched work per square

Give both widths the [11-product center and short encoder](prime_norm_window_reciprocal_sixteenpass.md).
Use the [18M streamed read ranges](prime_norm_window_reciprocal_stream.md)
and all ten 36-bit limbs there. Use [nine 40-bit limbs](prime_norm_window_reciprocal_sixteenfold.md)
and [jittered recoding](prime_norm_window_reciprocal_sixteenjitter.md)
at 16M. Include all three fields, reading one signed 64-bit input per
live digit per field and writing one signed output. Include all
live coefficient reconstructions and padding reads, including
the 18M parity reads. The [two Metal paths](prime_norm_window_reciprocal_sixteenbench.hpp)
now skip outer unity products at both widths.

| Quantity | 18M | 16M | Reduction |
|---|---:|---:|---:|
| Transform full modular products | 1,287,588,864 | 1,101,201,408 | 14.48% |
| Including five per live Garner lift | 1,383,329,664 | 1,187,169,393 | 14.18% |
| Transform modular add/subtract | 3,019,898,880 | 2,516,582,400 | 16.67% |
| Logical buffer bytes | 1,675,456,572 | 1,485,134,884 | 11.36% |
| Including every 32-bit twiddle reference | 4,640,120,892 | 4,003,093,540 | 13.73% |

The products count full modular multiplications. Input encoding
still uses a signed word reduction per digit per field. Each live
lift additionally reduces the first two-field pair, assembles
three words and determines the sign. The short products in the
fold, the shift and masking operations, wide addition corrections,
register traffic, constant taps, shared-memory operations, barriers,
launch overhead and status flags require a device comparison.
All three fields now require additions that handle overflow.
The [independent reduced chain](prime_norm_window_reciprocal_sixteenchain.md)
caught all 24 wrapping-add controls and eight omitted-top controls.

## Paired tile and boundary

At \(m=4,152,410\), there are 16,221 groups of up to 256 sites
per half. A separate boundary prepass handles both seams, the
top square and outgoing quotient, writing 23 corrections of
32 bytes each and the top digit. Read those corrections once.
The last live index is \(4m\) and the preceding index is live
as well. Include all 167,575 zero checks. Computing the two
neighboring shifted diagonals uses the original three-coefficient
overlap. The paired main tiles and boundary together need
17,193,597 live triples. Charge 75,619,629 logical tap products including
144 zero products for untrimmed ends. The two shifted blocks
with common input use one raw load.

A group stores 32 words of eight four-bit levels each, one word
for its displacement, and one word packing its predecessor level
and displacement. The unused first predecessor slot holds the
upper endpoint metadata for the boundary prepass. Keep the actual
incoming shift zero at the origin. The two halves together read
4,412,112 bytes plus four at the prepass. Evaluate 8,337,262
thresholds including the midpoint and final endpoint duplicates.
The [kernel](prime_norm_window_reciprocal_sixteen.metal) shares the
previous shifts in a threadgroup array with one barrier.
For shift level \(t\) and displacement \(s\), the integer expression
\(((128t+63)2^{24}+2s+1)2^5\) fits 40 bits. The 16M byte sum is
\[
 3(20\cdot2^{24}+8\cdot8304821)
 +12(17193597+167575)+8\cdot8304821+1472+4412116 .
\]
Even waiving every 18M overlap, parity and boundary read and write
leaves 1,654,236,992 bytes on its three-pass layout. The 16M
schedule saves 10.22% relative to that reduced control.

For 256 lanes distribute 259 coefficients using a second iteration
on three lanes. Reserve 12,720 bytes for raw three-word structs,
4,272 for 267 outer pairs, and 12,432 for two arrays of 259
three-long structs. Use scalar members to avoid vector padding.
Store 272 bytes of thresholds and 2,048 bytes of shifts.
Taps and corrections stay in constant and device memory.
The M4 compiler reports 31,744 bytes out of 32 KiB for the
main tile and 2,032 bytes for the boundary pass. Both 16M
transform directions and the square use the full 32 KiB.

## Calendar sensitivity

Start with the [early-launch model](prime_norm_window_reciprocal_early.md).
Retain the 300 ns sieve premium, 2,219 possible releases, cap of
2,200,000 attempts, 332,192,807 complete squares per attempt,
one base-six 20M replay at 14.8664943 ms per square, and 75 reserve
days. Allow one second once for table and transform setup and
two seconds per candidate for launch and preparation, including
the tap square. Charge the same pauses to CPU service, allowing
the full cap at every release. Charge two seconds at replay too.
These are allowances. Each square price must include the full short
reduction and all multipliers. Debit \(1.25\cdot10^{-33}\) from the
success bound. Apply the increased overhead and debit even to the
18M comparator in the paired scenarios.

At 50,171,470 days the last passing price at 0.1 ns resolution
is 6.5969052 ms for 1,978,052 launches. Adjacent scores are
.500000001051235 and .499999999366219. At 95% assumed yield
the price falls to 6.2670641 ms. These prices correspond to
225.126 and 236.975 GB/s of logical buffer traffic for 16M.
The group selection, ideal trajectory and draw order must be
independent of the recoding table.

| Assumed sustained logical GB/s for both widths | 18M ms | 16M ms | 18M years | 16M years | 16M attempts | Time saved |
|---:|---:|---:|---:|---:|---:|---:|
| 225 | 7.44647 | 6.60060 | 154,619 | 137,437 | 1,978,027 | 11.11% |
| 250 | 6.70183 | 5.94054 | 139,496 | 123,994 | 1,982,832 | 11.11% |
| 320 | 5.23580 | 4.64105 | 109,606 | 97,418 | 1,994,049 | 11.12% |

These scenarios assume equal effective rates for the two complete
squares, including all arithmetic. At 250 GB/s the modeled ratio
is 1.1250×. The 16M gain disappears if it sustains only 88.64%
of the 18M logical rate. A GPU's rated DRAM bandwidth gives no
guarantee on either rate. No change to the working estimate follows
from these scenarios. The next experiment uses the compiled paths
for full-size endpoint checks against GMP and reversed-order timing
replication.

The revised price and layout replay used .83 CPU seconds, .94 wall
and 42,598,400 bytes peak RSS on the M4. It used no GPU or cloud time.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_sixteencost.py
~~~

## Matched implementation and controls

The [paired driver](prime_norm_window_reciprocal_sixteenbench.hpp)
uses the same allocations for both widths. For the same \(u\)
and true input \(x\), let \(Y=Lx\) be the signed 18M row. The
[fixture](prime_norm_window_reciprocal_sixteeninput.hpp) converts it
to the 16M row by choosing \(k\) with \(Y+kN=0\bmod 65536\) and
recoding \(X=(Y+kN)/65536\). Both geometry-specific output checks
start independently at \(Y\), use GMP squaring and the existing
integer reduction, and compare modularly after scaling the 16M
result by 65,536. The test seeds reproduce timing fixtures only.

The [slab replay](prime_norm_window_reciprocal_slabcheck.py)
serializes Metal lanes at their barriers, checking the original,
pruned and matched 18M paths and the new 16M path in each field.
All 786,432 forward entries, 786,432 inverse entries and 645,120
twisted-square outputs agreed with direct sparse sums. The
[16M streamed replay](prime_norm_window_reciprocal_sixteenmetal.py)
used 51 cases with 77,527 signed lifts, 38,789 digits and 1,683
padding checks. The [18M lift](prime_norm_window_reciprocal_crt.py)
passed 4,232 live cases per scale and both sets of padding checks.
All 42,036 original streamed digits also passed.

The [independent GMP controls](prime_norm_window_reciprocal_sixteeninput.cpp)
checked 96 endpoints against ordinary modular powers, both signed
top extremes, and rejected 384 faults. The [paired CPU replay](prime_norm_window_reciprocal_sixteenpair.py)
uses those host fixtures, the actual encoder, modular operations,
scaled CRT, packed threshold table, boundary and tile kernel bodies.
It substitutes direct convolution for the separately tested spectral
transforms. It checked both steps at common exponents 4,644, 10,404,
20,484 and 24,084, both seeds, both widths and factors 1, 3, 6.
All 96 endpoints matched. An earlier temporary harness had an
unused-constant warning and then overflowed its own 64-bit product
when adding an extra modulus before scaling. Widening that product
to 128 bits resolved the mismatch. The retained replay exercises
the kernel's modular arithmetic directly with undefined-behavior
checks. It used 1.74 CPU and 2.11 wall seconds including compilation,
peak RSS 169,246,720 bytes.

The production Metal pipelines compiled at their full thread
counts. Building and running the host with the C++ flags
--sixteen --compile-only used 1.33 CPU and 2.84 wall seconds,
peak RSS 220,889,088 bytes. This returns before allocating the
large buffers or submitting commands. Full-size GPU correctness
and performance remain open.

The [guarded runner](prime_norm_window_reciprocal_chain.py) uses
AC, normal memory pressure and the existing single-worker lock.
The raw checks cover two signed plateaus per width, including
both 16M top endpoints and the 18M parity-dependent center.
The 16M maximum lies below 24,838 radix-squared units. Verify the
entire live output and the zero padding. The reported device
allocation after the lifts excludes the temporary raw array.
The check-only run uses two factor-six squares per width.
The timed run uses two factor-one squares per width with GMP
references followed by eight alternating pairs. Time both command
round trips. Restore the initial row before starting the clock,
then compare every output digit with the checked endpoint after
stopping it. Require lower pooled wall and GPU time overall and in
each half, then replicate a positive result with the opposite
order and a different seed. The log reader accepted four synthetic
sequences and rejected 428 omissions, duplicates, order changes
and invalid durations. An M4 measurement can compare the two paths
on that chip. A T4 projection still requires a separate port and
throughput evidence.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_slabcheck.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_crt.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_sixteenmetal.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_sixteenpair.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --sixteen --check
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --sixteen --save prime_norm_window_reciprocal_sixteen.txt
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --sixteen --replicate --save prime_norm_window_reciprocal_sixteen_repeat.txt
~~~
