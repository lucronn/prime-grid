# Extending the direct sieve beyond a machine word

## Protocol · 2026-12-19

The [TF64 comparison](prime_near_full.md) gives
10,551.46 projected CPU years within a 143,425–164,813
year calendar. Use the idle CPU interval to test one
or two additional bits of sieve coverage, buying
higher modeled odds for later launches. Keep the
same near-square family, uniform start, \(2^{26}\)
positions, nested launches, T4 proof and independent
replay, .002002 execution loss and 75-day reserve.
Use one M4 thread and low-priority tiny tests only.

Try a 66-bit radix for odd sieve primes between
\(2^{64}\) and \(2^{66}\). Retain the high part of
each product by splitting each operand after 64 bits.
For powers of two test left-to-right doubling or
halving after each square against ordinary
multiplication. Test the same two roots of two,
the two translated strike indices, and an independent
direct evaluation on each prime. Keep the old kernel
and timing for all primes under \(2^{64}\).
Compare five alternating passes on the 2,048 largest
active primes below each of \(2^{65},2^{66}\).
Verify all of them independently using Python integer
arithmetic and FLINT primality. Add 1,024 active primes
above each lower endpoint for carry and boundary checks
outside the timing panels. Reuse the original 2,040-bit
start. Include \(p-1\) products, negative differences,
zero and an omitted high-limb control. Freeze the larger
of the two fastest panel medians per prime for **both**
indices for the additional bands. Reject a kernel on one
mismatch. Keep the pilot costs separate from projected
full generation and from proof costs.

Use the earlier one-pass work through TF64. Above
that depth process one residue stream per band at a
time and regenerate the base primes at the beginning
of each pass. Store \(p\) by its index among odd integers.
Check that one additional active queue with the released
TF64 space and full strike state fits under 4 GiB.
Price 20 ns per odd integer in the new bands, with
10 and 50 ns sensitivities if the queue estimate
supports them. Charge range operations, setup and
publication, transferring only the bitmap between
the successive stages.

Keep the earlier depth costs, candidate count bounds
and launch rules through TF64. Extend the supply
calculation to both new depths with explicit rounding
and pricing bounds. Use the backward schedule on
both T4 prices with the same final-list rate law and
nested survivor estimate. Search from well below two
million primaries if needed. Check the previous day,
the alternative secant inequality, a lower rate on
the last list, and a doubled root price. Accept a new
baseline only if both linear prices improve on TF64
under the stated central assumptions and the sieve
actually completes by the last launch. Check the
effect on one-year odds separately. No extrapolation
of this incremental improvement to the prize goal.

## Fixed-rate result

With the frozen pilot prices the 66-bit sieve reaches
a modeled 50% budget in **140,376.19–161,115.76 years**.
The change from TF64 saves about 2.13–2.24% of the
projected calendar. Only the additional root arithmetic
was timed at its target integer width. Every test of an
actual prize-size candidate, sustained sieve rate and
independent replay is a projection.

### Population and charges

Use the [same direct proof and population](prime_near_full.md).
For a uniform integer \(0\le u<2^{2040}\) and \(0\le i<2^{26}\)
set
\[
 L_i=1+2^{166094356}(7\cdot 2^{2045}+3+6(u+i)),
 \qquad N_i=L_i^2-2.
\]
At each stage remove all positions struck through \(2^j\).
The distinct 100-million-digit labels stay on the same
nested lists, with zero prior exclusions. The [supply
bound](prime_near_wide_supply.md) uses a finite interval
of starts, 31 and 32 Bonferroni terms and the census
through \(2^{26}\). The [directed calculation](prime_near_depth.py)
gives the following tighter numerical enclosures.

| Cutoff exponent | Mean survivors, rounded out | Whole-band survivors in units of \(2^{2038}\) | Upper shortage risk for the fixed-depth half-odds count |
|---:|---:|---:|---:|
| 65 | 3,093,622–3,095,057 | .983435–.983892 | .000055074 |
| 66 | 3,046,744–3,048,167 | .968533–.968986 | .000056783 |

Those last probabilities price fixed-depth scans. The
concurrent [schedule](prime_near_pipeline.py) charges its
own actual launches and shortfall term. It assumes
independent final-list prime flags of probability
\(e^\gamma j/332192808\), and uses the [nested-list
bound](prime_near_nested.md) on uniform early selections
without replacement. Complete every launched test even
when a later screen removes it. The primary and independent
signed replay each use 332,198,947 squares at .0066899224
T4 seconds apiece. Charge the 332,200,996 and 332,211,232
respective linear operations at zero or .001 seconds.
Use the original 75-day reserve, one-second handoffs,
sampling error and .002002 absolute execution loss.
One long-run year is 365.25 days.

### Arithmetic and controls

Let \(R=2^{66},\ W=2^{64}\), and \(W<p<R\) be
an active sieve prime. The [new reduction](prime_near_wide.c)
computes \(k=-abp^{-1}\bmod R\) from the low product
and, for \(a=a_0+Wa_1,\ b=b_0+Wb_1\), evaluates
\[
 \lfloor ab/W\rfloor=\lfloor a_0 b_0/W\rfloor+a_1 b+b_1 a_0 .
\]
The high limbs are at most three. The low limbs of
\(ab,kp\) sum to zero modulo \(W\), so the carry is one
exactly when the first is nonzero. Add this carry to the
two high products and shift right twice. The result is
\((ab+kp)/R<2p\) for reduced operands. One subtraction
suffices. The full products can exceed 128 bits, but the
retained high-part sum fits in 69 bits. Horner reduction
of the start uses \(2^{130}\bmod p\) for one radix-scaled
64-bit shift. Ordinary words are reduced since \(W<p\).
Transform both signs of the root by subtracting the
start and \(2^{-166094356}\), then dividing by six modulo
\(p\), with the root itself scaled by \(2^{-166094356}\).

The [verifier](prime_near_wide.py) reconstructed the
multiplier independently and evaluated the defining
congruence at 12,288 indices on 6,144 FLINT-certified
primes. It covered 2,048 just below each upper cutoff
and 1,024 just above each lower cutoff. Both powering
implementations agreed. All 6,144 truncated-product
controls at \(a=b=p-1\) failed and omitting the one in
\(L_i\) spoiled all 12,288 evaluations. There were 3,045
translated bases above half the modulus, forcing a
negative difference for at least one root. The zero
and identity reductions also passed.

Median M4 microseconds per eligible prime for **both**
indices, five passes with alternating order, exclude
the independent verification pass.

| Exponent | Binary | Doubling and halving |
|---:|---:|---:|
| 65 | 1.46289062 | 1.42431641 |
| 66 | 1.39111328 | 1.37597656 |

Freeze 1.42431641 µs for the new bands and the prior
1.03027344 µs through TF64. These are local samples.
Variation in the generation rate and the population of
primes needing longer root computations remains a source
of uncertainty.

### CPU generation, memory and deadlines

Finish the original TF64 schedule before starting the
two additional bands. In each band generate \(8i+1\) and
\(8i+7\) in separate passes, restarting at the band edge.
Use wide arithmetic for \(p^2\), absolute strike positions
and the first in-range strike. The base count through
\(2^{33}-1\) is bounded by 471,318,997 using
\(1.25506x/\log x\). Store each odd prime as \(p\) shifted
right once in a 32-bit field, restoring the odd bit on
read. Store its in-segment offset in a second field.
For \(2^{20}\) positions per segment the largest possible
queue advance is 8,192. With 16,384 queues the
[original allocation rule](prime_near_enumerate.md) needs
956,925 blocks of 4,096 bytes for the active stream.
With 64 MiB for generation, bitmaps and rank selection
the peak after TF64 is **3,986,673,664 bytes**.
The inherited TF64 peak is 4,154,212,352 bytes.
T4 memory and proof checkpoints are separate.

At the earlier activation rates the two fresh base
generators take under 1,900 seconds per band. Allocate
3,600 seconds for setup and 60 for publication. The
log Euler-product ratio plus the endpoint allowance
gives below .505 queued visits per processed position.
At 23 ns per queued visit, \(7.932+.51(23)<20\) ns per
processed position, or 10 ns per odd input. Use 20 ns
per odd input centrally. For each band charge its upper
active count minus the preceding lower count at the
frozen root price, and 50 ns times six scan lengths plus
two operations per emitted prime for ranges and strikes.
The CPU finishes TF64, TF65 and TF66 after 10,551.46,
26,365.50 and 57,677.67 years respectively while the T4
works on the earlier lists.

| Linear ms | TF64 years | TF65 years | TF66 years | TF66 schedule primaries | Launched before TF66 ready |
|---:|---:|---:|---:|---:|---:|
| 0 | 143,425.31 | 141,633.32 | 140,376.19 | 1,993,319 | 819,015 |
| 1 | 164,813.07 | 162,691.96 | 161,115.76 | 1,990,308 | 712,509 |

For the fixed backward launch rule the crossings at
51,272,405 and 58,847,533 days give .500000045461 and
.500000031667. One day earlier the corresponding bounds
are .499999930710 and .499999916916. These are sufficient
budgets for this rule. The launch counts include the
successful deterministic primary.

| Changed assumption | Years at 0 ms | Years at 1 ms |
|---|---:|---:|
| Secant probability bound | 140,637.91 | 161,343.55 |
| Lower final-list density | 140,414.46 | 161,159.76 |
| 10 ns generation | 140,194.15 | 160,933.79 |
| 50 ns generation | 140,922.44 | 161,661.93 |
| Twice the new root cost | 140,951.89 | 161,691.36 |

No new stage is available inside a year. The
[shallow TF50 model](prime_near_pipeline.md) still gives
.000259242195% or .000208367187% conditional on successful
execution, below the absolute loss allowance.

### Reproduction

~~~sh
wide_dir=$(mktemp -d)
clang -O3 -std=c11 -Wall -Wextra -Werror prime_near_wide.c -o "$wide_dir/pilot"
nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_wide.py "$wide_dir/pilot"
nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_wide.py --rate 1.42431641
nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_full.py --rate 1.03027344
~~~

The pilot and pricing were initially run separately.
The first pricing call stopped on mixed Decimal and
float types in the queue endpoint term. The corrected
Decimal replay, preceding-depth replay, pilot, initial
failure and build together used 1.00 M4 CPU second,
1.26 wall seconds and 55,164,928 bytes peak RSS.
The two new bands use no physical GPU or cloud time.
