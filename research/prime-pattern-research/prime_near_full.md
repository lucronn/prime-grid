# Extending the concurrent sieve to the full unsigned word

## Registered comparison · 2026-12-19

Take the [direct schedule](prime_near_pipeline.md)
with the same \(2^{26}\) raw near-square labels,
random start, sieve history, 75-day reserve,
one-second handoffs and .002002 execution loss.
Use the [existing finite supply bounds](prime_near_supply.md)
through TF64. Extend the shared two-root arithmetic
through \(2^{64}-1\), and the projected rolling
generator through a cutoff of \(2^{64}\).
The candidate family, deterministic proof, replay and
final-list independence hypothesis are fixed.

Use the 2,048 consecutive eligible primes below
each of \(2^{62},2^{63},2^{64}\) in the pilot,
plus a separate crossing panel straddling \(2^{63}\).
Require both reduction kernels and independent
direct modular evaluation to agree on both classes.
Exercise carry-out explicitly and compare with
discarding it. Repeat the old lower-depth controls.
Freeze the higher of the two fastest medians
below \(2^{63},2^{64}\) for the new common root
price, with the same five alternating passes.
Use the upper active counts and 10 ns generation
per odd integer. Include 20 and 50 ns, the low
density and a second probability bound. Compare
the inherited 63-bit price, the new price at 63,
and the new price at 64, with the same launch
and bitmap charges.

Reject a speedup if either arithmetic or supply
fails or a concurrent half-odds deadline fails to
improve at either linear price. Compare the
conditional one-year yield separately since
generation at TF64 alone takes millennia in this
model. Do not run a physical candidate test.

## Result on the direct calendar model

The concurrent 64-bit screen crosses half odds
at **143,425.31–164,813.07 years** on the
price assumptions below. This saves 2,066.29
to 2,405.70 years relative to the old 63-bit
deadline. It is a roughly 1.4% reduction in
modeled calendar time. The CPU pilot measured
modular operations on small sets of sieve
primes. Both sustained sieve generation and
T4 throughput on this family are projections.

### Legal labels and density

Keep \(u\) uniform below \(2^{2040}\), \(i<2^{26}\),
\(d=166094357\), and
\[
   L_i=1+2^{d-1}(7\cdot2^{2045}+3+6(u+i)),\qquad
   N_i=L_i^2-2,\quad H=332192808 .
\]
These are distinct 100-million-digit labels.
There are no strikes at two or three. For each
prime \(p=1,7\bmod8\) the two classes where
\(L_i=\pm\sqrt 2\bmod p\) remove every multiple
of that prime in the scan. The [supply calculation](prime_near_supply.md)
controls the finite interval of starts through
TF64. Its complete-period survival fraction
is between .04680665 and .04685277. The
finite-start mean differs from that prediction
by at most \(3\cdot10^{-18}\) per slot and
the count variance is below 68 million. The full
multiplier band has more than \(.998\cdot2^{2038}\)
distinct survivors at TF64. Take zero previously
identified primes out of this population.

Adopt independent prime flags **on the final list**
at the working probability \(e^\gamma64/H\).
Earlier launches use the [nested-list bound](prime_near_nested.md)
with the same raw positions and uniform selection
without replacement. The schedule charges one
pass, shortages, sampling failures, the 75-day
reserve, one second per launch on each processor,
60 seconds per publication, and .002002 execution
loss. Early tests run to completion even if a
subsequent stage strikes the position. Include
both the successful deterministic primary and
one independent replay. The [near-square proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
costs 332,198,947 squares for each path,
332,200,996 primary linear operations and
332,211,232 for replay. Use .0066899224 T4
seconds per square and zero or .001 seconds
per linear operation, pricing long years at
365.25 days. The prime rate and arithmetic
transfer are hypotheses.

### The last word bit

For an odd prime \(p<R=2^{64}\), reduced
\(a,b\), let \(t=ab,\ k=-tp^{-1}\bmod R\).
Then \((t+kp)/R<2p\). The
[shared kernel](prime_two_roots.h) retains the
carry from adding the two 128-bit products.
If it carries, the truncated high word \(v\)
stands for \(v+R\). Unsigned subtraction
\(v-p\bmod R\) gives exactly the reduced answer.
Without a carry use the ordinary comparison with
\(p\). The same rule for a one-word addition
works when both operands are reduced. For odd
\(x\) compute \((x+p)/2\) by adding the two
shifted halves and one. For even \(x\) shift
directly.

The [pilot](prime_near_pilot.c) computes each
signed difference in the field before multiplying
by the inverse of six. The ordinary division
version of the start reduction fits a double word
since the previous remainder is below \(p\).
The independent verifier builds the start from
bytes then evaluates the original \(L_i^2-2\)
at both indices. In binary powering it reduces
the square before a possible doubling.

### Measured panels

The [timed control](prime_near_full.py) used
seven panels of 2,048 primes and a further
2,048 observations across the signed boundary.
All 32,768 root checks passed, including both
representations of the 2,048-bit starting value.
The crossing panel includes some positions
from the panel below \(2^{63}\). Omitting
the constant one changed all direct checks.
On the uppermost 2,048 primes the deliberately
truncated product at \(a=b=p-1\) failed every
time. The former short-scan caller reproduced
its 1,978,665-prime census and its strike counts
250,549, 75 and zero.

Median microseconds per prime for **both** roots
on one low-priority M4 thread, five alternating
passes per reduction. The check column is one
independent verification pass.

| Depth | Division | Radix | Direct check |
|---:|---:|---:|---:|
| 25 | .63965 | .53320 | 3.19482 |
| 45 | .91992 | .79053 | 3.13428 |
| 55 | 1.39453 | .90186 | 3.51709 |
| 60 | 1.21680 | 1.09961 | 2.97998 |
| 62 | 1.30908 | .91943 | 3.41162 |
| 63 | 1.50781 | .86865 | 3.26074 |
| 64 | 1.20264 | 1.03027 | 3.17480 |

The registered common charge is **1.03027344 µs**
per emitted prime. As in the previous model,
the direct root verifier is a control on the
pilot. The schedule includes full independent
primality replay on a success. Charging a second
pass over every sieve prime would be a separate
price assumption.

### Widened generation and memory

Extend the two [residue streams](prime_near_enumerate.md)
to \(i<2^{61}\) in \(8i+r,\ r=1,7\).
The exclusive cutoff \(2^{64}\) needs either
the index representation or a widened integer.
The base primes through \(2^{32}-1\) fit unsigned
32-bit records. Form \(p^2,6p\), absolute
positions and the next \(o+p\) in at least 64
bits, widening before arithmetic. The last sum
can take 33 bits. At segment size \(2^{20}\),
the largest queue advance is 4,096, so use a
ring of 8,192 queues. Only the stored prime
and in-segment offset occupy eight bytes together.

The old prime count upper gives fewer than
244 million base primes. Allocate at most
\(\lceil244000000/510\rceil+2(8192)+2=494818\)
blocks of 4,096 bytes per stream. With both
paused generators, 32 MiB additional space
per stream and 32 MiB for the three bitmaps
and rank index, this is 4,154,212,352 bytes,
under 4 GiB. T4 arithmetic and proof checkpoints
are separate. The two base generators together
take below 1,000 seconds at the previous assumed
activation and base generation rates.

The ratio of the Euler product upper at \(2^{32}\)
to the lower at \(2^{20}\), after taking its
logarithm and adding the endpoint term, bounds
queued visits by .474186 per processed position.
The 10 ns per odd-integer model needs 20 ns per
processed position. The previous 7.932 ns fixed
components plus .48 queued visits at 25 ns use
19.932 ns. This is a throughput requirement.
Neither the bucket traffic nor a full segmented
generation run was measured. Use the earlier
upper active counts, 50 ns per range or strike
and 1 ms per raw position. The projected TF64
scan lasts 10,551.46 CPU years, overlapped with
the T4 trials.

### Half-odds comparison

| Linear ms | Historical TF63 years | New kernel TF63 years | TF64 years | TF64 primary tests | Early launches |
|---:|---:|---:|---:|---:|---:|
| 0 | 145,491.59 | 145,529.20 | 143,425.31 | 2,036,616 | 149,829 |
| 1 | 167,218.78 | 167,256.39 | 164,813.07 | 2,035,982 | 130,345 |

The [same backward schedule](prime_near_pipeline.py)
passes at 52,386,093 and 60,197,975 days.
The bounds there are .500000001508 and
.500000112646. One day earlier gives .499999886785
and .499999997923. The independent secant bound
on the immediate schedule instead gives 143,443.40
and 164,831.37 years with 257 and 226 additional
tests. Substituting the lower local rate gives
143,501.86 and 164,901.02 years on the backward
schedule. At 20 ns per odd integer generation
the central estimates are 143,519.42 and
164,907.14 years. At 50 ns they are 143,801.72
and 165,189.43 years. These sensitivity calculations
vary individual model inputs.

The annual calculation with \(2^{20}\) raw slots
uses TF49 and ten or eight tests, giving
.000255549727% or .000205719502% conditional
on successful execution. The [faster shallow
measurements](prime_near_pipeline.md) still
give .000259242195% and .000208367187% at TF50.
The absolute .002002 execution allowance exceeds
these probabilities. A full TF64 screen alone
cannot fit in one year.

### Reproduction

~~~sh
scan_dir=$(mktemp -d)
clang -O3 -std=c11 -Wall -Wextra -Werror prime_near_pilot.c -o "$scan_dir/pilot"
nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_full.py "$scan_dir/pilot"
nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_full.py --rate 1.03027344
clang -O3 -std=c11 -Wall -Wextra -Werror quadratic_line_radius_strip_singular_grid_shortscan.c -o "$scan_dir/legacy"
nice -n 19 "$scan_dir/legacy"
~~~

The first run measures the local machine anew.
The fixed-rate replay reproduces the stated
prices. A separate prime-researcher review
checked the carry, queue limits, memory, and
propagation of the new depth through the
calendar calculation.


