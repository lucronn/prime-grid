# Independent reconstruction of the wider native queue

## Protocol · December 20, 2026

Freeze the [native six-bit result](prime_norm_window_wheel_quarticdense.md)
at the ten cumulative bin ends 2, 5, 12, 28, 44,
60, 76, 92, 108 and 124. Rebuild the coefficient
bounds from individual powers of the block variable
and invert the height formula directly. Use the same
certified split moduli. Independent confirmation
requires agreement on raw supply and every one of
the 256 TF17 counts from the first census.

Use the [shortest even period](prime_norm_window_wheel_quarticbatch.md)
and the 16-lane filter, switching to an exact recurrence
below the certified gate. Clip at the per-multiplier
endpoint. Require exact scalar matches on every 257th
filtered period. Continue through TF18 to measure the
survival of each TF17 prefix and reprice the fixed queue
with this single level observed. Flag a prefix falling
below .90 times the nominal \(17/18\). This is a
sieve check with no target prime labels.

Use two small positive controls with full-order base
two above TF17 and eight distinct random primes in
each of the 56-, 57- and 58-bit bands, seed 20261220375.
Alternate split and contiguous passes three times
per high prime. Require ordered strike lists to match
a scalar implementation and independently check the
clipped totals on the small controls. Include constructed
high-prime strikes beyond the old range on all lanes
and both signs. Compare each batch median against
10 microseconds plus .8 ns per exponent. Reprice the
frozen queue with the measured 57-bit median and
worst aggregate phase times plus the full extra setup
allowance. Report all overruns. A sample clock cannot
validate the unmeasured GPU path or all deeper primes.

## Result

All 256 TF17 bins and all 109,970,845 raw positions
matched. Of 9,605,893 TF17 positions through the last
release, 9,075,478 survived TF18. The ten cumulative
survival ratios divided by \(17/18\) ranged from
.99994817 to 1.00047944. Conditioning on this single
extra level raises the projected fixed-queue score
from .5000000150 to .5000010050. The remaining
39 levels of survival and the prime rate are assumptions.

### Widths and census

The [second implementation](prime_norm_window_wheel_quarticrecheck.py)
starts at the constant one, divides by the block
variable twice in the quartic quotient ring and
multiplies forward seven times to obtain all four
native sequences. It evaluates both inner carries
on every sign vertex. At a maximum Bernstein
coefficient \(W\) and field product \(Q\), let
\(B=\lceil Q/W\rceil-1\). The largest \(2a\)
allowed by the envelope before restricting to
even arguments is
\[
 d n + \left\lfloor B/2^{d-1}\right\rfloor - n,
 \qquad d=1+\lfloor\log_2\lfloor B/n\rfloor\rfloor.
\]
The replay used integer bit lengths and 60-decimal
precision, checked both sides of each boundary and
required a gap larger than \(10^{-35}\) in the load
ratio. This checks the earlier exact-rational search
using the same field inputs. The nonempty rows are
exactly the eligible \(|v|\le239\).

The [second sieve](prime_norm_window_wheel_quarticbatch.c)
uses \(2\operatorname{ord}_p(4)\), with the
[16-lane gate](prime_norm_window_wheel_quarticstrip.c)
above \(256\cdot239\). The small-prime branch now
uses a widened square and reduces the low two bits
before forming the inverse correction. Both avoid
signed overflow on the extended range. The larger
decoding reserves nine bits for the signed multiplier
index. Only exact hits below the certified row cap
count. The default narrow build keeps its original
seven-bit format.

The run examined 1,941,786,170 period sites with
129,234 padded positions. All 66 sampled scalar
replays matched the complete ordered hit sequences.
Contacts through TF17 totaled 205,444,849. The two
subsequent halves generated 3,162,929 and 3,080,903
contacts before overlap. Over the entire panel
15,110,340 of 15,993,105 survived TF18.

### Physical phase timings

Primes 131,213 and 131,221 produced 636 and 501
strikes on the ten-release interval. Row clipping
left 507 and 420. Both matched direct powers over
the full period. All 32 constructed lane-sign cases
with \(|v|>63\) matched direct polynomial evaluation,
the smallest control prime being 4,503,055,038,939,137.
The 24 random high primes had no natural hits. Each
was timed three times on one Apple M4 thread.

| Prime bits | Scalar median ns | Contiguous median ns | Split median ns | Worst split ns | Largest batch median / budget |
|---|---:|---:|---:|---:|---:|
| 56 | 2.487 | .557 | .585 | .776 | .625 |
| 57 | 2.496 | .532 | .591 | .782 | .625 |
| 58 | 2.514 | .569 | .595 | .784 | .633 |

Times per exponent use process CPU time for the
paired scans. Of 720 high-prime batch observations
none exceeded the stated budget. The largest ratio
was .833. Primorial generation and production bitmap
writes on natural high hits remain unmeasured.
With a further 10 microseconds per prime per release,
the 57-bit median and maximum split times price
the frozen queue at 133,506 and 133,692 years. The
scalar median would take 174,995 years. Retain
**133,710 modeled years** at .8 ns with the full
[previous costs and replay](prime_norm_window_wheel_quarticdense.md).
At these prices the initial delay is 1,991 years
even though most later screening overlaps the GPU.
The next question is whether a shallow first
release can cover deeper setup while paying for
its lower prime rate and additional shortage risk.

## Reproduction

Rebuild the six-panel histogram with the preceding
study if its temporary file is absent. Then run

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -Wall -Wextra -Werror -O3 -DDENSE_PANEL prime_norm_window_wheel_quarticbatch.c -o /tmp/prime_norm_window_wheel_quarticrecheck
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -Wall -Wextra -Werror -O3 -DDENSE_PANEL prime_norm_window_wheel_quarticstrip.c -o /tmp/prime_norm_window_wheel_quarticrecheck-block
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -O3 -Wall -Wextra -Werror -fsyntax-only prime_norm_window_wheel_quartic{strip,batch,orbit,codes}.c
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticrecheck.py
~~~

The two builds, narrow-profile checks and replay
used 3.80 CPU and 3.94 wall seconds, peak RSS
69,206,016 bytes. No GPU, cloud or full-size
primality tests.
