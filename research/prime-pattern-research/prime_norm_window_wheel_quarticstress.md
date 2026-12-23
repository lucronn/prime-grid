# Testing a high multiplier and separating the endpoint gains

## Protocol · December 20, 2026

The [eight-step pilot](prime_norm_window_wheel_quarticouter.md)
bundled three endpoint changes. Its trace arithmetic also reaches
past signed 64 bits on some rows. Test
\(a=83050879,\ X=2^a,\ N=X^4-X^3+239X^2+1\). The exponent
is odd and the multiplier lies near the limit of the
six-bit recoding panel. Independently check its position,
TF17 survival, field roots and reconstruction bounds.

Use a new stream from mt19937_64 seed 20261220492. Draw
6,291,456 thresholds and then the balanced digits as before.
Place \(-2^{46},-2^{46},2^{46},2^{46}\) at the first digit of
the four blocks, set their thresholds to zero and disable
incoming unit carries at those sites. Force a positive top carry
by setting the last threshold to zero and the last input digit
to half its radix less one. Demand recoded digits with signs
\(++--\) and common magnitude \(127\cdot 2^{46}\) at the
chosen positions. The signed trace there must exceed
\(2^{63}-1\). Start with scale six to force a large correction,
then use 1, 3, 1, 1, 6, 1, 1.

Check the first square with a distinct radix-two CPU replay
and all three full endpoint hashes at steps 1, 2 and 8 with
the GMP oracle. Check both widths, both parities and the carry
fold separately. This deliberately adversarial input requires
an exact comparison. The random threshold bound is a separate
conditional calculation.

For the hardware test keep the existing five-arm Latin order,
paired visits and clocks. Use negative, cyclic, tiled full
Horner, trace and joint. Tiled full Horner shares adjacent
packing, the new phase correction, aligned vector transfers
and the tile with trace. It evaluates all four roots and the
ordinary inverse matrix. Neither of these two arms fuses the
outer transforms. Compare trace against tiled full Horner to
isolate the trace calculation, and compare tiled full Horner
against shifted cyclic to estimate the layout contribution.
The primary comparison is joint against cyclic. Require the
direction to agree in the pooled comparison, paired median,
both halves and both lead orders to retain a gain. Check all
final digits and trits. Use the frozen schedules from the
eight-step study with measured costs and no retuning.

## Extension to the nine-release panel

The [new schedule](prime_norm_window_wheel_quarticmargin.md)
uses 317 multipliers and 53 bins through \(a=83,265,289\).
This limits the primary digits to 52 and 53 bits. Test every
capped upper endpoint for both exponent parities, both twist
signs and both field widths. Compare the load to the exact
integer capacity and test the coefficient and carry formulas
with both even and odd multipliers.

Before collecting full-size host results, select the even
row \(v=-238,t=1,a=83,056,058\) near its range limit and the
upper corner \(v=193,t=1,a=83,265,289\). Check TF18 by direct
substitution. Replay the scale-six square of a fresh dense input
on these rows. Require all four host arithmetic paths to match
the signed carry implementation on every digit and trit. Check
the original unrecoded integer and answer by GMP independently.
Reprice the frozen nine releases using each recorded joint mean.
Keep the measured clocks distinct. Comparing rates on different
assignments cannot isolate a small parity surcharge.

## Result

The [T4 report](<../experiments/short-transform-332268407/race/cuda-quartic-96/59931524f8f849109b1f217f2b78e367/report.json>)
has SHA-256 ee40a70e47da13de06bc2f8c22e16e443400d6ba8d7f1eaeeb421f729aa1b34e.
All 15 hashes at steps one, two and eight matched the independent
[GMP computation](prime_norm_window_wheel_quarticdeviceref.cpp).
All 50 timed and five diagnostic outputs matched the checked
negative final digits and trit. A second calculation from the
receipt reproduced the timings, lead groups and hashes.
The input reset at every visit, so there were eight distinct
steps and 400 timed squares.

| Path | Mean ms | Sampled SM MHz | Saving vs shifted cyclic |
| --- | ---: | ---: | ---: |
| Negative | 23.731678 | 1134.75 | −4.41% |
| Shifted cyclic | 22.728844 | 1200.75 | 0 |
| Tiled full Horner | 13.868256 | 1178.25 | 38.9839% |
| Tiled trace | 13.865322 | 1180.50 | 38.9968% |
| Tiled trace and outer fusion | **13.288148** | 1215.75 | **41.5362%** |

The joint path won 10/10. The median saving was 41.4880%,
the halves 41.6478% and 41.4243%, and lead groups 41.4559%
and 41.6163%. Removing the initial low-clock visit gives 41.4614%.
The joint path also won 10/10 versus trace alone by 4.1627%.
Memory ran at 5,000 MHz.

The [full-Horner control](prime_norm_window_wheel_quartictrace.cuh)
won 10/10 against shifted cyclic. The changes to layout and
shared data access account for 8.861 of the 9.441 ms joint
saving on this row. They include the different correction
for adjacent placement. The separate stage timings give
11.722076 ms for shifted projection and interpolation,
2.840748 ms for full Horner and 2.841556 ms for trace.
The two tiled implementations use 78 registers for projection
and 76 versus 80 for interpolation, both at 12 KiB of shared
memory. The lift used 48 registers. All queried kernels reported
zero local bytes.

Trace reduces endpoint products from 36 to 27 per field
and scalar. Its paired elapsed saving against full Horner
was .02115%, with six wins, .02105% median and halves
−.00196% and .04424%. **Reject a separate trace speed claim.**
The current fused winner uses trace. A future fused full-Horner
control can establish whether we can remove the row-specific
trace arithmetic while keeping its speed. No extrapolation from
the isolated arithmetic count enters the prices.

### Exact stress checks

The 100,003,223-digit candidate is inside the first screening
bin. All 23,000 primes through \(2^{18}\) failed to divide
it by direct substitution. Four distinct roots per prime,
their powers and interpolation matrices were verified by the
[field builder](prime_norm_window_wheel_quarticdevice.py).
The two six-bit Bernstein loads are .9999293791 and
.9999293724 of capacity. These are model bounds for independent
thresholds. The forced test used direct GMP comparisons.

The four recoded digits forced the trace
\(1198\cdot127\cdot2^{46}=10,706,322,951,654,866,944\).
The scaled correction at the first digit of block two was
51,368,901,774,718,350,630. Both exceed the signed 64-bit
limit. For \(B=2^{53}\) and the whole panel, split the trace
into the first three terms and the final term whenever the
sum of absolute coefficients exceeds 1,023. Their magnitudes
are bounded by \(484B\) and \(718B\). Reduce each before
adding in the field. The two inverse row corrections are
\(2v\) and \(3t\) times the last weighted value. The former
uses a Montgomery constant for most multipliers.

In the [carry implementation](prime_norm_window_wheel_quarticdevicecarry.cuh)
each unscaled body term is bounded by \(479B<2^{62}\).
For large multipliers, write it as \(r+2^w h\) before
multiplication by twice the top digit. The bound
\(|h|\le958\) allows the scaled quotient to move into the
middle word. The \(X^6\) coefficients have magnitude at most
57,359 over the full panel, attained at \(v=-239\).
Normalize the outgoing high carry at width 53 before multiplying
by the signed multiplier. The two resulting contributions fit
signed 64 bits and the second digit again leaves at most a trit.

A diagonal from raw block \(k\) at index \(i\) survives modulo
two exactly when \(i\) and \(\lceil ia/n\rceil+ka\) are even.
The odd exponent alternates the two raw block parities at the
relevant sites. Reduction of the eight parity bits depends on
the parity of \(v\). Six full schedules spanning every class of
\(a\bmod 6\) gave 37,748,736 correct width, parity and correction
comparisons. Using odd-only parity changed 3,538,717 bits in
the controls. The independent reduced-size carry tests checked
4,915,200 digits and 24 extreme folds. The trace tests verified
15,328 sign patterns and 319,488 comparisons in 13 cases under
signed-overflow checking.

### Full-size coverage

[The panel replay](prime_norm_window_wheel_quarticpanel.py)
counts 63,303,611 raw positions through bin 53. It checks all
1,268 combinations of multiplier, exponent parity and twist sign
at their upper endpoints. The maximum six-bit load was
.9999999726475331 at \(v=-220,t=-1,a=83,159,691\) for the
negative pair. The deterministic wider maximum was
.03534838956. The primary block lengths give widths 52 and
53 throughout the nine releases. The longer odd-only queue
extends beyond this width range, so its costing is a transfer
assumption.

Both additional full-size squares passed with a fresh stream
from seed \(20261220493+a\), positive top for \(v=193\) and
negative for \(v=-238\). Neither input forces extreme block
starts. Each passed direct TF18 screening before the square.
For each candidate the four radix-two CPU paths agreed on
all 6,291,456 digits and the final trit. The [warp replay](prime_norm_window_wheel_quarticpanel.hpp)
used explicit neighbors and matched the independent 128-bit
carry on every output. GMP independently verified
\(6D^2-X^2Y=0\bmod N\) from the original input and output.
These two rows have host checks only. Native T4 measurements
cover three odd multipliers.

## Transfer to projected discovery costs

On the stress row the previous 11-release cyclic control takes
526,412.42 / 526,419.11 modeled years at .8 / 1 ns.
The same schedule with joint takes 428,702.84 / 513,225.98.
The revised 11 releases with joint take 311,739.16 / 311,745.86,
a 40.78% combined saving. One stress primary projects to 51.09
days, down from 87.39, plus 108.90 days for the independent
wider proof when needed. These prices include the measured
2.762183 s setup and 318 builds at 20.407 s.

Holding the [nine-release schedule](prime_norm_window_wheel_quarticmargin.md)
and its conditional .500081889 model fixed gives the following
sensitivity. Each line applies one measured mean to every row.
The model charges all 218,911,112 raw positions and 634 signed
builds. It includes 2,204,178 slots, 733,270,740,295,798 primary
squares, an independent wider proof and the 75-day reserve.

| T4 input | Odd only, .8 ns years | Both parities, 1.6 ns years | GPU work years | Additional years for a build per slot |
| --- | ---: | ---: | ---: | ---: |
| \(v=-7\) | 310,534.91 | 307,638.79 | 307,569.73 | 1.35 |
| \(v=1\) | 319,694.03 | 316,712.47 | 316,643.41 | 1.37 |
| \(v=239\) | 311,739.16 | 308,831.81 | 308,762.71 | 1.42 |

These are three scenarios, with 284,103.97 concurrent M4 years
per scenario. The last column additionally prices compiling for
each exponent, as required by the current specialization. The
stress mean exceeds the pilot by 51.34 microseconds, inside the
124.64 microsecond margin. The confirmation mean exceeds it by
390.50 microseconds. The clocks span more than the margin, so
the data cannot establish a sub-percent benefit from adding
even multipliers. The 39–41% benefit of the revised 11 releases
and joint implementation versus each matched cyclic control
survives across the three GPU inputs. Long-run clocks, reliability,
prime density and an actual complete proof remain open.

## Replay and resources

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quarticdevice.py --host --stress --reference
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quartict4.py --stress --verify 59931524f8f849109b1f217f2b78e367
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticdevicecost.py --stress 59931524f8f849109b1f217f2b78e367
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticpanel.py --host
~~~

CUDA 13.0.88 compiled the stress trial in 20.407 s and ran
it in 16.925 s including 4.325 s of checks. Through release
the assignment took 49.373 s with 16 meter checks at or below
1.32 CU/h. Estimated use was .018103 CU, with zero paid balance
throughout. The release receipt and fresh query showed zero
assignments and zero CU/h. Including the failed poll and the
successful 16-step confirmation, the three allocations used
an estimated .064649 CU. The controller's timeout recovery
rechecks the original worker on the same assignment.

The local stress reference, host replay, and supervisor took
7.81, 5.04 and 6.55 CPU seconds. The panel and two further
full-size squares took 15.48 CPU and 16.26 wall seconds,
peak RSS 781,221,888 bytes. The final Clang PTX compilation
used 1.66 CPU seconds. Auxiliary verification was partially
timed. The Mac runs used low priority on battery.
