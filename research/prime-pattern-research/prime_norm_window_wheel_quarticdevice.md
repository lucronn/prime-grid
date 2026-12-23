# T4 comparison of complete two-field quartic squares

## Protocol · December 20, 2026

Test the first [full-size CPU row](prime_norm_window_wheel_quarticfull.md)
\(X=2^{83048220}, N=X^4-X^3+X^2+1\). It survived the primes
through \(2^{17}\) and has at least 100,000,021 decimal digits.
Use the same two field pairs, scaled by a single Montgomery word
per scalar. Compare a negative wrap with the shifted positive
wrap. Use a common \(512\times512\) binary Fourier layout with
ordinary length-512 roots, an explicit phase between the dimensions,
and three residue classes modulo three. Include all eight transforms
in both directions, projection, interpolation, the randomized
representation, reconstruction, top digit and both carries.

Freeze the initial generator at 20261220488, fill the six-bit
thresholds before the balanced input, set the final threshold to
zero and last input to the positive limit less one. Use scales
1, 3, 3, 1. Independently generate the modular answers using GMP
on the original integer before requesting a T4. Compare all
6,291,456 signed digits and the final trit after steps one, two
and four against those saved hashes for both methods. Require the
two methods to match at every tested endpoint. A rejected device
answer invalidates its speed measurement.

Use 12 paired timed visits per arm of four dependent steps,
resetting both to the common input before each visit. Use forward,
reverse, reverse, forward lead order in each block of four.
Time with CUDA events. Log clock observations and report setup,
warm-up and data checks separately. Retain a device advantage only
if both the total and paired median improve, with consistent
direction in both halves and both lead orders. A second independent
row and sustained runs are required before any change in modeled
discovery cost. Price the full arithmetic against the earlier
conditional workload model even if both designs miss the budget.
Use one bounded supervised assignment with automatic release if
available. No candidate power search.

### Matched fusion control before hardware testing

Add a third arm on the **identical negative fields**. Each block
keeps three rows of 512 Gaussian pairs in registers, runs the last
forward stage on each row, squares the three-component vector at
each frequency and runs the first inverse stage before writing.
This saves four transfers of a combined 96 MiB per square, or
384 MiB. The ideal 320 GB/s transfer time of that volume is
1.258 ms. Extra live registers, lower occupancy and spills can
erase the advantage. Require the same three GMP checks. To balance
the third arm, use all six permutations in order in the first six
visits, then the same permutations in reverse order in the final
six visits, superseding the two-arm ordering above. Apply the
same retention criteria to each comparison.

### Schedule protocol after timing the first T4

The positive square averaged 22.653 ms. The provisional 5.444 ms
budget for two fields is too low for this implementation. Reprice
the [12-release schedule](prime_norm_window_wheel_quarticreserve.md)
at all three observed prices with one T4 and concurrent M4 screening.
Charge the entire common device setup once per candidate, the
measured build once per signed row, previous fixed and handoff
costs and an independent base-six proof using the negative price
times the 108-to-96 direct-radix ratio. Test both .8 and 1 ns CPU
phase prices. Also drop the slow initial visit and price the two
timing halves separately.

The higher price allows more of the sieve to overlap with the
GPU. Before looking at deeper schedules, freeze the earlier
TF52 and TF56 openings, followed by TF58 through TF61. Allow
a single intermediate run of depth 57 through one less than the
main depth over 4, 8, 12, 16, 24, 32, 48, 64 or 96 bins.
Use .88, .90, .92, .94 and .96 utilization and width caps
12, 16, 20, 24 or 32. Minimize elapsed time at 1 ns for the
positive price. Retain a modeled gain if the plan saves at
least 1% against the same positive 12-release price at both
CPU rates and passes both probability calculations. Use
the [paired sieve replay](prime_norm_window_wheel_quarticrampcheck.py)
on the selected schedule with eight fresh primes per depth,
three trials each, seed 20261220489. Reconstruct the TF17 and
TF18 counts and check both the rational and exponential shortage
bounds. Report timing overruns and reprice with the largest
observed costs. Hold the implied prime and sieve probabilities
conditional throughout.

## Device result

The shifted cyclic configuration averaged **22.653017 ms per
square** and won all 12 matched visits over the negative control.
It saved 4.0943% overall (1.0427×) and 3.7274% at the median.
The first half saved 4.4813% and the second 3.7032%. By lead
order the savings were 3.7159% and 4.4687%. Dropping the first
visit, when the negative control started at 585 MHz, leaves
3.7034%. The negative and positive configurations change both
the field pair and packing, and use the same seven-product cubic
center. This GPU comparison has its own baseline.

Combining the second row transform, square and first inverse
transform on the **same negative fields** lost all 12 visits
and took 5.8567% longer overall. The fused kernel used 182
registers per thread, versus 80 for one row, 50 for the
negative center and 76 for positive. Each row and fused block
used 8,192 shared bytes. At 65,536 registers per SM, 64 threads
per block and up to 64 KiB shared, registers alone limit fused
blocks to five, while the shared allocation caps the separate
rows at eight. The result rules out this fusion on the tested
configuration. Register pressure is a plausible explanation.

| Visit | Order | Negative ms | Positive ms | Fused ms |
| ---: | :---: | ---: | ---: | ---: |
| 1 | NPF | 24.992624 | 22.959105 | 26.183855 |
| 2 | NFP | 23.471992 | 22.643711 | 24.840288 |
| 3 | PNF | 23.490904 | 22.611176 | 24.875153 |
| 4 | PFN | 23.501776 | 22.615185 | 24.889145 |
| 5 | FNP | 23.487432 | 22.620895 | 24.901119 |
| 6 | FPN | 23.525824 | 22.635984 | 24.879185 |
| 7 | FPN | 23.479809 | 22.618113 | 24.912895 |
| 8 | FNP | 23.502319 | 22.628887 | 24.900616 |
| 9 | PFN | 23.479897 | 22.611456 | 24.930344 |
| 10 | PNF | 23.494240 | 22.642120 | 24.920328 |
| 11 | NFP | 23.511951 | 22.632959 | 24.889343 |
| 12 | NPF | 23.502377 | 22.616615 | 24.919041 |
| **Mean** | | **23.620095** | **22.653017** | **25.003443** |

Each number averages four connected squares, starting from the
same original input each visit. N, P and F denote the table
columns. Each arm ran 48 timed squares, plus four for the
initial checks. SM clocks averaged 1,265, 1,295.6 and 1,343.1
MHz from the before/after samples. Memory ran at 5,000 MHz.
The event clock includes recoding, field work and the complete
dependent carry on the default CUDA stream. Input reset, comparison,
setup and copying verification data are outside the events.
The experiment measures short, repeated four-step trajectories
on a single T4. Sustained clocks, longer trajectories and other
signed rows still require independent measurement.

### Arithmetic and checks

For each field and root let \(R=2^{18}\), \(n=6R\) and
\(\rho^R=i,\ \omega=\rho^4\) with \(\rho\bar\rho=1\).
The [implementation](prime_norm_window_wheel_quarticdevice.cu)
uses the [signed packing](prime_norm_window_wheel_quarticnegpack.md).
For \(c=j\bmod3,\ d=j\bmod R\), the packed index is
\(j=d+R((c-d)\bmod3)\), since \(R=1\bmod3\).
Negative packing multiplies the two signed halves by
\(i^{\lfloor j/R\rfloor}\rho^d\). Positive packing pairs
\(2j\) with \(2j+3\bmod n\), so the correction at frequency
\(k\) uses \((1+\omega^{3k})/4\). Both correct the
unnormalized inverse by \(1/(3Rx^2)\) in the output weights.

For \(d=x_0+512y,\ k=u+512v_0\), reducing the product
\(dk\) modulo \(R\) separates a transform from \(y\) to \(u\),
a multiplication by \(\omega^{x_0u}\), and a transform from
\(x_0\) to \(v_0\). The [radix-eight kernel](prime_norm_window_wheel_quarticdevicefft.cuh)
performs each length-512 transform in three stages. The
[carry kernels](prime_norm_window_wheel_quarticdevicecarry.cuh)
use diagonal parity and the pair of field residues to recover
each signed coefficient, split into three consecutive radix
pieces. Warp shuffles handle adjacent pieces. A second launch
joins warp boundaries, and a final fold corrects the top
coefficient, with a separate path for a spill spanning a
complete group. The implementation specializes this formula
to \(t=-1,v=1,a=83048220\).

The [GMP oracle](prime_norm_window_wheel_quarticdeviceref.cpp)
starts from the ordinary balanced integer. For scale \(s\)
and current value \(D\), reduce \(z=sD^2\) by rounded multiples
of \(N\). Taking \(b=z\bmod X^2\), compute
\[
 Y=(z-bN)/X^2=\lfloor z/X^2\rfloor-b(X^2-X+1).
\]
Reduce again, unpack and check exact repacking. All four answers
had zero top trit. This operation uses neither the GPU tables
nor the two-field reconstruction. The initial input recodes to
top trit one. The physical modulus has **100,000,022 digits**,
since \(\log_{10} X^4=100000021.2260054\ldots\) and
\(1-1/X<N/X^4<1\). Independent substitution found no divisor
among all 12,251 primes through 131,072.

The nine hashes from the initial three trajectories matched
GMP at steps 1, 2 and 4, covering the entire balanced digit
array and final trit. Each of the 36 timed visits checked the
full fourth output against the first negative trajectory.
Two independent CPU row transforms with scalar radix two and
the shared GPU indexing matched GMP at step one. Separately,
a host replay of the 64-lane row routine made 23,040 exact
comparisons. The carry simulation agreed on 8,388,608 digits
and checked physical parity and widths at 6,291,456 sites.
These fixture checks leave production lift reliability open.
The fixed six-bit thresholds use one byte each and force the
last threshold. A general failure bound needs the independent
threshold assumptions in the [range analysis](prime_norm_window_wheel_quarticmix.md).

### Traffic limit

One intermediate array spanning the two fields is 96 MiB.
Four row passes, two transposes and a center read and write
14 such volumes. Packing writes one, interpolation reads one,
and entry/exit tables and residue write/read add four more.
Reading recoded data once per field adds another volume.
With 102 MiB for input recoding and 48 MiB for the final digits,
this counts 2,166 MiB of distinct large-array accesses across
kernel boundaries, or 1,782 MiB with center fusion. At 320 GB/s
the corresponding streaming prices are 7.098 and 5.839 ms.
This calculation excludes small tables, parity and repeated
loads and assumes no cross-kernel cache reuse. It describes
logical traffic. The benchmark collected no DRAM counters.

As a sensitivity, allow 4 MiB of read reuse and 4 MiB of write
reuse per large kernel. Count 20 launches on the ordinary
paths, 16 after fusion. Add 16 MiB of distinct middle weights,
16 MiB of negative or 4 MiB of cyclic phases and at least 24 MiB
of parity inputs. The corresponding optimistic streaming times
are 6.757, 6.717 and 5.603 ms respectively. Each exceeds the
old 5.444 ms assumption even before considering arithmetic.
The next device comparison should keep the positive path and
merge each outer row pass with its adjacent transpose. It can
remove the same four volumes with eight live pairs per thread
in place of the fused center's 24.

## Cost at comparable modeled odds

The positive path measured **4.161 times the provisional cost
per square**. Extrapolating to \(4a-1\) steps at this single
modulus gives 87.10 T4-days for one primary, before any proof.
The negative path would take 90.82 days and the fused path
96.13 days. Earlier projections from the assumed 5.444 ms
price are too optimistic for the present kernels.

The [replay](prime_norm_window_wheel_quarticdevicecost.py)
uses one T4 and one concurrently screening M4 thread. Each
entry charges every scheduled attempt, all preparation and
one independent proof. The last column is primary GPU work
only. Times in years are conditional extrapolations.

| Configuration | Slots | .8 ns elapsed | 1 ns elapsed | T4 work |
| --- | ---: | ---: | ---: | ---: |
| 12 releases, negative | 2,267,204 | 565,446.33 | 565,453.02 | 565,377.30 |
| 12 releases, positive | 2,267,204 | 542,298.07 | 542,304.76 | 542,229.04 |
| 12 releases, fused | 2,267,204 | 598,558.52 | 598,565.21 | 598,489.49 |
| 11 releases, positive | 2,193,248 | 524,656.39 | 524,663.08 | 524,587.37 |

The measured speed motivates deeper filtering. Of 2,350
configurations, the best maximum depths 58, 59, 60 and 61
gave 540,593, 532,001, 524,663 and 527,050 years respectively
at 1 ns. The selected depth-60 schedule uses .92 utilization
and a 16-bin cap. Each bin contains 4,096 exponent offsets.
The streams at 52, 56 and 59 bits stop at cumulative bins
2, 6 and 14. Depth 60 uses bins ending at 26, 39, 53, 68,
84, 99, 113 and 124. Slot counts are 50,385, 93,278, 173,321,
248,551, 258,571, 268,107, 275,748, 281,865, 246,333, 214,503
and 82,586. The risk bound charges the last depth-60 prefix
quota of 1,952,382.

Relative to the same positive arithmetic, this eliminates
73,956 primary slots and 24,576,366,964,524 square charges,
saving 3.253% of elapsed time. At the two prices the M4 sieve
grows from 103,402–123,719 years to 417,079–501,603 years.
The T4 and M4 timelines overlap except for 68.32 or 75.01
years of wait. **The combined comparison against the measured
negative implementation on the earlier schedule is 7.214%
saved (1.078×)**. The [forward and reverse schedules](prime_norm_window_wheel_quarticramp.py)
agreed within \(10^{-24}\) years using the same decimal inputs.
Removing the low-clock first round gives a 6.836% saving.
The two timing halves give 7.588% and 6.835% respectively.
These sensitivities use the frozen plans.

### Supply and uncertainty

The [census](prime_norm_window_wheel_quarticdense.md) covers
109,970,845 raw positions in 159 multiplier rows. Of 15,993,105
TF17 survivors, 9,605,893 fall in the selected prefixes.
A second implementation reproduced all 256 TF17 bins and counted
9,075,478 survivors through TF18 in those prefixes. Per-stream
cumulative survival divided by \(17/18\) ranged from .99994817
to 1.00076339. The two small controls clipped 636 and 501 raw
hits to 507 and 420.

Use the [original conditional model](prime_norm_window_wheel_quarticramp.md)
with per-slot prime chance at least \(ke^\gamma/(4a+1)\)
given prior failures, prefix mean at least \(.9(17/k)\)
times the TF17 count, variance at most 100 times that mean,
execution debit .002002 and the earlier carry debit. The
12-release score is .500000079714. For the revised plan, the
exponential shortage debit is .000582232962 and the resulting
score .500000134486. One fewer slot falls below .50 under this
bound. The independently implemented rational calculation gives
.500001318597 from TF17 and .500003472884 using TF18.
The two calculations independently check the model arithmetic.
The assumed prime rate and the remaining levels of survival
lack direct measurements.

Changing the prime-rate multiplier to .99 reduces the revised
score to .496517. Changing the survival multiplier to .88 or
doubling variance individually gives .499805 and .499431.
All 264 fresh phase observations met the 10-microsecond plus
.8-ns-per-offset price, as did the repeat on the same primes.
The largest budget fractions were .8115 and .9529. Using each
release's sample maximum and the full extra setup gives
524,662.30 years. Sample timings leave actual prime generation,
high-bit strike density and sustained throughput unverified.

The model retains the original 75 reserve days, TF17 and raw
input charges and 1.080 seconds per attempted handoff including
signed corrections. Add the full observed 1.781118 s of setup
per candidate and 318 copies of the measured compilation time.
For the [independent base-six proof](prime_norm_window_wheel_quarticrows.md)
charge the largest exponent and the negative mean times
\(108\cdot22/(96\cdot21)=33/28\), giving 108.38 days.
This accounts for the proposed deterministic wider replay as a
projection. The GPU implementation specializes one row. No
full Euler power, independent primality certificate, new prime
label or EFF claim was produced.

## Reproduction and resource use

[Archived report](<../experiments/short-transform-332268407/race/cuda-quartic-96/b04fa00cec4d471e80f38c2d88d92fb9/report.json>)
with SHA-256
974973be30b463ea7c1a26ce78b9023ff3ddb12cbb26bb08104573f018adfa36.
The [controller](prime_norm_window_wheel_quartict4.py) archives
the uploaded sources, generated parameters, validator, reference
hashes, usage history and report. The [offline checks](prime_norm_window_wheel_quarticdevice.py)
verify the field tables, device identity, visit ordering and
timing values. Five corrupted logs and four incorrect meter
observations failed. A separate calculation from the raw log
reproduced the timing means and paired comparisons. Use the
previous six-panel histogram, rebuilding it by the
[census instructions](prime_norm_window_wheel_quarticdense.md)
if the temporary file has expired.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quarticdevice.py --host --reference
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quartict4.py --verify b04fa00cec4d471e80f38c2d88d92fb9
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticdevicecost.py --physical
~~~

The T4 used CUDA 13.0.88, 57.376 s to compile and 7.998 s to
run. Initial checks including writing the nine buffers took
1.259102 s within the run. The first allocation ended in
3.678 s before a workload because the account reported zero
paid balance and a nonzero rate. The [bounded controller](prime_norm_window_wheel_quartict4.py)
then used the same 1.32 CU/h rate ceiling on an idle account
with a 100-second work window and a separate release reserve.
The successful assignment took 75.560 s through release with
25 single-endpoint rate observations. The two allocations
together imply .029054 CU by elapsed time. The reported balance
was zero throughout and cannot measure a debit below zero.
The release reading and a fresh status query confirmed zero
assignments and zero CU/h.

The independent initial GMP and host runs consumed 4.42 and
3.17 local CPU seconds. Repeating both on the final source
took 6.79 CPU and 7.14 wall seconds, peak RSS 636,387,328
bytes. Clang syntax and device PTX checks using temporary
runtime declarations took 4.37 CPU seconds combined. The two
supervisors used 8.59 local CPU seconds in total. The pricing
grid and two physical replays used 6.89 CPU seconds, peak
RSS 68,845,568 bytes. Auxiliary local checks were short and
only partially timed. All local computation used low-priority
CPU, with the Mac on battery.
