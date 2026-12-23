# Independent full-block test on the second parity base

## Protocol before the first integrated replay or allocation · December 21, 2026

The [matched study](gfn_discovery_match.md#combined-result-at-modeled-50-discovery-odds)
measured 17.45% and 17.54% savings per step and modeled
11.85% lower campaign cost. Its R references shared the fast
arithmetic, used one base and switched engines every slice.
Test the combined sensitivity to different data, a different
field set and longer uninterrupted runs. A loss would require
separate tests to assign cause.

* Use d = 538, the multiplier with the largest pilot bill at the
  conservative measured rates. Among its 32-bit survivors maximize
  the number of new variable fields, then C. An independent census
  counted 88,189 such survivors, of which 28,876 changed all five.
  The largest overall used the previous five fields. The held-out
  choice at zero-based row 18, column 1 uses indices 2, 3, 5, 15,
  35, C = 574094988618953658392043778029369607617131840026,
  giving 100,157,849 digits for \(C^{2^{21}}+1\). The six fixed
  fields and arithmetic design are shared. No prime label enters.
* Check the 1,217-bit exponent head by outward integer interval
  multiplication and a separate Arb calculation. The first 28
  steps use 18 triples, reaching 0x1999FB1F. The mixed block uses
  the next 396 bits with 196 triples. The plain block starts from
  the same warm exponent and uses 384 squares. Verify the alternate
  wrap choices 3284 and 3292 on the first triple. Keep the seven
  endpoint damage probes and the original shift-four V, P, Q checks.
* Compute both warm images and the two complete block endpoints
  by an ordinary twelve-prime transform and independent signed
  carry, starting from the integer 3. Check exact equality under
  the scale d and negative wrap by host GMP. Verify every word
  and parity byte. Before device use require host checks of the
  unscaled carry against exact arithmetic, a full short-ring
  schedule with direct powers, short negative controls, a physical
  NTT plane and local CUDA compilation. Any arithmetic mismatch
  invalidates the run.
* Keep 20 rounds. Score rounds 14–19 only, each phase consisting
  of all twelve 33- or 32-step calls per engine in succession.
  Keep the twelve final materializations. Use the established
  RPQV, PVRQ, VQPR and QRVP slot rotations. For rounds 0–13 use
  the round number plus phase modulo four. In the six scored
  mixed phases use 0,1,2,3,0,2 and in the plain phases 1,2,3,0,1,3.
  Every pair of engines is balanced before and after within a
  phase. Each rotation appears three times overall. Treat these
  as twelve scored blocks with correlated slices. Measure the
  first slice and the last eleven separately as diagnostics.
* Apply the original drift, duplicate, relative, price and
  [receipt requirements](gfn_discovery_match.md#timing-and-campaign-gates)
  to every scored slice. Also combine the componentwise slowest
  calibrated rates from all three allocations, reprice against
  both historical caps and keep the larger charge. Preserve
  all failures. A pass extends timing and block correctness
  evidence. Transfer across full candidates, deep survival and
  prime marginals still require validation.
* Use one low-priority CPU thread and a single free T4 when
  available under the existing idle, zero-balance, watchdog,
  cutoff and release guards. The previous comparison took 512 s
  through receipt. The ordinary transform costs about 11 GB
  of logical traffic per step. At 100 GB/s for 808 steps this
  adds roughly 89 s before carry and GMP work. Use the original
  720 s work limit.

## Unscaled reference and exactness

The [holdout generator](gfn_discovery_ordinary.py) reproduces the
32-bit masks. Counts for zero through five new variable fields
are 1, 58, 1,308, 13,411, 44,535 and 28,876. Put \(N=2^{21}\),
\(S=C/538\), \(M=C^N+1\). For the odd prime 269 use
\(269^4<2^{37}\le269^5\). The exponent is
\[
 \frac{C^N}{2S^2 269^5} = 2^{N-1}(269S)^{N-5} S^3.
\]
Its mixed and plain lengths are 330,619,678 and 2,097,151.
An independent calculation trimmed the binary-power interval
outwards to 1,480 bits per step and checked with 512-decimal
logarithms. The generator uses Arb and the receipt uses two
1,408-bit MPFR roundings of the full power. The ASCII digest
of the first 1,217 bits is
`1ed162a0a1da709016c4a293ec8ff4894b8f83f1aa9fe5e889f5a903b74c4e8c`.
The compact representation starts with \(-3S\) at position
\(N-1\), so \(538x\equiv3\bmod M\). Since bit one is set,
the first new scaled value is 27. Low and final digits are
\(w\) and \((538w-27)S\) with \(w\) the indicator that
\(538\,\mathrm{draw}<27\cdot65536\).

The [ordinary transform](gfn_discovery_ordinary_ntt.cuh) starts
with digit 3 at position zero. It uses twelve primes \(q_j\)
below \(2^{30}\) with \(2N\mid q_j-1\), each with an independent
twist of order \(2N\), radix-two forward DIF, scalar square,
inverse DIT and normalized untwist. It runs 45 kernels per
square with 192 MiB plus 384 bytes of device tables. The [carry](gfn_discovery_ordinary_carry.cuh)
uses neither parity nor the compact representation's shuffled
octets or dither. One field, 985661441, appears in both prime
sets. All inversions stay within their respective sets.

Let \(Q=\prod q_j\), \(W_j=Q/q_j\). For an unscaled input in
\([-2C,2C]^N\), a raw negacyclic coefficient multiplied by
\(a\in\{1,3\}\) satisfies
\[
 |X|\le 12NC^2<Q/10000 .
\]
Recover centered \(t_j=X W_j^{-1}\bmod q_j\). The coefficient is
\(\sum t_jW_j-kQ\) where k is the nearest integer to
\(\sum t_j/q_j\). The estimate using reciprocals rounded
to 40 fractional bits has error at most \(B/2^{41}<.0025\),
where \(B=6+\sum\lfloor q_j/2\rfloor\). Thus k is exact and
\(|k|\le6\). Append \(-k\) to the terms and Q to the weights.

Write each weight in radix C. Sum the corresponding three
digit columns against the terms, obtaining \(L,D,H\).
Choose integers u and v by rounding the sums of the 40-bit
approximations of \(L/C,D/C\). Compute the three digits
\[
 A=L-uC,\quad B'=D-vC+u,\quad E=H+v.
\]
The identity \(A+CB'+C^2E=X\) is exact on either side of a
rounding tie. Both lower digits have magnitude below \(.51C\)
by the same approximation error and \(|u|,|v|\le B+1\).
The generated bounds give \(|E|<2^{42}\). The next digit
vector is \(A+J B'+J^2 E\) for the negacyclic shift J. It
represents the required power modulo M and stays within \(2C\),
closing the induction. Signed six-limb sums use radix \(2^{27}\).
Five times \(B2^{27}\) fits a signed 64-bit word, covering
the two combined dot products, radix corrections and propagated
carry. The final centered high limb fits because \(2C<2^{161}\).
The generated tables check the bounds before staging.

The [GMP checker](gfn_discovery_ordinary_compare.h) recovers
each signed digit from its own six-field basis, checking all
23 residues and the compact bit. Equality is equivalent to
\(538x_i-z_i+c_{i-1}=C c_i\) and \(c_{-1}=-c_{N-1}\).
Indeed evaluation telescopes modulo M. Conversely congruence
provides the terminal carry by division by M and then each
successive carry by division by C. The maximum satisfies
\((C-1)\max|c_i|\le540C\), giving the integer bound 540.
The unique small incoming carry is determined by position zero.
This includes the exceptional residue \(-1\).

## Local validation

* The [transform test](gfn_discovery_ordinary_ntt.py) verified
  192 spectra, 384 short squares, 84 damage cases and a physical
  plane of 2,097,152 residues against an existing separate NTT.
  The final run used 1.95 CPU / 2.16 elapsed seconds on one
  low-priority M4 core with peak RSS 132,251,648 bytes.
* The [comparison test](gfn_discovery_ordinary_compare.py)
  accepted 61 valid congruences and rejected 37 faults including
  oversized digits and damage to each plane. It used 1.39 CPU /
  1.47 elapsed seconds and 131,809,280 peak bytes.
* The [integrated host check](gfn_discovery_ordinary_host.cpp)
  covered 8,192 coefficient extremes and random samples, 808
  transitions in a 32-digit ring, 310,272 raw field words
  against direct GMP convolutions and three direct modular
  powers. With the census, 2.60 CPU / 2.84 elapsed seconds,
  peak RSS 145,489,920 bytes.
* The first Clang inspection found local storage in the
  independent split. Explicitly unrolling the fixed loops
  cleared that check. The final host and sm_75 preflight
  imported the remote worker from just its payload and inspected
  58 device entries. Both parity pipelines used 2,608 virtual
  instructions and both V pipelines 4,325. It used 10.81 CPU /
  11.11 elapsed seconds and 231,964,672 peak bytes.
* The [synthetic receipt](gfn_discovery_ordinary_receipt.py)
  passed all 40 blocks, rejected damaged images, rotation and
  header records, and distinguished a 2% arithmetic gain from
  a price pass. It used 6.55 CPU / 6.70 elapsed seconds and
  181,223,424 peak bytes. Combining the fixture with both
  prior receipts reproduced the earlier conservative prices in
  6.19 CPU / 6.34 elapsed seconds, peak 178,814,976 bytes.

The [driver](gfn_discovery_ordinary_t4.py) pinned 80 sources at
`3325be77b5babc3ecfed7725ee5f8405df7ab06a69659ae474d77f364757d731`.
The new execution order changes only the loops across engines
and slices. All twelve exits, the CUDA timers, the full Q/P
duplicate checks and both reference endpoints stay in use.

## Grouped T4 result · December 21, 2026

**Measured.** The second parity base used **18.581727% less
GPU time per step** than V over the scored calls. The separate
ordinary implementation started at 3, ran 28 warm steps, then
branched from that state for 396 mixed steps and 384 squares.
GMP checked the two warm images and both endpoints across
2,097,152 positions each. Each timed replay matched its saved
endpoint, including 23,068,672 compact words and 2,097,152
parity bytes for R. The 384 squares form a timing workload.
The consecutive prefix of the candidate test checked here is
424 of 332,716,829 steps. Primality is unresolved.

| Scored calls | R ms/step | V ms/step | Time saved | R wins |
| --- | ---: | ---: | ---: | ---: |
| Mixed | 3.735568843 | 4.602104097 | 18.829110% | 72/72 |
| Plain | 3.740798407 | 4.580123922 | 18.325389% | 72/72 |
| All | 3.738143398 | 4.591283088 | 18.581727% | 144/144 |
| First in each block | 3.928488554 | 4.812550270 | 18.369922% | 12/12 |
| Subsequent | 3.720839292 | 4.571167890 | 18.601999% | 132/132 |

The six rounds saved 19.001981%, 18.986539%, 17.506355%,
18.506362%, 19.558249% and 17.913560%. The twelve scored
blocks contain correlated calls. The largest absolute half
drift was 0.998233% and the largest duplicate discrepancy was
0.477408%. Both duplicate comparisons failed to produce a
false winner. Across scored sensor readings the clock ranged
from 450 to 735 MHz at 77 °C. A separate parse of the raw
timings checked all 40 replay blocks, 480 records and rotations.

| Order | First call saved | Subsequent calls saved |
| --- | ---: | ---: |
| RPQV | 28.302512% | 18.734098% |
| PVRQ | 25.454622% | 18.393306% |
| VQPR | 10.289199% | 18.714098% |
| QRVP | 7.814423% | 18.563630% |

The spread across orders fell from 20.49 percentage points
on entry to 0.34 for calls 2–12. The prices include every
scored call. The grouped trial also changed the parity base.
These observations alone cannot attribute the difference
between trials to grouping.

### Campaign prices for the grouped allocation

All values below are **modeled T4-years**. Each of the two R
charges must beat the smaller of the comparable V price and
the historical cap. The [pricing rules](gfn_discovery_parity_rates.md#matched-prices)
charge the pilot at the largest repeated primary price and
integration at the largest distinct-job total with extra costs.

| Calibration | Density | Matched V | R base | R pilot | R integration |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mean | 1 | 81,361.705694 | 69,288.404959 | 70,044.648260 | 70,072.274955 |
| Mean | .99 | 82,163.888746 | 69,959.944428 | 70,717.273510 | 70,744.978633 |
| Peak | 1 | 82,149.629127 | 69,812.381099 | 70,569.707233 | 70,596.251095 |
| Peak | .99 | 82,959.786300 | 70,489.212478 | 71,247.636809 | 71,274.246682 |
| Paired transfer | 1 | 100,850.637830 | 85,980.289268 | 86,757.369351 | 86,764.159264 |
| Paired transfer | .99 | 101,850.049854 | 86,820.402586 | 87,598.831830 | 87,605.436791 |
| V transfer | 1 | 112,524.691365 | 95,656.994031 | 96,447.570983 | 96,440.864027 |
| V transfer | .99 | 113,642.000729 | 96,594.829111 | 97,386.926824 | 97,379.863315 |

The mean nominal comparison saves 13.875607%. The highest new
nominal charge saves 14.287638% against the historical cap.
The costliest multiplier was 538 except for the V transfer,
where it was 544. All 16 comparisons passed. An independent
27-bit histogram, rational pricing and separate reading of
the timing records agreed on the decisions across all three
allocations. The two calculations share fee assumptions.

### Combined estimate at modeled 50% discovery odds

The three completed allocations gave 14,040 scored steps per
arm on two R bases and passed all 48 price comparisons.
The [earlier paired transfer on shift one](gfn_discovery_match.md#combined-result-at-modeled-50-discovery-odds)
still gave the slowest calibrated R times of 5.451383687507 ms
mixed and 5.423939039534 ms plain. Using the higher R charge
at those times gives the following comparison.

| Quantity | Nominal | .99 density for both |
| --- | ---: | ---: |
| V primaries | 1,562,267 | 1,578,064 |
| R primaries | 1,600,004 | 1,616,168 |
| R retry grants | 3,187,193 | 3,219,315 |
| Historical V, T4-years | 112,524.691365 | 113,642.000729 |
| R pilot, T4-years | 99,185.038034 | 100,152.048768 |
| R integration, T4-years | 99,180.310625 | 100,146.981169 |
| Savings, T4-years | 13,339.653331 | 13,489.951961 |
| Reduction | 11.854868% | 11.870569% |
| Speedup | 1.134493× | 1.134695× |

These are funded budgets conditional on the [deep supply and
prime model](gfn_discovery_parity_grid.md#census-and-candidate-supply),
the [incident and recovery assumptions](gfn_prefix_recovery.md#incident-and-retry-bounds)
and sustained rates. They include screening, transfers, retries,
proof, independent verification and audit. The 4,701,323 distinct
32-bit survivors were counted. The deeper mean of 1,655,780.05
is a model input.

### Resources and offline reproduction

[Report](<../experiments/short-transform-332268407/race/cuda-gfn-discovery-ordinary-four/7540f41ddb234aeeb9f51426a0400f13/report.json>) SHA-256
`7f9eb6d587508a89a5397fa86dc96669045d17c15496bbc268608fa9f7e2752a`.
Build took 32.905 s, the device trial 513.489 s and receipt
560.520 s from the start. Release accounting lagged after the
endpoint disappeared. Reconciliation under the original lock
completed at 816.565 s. The meter (local file `budget.json`)
recorded 150 checks, peak 1.32 CU/hour, 0.299407 CU elapsed
equivalent including lag and zero metered CU. A fresh check
showed zero assignments, zero balance and zero CU/hour.

| M4 work | CPU seconds | Elapsed seconds | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Controller | 59.79 | 632.23 | 133,922,816 |
| Reconciliation | 0.87 | 184.45 | 86,130,688 |
| Independent pricing | 5.29 | 5.35 | 208,191,488 |
| Production verification | 7.91 | 8.84 | 180,174,848 |
| Three-allocation comparison | 7.72 | 8.30 | 180,289,536 |

The independent timing audit took 0.04 CPU seconds. Use the
[low-priority Python prefix](gfn_discovery_survival.md#reproduction-and-resources)
for each of the following offline commands.

~~~text
gfn_discovery_ordinary_ntt.py
gfn_discovery_ordinary_compare.py
gfn_discovery_ordinary.py
gfn_discovery_ordinary.py --preflight
gfn_discovery_ordinary_receipt.py --self-test
gfn_discovery_ordinary_t4.py --verify 7540f41ddb234aeeb9f51426a0400f13
gfn_discovery_match_boundary.py --replication debfa9f4fddd4893b8a94d3d94bba0f7 6587c57e97c74d9baa946f6a452a47c4 --ordinary 7540f41ddb234aeeb9f51426a0400f13
~~~

## Sensitivity protocol before the additional sample

Keep the combined rates and historical nominal V budget fixed.
The earlier .99 scenario changed both prime rates together.
Reduce R alone by 1% using the existing .99 schedule. At a
5% reduction check gross odds using the original deep mean
rounded down and the number of independent tests needed
for a 50% chance of at least one prime. These plug-in odds diagnose
the model's sensitivity to yield.

Separately test a conditional mean floor of 1,700,000 at
81.773 bits using a fresh fixed-sign sample at the deeper
cut of 82 + log₂(5/4). Use 2²⁰ proposals, seed 20261221539
and Chernoff exponent 27 with the same grid, signs and
sample method. Reject this sensitivity case if the sample
fails that floor. At .95 R density charge a fixed 1,685,000
positions, the grouped fourth moment, original recovery rule,
all fees and both stress budgets. Require delivery at least
.500088382620094159 and price below 112,524.691365 T4-years.
Keep this conditional alternative separate from the declared
baseline. Also compute the excess per redraw or export that
would leave a 10% saving and the amount that erases it, holding
all other fees fixed.

### Yield and checkpoint sensitivity results

**The original supply assumption becomes material at a 5% drop
in R prime density.** With the nominal quota of 1,600,004 and
the same deep mean, the conditional delivery score falls from
50.008852% to **48.240547%**. Substituting 1,655,780 available
jobs and independent labels yields 49.720781% gross. At this
lower density, 1,669,191 independent jobs would be needed for
50% gross, a gap of 13,411 before recovery. The original mean
is a conservative model input. Actual supply could be higher
or lower.

In the separate supply test, 38,386 of 1,048,576 proposals
passed the probable-prime filter on screening moduli and 19,229
had a compatible sign. The Chernoff expression was 26.995836
at 20,266 and 27.047028 at 20,267. The [fixed-sign model](gfn_aligned_octet_supply.md#conditional-deep-supply)
therefore gave a lower conditional mean of
`4701323 × exp(−1024 × 51 × 20267 / (1023 × 1048576)) = 1,752,680.62337`
at the deeper cut, clearing the 1,700,000 floor. The union of
the three sampling risks costs at most 2 exp(−27) + exp(−25),
below the existing 10⁻¹⁰ debit. That bound covers sampling only.
The model assumes independent higher coordinates across primes
and a separate calibration of primality after the screen.
The sample evaluated zero target primality labels.

At the new floor, 1,685,000 positions leave 15,000 of mean
supply slack. The [grouped fourth moment](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets)
bounds expected shortage by 10.561882. With 3,356,100 retry
grants the net score was .50024634658127, above the nominal
V threshold .500088382620094159. The comparison below fixes V
at 112,524.691365 T4-years throughout. Only the last row uses
the stronger supply premise.

| R density | R primaries | R pilot years | R integration years | Reduction | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,600,004 | 99,185.038034 | 99,180.310625 | 11.854868% | 1.134493× |
| .99 | 1,616,168 | 100,152.048768 | 100,146.981169 | 10.995491% | 1.123539× |
| .95 with revised supply | 1,685,000 | 104,269.920156 | 104,263.369348 | 7.335964% | 1.079167× |

Let J count primaries, A count retry grants and x be the same
excess milliseconds per redraw and export above the underlying
transfer charges. Keep the import premium fixed. The slope in
T4-years per millisecond is
`s = 1367 (318 J + 1.05 A) / 31557600000`. The two bills already
include 1 and 5 ms respectively. The conservative charge becomes
`max(pilot − s, integration − 5s) + sx`. Bounds below give the
total excess x at equality. Each extra millisecond reduces the
remaining budget margin by s.

| R density | s | x for 10% saving | x at cost tie |
| --- | ---: | ---: | ---: |
| 1 | 22.185023 | 95.081 ms | 602.291 ms |
| .99 | 22.409143 | 50.987 ms | 553.125 ms |
| .95 with revised supply | 23.363525 | Below 10% at zero excess | 354.319 ms |

The first draft used the .99 V price for the .99 checkpoint
limits, overstating both. The corrected calculation uses nominal
V in every row, checks a microsecond on either side of each
attainable boundary and agrees with a separate scalar evaluation.
These are sensitivity limits. The next test is a measurement of
complete checked redraw, export and restore times on the two
parity layouts.

Run [gfn_discovery_ordinary_stress.py](gfn_discovery_ordinary_stress.py)
with the same offline prefix. The first run used 5.08 CPU /
5.39 elapsed seconds, peak RSS 172,572,672 bytes. The corrected
run used 4.64 CPU / 4.78 elapsed seconds, peak RSS 172,343,296
bytes. Both used a single low-priority M4 thread. The replay
adds one unit in the final printed decimal place to the combined
phase times. The nominal and .99 prices reproduce to six places.
