# Pricing two changes to the Mersenne test

## Which clock changes

The deployed [supervisor](../eff-prime-search/screened_prp_worker.py)
requests a power-7 proof for \(p=332268407\), or 100,022,758
decimal digits in \(2^p-1\). A higher power saves more intermediate
residues, letting each verifier finish with fewer squarings.
The GPU generates and normally verifies the proof before release.
On a composite the supervisor then verifies it independently on
the CPU. The [follow-up job](../eff-prime-search/screened_prp_band78.zsh)
can use the released GPU concurrently. On a probable prime, or
when the composite proof is unavailable or rejected, the supervisor
runs a fresh [Lucas–Lehmer calculation](../eff-prime-search/ll_terminal.py).
The independent composite verifier contributes **zero** to the
probable-prime path.

The comparison uses identical test inputs and exponent lists. For a fixed list ending in
a prime, count the preceding composites as below. Add native time
on the last candidate, the deterministic test from seed 4
(\(p-2=332268405\) iterations), its audit and a separate complete
independent confirmation. A matched full-size price for the latter
steps is missing. A positive PRP alone earns no discovery credit.

## Stock program controls

The [power replay](mersenne_proof_power.py) runs the installed
PrMers 4.20.97-alpha-v100.51-aevum-v03111, checking the executable,
kernel and library hashes against the supervisor's manifest.
Use one fresh temporary directory per test, the native sandbox,
Marin, block length 64 and check level 32. Change just the proof
power. Check both terminal records, zero Gerbicz errors, the
requested power actually emitted, native verification, the
[existing independent verifier](../eff-prime-search/verify_prp_proof.py),
the entire final residue by direct modular exponentiation and
the Lucas–Lehmer result. For these controls run the verifier also
on the prime. The power-7 proof body must be an exact prefix of
the power-10 body. Each proof is generated independently.

| Exponent | Order | Lucas–Lehmer low 64 bits | Final span 7 / 10 | Shared bytes | Native wall s, 7 / 10 |
|---:|:---|:---|---:|---:|---:|
| 8,179 | 7 then 10 | 1466864C904C4854 | 64 / 8 | 8,184 | 5.567 / 14.203 |
| 8,191 | 10 then 7 | C6E2B3249D960794 | 64 / 8 | 8,192 | 5.380 / 16.864 |
| 9,689 | 10 then 7 | 0000000000000000 | 76 / 10 | 9,696 | 5.737 / 19.116 |

All six native results agreed with the independent arithmetic.
Generation took 1.19–1.51 s at 7 and 8.78–13.25 s at 10. At these
small sizes the higher power made each run slower. Native calls
include startup. Python verification took 9.85–14.47 ms.
The initial expectation for exponent 8,191 was wrong. The
independent LL check flagged it as composite after both native
runs and the proof comparison. Recalculation confirmed the
nonzero residue. Exponent 9,689 supplied the prime control.

### A proof-point constraint

A preliminary small control at exponent 4,421 passed power 7
and hit a native assertion at power 10. The checkpoint formula
explains it. Use the [stock point construction](<../experiments/short-transform-332268407/proof-set-marin.cpp#L76>).
Put \(s_0=p,\ s_i=\lceil s_{i-1}/2\rceil\). It forms every
nonempty subset sum of \(s_1,\ldots,s_k\), then adds \(p\).
Writing \(h\) for the number of odd spans among \(s_0,\ldots,s_{k-1}\)
gives
\[
 \sum_{i=1}^k s_i=p-s_k+h,\qquad
 h=k-\operatorname{popcount}((p-1)\bmod 2^k).
\]
Indeed \(2s_{i+1}-s_i\) is the odd indicator, and
\(s_i=1+\lfloor(p-1)/2^i\rfloor\). Thus \(s_k>h\)
is necessary and sufficient for distinct ordered points ending
at \(p\). Apply the same inequality to every suffix to see that
each term exceeds the sum of all later terms. At 4,421 the
largest subset sum is 4,423. The replay now checks this before
launching. At target width every power through 12 fits.

## Target counts and rates

The independent verifier has \(L=s_k\) final folded squares,
\(2k\) 64-bit challenge powers followed by multiplications,
\(h\) odd-span squarings and \(k+1\) unit checks. The
[construction tree](<../experiments/short-transform-332268407/proof-set-marin.cpp#L309>)
uses \(A=\sum_{i=0}^{k-1}(2^i-1)=2^k-1-k\) internal combinations.
The storage column counts temporary points including CRC at
\(4+4\lceil p/32\rceil\) bytes each. The final payload contains
\(k+1\) unpadded residues of \(\lceil p/8\rceil\) bytes. Allow
extra space for the proof, checkpoint generations, logs and
filesystem overhead.

| Power | Final squares | Combinations | Raw temporary GB | Final payload MB |
|---:|---:|---:|---:|---:|
| 7 | 2,595,847 | 120 | 5.316 | 332.268 |
| 8 | 1,297,924 | 247 | 10.633 | 373.802 |
| 9 | 648,962 | 502 | 21.265 | 415.336 |
| 10 | 324,481 | 1,013 | 42.530 | 456.869 |
| 11 | 162,241 | 2,036 | 85.061 | 498.403 |
| 12 | 81,121 | 4,083 | 170.121 | 539.936 |

At power 10 the first point is 324,481. The existing short
workers and [handoff](<../experiments/short-transform-332268407/stage-handoff.py#L16>)
use power 7. A fresh native run can choose 10 from the start.
A resumed run needs every required earlier point. Check the
emitted power on every job since missing files or GPU retries
can reduce it. The installed launch configuration uses power 7.

On one low-priority M4 CPU thread, with gmpy2 2.3.2 and GMP 6.3.0,
the same square-and-fold loop as the verifier took .826, .785,
.772 and .777 wall seconds on four successive full-size operands.
All 41,533,551 bytes matched archived controls at 4,152 and
4,155 from the [4,151 input](<../experiments/short-transform-332268407/scaled/cpu-result.json>).
Use \(v=.7898870833\) s as a short calibration. A slower
[archived control](<../experiments/short-transform-332268407/idle-stream/gmp15543.log>)
took 156.62 s over 48 updates from 15,487 to 15,535 with power
polling. These observations reflect different loads and timing
boundaries.

The exact break-even condition at constant \(v\) is that all
additional costs outside the independent final loop total less
than \(2271366v\) seconds on a serial composite. At the short
calibration this is 20.77 days. Charge 896 extra point files,
37,214,066,176 additional bytes per full pass, 893 more internal
combinations, one extra odd step, six more challenge powers and
three more unit checks. Include the change in native verification,
actual I/O, restart scans, contention and fallback costs.

## Serial and overlapping schedules

Set \(m=185.85/2048\) s per checked native update from the
[first matched block](<../experiments/prp-332268407/bounded-timing.json>).
As an illustrative scenario, charge \(u=m\) per native proof
square, 96 such units per native exponentiation and multiply,
and 1 s per temporary point for extraction and I/O. Price the
CPU verifier's general modular operations at four times its
folded rate and allow 180 s per unit check including incidentals.
The [stock estimator](<../experiments/short-transform-332268407/upstream/include/core/ProofVerifyCpu.hpp#L53>)
uses 96 square equivalents for a 64-bit exponent. All prices
except the measured \(m,v\) samples are assumptions.

\[
 G_k=p m+2^k+[L+h+96(A+2k)]u,\qquad
 C_k=(L+4h+768k)v+180(k+1).
\]

| Power | Native \(G\), days | Independent \(C\), days | Serial \(G+C\), days |
|---:|---:|---:|---:|
| 7 | 351.727 | 23.798 | 375.525 |
| 8 | 350.379 | 11.941 | 362.320 |
| 9 | 349.726 | 6.017 | 355.743 |
| 10 | 349.443 | 3.060 | 352.502 |
| 11 | 349.388 | 1.586 | 350.973 |
| 12 | 349.533 | .853 | 350.386 |

Power 10 versus 7 saves 6.13% per serial composite at the new
rate or 19.55% with the slower archived rate. With independent,
fully overlapping stages, \(n\) equal-cost composites take
\(G+C+(n-1)\max(G,C)\). Native work limits steady throughput
in both cases. Its modeled saving is **0.65%**, erased by an
extra .594 ms per main update. If the independent check already
finishes in the background, the shorter CPU loop mainly frees
CPU time. The [GPU release gate](../eff-prime-search/screened_prp_band78.zsh)
allows overlap. The data do not establish sustained throughput,
the frequency of reverting to a lower power or fallback LL,
or the change in time to a winning number.

At the illustrative prices the serial saving in seconds is
\(2185061u-896+2269058v-540\). This provides a direct check
against summing the two schedules. Independent review reproduced
the slower-case serial and overlapping differences. The
target's native best-power rule already suggests 11 if disk
space is free. The experiment tests a change from the explicitly
configured 7.

## Protected transform timing

The [earlier M4 comparison](../eff-prime-search/README.md#one-extra-bit-makes-a-shorter-transform-usable)
used the basic parity-assisted 8M worker. The guarded version
adds an unequal-product checksum and GMP recovery. At steps
15,479 through 17,527, the [archived guarded record](<../experiments/short-transform-332268407/race/parity/product/replay.json>)
took 31.634 s with 32 product checks, saving 9.47% against
34.943 s for the [9M control](<../experiments/short-transform-332268407/race/metal-replay/stream.json>).
That leaves 3.309 s per 2,048 updates for extra work. If each
failed interval costs a full 9M rerun after the 8M attempt,
break-even requires
\[
 34.943 f+32r t+\Delta <3.309
\]
where \(f\) is the rerun fraction, \(r\) the mean number of
recoveries per product, \(t\) their incremental seconds and
\(\Delta\) the remaining differential cost per interval.
The [injected recovery](<../experiments/short-transform-332268407/race/parity/product/wrap.json>)
took 7.437 s against a [control](<../experiments/short-transform-332268407/race/parity/product/control.json>)
of 5.726 s and included an additional check of the injected
error. At that difference alone the break-even rate is 6.04%
per product. Zero recoveries in the one interval give insufficient
evidence for a long-run rate.

I ran the [paired replay](mersenne_guarded_replay.py) on
steps 15,479 through 15,607. Each run used a fresh directory
and the paced mode, including three times the measured arithmetic
duration in deliberate sleeps after each batch. The worker
restored the same two GMP registers, performed 128 main squares,
two product updates and 64 verification squares. I verified
both output digests against the [independent CPU pair](<../experiments/short-transform-332268407/cpu-dwt/checked-15607/receipt.json>)
and the other Mac replay. Wall time includes startup, checks,
file writes, register sync, fingerprinting, a scratch receipt
and directory sync. It excludes input staging and cleanup.

| Order | Worker | Wall s | Logged arithmetic s | Commit s | Corrections | Recoveries |
|---:|---|---:|---:|---:|---:|---:|
| 1 | 9M | 30.240 | 6.978 | .033 | | |
| 2 | Guarded 8M | 26.677 | 6.177 | .033 | 201 | 0 |
| 3 | Guarded 8M | 15.911 | 3.714 | .035 | 201 | 0 |
| 4 | 9M | 18.095 | 4.277 | .034 | | |

Paired wall savings were 11.78% and 12.07%, with 48.335 s
versus 42.588 s pooled, **11.89% saved**. The two pairs
repeated one interval. The large timing drift, deliberate
pacing and relatively frequent checks limit extrapolation.
An estimate of sustained throughput requires longer runs over
disjoint intervals. The source fixes this exponent and stops before
the first power-7 proof point.

## Capturing a proof inside a block

Power 10 has 1,008 points away from a 64-step product boundary
and 1,023 away from a regular 2,048-step check, relative to the
stored step 19,575. The corresponding counts for 7 are 126
and 128. The CPU replay took the requested residues inside
each block and updated the cumulative product only at the
original boundaries. At each full check and the last partial
interval it compared \(D_{\rm new}\) to
\(D_{\rm previous}^{2^{64}}3^{2^{p\bmod64}}\) modulo the
Mersenne candidate. The three power-10 captures included
1,023, 1,023 and 1,007 off-boundary points respectively.
An independent evaluation of the proof tree from these
captures reproduced the complete SHA-256 digest of each of
the six native proofs. All six passed the stock workflow's
independent verifier. The code also checks 3,132 proof-point
schedules against explicit enumeration.

For one full-width check I built a temporary copy of the guarded
Metal worker. The first target point, 324,481, falls ten squares
after a product boundary. I split the first block in the replay
at the same offset, stopping after ten squares at step 15,489.
I read and saved the canonical residue, resumed for 54 squares
and performed the original product update. The capture matched
all 41,533,551 bytes of an independent ten-square GMP replay.
Its SHA-256 was
`ba5e1d11a027265dd3335ca1316e9b5898dec324d85a127db33ac6494cc5c563`.
Both final registers at 15,607 matched the CPU reference after
201 corrections and zero recoveries. This paced run took 25.971 s
including the scratch commit. The timed read, validation and
save cost 80.025 ms. That component excludes the loss of fusion,
durable sync and proof file conversion. One observation cannot
price all 1,024 captures.

The split pilot used the big-endian scratch format. Native
checkpoint integration still requires conversion to the padded
little-endian words with CRC, restart handling and release of
points only after the enclosing interval checks out. The sample
at 15,489 exercises the same block position as the first real
point. All test writes were in temporary directories.

## Reproduction

The scripts use Python 3.13 and the local PrMers archive under
the user's Application Support directory. The first command
exercises the model and the six CPU proof reconstructions.
The second checks four full-width CPU squares. The final three
use the Mac GPU in temporary directories. The split control
also needs the archived PRPLL Metal objects and Homebrew GMP.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_proof_power.py --capture
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_proof_power.py --calibrate
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_proof_power.py --native 8179 8191 9689
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_guarded_replay.py
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_guarded_replay.py --split
~~~

Including probes, the two preliminary failures, compilation,
the CPU calibration, all native runs and the five paced
replays, timed work through the split control took 53.12 CPU
seconds and 228.38 summed wall seconds. Maximum reported RSS
was 632,078,336 bytes. GPU allocation is separate. These were
local M4 checks with no Colab expenditure.

## Interrupted captures and native readback

The [restart experiment](mersenne_checkpoint_replay.py) used PrMers
at commit [aa48ff3](https://github.com/cherubrock-seb/PrMers/tree/aa48ff32564597ce6b1f0e48a0b0dabf43c1835a).
The CPU assembler and loader were built directly from the six
source files whose SHA-256 digests the script checks. The local
copy of ProofSetMarin.cpp matches the upstream file. For a native
point at step \(t\), write \(3^{2^t}\bmod (2^p-1)\) unnormalized
as \(4\lceil p/32\rceil\) little-endian bytes. Prefix its IEEE
CRC32 as four little-endian bytes and name it <code>p/proof/t</code>
under the scratch save path, using decimal numbers. Check the
length, padding, canonical range, CRC and the original value's
digest, including the terminal point. Native resume checks only
the nonterminal points, since the stock worker rewrites the last.
Direct exponentiation and re-encoding reproduced all seven
[archived fixtures](<../experiments/prp-proof-controls>) at exponents 1,279, 1,283 and 2,203.

The single-writer scratch replay syncs provisional point files,
checks the cumulative Gerbicz identity, saves both registers
and a receipt linked to the preceding interval, then publishes
the directory by renaming it and syncing its parent. On restart
it requires a contiguous history, validates the old proof points
against the schedule and checks the most recent register pair.
The miniature tests use CPU modular arithmetic with the same
64-step product cadence and 2,048-step check spacing. Each
child exited abruptly after syncing two points in the second
interval. The parent ignored those points and forced a failed
product check on a retry. A further restart used only the
first accepted interval. After completion, separate changes
to CRC-covered data, record length, a valid point copied to
the wrong step and a replaced product register were all rejected.

| Exponent | Restart step | Checked intervals per power | Native proof comparison |
|---:|---:|---:|:---|
| 8,179 | 2,099 | 4 | Both identical |
| 8,191 | 2,111 | 4 | Both identical |
| 9,689 | 2,073 | 5 | Both identical |

Across powers 7 and 10, the six recovered runs produced
3,456 accepted point files over 26 intervals. PrMers rebuilt and
read each complete proof, the separate Python tree agreed byte
for byte, all six file digests matched the uninterrupted GPU
reference runs, and the independent verifier accepted each one.
These are controls for interrupted processes. Disk power loss
and a production restart on the target remain untested.

### Physical-width sample

I repeated the paced 8M split at 15,489 on the M4. The run
took 24.371 s through the paired scratch receipt, including
5.693 s of logged batches, 201 corrections and zero recoveries.
The saved point matched the prior digest and direct GMP
calculation, and both endpoint registers matched at 15,607.
I used a temporary link at the native reader's first scheduled
filename to exercise its codec. The actual sample is from
15,489. The first genuine power-10 point is at 324,481.

| Component | Wall ms |
|---|---:|
| Read, validate and save GPU sample | 70.644 |
| Convert, sync, compare readback, publish receipt | 109.967 |
| Reopen and check one point and both registers | 70.490 |
| Separate PrMers loader process and raw output | 183.106 |

The native record was 41,533,556 bytes, consisting of four
CRC bytes, 41,533,551 residue bytes and one zero byte. The stock
reader returned the expected padded words. The replay includes
the first row of the table. The last three rows were timed
separately after independent validation. File reads can be cached.

At power 10, gaps between successive points are 324,478 to
324,481 steps, so each of the remaining 162,231 intervals
from 19,575 holds at most one point, including the final
partial interval. Charging the first two rows at every one
of 1,024 points gives **184.95 s** over the remaining test,
or **1.14 ms per interval** on average. That is 0.0345% of
the earlier 3.309 s guarded arithmetic margin. This simple
sensitivity estimate charges even the points common to both
powers. It excludes lost GPU fusion, general per-interval
commit costs, restarts, whole-history scans, proof generation,
verification and failure rates. A single timing does not bound
those costs. The scratch history kept all miniatures' register
pairs. A production stream must retire old register pairs
after a successful durable replacement to bound disk use.

I also checked the [second archived interval](<../experiments/short-transform-332268407/race/parity/19575/paired.json>)
at steps 17,527 to 19,575. The input and output files matched
both idle-stream receipts, and the logs and executable hashes
matched the comparison record. Wall time fell 11.68% from
37.286 to 32.929 s for the basic 8M worker. Its executable
lacks the guarded product checks. A disjoint guarded replay
and an actual proof crossing remain necessary.

To reproduce, run the following from the project with Python
3.13, the local archive, Homebrew GMP and clang++. Supply a
temporary directory containing just the six pinned source
files copied by basename from the commit above. They are
core/ProofSetMarin.cpp, core/ProofMarin.cpp, util/GmpUtils.cpp,
util/Crc32.cpp, util/Timer.cpp and io/sha3.cpp under src.
Omitting the stock option runs the CPU reconstruction and
independent verifier without building the C++ driver.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_checkpoint_replay.py --stock "$PRMERS_SOURCES"
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_checkpoint_replay.py --stock "$PRMERS_SOURCES" --full-sample
~~~

These two commands plus the archive comparison took 28.76
CPU and 53.81 summed wall seconds on the M4. Maximum reported
RSS was 631,881,728 bytes plus GPU allocations. No Colab
charges or production progress.

## Two further paired M4 intervals

The [paired experiment](mersenne_disjoint_replay.py) starts
from two distinct verified inputs at 17,527 and 19,575. Both
workers use the same 128 main squares, two product updates,
64 verification squares and an additional 64-square control.
Each first block runs with and without a read at offset ten.
Both computations must produce the same full residue. The
timed work includes setup, deliberately paced batches, the
original arithmetic checks, saving both registers, native
point conversion, receipt sync, reopening and checking the
committed files. Input cloning and compilation are outside
the timing. The product checksum is specific to the guarded
8M worker. The 9M worker uses its regular product. Both
make the same full Gerbicz comparison.

| Steps | Worker order | 9M wall s | Guarded 8M wall s | Time saved |
|---|---|---:|---:|---:|
| 17,527–17,655 | 8M then 9M | 32.397 | 29.191 | 9.90% |
| 19,575–19,703 | 9M then 8M | 36.220 | 31.466 | 13.13% |
| Combined | | 68.617 | 60.657 | 11.60% |

This is a 1.131× speedup on these two experiments. Removing
the separately timed control and its comparison leaves 49.707
versus 42.949 s, or 13.60% saved. The earlier 2,048-step
comparison overlaps neither new interval. I use the longer
unpaced measurement for the model below.

| Start | Worker | First 64 with split s | Same 64 unsplit s | Capture ms | Commit ms | Reopen ms |
|---:|---:|---:|---:|---:|---:|---:|
| 17,527 | 8M | 3.584 | 1.020 | 63.938 | 100.038 | 60.349 |
| 17,527 | 9M | 3.966 | 1.094 | 108.504 | 172.585 | 77.641 |
| 19,575 | 9M | 1.365 | 3.332 | 146.121 | 260.380 | 201.446 |
| 19,575 | 8M | 1.157 | 3.223 | 143.891 | 227.730 | 109.164 |

The first two timing columns count GPU queue batches and
exclude the read and deliberate sleeps. Whichever version
ran first was much slower, reversing the sign of the split
penalty when I reversed the order. This experiment cannot
isolate a sustained cost for interrupting transform fusion.
Both points use the same offset as the first future proof
point. The actual point at 324,481 remains uncomputed.

In both pairs the two Metal plans matched all three SHA-256
digests. The guarded runs reported 280 and 238 corrections
including repeated control work, with zero near-limit flags
and zero product recoveries. With the previous 32 checked
products there are 36 distinct observations. Even under
independent identical recovery probabilities, zero in 36
gives a one-sided 95% upper bound of 7.98%, above the
illustrative break-even rate of 6.04%. The 32-bit product
check has a [documented cancellation for three coefficient errors](<../experiments/short-transform-332268407/race/parity/product/check_math.json>).
The subsequent full check and independent verification remain
important.

### Independent replay and memory use

The four-register OpenCL comparison on 17,527 stopped when
the Mac reported memory pressure. I changed the scratch
referee to compute just the repeated squares with two Marin
registers. Its planned device allocation dropped from 0.984
to 0.734 GiB. After GPU release, GMP forms the product
from the starting product and residues at offsets 64 and
128. The first build picked up a different weight layout
and failed on input readback. I pinned the planar headers
and put them first in the include path. The corrected
OpenCL and GMP run on 19,575 reproduced all three values
in 26.922 s excluding compilation and input staging.

| Value | SHA-256 |
|---|---|
| Sample at 19,585 | `30399baeacd0ab4530ff2207eba23463a6b3ef475fd6add3bc8ae3190882a58c` |
| Residue at 19,703 | `2576de301a0032782b0dbce350c54feabc7818fc483bf7da4b30bf47f630e365` |
| Product at 19,703 | `05002a7f7cd10cb3a7edcfeaa33c84f960de393b25b09cfa4e4e4e10d805ce59` |

The first pair's equality check passed before the original
referee stopped. Its temporary files were then released.
The script now prints digests before invoking the referee.
The first retry stopped on memory pressure. A later fresh
guarded 8M run and independent two-register Marin plus GMP
replay matched at all three saved values. The retry took
38.981 s for paced Metal and 26.075 s for the independent
calculation, excluding compilation and staging. Metal recorded
280 parity corrections and zero product recoveries. These
timings cover the additional check and are excluded from the
paired speed comparison. Both scratch runs used the saved
production inputs and separate temporary output directories.

| Value | SHA-256 |
|---|---|
| Sample at 17,537 | `db5223732a610ccf21f3167e07cea30da4b6dca80c10000a68e0e815969143d4` |
| Residue at 17,655 | `1393921822ba865c2687da474fbcc2be9b50652dff02ff80ce210ae3995a5d95` |
| Product at 17,655 | `c77e1a2880d26ce5dc6654a9cfc14e52c10ba5c97f08c820d70417f51d1b32d6` |

### A fixed-exponent cost scenario

For the 332,248,832 remaining main steps at the original
exponent, extrapolating only the two archived unpaced rates
and keeping the same power-7 proof price gives the following
sensitivity calculation. It uses the earlier illustrative
2.741 days of native proof work and 23.798 days of independent
composite verification. It assumes sustained rates, no retries
and no extra cost for making the worker handle real proof
boundaries. Both workers still stop before those boundaries.

| Work | 9M days | Guarded 8M days | Modeled saving |
|---|---:|---:|---:|
| Main work | 65.612 | 59.398 | 9.47% |
| Through native proof | 68.353 | 62.139 | 9.09% |
| With serial independent composite verification | 92.151 | 85.937 | 6.74% |

A winning result requires another 664,536,810 Lucas–Lehmer
iterations across the deterministic proof and the independent
CPU pass, plus the audit. No measured change to those costs
is available. The same 6.214-day modeled main saving would
be divided by the longer winning path's own baseline time.

## How much of the search can use a shorter transform?

The [coverage replay](mersenne_plan_coverage.py) reconstructs
the relevant December 20 PrimeNet pages, checks each updated
page against its SHA-256 receipt, and uses the same screened
probability model as the [direct Mersenne schedule](<../experiments/short-transform-332268407/race/common-power/folded-lucas/grid_inspector.md>).
I used the archived inputs. Availability and new results after
the query are unknown. The measured guarded worker currently
accepts **one exponent**. Its modeled probability is 1 in
2,349,674. Counting all 147 entries in the 8M band sharing
its product phase gives 0.00611% under the independence model.
Each needs its own initial state and validation.

The [plan limits](<../experiments/short-transform-332268407/race/checked-prpll/src/FFTConfig.cpp#L187>)
use float32 interpolation of the listed 39.15 and 38.97 bits
per word. The potential extension adds half a bit per word,
as in the existing 8M host guard. This is a test window.
Arithmetic correctness and full throughput require separate
validation at each plan and exponent.

| Plan | Stock max p | Hypothetical max p | Extra rows | Modeled odds | Share of step budget at most |
|---|---:|---:|---:|---:|---:|
| 8M | 328,414,016 | 332,608,320 | 5,316 | 0.22101% | 0.22657% |
| 9M | 369,177,120 | 373,895,712 | 93,517 | 3.21774% | 4.45406% |
| 11M | 450,615,392 | 456,382,560 | 113 | 0.00352% | 0.00655% |
| 12M | 491,296,128 | 497,587,584 | 12 | 0.00035% | 0.00077% |

The last two rows include only the strongly screened entries
present above 450 million in the fixed archive. Pooling all four
windows gives 98,958 candidates with 3.43538% modeled discovery
odds. Their main-test costs sum to 36,568,839,127,301 steps,
allowing credit for 19,575 saved steps only on the current input.

For the fixed 2,329,787-candidate universe, take the old minimum
step cost at 50% modeled odds. The fractional greedy lower bound
is at least the 780,064,805,638,073-step feasible prefix less
one last test of at most 464,061,209 steps. Any new feasible
selection still costs at least that lower bound at old prices.
Its discount cannot exceed the sum of all discounts offered on
the entire inventory. Consequently even with reordering, a 10%
discount throughout the 8M window cuts the old optimal step cost
by **at most 0.02266%**. Across all four windows the corresponding
ceiling is **0.46880%**. This bound uses unchanged modeled odds,
a common base cost per main step and identical costs elsewhere.
It concerns only the extra half-bit windows in this archive.
The measured Mac percentage cannot be applied to the T4 estimate.

## Recovering the parity in a mixed-radix layout

In the [PRPLL layout](<../experiments/short-transform-332268407/race/checked-prpll/src/cl/base.cl#L312>)
write \(W=512\), \(H=1024m=BR\), with \(R\) the odd part of
the middle radix \(m\), \(L=WB\) and \(N=2LR\). Physical
column \(c\), line \(g\) contain logical pair \(d=q+aL\),
where \(q=cB+(g\bmod B)\), \(0\le a<R\), \(d\equiv g\bmod R\).
Set \(h=\lfloor g/B\rfloor\). Then \(aW\equiv h-c\bmod R\).

The bit origin of digit \(j\) is \(e_j=\lceil pj/N\rceil\).
In a square all off-diagonal products occur twice. For output
digit \(2d\), only \(j=d\) or \(j=d+N/2\) can contribute an
odd diagonal. Their shifts relative to \(e_{2d}\), subtracting
\(p\) for the second, are zero and one in some order because
\(p\) is odd. Choose \(j=d+uN/2\) where
\(u=[(-pd\bmod N)\ge N/2]\). The unit-weight source digit
then determines the output coefficient parity. Odd-index
outputs have even parity.

Inverting the physical layout on \(\lfloor j/2\rfloor\)
gives the source of the packed parity bit for each output pair.
With each of 64 lanes storing eight pairs the result is

\[
 g'=\lfloor g/2\rfloor+((c+h)\bmod2)H/2,\quad
 \ell=\lfloor c/2\rfloor\bmod64,\quad
 b=2\lfloor c/128\rfloor+(g\bmod2)+8((a+u)\bmod2).
\]

Indeed, modulo \(B\) the source row is
\(\lfloor(g\bmod B)/2\rfloor+(c\bmod2)B/2\), and modulo
\(R\) it is \(\lfloor g/2\rfloor\). The extra \(h\) fixes
the case in which the old row formula already includes an
unwanted \(B/2\). The source column is \(\lfloor c/2\rfloor\)
plus the high half selected by \(a+u\) modulo two.

For a cheaper upper bit let \(A=pR^{-1}\bmod 1024\). Then

\[
 (a+u)\bmod 2 =
 \left\lfloor\frac{\lfloor-pg/H\rfloor+A(h-c)}{512}\right\rfloor\bmod2.
\]

To see this, \(-pg+HA(h-c)\equiv-pd+aLR\bmod 2LR\).
After dividing their difference by \(B\), the result is a
multiple of \(2W\) because \(R-p\) is even and \(AR-p\)
is divisible by \(2W\). It is a multiple of \(R\) by the
relation for \(aW\). These two divisors are coprime.
The [fixed-point weight](<../experiments/short-transform-332268407/race/checked-prpll/src/Gpu.cpp#L973>)
allows the row term modulo 1024 to be read as the high ten
bits of the complemented 32-bit fracBits(g) value. For
\(0<g<H\) and \(\gcd(p,H)=1\), the distance of \(pg/H\)
from any integer is at least \(1/H\). The fixed-point
error in units of a 32-bit fractional word is below two,
while a row boundary is at least \(2^{22}/H>341\)
such units away. The zero row evaluates directly to zero.

An independent review caught my first row formula missing
\(h\). It gives 6,815,744 wrong source rows across the three
mixed-radix examples. The corrected lookup matched all
20,971,520 physical pairs over the four plans. The oracle
formed both diagonal shifts from exact bit indices and used
the [inverse storage map](<../experiments/short-transform-332268407/race/checked-prpll/src/cl/etc.cl#L13>).

| Middle | Sample exponent | Rows wrong with old mapping | Corrected errors | A |
|---|---:|---:|---:|---:|
| 8 | 332,608,259 | 0 | 0 | 771 |
| 9 | 373,895,701 | 2,097,152 | 0 | 173 |
| 11 | 456,050,921 | 2,621,440 | 0 | 859 |
| 12 | 497,000,039 | 2,097,152 | 0 | 205 |

The CPU check covers address selection. A GPU test needs to
remap product weights to the same storage, use the new root
for each length, replace the power-of-two residue mask with a
conditional wrap, and recheck the actual plan's reconstruction
and carry limits. The direct formulas preserve two source
words per lane because adding 64 to \(c\) leaves \(g'\)
fixed and alternates \(\ell\) between two values.

### Reproducing the new checks

Use the local archive, Python 3.13 with NumPy, and the
existing Homebrew GMP and Apple build tools. The first
command is the CPU price and layout check. The second runs
the paired Mac comparisons with the independent verifier.
Use the seed option with 17527 or 19575 for one pair.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_plan_coverage.py
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_disjoint_replay.py --marin
~~~

The additional timed M4 checks, including the two resource
stops and the initial header failure, used 63.29 CPU and
295.72 summed wall seconds. Peak reported RSS was 945,831,936
bytes plus GPU allocations. There was no Colab usage.

## Checking exactly at proof points

For a fresh run at \(p=332268407\), a check at each power-10
proof point projects to **4.75% less steady pipeline time**
than the custom 64/2,048 settings at the central prices below.
The standard PrMers interval projects to a further 47 minutes
saved per composite when there are no faults. The opportunity
here is to check every proof point for a small extra arithmetic
cost. Longer intervals already exist in both stock clients.

### Identity and test

Let \(X_i=X_0^{2^i}\pmod M\) from a trusted start. For a
span of \(L\) steps and sample spacing \(B\), use
\(T=\lceil L/B\rceil\), \(a=L-(T-1)B\). Sample at
\(a,a+B,\ldots,L\). Let \(P\) be the product of all samples
before the last. Raising each factor to \(2^B\) advances
it one sample. Thus
\[
 P X_L=\left(P^{2^{B-a}}X_0\right)^{2^a}\pmod M .
\]
This places the short gap at the start. The right side uses
the trusted input to check the arithmetic in that gap.
For \(T>1\), copy the first sample, multiply in the other
\(T-1\), and use one product and \(B\) squares on the right.
For a single sample, repeat the \(L\) squares directly. Start
a fresh product at the next span. The custom worker keeps a
cumulative base-3 product, so a new implementation would have
to restore a verified seed and explicitly select its schedule.

The [CPU replay](mersenne_gerbicz_cadence.py) regenerated all six
native proofs at \(p=8179,8191,9689\) and powers 7 and 10.
It round-tripped each run's midpoint through the native point
codec. The file digests and independent verifier agreed on
both the prime and composite controls. These small runs use
spacings 7 and 3 to exercise partial blocks. The final replay
took 9.79 wall seconds, 9.57 CPU seconds and 34,390,016 bytes
peak RSS on the M4. Reproduce with the local archive and GMP.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_gerbicz_cadence.py
~~~

### Faults and provisional checkpoints

Assume a single main-stream fault, exact subsequent operations
and invertible samples. If the first affected sampled ratio
is \(z\), subsequent ratios are \(z^{2^B},z^{2^{2B}},\ldots\).
The ratio of the two sides at every affected prefix reduces
to \(z\). A sampled fault with \(z\ne1\) keeps failing even
if the last residue later returns to the correct value.
A sign error at an unsampled proof point can spoil the saved
value and disappear on the next square. Ending the segment
there catches it.

On moduli 127 and 2047, 10,530 injected unit faults gave
7,280 detected wrong endpoints, 1,378 detections despite
a healed endpoint and 1,872 self-corrections before sampling.
Every detected case located a valid earlier seed and produced
the correct result on replay. A separate enumeration over
66,768 cases found the same behavior, including 58,368
detected faults. Two limits have executable counterexamples.

- Modulo 2047 a nonunit error can fail the first check and
  pass later ones. Require a unit check before trusting a
  recovered endpoint. The independent verifier checks its own
  input residues. The cost of an extra unit check at each
  local boundary must be priced if required by the implementation.
- A sample pair from step 1 modulo 31 passes as step 7 at
  spacing 2. Checkpoint recovery also needs an authenticated
  or independently verified association between the run,
  seed, phase, step and both register values. Damage confined
  to a snapshot can break monotonicity. Errors after sampling,
  in the product or in the verification arithmetic fall
  outside the single main-stream fault proof.

For a failed endpoint, bisect intact provisional pairs
\((X_t,P_t)\) using the same identity. Each probe costs
up to \(B\) squares and two products. At \(L=324481,B=512\)
there are 634 samples. Saving every fourth sample before
the endpoint gave 159 possible fault windows. With small
residues the replay tested every window at this actual
length. It needed at most eight probes to localize the
first bad window to 2,048 steps. An error in the first
window still requires redoing the full 324,481 steps.

| Save every N samples | Pairs per span | Live GB | Writes per test, TB | Mean steps redone |
|---:|---:|---:|---:|---:|
| 4 | 158 | 13.125 | 13.440 | 163,263 |
| 16 | 39 | 3.240 | 3.317 | 166,311 |
| 64 | 9 | .748 | .766 | 178,478 |
| 128 | 4 | .332 | .340 | 194,700 |

The mean assumes one uniformly located persistent fault in
the longest span. Storage counts two raw residues per pair
over 1,024 spans, before proof files and metadata. These
provisional saves are optional and their costs and benefits
are excluded from the following full-retry model.

### Matched cost comparison

The [custom GPU loop](<../experiments/short-transform-332268407/race/checked-prpll.cpp#L112>)
charges one product per 64 squares and 64 check squares per
2,048 main steps. The [PrMers defaults](<../experiments/short-transform-332268407/upstream/src/modes/RunPrpOrLlMarin.cpp#L388>)
for a fresh target are 1,000/600,000. A restart honors
the saved block size. [PRPLL](<../experiments/short-transform-332268407/race/checked-prpll/src/Gpu.cpp#L1047>)
also supports checks every million steps.

For each span price \(L+B+\mu\lceil L/B\rceil\) in square
units. Set \(\mu=1.5\) and scale the configured total to
the [T4 measurement](<../experiments/short-transform-332268407/race/broad-screen/cuda/summary.json>)
of 6.689922 ms per checked step at \(p=337223773\).
This imputes 6.343037 ms per square. The timed baseline
includes register saves. The model spreads these costs
over operations and omits differential I/O. Use the same
[proof prices](#serial-and-overlapping-schedules) at power
10 throughout, with the checked GPU rate for native proof
work and .789887 s per independent folded square. Native
proof work adds 3,858 s and the independent stage adds
264,359 s. GPU work limits the overlapping pipeline here.

| Sample / check spacing | Products | Checks | GPU days | Serial days |
|---|---:|---:|---:|---:|
| 64 / 2,048 | 5,191,694 | 162,241 | 25.77208 | 28.83180 |
| 256 / 32,768 | 1,297,924 | 10,141 | 24.77159 | 27.83130 |
| 512 / 131,072 | 648,962 | 2,536 | 24.60486 | 27.66457 |
| 512 / 324,608 | 648,962 | 1,024 | 24.54802 | 27.60774 |
| 512 / each proof point | 649,216 | 1,024 | 24.54805 | 27.60776 |
| 1,000 / 600,000 | 332,269 | 554 | 24.51533 | 27.57504 |
| 1,000 / 1,000,000 | 332,269 | 333 | 24.49910 | 27.55882 |

Alignment adds 254 products or a modeled 2.42 s per test
versus a fixed 634 samples per check. The 1,024 spans have
lengths 324,478 through 324,481 with counts 1, 7, 120, 896.
Relative to 64/2,048 this gives 4.25% saved serially and
4.75% with overlap, or 1.044× and 1.050× respectively.
Varying \(\mu\) from 1 to 2 gives 4.13–5.36% with overlap.
An extra 103.28 s of serial overhead per proof point erases
the central estimate. This matters if a local unit check
blocks the GPU. Timings of the full implementation, including
checkpoint handling and fault protection, remain open.

For independent Poisson faults at rate \(\lambda\) per main
step, detected at the end with full retries, multiply each
span cost by \(e^{\lambda L}\). At mean spacings of 100M,
10M and 1M steps the aligned main-loop saving relative to
64/2,048 becomes 4.45%, 1.64% and −31.48%. Break-even is
6.61M steps per fault. With zero events, a one-sided 95%
Poisson bound below that rate would need 19.82M comparable
steps. The aligned schedule beats the default PrMers cadence
under these assumptions when faults are more frequent than
once per 206M steps. The available runs do not establish the
rate. These figures compare schedules under one price model,
exclude changes in candidate selection and leave separate
the deterministic verification of any winning number.

## Full-width product timing and a single coprimality check

### Incremental product cost

The [paired probe](mersenne_product_probe.py) ran the 9M
Metal plan for \(p=332268407\) in a scratch directory.
It loaded the full-width residue from step 4,151 and
the product from 15,479 as two real, unrelated operands.
These isolate the arithmetic. A continuous search would
use both inputs from the same chain position. For every
trial the program reloaded both operands, drained the
queue, timed one treatment through queue completion, then
read and compared both full registers with GMP. The
independent product digest was
~~~text
e3d7cef269c45bb53a8afa082e71e2ceec08ea6412e6ddec8f1dacf528842928
~~~

One cold pass preceded four rows with each treatment in
each position once. The columns below give milliseconds.
Reset computes the product then performs four new squares.
Reuse passes the existing transform of the second operand
to the first square, as in [stock PRPLL](<../experiments/short-transform-332268407/race/checked-prpll/src/Gpu.cpp#L3632>).

| Row | Four squares | Product | Reset | Reuse | Reset minus reuse |
|---:|---:|---:|---:|---:|---:|
| 1 | 87.491 | 44.076 | 98.005 | 92.808 | 5.197 |
| 2 | 75.768 | 38.597 | 117.401 | 114.161 | 3.240 |
| 3 | 73.252 | 32.391 | 113.661 | 107.122 | 6.539 |
| 4 | 81.990 | 36.203 | 109.189 | 102.789 | 6.400 |

Dividing the pooled time difference against four squares
by their pooled per-square price gives 1.504 squares per
extra product on reset and 1.236 on reuse. The isolated
product costs 1.900 squares. The per-treatment output
comparison includes both the updated and any untouched
register. The short square reference pays for an unfused
start and final carry every four steps. The T4 and longer
intervals need separate measurements.

The average paired difference was 5.344 ms, or **4.88%**
on just a product plus four squares. The custom 2,048-step
loop has 31 applicable boundaries. At the last boundary it
checks a different register. Applying that difference to the
[34.943 s Mac interval](<../experiments/short-transform-332268407/race/metal-replay/stream.json>)
would save 166 ms or **0.47%**. At spacing 512 the same
estimate is about 0.06%. Stock PRPLL already reuses the
transform. A [separate T4 comparison](../eff-prime-search/README.md:2699)
changed several settings together and was slower.

Median readback and compaction of both registers took
68.958 ms. Two scratch file-pair saves took 25.963 and
102.333 ms including rename and file sync. These exclude
the extra verification-register read, directory sync
and receipt. Cold kernels, system load, repetition on a
single pair of inputs and pauses of three times the measured
arithmetic time limit the inference from these results.

The first build needed the archive's CheckedBlock interface
to access the arithmetic registers. The first completed GPU
attempt passed the register tests, then the analyzer expected
two saved filenames in the wrong order. It now checks the
names independently of order. The table uses the successful
repeat. The two GPU attempts took 35.76 and 20.47 wall seconds
including preparation, with peak process RSS 676,610,048 bytes
plus device allocations.

### Which proof points does a unit test cover?

A unit modulo \(M\) is a residue coprime to \(M\). For every
integer modulus \(M>1\) and \(h>0\), \(A^hB\) is a unit if
and only if both \(A\) and \(B\) are units. For \(h=0\) only
\(B\) contributes. The [stock independent verifier](../eff-prime-search/verify_prp_proof.py:34)
checks the terminal and all \(k\) midpoints separately. Its
right register starts at the terminal and at each level becomes
\[
 R' = C_i^{h_i} R^{1+(\text{span}\bmod 2)} \pmod M.
\]
Here \(C_i\) is the compact midpoint and \(h_i\) its challenge.
Thus **one GCD** on the final right register times the product
of any \(C_i\) with \(h_i=0\) has exactly the same unit
predicate. The temporary verifier retains every range, format,
challenge and final repeated-squaring check. The common path
uses the right register already formed during verification.

The [construction tree](<../experiments/short-transform-332268407/proof-set-marin.cpp#L335>)
also uses the operation \(A^h B\). At emitted power \(k\),
level \(\ell\) includes indices \((2i+1)2^{k-\ell-1}\) in the
one-based point list, \(0\le i<2^\ell\). These levels
partition the nonterminal points by the power of two in
their index. Consequently the compact checks cover all
\(2^k\) endpoints of an exact complete assembly if the first
\(k-1\) challenges are positive. The last challenge enters
the verifier only. Applying this argument to saved values
requires exact assembly from those same values and their
verified point identities. An independent verifier receiving
just a compact file can check its own records.

When earlier challenge \(j\) vanishes, a leaf from a deeper
level contributes only if its zero-based level index \(i\)
has bit \(\ell-1-j\) set. A single such zero drops
\(2^{k-1}-2^j\) leaves. For multiple zeros require all
corresponding bits. If power drops from \(K\) to \(k\),
the emitted list uses every \(2^{K-k}\)-th requested point.
The [coverage replay](mersenne_endpoint_units.py) includes
omitted raw values in the unit witness when available.
It rejects the larger coverage claim when a required value
is missing. It still requires separate checkpoint identity
and integrity checks. Delayed unit validation gives no
permission to trust provisional bisection results before
the unit condition holds. A failed interval needs its own
recovery checks. The production supervisor independently
verifies proofs only on its composite path.

### Tests and impact

- All six reference files matched native digests. The
  isolated one-GCD verifier and deployed verifier returned
  identical records on every run. With four timed calls per
  file per method, totals were 306.92 versus 313.58 ms,
  2.12% saved. Individual file medians favored each method
  on three files. These small timings do not establish a
  sustained improvement.
- An independent stack traversal over 65,536 endpoint lists
  modulo 2047 and eight zero or positive coefficient patterns
  agreed on all 524,288 cases after restoring omitted values.
  There were up to 255 false unit conclusions per pattern
  before restoring them. The target point map passed at all
  12 powers and 78 single-zero placements. Lowering 10 to
  7 omitted 896 points. The replay caught both a damaged
  omitted value and an absent one.
- At 131,071, 524,287 and 1,048,573 bits the isolated
  11-to-one GCD ratios were 11.34×, 10.96× and 11.73×.
  These exclude proof arithmetic common to both. An archived
  [Mac GMP call](<../experiments/short-transform-332268407/race/cofactor/p1-overlap/fold/retry/gcd.json>)
  on a different 340,127,537-bit input took 64.53 s. Using
  that proxy in place of 180 s per unit test puts ten saved
  calls at 645 s, about 0.25% of independent CPU time or
  **0.027% of serial composite time** with the aligned
  schedule above. A busy GPU still determines overlapping
  throughput. The deployed verifier already uses only 11
  checks. Counting 1,024 avoided GCDs as a saving against
  production would overstate the gain.

The retry on the other input at 17,527 also passed the
[independent OpenCL and GMP comparison](#independent-replay-and-memory-use).
The full replay with compilation, 8M verification and cleanup
took 73.58 wall and 14.52 CPU seconds, peak process RSS
787,562,496 bytes plus device allocations. The final coverage
replay took 8.28 wall and 7.87 CPU seconds at 41,238,528
bytes peak RSS. All work here used the Mac. No Colab units.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_product_probe.py
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_endpoint_units.py
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_disjoint_replay.py --seed 17527 --marin
~~~

The last command reruns both Metal plans as well as the
referee. The retry itself needed only the 8M plan and referee.
