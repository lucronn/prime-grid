# Carry and both column transforms in one GFN kernel

## Protocol · December 21, 2026

Test two ways to shorten the [two-term primary square](gfn_tail.md).
The first changes the scale of all internal field values. The second
also replaces three global passes with one across four successive
groups of eight adjacent columns. The [earlier fusion](gfn_boundary.md)
retains a separate inverse column pass. On the new schedule every
fourth group needs two extra predecessor columns, and the middle
transform grows from 4,096 to 8,192 positions. Include these costs.

* Keep six fields, the full Shoup table, identical lifted coefficients,
  exact carries and canonical unscaled samples at every external block
  endpoint. The 53-bit shift is the first full-device comparison.
  Check the digit conversion separately at shifts 48 and 53. Exercise
  centered negative values, both wrap signs, both multipliers, and
  stale weight constants. Verify every column layout against independent
  arithmetic, including the two-column predecessor and the extra
  butterfly on a middle row. Check all row and column permutations,
  halo handoffs inside the strip and at the initial wrap. Reject any
  discrepancy or incorrect bound.
* Use cases strip-three and strip-three-low in the [compact driver](gfn_compact_t4.py).
  Compare paired, two-term, scaled conversion with ordinary column sizes,
  and scaled four-tile fusion. Use the same 145-second limit, actual
  exponent blocks, plain suffix sample, checks at 19 endpoints, nine
  full comparisons with the separate wide engine, GMP controls, balanced
  timing orders and [two-input gates](gfn_deferred.md#protocol--2026-12-21).
  Check the release receipt, data transfer, source hashes and resource
  attributes. Require 2% and 1% savings per weighted half against paired
  and two-term respectively, at least seven and six wins per phase and
  lower peaks against both. Repeat only after a first-input pass.
* Require a replicated lower conservative phase price before assigning
  time credit. Report the calibrated effect at fixed odds with existing
  proof, screen and replay reserves. The current [clipped plan](gfn_clipped_recovery.md)
  additionally requires transfer to the 48-bit shift. Static instruction
  counts, bandwidth equivalents and host emulation alone earn zero credit.

## Scaled carry

After the archived recenter and both incoming corrections, a digit is
\(x=l+2^s h\) where \(s=48\) or 53. Take the parts before moving the
carry out of l. They satisfy \(|l|<2^{54}\) and
\(|h|\le\lfloor D/2\rfloor+1\) since rounding the original low sum
changes h by at most one. At shift 48 widen both high summands before
adding, and narrow only after recentering. The [encoder](gfn_scaled_digit.cuh)
uses one signed wide product per field. Put \(R=2^{32}\), choose
\(t\equiv2^s\bmod q,\ |t|<q/2\), and set

\[
 z=l+ht,\quad m=z(2-q)\bmod R\ \text{as a signed word},\qquad
 y=q+(z-mq)/R .
\]

Here \(q>2^{24}\), \(q=1\bmod 2^{22}\) and \(q^{-1}=2-q\bmod R\).
The low words cancel exactly, so subtracting signed high words gives
the quotient. Since \(|z|<2^{54}+qR/4<qR/2\) and \(|mq|\le qR/2\),
\(0<y<2q\) and \(Ry=x\bmod q\). Save parity from l, independently of y.
All subsequent Shoup operations preserve congruence. The inverse of
the folded square gives \(c/(2048R^2)\). Multiplying each old CRT
scale by \(R^2\bmod q\) gives exactly the former canonical weights.
The [generated split](gfn_strip_sources.py) keeps the six original
columns, lift, divisions, bias and signed bounds.

The scaled-only schedule uses ordinary input weights on step one,
scaled input weights thereafter, and ordinary output conversion on
the last step. A one-step request uses the original carry. The fused
schedule instead enters with the original field product of each
canonical word and one, yielding \(x/R\). It uses scaled weights even
for its first inverse. Both schedules expose the original unscaled
canonical fields and parity after each requested block.

## Two kernels per internal step

Reshape the 4,194,304 positions to 512 rows of 8,192. The first
nine [column levels](gfn_strip_columns.cuh) use three radix-eight
groups. The spectrum at physical row r has logical index
\(j=8(r\bmod64)+\lfloor r/64\rfloor\). The [middle step](gfn_strip_middle.cuh)
first splits at root \(w_{512+j}\), applies the original 4,096-entry
two-term method at packed indices \(1024+2j,1025+2j\), then uses
the complementary \(w_{1023-j}\) in the inverse. The middle scale
is \(4096/R\), which gives \(1/2048\) after nine inverse doublings.
The same block processes both halves with a shared 16 KiB transpose
buffer. Its first barrier in each new reorder protects the old reads.

Between steps a [single block](gfn_strip.cuh) of 512 threads owns
four consecutive eight-column tiles. The first 128 threads also
transform the two preceding columns once. Every thread participates
in all column barriers. Do the two-column inverse at the original
row positions. At strip zero publish those two inputs from row r
to row \((r+1)\bmod512\) after the inverse. Rotating before the
inverse would change the transformed data.

With split \(a c_i=u_i+Bv_i+B^2w_i\) and recenter correction \(e_i\)
on \(u_i+v_{i-1}\), store \(v_{-1}\) in three words and the two
scalars \(w_{-1},w_{-2}+e_{-1}\) for each row. These five words
suffice by the [boundary identities](gfn_boundary.md#arithmetic).
Negate the incoming pair and previous second digit at position zero.
At position one only the wrapped third digit changes sign. The same
eight lanes own each row on the next tile. Lane seven updates those
five words after a warp barrier protecting the reads in lanes zero
and one. Block barriers in the next transform precede the next read.
Source and destination images are disjoint, including both parity
buffers. The final in-place inverse owns each column exactly once.
The new block uses 16 KiB of scratch plus 10 KiB for predecessor
data. A block executes 217 block barriers and 32 warp barriers.

## Cost before timing

The [sector model](gfn_boundary.md#storage-and-cost-model) charges
each emitted scalar warp access separately in 32-byte sectors.
One four-tile boundary uses 96 MiB each for field reads and writes
and 32 and 16 MiB respectively for parity. The narrow reads add
\((96+32)/4=32\) MiB, giving 272 MiB. Each middle step uses
192 MiB. A 48-square sample costs \(48(192)+2(192)+248.6702+47(272)\)
MiB with the first and last column passes and final ordinary carry.

| 48 squares | Ordinary | Earlier fusion | Four tiles |
| --- | ---: | ---: | ---: |
| Kernel launches | 192 | 145 | 98 |
| Field and parity sector requests in MiB | 39,584.17 | 36,168.67 | 22,632.67 |

The reduction in modeled requests is 42.824% versus ordinary.
The 353.156 MiB per square difference is equivalent to 1.157 ms
of transfers at 320 GB/s. Root loads, spills and cache behavior
are outside that figure. Splits rise from 202,924,032 to
213,680,640 (+5.30%). The extra two-column evaluations add
332,660,736 inverse butterflies per block of 48 squares. The initial
scale requires 25,165,824 field products. The first 24 barriers of
each strip operate with only a quarter of lanes doing arithmetic.
The timing comparison includes all these costs.

## Arithmetic controls

The [encoder replay](gfn_scaled_digit_host.py) tested shifts 48 and
53 on six odd parts, including 158,025 negative digits and 360 high
sums exceeding signed 32-bit range. All 315,972 encodings, 311,112
ordinary outputs and 1,179,648 CRT lifts agreed. Keeping a stale
scale failed on all 294,912 square coefficients.

The [column replay](gfn_strip_columns_host.py) compared 245,760
forward and inverse outputs with direct evaluation and 122,880
round-trip values with the expected factor 512. It rejected 72
mutations and found 32 distinct banks in every one of 480 tested
warp layouts. The [middle replay](gfn_strip_middle_host.py)
compared 589,824 outputs on 72 full rows with independent zero-padded
16,384-point convolutions. All 7,032 root checks passed and all
24 adverse changes failed.

The [strip replay](gfn_strip_host.py) built synthetic signed inputs
and exercised the generated split at D = 90,999,989 and 77,137,957.
Each D passed 4,194,304 interiors, 262,144 predecessor inputs and
25,165,824 field encodings. All 16 corrupted predecessor words changed
their expected digit. A sanitized run used alternating multipliers
one and three on successive strips.

The [full-width host square](gfn_strip_square.py) used all six
4,194,304-word field arrays at D = 90,999,989. For each field it
ran the actual host-emulated forward and inverse column code,
the two-half middle routine, and the scaled CRT and sequential
carry, with multiplier three throughout. The host completes each
transpose from snapshots of all participating lanes. It processes
one field at a time before the carry. On the device each strip
also needs its own narrow inverse, which has a separate layout test.

For a direct answer let every digit equal d = B/2 − 1 with additive
changes −5, −32,769 and −131,071 at positions 1, 8,191 and 2,105,347.
Writing the changes as e, the coefficient at i before multiplication
by three is

~~~
t (B²/4 − B + 1) + (B − 2) h + g
t = 2i + 2 − L
h = sum of changes through i minus sum of changes after i
g = signed sum of the nine ordered products in e² landing at i
~~~

There are i + 1 positive constant products and L − i − 1 wrapped
ones. The change products wrap once at most. Splitting t at four
retains the formula within signed 128-bit limbs. This oracle checked
all 25,165,824 transformed words modulo their fields, all 4,194,304
signed carried digits, half negative, and all output encodings.
Eight deliberate predecessor mutations failed. The input is a
chosen dense residue at full width. The exponent chain is still open.
An independent integer calculation verified the signs at every
change point, the six distinct supports of the nine change products,
the single negative wrap at position 16,390 and the exact count of
2,097,152 negative output digits.

| Low-priority M4 control | CPU s | Wall s | Peak RSS in bytes |
| --- | ---: | ---: | ---: |
| Encoding | .38 | .56 | 77,578,240 |
| Columns | .54 | .85 | 116,129,792 |
| Middle | .66 | .94 | 138,477,568 |
| Two synthetic strips at full length | 2.62 | 2.97 | 92,487,680 |
| Dense triple square | 4.43 | 4.90 | 245,137,408 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_scaled_digit_host.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_strip_columns_host.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_strip_middle_host.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_strip_host.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_strip_square.py
~~~

## T4 comparison

At D = 90,999,989 the [receipt replay](gfn_compact_replay.py)
verified the 26 source hashes, command, T4, order, exponent words,
GMP seeds, 19 field and parity checkpoints, nine wide comparisons,
mutations, positive timings and release. All times below are ms per
square on the same device, including sample entry and exit. Each
mean uses eight 48-step blocks. The model weights are 110,894,726
mixed and 222,298,111 plain.

| Method | Mixed | Plain | Weighted | Wins vs two-term, mixed / plain |
| --- | ---: | ---: | ---: | ---: |
| Paired | 5.499161 | 5.542026 | 5.527760 | 0 / 0 |
| Two-term | 5.117688 | 5.185287 | 5.162788 | |
| Scaled | 5.245522 | 5.315523 | 5.292225 | 2 / 0 |
| Scaled four-tile fusion | 7.647662 | 7.682257 | 7.670743 | 0 / 0 |

Scaled conversion cost **2.50711% more** than two-term, and fusion
cost **48.57753% more**. The respective two-half increases were
2.213% and 2.801%, then 48.208% and 48.948%. Neither passes the
first-input gates. Retire both implementations at this point.
The middle kernel used 128 registers, zero local bytes and two
resident blocks. The boundary kernels used 128 registers, 16 and
24 local bytes per thread respectively and one resident block.
The trial measures the joint effects of arithmetic, occupancy and
memory traffic. It cannot attribute a specific share to each.

The first build c5b73ae06f53482ba4f15d03d78ce535 identified an
NVCC restriction on runtime indexing of the host prime array.
Using the existing device constant array fixed it. This attempt
closed after 20.45 s with four meter checks. The accepted run took
105.81 s to idle, 31.47 s build and 61.25 s trial, with 30 meter
checks. The combined ceiling-rate estimate was .046292 CU. Both
receipts show zero metered CU, zero remaining assignments and zero
CU/hour. The accepted report SHA-256 is
a2ba4b7407d5a611a9d171b2c5bf55880b858ed96dd661fc97dd7d1da93e454e.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_compact_replay.py --strip-three a31258795e084fbe814ed89a4280dffa
~~~
