# Why fewer instructions can carry a larger encoded distance

## Native check · December 21, 2026

The [centered middle comparison](gfn_carry_mid.md) removes
**3.252009% of warp visits** against the lane-negative
control. Its encoded distance sum rises **4.487960%**.
Most of that difference follows the spacing between
neighboring integer multiplies. The actual waiting time
depends on which other warps can issue.

The [independent replay](gfn_carry_mid_cost.py) locates
the instruction bytes from each sm_75 assembly listing
in its cubin. It reads bits 105–108 for distance and
116–121 for the dependency wait mask. Count a successful
first poll at each active leader, the held inverse under
forward setup, and the six high and five low fields in
the middle. Omit the common grid barrier. The script
subtracts skipped spans from the full loop counts using
the actual branch addresses. Both multipliers and both
timing shifts agree.

| Metric per internal step | Control | Centered |
| --- | ---: | ---: |
| Warp visits V | 134,402,568 | 130,031,784 |
| Encoded distance D | 307,902,952 | 321,721,512 |
| Nonempty wait masks | 6,209,488 | 6,209,136 |
| Total set bits in wait masks | 6,344,304 | 6,344,304 |
| IMAD followed by either multiply | 23,352,032 | 27,784,608 |
| IMAD.HI followed by either multiply | 11,406,528 | 15,998,496 |

### Structural test

Use only the exact opcodes IMAD and IMAD.HI as the two
multiplies. At every adjacent pair of these instructions,
the first has encoded distance at least two for IMAD
and exactly four for IMAD.HI. This includes 5,591,488
and 6,442,720 high-to-high pairs respectively, all
without the preceding destination among the next explicit
source registers. The spacing therefore also occurs
without an immediate explicit read of that result.

Count each such pair at its first instruction, even in a
long run. Call the number starting low L and the number
starting high H. With \(A=L+3H\), record the remaining
signed term \(B=D-V-A\). This accounting assigns one
unit per visit, then the observed minimum extra spacing
on the measured pairs. Distance-zero counts agree in
each role. The spacing condition was checked on these
binaries. A new compiler schedule requires a fresh check.

| Centered minus control | V | D | Wait sites | A | B |
| --- | ---: | ---: | ---: | ---: | ---: |
| Carry | 0 | +458,688 | 0 | +458,176 | +512 |
| Forward | −683,936 | +1,550,560 | +225,632 | +3,995,552 | −1,761,056 |
| Inverse | −983,488 | +2,101,792 | +89,408 | +4,112,768 | −1,027,488 |
| Middle | −2,703,360 | +9,707,520 | −315,392 | +9,641,984 | +2,768,896 |
| Total | −4,370,784 | +13,818,560 | −352 | +18,208,480 | −19,136 |

The aggregate residual is small because the two column
changes largely cancel the middle change. The wait
masks exhibit a similar cancellation across roles.

### Opcode counts versus scheduling

Only four middle opcode counts change. IMAD.HI gains
3,244,032 visits and SHF.R.S32.HI loses as many. LEA
gains 2,523,136 and IADD3 loses 5,226,496. Plain IMAD
keeps 20,418,560 visits but contributes **4,435,968**
extra distance. To see whether counts explain the
total, keep each role and opcode's mean distance fixed
and price both histograms at those same means. For
an opcode present on just one arm use its observed
mean. Compute on both bases using exact rational numbers.

| Per-opcode mean taken from | Count effect | Remaining within-opcode effect |
| --- | ---: | ---: |
| Control | +2,657,922 | +11,160,638 |
| Centered | −16,373 | +13,834,933 |

The numbers are rounded to the nearest distance unit.
Both choices attribute most of the excess to the change
of distance within the opcode categories. This includes
changes in operand types, register allocation and ordering.

### Ranking sensitivity

For a common price \(V+\lambda(D-V)+wW\) with W the
number of nonempty waits, the centered change is
\[
 -4,370,784+18,189,344\lambda-352w.
\]
At zero wait price the crossover is
\(136587/568417=0.240293658\) to nine decimals.
Smaller distance weights favor the centered schedule.
Charging set wait bits instead cancels that term for
all prices. These aggregate thresholds leave placement,
poll failures and actual latency unmeasured.

Holding V and B fixed would require removing more than
75.89% of the additional A to win on D as well. A useful
next trial would interleave independent work between
high multiplies and repeat the full role accounting.
Any extra visits and shifts in B must enter that test.
The [campaign projection](gfn_skip_weave.md#campaign-sensitivity)
retains 0% elapsed credit and 1× speedup from this change.

### Replay

Use the two native build roots containing control_one
and both_one, then control_four and both_four.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_cost.py "$one_root" "$four_root"
~~~

On the M4 the replay used 0.12 CPU and 0.14 elapsed
seconds, peak 31,047,680 bytes. Including the preliminary
read-only probes, 0.81 CPU and 1.00 elapsed seconds
at the same peak. No device time used in this analysis.
