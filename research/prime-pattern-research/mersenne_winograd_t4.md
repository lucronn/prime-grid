# T4 comparison of the four-product radix-five transform

The four-product code saved **0.521%** in the main loop at
one 117,146,371-digit candidate. It won 12 of 24 pairs. The
first eight pairs favored stock, and both isolated kernels
took longer with the change. Credit **zero incremental saving**
in the discovery estimate. A second implementation verified
the arithmetic checks and prices offline.

| Measured stage | Original 10M | Four products |
|---|---:|---:|
| Initial steps and copies, s | 0.94416 | 0.93751 |
| Main 6,144 squares, s | 48.67702 | 48.42336 |
| Five updates, s | 0.32318 | 0.32060 |
| Terminal read, s | 0.24822 | 0.29555 |
| Final three checks, s | 26.24971 | 26.13422 |
| Active total, s | 76.44229 | 76.11123 |
| Isolated forward middle, ms | 1.32826 | 1.35210 |
| Isolated inverse middle, ms | 0.82092 | 0.83793 |

Active time fell 0.433% (1.00435×). The main-loop speed
ratio was 1.00524×. Removing any one pair gave 0.194–0.645%
saved. The paired median was −0.051%. When stock ran first,
the main total fell 0.183%. When the four-product variant
ran first, it fell 0.860%.

| Timing group | SM clock MHz, stock / new | Main saving | Projected days with serial replay, stock / new |
|---|---:|---:|---:|
| Pairs 1–8 | 1,006 / 1,011 | −0.303% | 37.208 / 37.305 |
| Pairs 9–16 | 804 / 817 | 0.111% | 38.877 / 38.835 |
| Pairs 17–24 | 558 / 589 | 1.571% | 43.656 / 43.034 |
| All pairs | 790 / 806 | 0.521% | 39.914 / 39.724 |

Memory clocks stayed at 5,000 MHz. The largest gain
coincided with the largest difference in sampled processor
clocks. The mean of each isolated stage worsened by 1.79%
and 2.07% respectively, with opposite signs across lead
orders. Isolation ran at much lower processor clocks
(327–363 MHz averaged by stage and arm). Both middle
kernels used two fewer registers per thread, from 74 to
72 and 80 to 78 respectively. Both reported zero local
bytes, 5,120 shared bytes per block and 128 threads. PTX
lengths fell by 5,741 bytes in each direction. Resource
counts for the other seven kernels matched.

The projected mean span cost fell from 3,061.213 to
3,045.263 seconds. At these rates a clean negative test
with proof and serial replay would save 0.474% (1.00476×).
The shift in clocks and varying sign across windows leave
the sustained effect open. Even transferring the full
0.521% main difference to the whole [conservative 10M window](mersenne_radix_five.md#checked-base-3-intervals)
at its original 41.79–41.93% cost share would change
modeled Mersenne main work by about 0.22%. The experiment
gives no new information on prime incidence. It covered
6,272 advances per plan after the seed.

## Design and comparison

On December 20 the [paired driver](mersenne_winograd_t4.py)
tested two resident 10M plans in one Colab T4 process using
\(p=389151821\), separate buffers, two streams, no graphs,
width 1,024, height 512 and two lines per carry group.
The sole arithmetic change is the
[four-product code](mersenne_folded_correction.md#four-product-butterfly)
for the 61-bit radix-five transform. Each plan gets its own
compiler flag for exactly two kernels. The runner records
the flag and a 64-bit fingerprint of the generated PTX before
any register cap. The other kernels share their cache keys.

The primary measure was the total main-loop time for 24
matched pairs of 256 squarings. After loading a dense seed
at step 30 the plans first ran 128 steps. They then advanced
6,144 more, alternating in the order 0, 1, 1, 0, 1, 0, 0, 1
for the leading plan, repeated three times. The other plan
follows immediately on the same steps. This balances first
position through quadratic drift in pair number. A queue
drain and clock reading every 64 steps are inside the timer.
Each sequence runs continuously across pairs. The blocks
therefore share a thermal history and arithmetic trajectory.

Both plans paid for the same [three checks](mersenne_direct_checks.md#price-at-the-native-proof-spacing).
Active time includes the initial arithmetic, accumulator copies,
main blocks, five product updates, terminal read, and final rows
0 through 2 with their comparisons. The fourth row checks the
ordinary identity as a diagnostic. The price excludes that
row, setup, seed transfers, cross-checks, digesting and disk I/O.
The GPU also executed [isolated timings](mersenne_winograd_t4.hpp)
after all checks, with 24 pairs of 64 launches per direction on
fixed inputs. These use a single queue and exclude the cost of
making the input. They measure a different workload from the
two-stream arithmetic and cannot be added to the main savings.

To price one clean negative probable-prime screen, project
371 main gaps and 370 updates per span, average 127.0751953125
initial steps, and 1,024 spans. Both arms receive the same
313,844.79 seconds for native proof construction, independent
CPU verification and a terminal GCD, using the
[earlier concurrent 11M price](mersenne_crossover_t4.md#full-test-projections)
for the native proof. Timing subsets change only the main
rate. This projection omits retries and any eventual prime's
deterministic proof. The [range restriction](mersenne_radix_five.md#reconstruction-limits)
of the original 10M reconstruction still applies.

## Two other arithmetic changes

### Permuting width lines once

In a separate-buffer transform put \(H=512,\ W=1024,\ M=9,10,11\).
Write \(M=dR\) with \(R\) odd and \(B=dH\). The existing middle
input loads element \(i=m+dj\) at height \(y\) from logical line

\[
g=b+B((j-bB^{-1})\bmod R),\qquad b=y+mH,\quad 0\le b<B.
\]

The inverse sends the element back to this line. Store the
line at physical address

\[
\sigma(g)=(g\bmod B)+B((gB^{-1})\bmod R).
\]

The second term is \(Bj\) since \(g\equiv Bj\bmod R\), so
\(\sigma(g)=y+iH\). This is a permutation, and one lane of
the carry pass can reuse a single index for its eight columns
and two fields. Apply it to the width-side scratch reads and
writes, including the standalone first and last kernels.
Carry dependencies, digit sizes and weights use the logical
line. The middle reads in order and the inverse omits both
the register rotation and any row rotation in shared memory.

The [address replay](mersenne_width_order.py) compiled the
four patched pointer functions from each field, with a tagged
32-bit word per element. It verified the destinations against
the original line map at all three sizes, with 8 and 16 columns
per tile, both directions and both fields. This covers
125,829,120 tagged positions. The test exercises index
arithmetic, excluding the device compiler and arithmetic on
the elements. The M4 used 1.09 wall and 0.90 CPU seconds with
101,777,408 bytes peak RSS.

One option now uses direct transposed stores. At 128 threads
and eight columns, aligned full-width accesses request eight
32-byte sectors per warp in the 31-bit field and 16 in the
61-bit field in each direction. At 16 columns a direct store
doubles the 31-bit sector count. The eight-column layout
could remove the local transpose, which uses seven workgroup
barriers per 61-bit middle and three per 31-bit middle here.
The sector count assumes a single vector instruction per
pair and counts requested sectors, excluding cache effects.
PRPLL already supports direct stores with an explicit row
rotation. Compare the new and existing maps with identical
tile choices before attributing a gain to this permutation.

### Shared edges for the 11M plan

The [radix-11 prototype](mersenne_rader11.cl) pairs opposite
input indices using \(g_i=3^i\bmod11\) for \(0\le i<5\).
Since \(g_i g_j=g_{i+j\bmod5}\), the even and negative odd
coefficient matrices both have the form \(H_{ij}=h_{i+j}\).
Put \(a=\sum h/5\) in the field and choose centered integer
representatives \(d_i=h_i-a\). Here both deviation vectors
sum to exactly zero over the integers. Thus

\[
 (Hx)_i=a\sum_j x_j+\sum_{j\ne i}d_{i+j}(x_j-x_i).
\]

Each unordered pair shares its product across two accumulators
with opposite signs. Two sets of ten edges plus two common
products replace 42 wide products with 22 per scalar transform.
Across two passes this saves 41,943,040 wide products per 11M
square, at the cost of extra differences, accumulator additions
and live values.

For \(M_{61}=2^{61}-1\) and \(U=M_{61}+7\), each five-element
vector lies in an interval of width \(2U\). Center it to bound
the deviation contribution by \(U\sum |d_j|\). The signed
reference uses a common bias divisible by \(M_{61}\), and the
unsigned implementation shifts each edge and compensates in
the initial row values. Final raw sums before optional scaling
lie between \(0.03795M_{61}^2\) and \(2.93994M_{61}^2\).
Even at scale eight the results fit unsigned 128 bits after
intermediate modular wrap. The [CPU checks](mersenne_rader11.py)
covered 2,048 endpoint combinations and 4,096 seeded inputs
against the signed reference, direct DFT, stock and inverse
in two compiled modes. The M4 repeat used 0.59 wall and 0.55
CPU seconds with 64,897,024 bytes peak RSS. Register use and
GPU speed remain open.

## Verification and receipts

Both plans matched the live GMP reference at steps 27 and
30 and on an unequal product. The seed, product, terminal
step 6,302 and all three saved accumulators matched the
six archived SHA-256 values from the [prior test](mersenne_direct_checks.md#second-exponent-on-a-t4).
All eight row comparisons passed. Altering a digest,
reusing the same PTX fingerprint, mislabeling a compiled
plan, changing the block or isolated order, and dropping a
product or identity comparison each triggered rejection.

The [report](<../experiments/short-transform-332268407/race/cuda-389151821-winograd/report.json>)
and release receipt (local file `budget.json`)
record a Tesla T4 with driver 580.82.07, g++ 13.3.0,
87.898 s compilation, and 221.097 s resident runtime
including 13.228 s for GMP. Allocation through confirmed
release took 331.783 s. At 1.32 CU/h this is 0.12165 CU.
The balance at release had fallen by 0.08573 CU to
283.36159 CU. A fresh meter read returned zero assignments
and zero CU/h. The [controller](mersenne_native_t4.py)
requires the saved hashes. The 573,858-byte archive was
regenerated byte for byte.

- Source archive `537c259e0db029218623705fb1802df96063fd7ee230c77da579ea66d27ac332`
- Worker `687127cbef0b5dcd6fa0fa7f23377a1376c91b707705edac8b22d0a4e846185d`
- Report `0ccafc3fe22fecb1cc2a088ad6ced25a5da2e63fa48e627a20724f22bc937c8e`

Recheck the saved run and the CPU prototypes locally.

~~~sh
rtk proxy nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_native_t4.py --winograd --verify
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_width_order.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_rader11.py
~~~
