# Generating Proth label pairs with one short multiplier

At 100,000,009 digits, the measured depth-one chain used **17.368 ms
of CPU time for a uniform start** and **17.758 ms per subsequent
label**, including drawing the twist and computing its Jacobi sign.
The sample used 12 transitions on one low-priority Apple M4 core.
These timings cover label generation. A working sign predictor and its
cost remain open. [Native generator](proth_pair.cpp) · [Driver](proth_pair.py)

## Chained inputs

The [archived Proth mask](paired_band.md) gave the first surviving
position at or above \(7\cdot2^{24}\) as \(j=117440516\). The driver
replayed the two factor archives and verified the SHA-256 digests of
the initial, intermediate and final masks. The modulus was
\[
 n=1+k2^m,\qquad m=332192752,\qquad
 k=5^{24}(1+6j)=42000001490116119384765625.
\]

At each depth \(h\) start with \(z_0\) uniform in \(1,\dots,n-1\).
For each new independent prime twist \(s_i\) generate
\[
 z_{i+1}=s_i^{2^h} z_i\bmod n,\qquad
 \chi_n(s_i)=(n/s_i).
\]
Use the [integer-weighted law](twist_all.md) below \(2^{128}\).
Sample integers in \([0,2^{128})\) and accept an odd unit prime with
probability equal to its integer weight divided by \(32\cdot2^{128}\).
The weight of 2 is zero. Reciprocity uses \(n\equiv1\bmod4\), so the
driver needs only \(1+k(2^m\bmod s_i)\) modulo the short prime.

The native generator draws a uniform high part in \(0,\dots,k\)
by rejection and \(m\) independent low bits from the OS random stream.
It accepts the concatenation if it lies in the requested range.
Each multiplier is a unit, hence each individual chain label is
uniform on the starting range. Adjacent pairs share a label and
need a dependence-aware analysis for statistical use.

All times below are milliseconds. Each cell reports CPU / wall.
Start was charged once per chain. The transition cost is the mean over
its listed steps. The inclusive column adds the corresponding mean
cost of the pre-sampled weighted twists, primality tests and tags.

| \(h\) | Steps | Start | Power, product and reduction per step | Inclusive per step |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 12 | 17.368 / 17.670 | 14.020 / 14.944 | 17.758 / 18.734 |
| 3 | 4 | 18.007 / 22.216 | 48.481 / 50.737 | 52.538 / 54.838 |
| 7 | 2 | 12.416 / 12.735 | 185.646 / 189.950 | 190.068 / 194.483 |

Native peak resident memory was 209,715,200 bytes. The entire driver,
including archive checks, compilation, controls and native execution,
used 1.400 CPU seconds. Each depth has one short chain. These figures
give a sample for costing a model, with sustained throughput unmeasured.

## Fresh independent pairs

A separate first run drew a new \(z\) uniformly in \(0,\dots,n-1\)
and a uniform 128-bit unit prime at each depth. The table reports a
single pair per depth. The four prime draws and tags together used an
additional 10.256 ms of CPU time. Peak native memory was 209,764,352
bytes. The whole driver used 1.761 CPU seconds.

| \(h\) | Multiplier bits | Draw CPU ms | Arithmetic CPU ms | Pair CPU ms | Pair wall ms |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 255 | 34.852 | 37.611 | 72.463 | 135.638 |
| 3 | 1,023 | 16.994 | 71.948 | 88.942 | 158.479 |
| 5 | 4,091 | 22.235 | 133.623 | 155.858 | 228.513 |
| 7 | 16,384 | 20.228 | 290.140 | 310.368 | 552.139 |

## Reduction and verification

Write \(Q=2^m,\ M=s^{2^h}\). Compute the one product
\[
               X=zM=L+(qk+r)Q,\quad 0\le L<Q,\quad 0\le r<k .
\]
Then \(X=qn+Y\) with \(Y=L+rQ-q\). Since \(z\le kQ\),
\(q\le M<2^{16384}<Q\) for the measured full-size inputs. Thus
\(-n<Y<n\). If \(Y<0\), add \(n\) and decrement \(q\). The division
of the upper part by the 86-bit \(k\) uses only short operands.
The generator reuses its wide buffers throughout each chain.

Outside timed sections the program checks \(0\le Y<n\) and reconstructs
the entire product as \(Y+q+(qk)Q\) on every transition. At each tested
depth it also checks the negative correction and five products at
\(m=32768\) against repeated squaring and generic modular division.
All checks passed. The driver caps native CPU time at three seconds.

The default command runs the short controls. Append `--full`
for four fresh prize-size pairs or `--chain` for the three
short prize-size chains. Fresh randomness and scheduling affect timings.

    nice -n 19 rtk uv run --offline --no-project --with python-flint --python 3.12 python -B proth_pair.py
