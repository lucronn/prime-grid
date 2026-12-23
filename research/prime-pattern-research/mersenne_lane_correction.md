# Exact correction in a 10M carry thread

On December 20, 2026 the CPU replay recovered **94,371,840**
full-width coefficients in nine structured cases. The shortest
auxiliary transform has one eighth as many real positions as
the primary transform. It covers 161,641 archived exponents for
squares, including 57,954 for which it also covers unequal
products. A [T4 component trial](#t4-component-trial) priced
the five-byte implementation at an extra 0.280 ms per square
against a projected allowance of 0.634 ms in the first band.
The [integrated T4 measurement](#integrated-t4-result)
supersedes that projection. The corrected arm took **27.42%
longer** across 8,320 advances with checking. Retire this
implementation for the discovery schedule.

## Arithmetic and certified input range

Use the [quarter-length derivation](mersenne_folded_correction.md)
with \(N=10\cdot2^{20}\), \(Q=(2^{31}-1)(2^{61}-1)\),
\(P=2^{19}-1\), \(p=wN+r\) coprime to \(N\), and
\(35\le w\le38\). The phase is \(F_i=(-pi)\bmod N\).
For each digit allow an extra \(T=2^{25}\) in magnitude above
\(H(1+[F_i<r])\), where \(H=2^{w-1}\). This includes the
carry left in the high digit and accommodates multiplication
by three after the convolution.

Write \(f=F_k\). The exact maximum modulus of a raw coefficient
on this enlarged input box is
\[
 C_T(f)=C(f)+(2HT+T^2)(2N-1-f)
                 +2HT\{r+\max(0,r-f-1)\}.
\]
Here \(C(f)\) is the [balanced maximum](mersenne_folded_correction.md#sharp-limit-for-balanced-squares).
For \(i+j=k\bmod N\), the multiplier is \(1+[F_i>f]\).
Summing this over the whole phase permutation gives \(2N-1-f\).
Restricting to \(F_i<r\) gives the expression in braces.
Expand both enlarged magnitudes and use symmetry for the two
linear terms. Taking all digits at their negative endpoints
attains the bound simultaneously. The function is nonincreasing
in \(f\), including the downward step when the scale halves.
It increases with \(p\) at each fixed width. The program
checks the width transitions separately.

### Fold and decode

Let \(D=8,4,2\), \(m=N/D\). Weight the input by
\(2^{F_i N^{-1}\bmod19}\) in the field modulo \(P\), add all
positions equal modulo \(m\), then convolve cyclically. A
square can use the diagonal parity bit to lift its primary
residue to \(U=2Q\). Otherwise \(U=Q\). Use the unsigned
representative \(a_k\) and write \(c_k=a_k+U d_k\).
Subtract the weighted fold of \(a_k\). In bucket \(i\)
divide by \(U2^{(F_i\bmod m)N^{-1}\bmod19}\). The remaining
word equals
\[
 \sum_{k\equiv i\bmod m} d_k 2^{z_j}\pmod P,\qquad
 j=\lfloor F_k/m\rfloor,\quad z_j=jD^{-1}\bmod19 .
\]
The \(j\)'s are a permutation because \(p\) is coprime to \(D\).
The sorted positions tile 19 bits. In phase order, the shifts
are 0, 12, 5, 17, 10, 3, 15, 8 for eight slots, 0, 5, 10, 15
for four, and 0, 10 for two. The first \(19\bmod D\) phase
slots each have one more bit than the others.

Add a midpoint bias \(b_j=2^{\text{bits}_j-1}\) in each slot.
Require \(C_T < (b_j-1)U\) for the wider slots and
\(C_T < b_jU\) for the shorter ones. Then all biased digits
fit, and a wide digit rules out both the all-zero and all-one
words. The [oracle](mersenne_lane_correction.py) rejects an
invalid range before decoding. At the prime exponent 377,356,313,
negative balanced endpoints give eight true quotients
\((2,2,2,2,1,1,1,1)\) in phase order. Ignoring the range
test gives \((3,2,2,-2,1,1,1,1)\) despite a nonzero packed word.
Three more boundary violations reproduced this failure mode.

The auxiliary paired binary length is \(2^{20}/D\). All
three lengths divide \(P+1\), including the limiting
\(2^{19}\) for two slots. Since \(P=2\bmod5\), the
[Python implementation](mersenne_radix_five.py) uses the same
two quadratic factors as the primary 31-bit transform.

### Carry width

Let the primary CRT representative be
\(B=t(2^{31}-1)+a\), with \(a\) the M31 residue and
\(|B|<Q\). Set \(s=[B<0]\). For a parity lift increase
\(s\) by the low bit of \(B+sQ\) XOR the target parity.
Then \(h=s+(U/Q)d\) gives \(c=B+hQ\). The sign test must
treat \(t=-1,a=2^{31}-1\) as zero. The M19 fold of this
representative uses \(2^{31}-1=4095\) and \(Q=61425\)
modulo \(P\). Reduce \(t\) first.

Use the identity
\[
 c=(t-h)(2^{31}-1)+a+h(2^{92}-2^{61}).
\]
The first two terms, scaled by 1 or 3 and added to the incoming
carry, fit signed 96 bits. For digit width \(b\) add the scaled
\(h(2^{92-b}-2^{61-b})\) to the outgoing carry. Even the
temporary low word of width \(w+1\) is unaffected by the
removed high term. Use the corrected carry for the next digit.

For the inductive bound let \(\lambda=1+T/H\).
The power in the balanced envelope satisfies
\(\lceil(2r-f)/N\rceil\le1+[f<r]\), so
\(|c|/2^b<N2^w\lambda^2\). Also
\(3N\lambda^2\le31,580,280<T-4\). For incoming magnitude
below \(K=(T-4)2^w\), either temporary carry is bounded by
\(31,580,280\cdot2^w+K/2^w+2<K\). Adding a neighbor's
carry to the temporary low word changes the high word by
less than \((K+2^{w+1})/2^w+1/2<T\). This closes the
digit bound. \(K+2^{w+1}<2^{63}\). The absolute high
correction is bounded by
\(3(10,526,760\cdot2^{38}+2^{57})2^{92}/Q<2^{63}\).
A device port must use unsigned shifts and a signed final
product. These bounds address arithmetic on valid input digits.

## Layout and coverage

The [address replay](mersenne_lane_layout.py) checked all
5,242,880 pairs in the separate-buffer plan. For line \(g\),
lane \(u<128\), slot \(i<8\), column \(x=u+128i\), the pair
is \(q+2^{20}((g-q)\bmod 5)\), with
\(q=1024x+(g\bmod1024)\). Incrementing the slot advances
the digit by \(5N/8\bmod N\). Thus all the members of a fold
are available in the same thread after the inverse width
transform. Immediately before the next forward width transform
the thread also has the input digits to fold. A separate
full-size array of raw coefficients can be avoided.

For \(D=4,2\) reduce the column modulo \(1024/D\) and keep
the line. For \(D=8\) use a width of 256, line \(g\bmod2560\)
and column \(2u+(\lfloor g/512\rfloor\bmod2)\). For square
parity each source lane can publish one byte. The two candidate
digits differ by \(N/2\) and only the one with phase below
\(N/2\) contributes. The replay checked the reverse lookup
of every bit. Old and new parity planes must be distinct.

For the [stock carry buffer](<../experiments/short-transform-332268407/race/checked-prpll/src/Gpu.cpp#L1483>)
at WMUL 2, the shuttle uses 20 MiB of 40 MiB plus 8 KiB.
Five bytes per pair give 3.125, 6.25 or 12.5 MiB per surface.
For eight and four slots the active carry data fit with disjoint
inverse and forward surfaces plus two 640 KiB parity planes.
Two slots require same-lane replacement with a separate 5 KiB
staging area for the group redoing lines 0 and 1. The storage
calculation is limited to the carry pass. The GPU implementation
still needs stream ordering, transform scratch, seed handling,
and the materialized endpoints. For a standalone carry, group
columns differing by \(1024/D\) and retain a separate carry
chain for each, restoring the original carry output indices.

The December 20 [inventory](mersenne_folded_correction.py)
contains 788,011 exponents above 369,177,120 through 408,944,640.
Use the shortest sufficient transform for each operation.
Limits below are rounded down to odd exponents and capped
at \(39N-1\).

| Last odd exponent | Square fold | Extra parity | Product fold | New exponents | Cumulative |
|---:|---:|:---:|---:|---:|---:|
| 372,090,651 | 8 | No | 8 | 57,954 | 57,954 |
| 377,339,783 | 8 | Yes | 4 | 103,687 | 161,641 |
| 384,555,393 | 4 | No | 4 | 143,248 | 304,889 |
| 389,800,833 | 4 | Yes | 2 | 104,369 | 409,258 |
| 408,944,639 | 2 | No | 2 | 378,753 | 788,011 |

The eight-slot square bands contain 60,333,146,189,641 steps.
Relative to 306,578,550,867,069 steps in the conservative 10M
range, this is 19.68%. Applying the [earlier size-sensitive
work shares](mersenne_crossover_t4.md#limits-on-extrapolation)
puts their share of the modeled Mersenne main work at 8.22–8.25%.
The arithmetic coverage has no measured effect on prime odds.

## Validation and cost

The small oracle ran all three packed transforms, including
unequal products and the parity lift. All 11,520 coefficients
matched direct sums. Of these, 5,667 exceeded half the primary
modulus in absolute value and 3,313 exceeded the signed 96-bit
range. The scale-1 and scale-3 carry paths matched reduced
integer products. All 2,592 carry boundary probes passed and
24 deliberately broken conjugation variants failed. Independent
checks confirmed the slot tilings, slack bound and carry bridge.

The [full-width C++ replay](mersenne_lane_replay.cpp) uses a
32-bit low plane and an 8-bit high plane for every pair of M19
residues, with one unpacked binary row in scratch per pass.
It sums the five row products directly, using two forward
passes and one inverse on unequal inputs. For an endpoint
vector enlarged by \(T-1\), the independent exact reference
counts complementary phase pairs using triangle counts at
\(f\) and \(f+N\). The second operand for products is the
negated vector with one subtracted at position zero. The
reference supplies the primary residues. All nine full M19
convolutions and decodes matched, with 48,516,205 coefficients
outside signed 96 bits. A complete GPU chain on evolving
residues has yet to be run.

The [price calculation](mersenne_lane_layout.py) takes the
[49,280-step trial](mersenne_crossover_t4.md) at 389,151,821
and assumes the same measured per-step prices for each example.
For the other bands it selects the largest archived exponent
matching the trial's seed phase 5 and initial block of 128
steps. It recomputes the number of blocks, products, checksum
squares, native proof and serial replay. Charge one terminal
GCD on 10M. Price the extra transform in proportion to bytes
per scalar at the 10M square rate, adding one sixteenth of a
byte per digit for parity when needed, with 1.5 times the
square rate for products. The measured width of the primary
representation is 12 bytes per scalar. This proxy omits any
extra cost for normalizing, address arithmetic, packing,
synchronization, lost occupancy or retries beyond that byte
charge. The two timing halves show sensitivity to the original
GPU clock history.

| Exponent | Standard days | Corrected days | Projected saving | Speed ratio | Saving by half |
|---:|---:|---:|---:|---:|---:|
| 371,326,717 | 41.271 | 39.413 | 4.50% | 1.0471× | 2.59%, 6.34% |
| 376,569,629 | 41.850 | 40.151 | 4.06% | 1.0423× | 2.14%, 5.91% |
| 383,909,501 | 42.661 | 41.674 | 2.31% | 1.0237× | 0.35%, 4.19% |
| 389,151,821 | 43.240 | 42.436 | 1.86% | 1.0190× | −0.11%, 3.75% |
| 408,026,909 | 45.326 | 46.264 | −2.07% | 0.9797× | −4.12%, −0.11% |

At the measured exponent charge 384,213.075 squares and 1,138
products per average span including the checks. The model
adds 177.740 s against 245.632 s available after the terminal
charge. At six bytes per pair the projected saving falls to
0.97%. At eight it becomes a 0.80% loss. Drop the two-slot
square as a speed candidate and keep it as a product fallback.

The first implementation target was the eight-slot plane at
371,326,717. It covers both products and squares without
parity. The total break-even price of the extra work per
square, with products charged as 1.5 squares, is 0.634 ms
pooled and 0.448 ms using the first timing half.

### Reproduction

The three final low-priority M4 runs used 0.83, 1.34 and
3.79 CPU seconds respectively with 20.7, 114.3 and 133.7 MB
peak RSS, including compilation for the C++ run. No GPU or
Colab allocation was needed. The previous 31/61 controls,
quarter-length oracle and archived crossover replay passed.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_lane_correction.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_lane_layout.py
rtk proxy nice -n 19 clang++ -std=c++20 -O2 -Wall -Wextra -Werror mersenne_lane_replay.cpp -o /tmp/mersenne_lane_replay
rtk proxy nice -n 19 /tmp/mersenne_lane_replay
~~~

## T4 component trial

On December 20, 2026, the [CUDA replay](mersenne_lane_t4.cu)
at \(p=371326717\) used the full 10M digit count. The input
places every digit at its negative endpoint with slack
\(2^{25}-1\) and adds one at digit zero. The host supplied
canonical M31 and M61 residues from the exact weighted sum.
The device computed the [binary transforms](mersenne_lane_binary.cuh),
the five-row product, and the [paired carry](mersenne_lane_carry.cuh).
Each low digit takes zero incoming carry and each high digit
takes the low digit's carry. The output includes the carry to
the next pair and the weighted fold before propagation.

All 12 device buffers matched the [independent direct sums](mersenne_lane_expected.py)
byte for byte by SHA-256. This checks packed and wide input,
inverse, digits, outgoing carries and provisional next plane,
plus two centered baseline buffers. The centered control
measures the common workload even where its uncorrected
primary residues alias. A separate CPU emulation checked
2,621,440 complex row outputs on structured and adversarial
inputs. The tests use a fixed operand. A full chain needs
the actual primary transforms, propagation between pairs,
rebuilding the plane after propagation, and unequal products.

The device warmed up for 384 calls. Each of 24 matched rounds
timed six batches of 48 calls using CUDA events. Each variant
preceded the control in 12 rounds and followed it in 12.
Memory ran at 5,000 MHz. The compiler reported zero spills.
The centered and corrected carries used 72 and 96 registers.
Binary passes used 55–64 registers and 32 KiB shared memory.

| Timed arm | Mean ms | Mean SM MHz |
|---|---:|---:|
| Centered carry | 1.102060 | 1308 |
| Packed transform and corrected carry | 1.382481 | 1265 |
| Wide transform and corrected carry | 1.462312 | 1275 |
| Packed transform alone | 0.254386 | 1286 |
| Wide transform alone | 0.317919 | 1299 |
| Packed corrected carry alone | 1.130121 | 1280 |

The packed increment averaged **0.280421 ms**, median
0.279979 and range 0.274884–0.285567. The two halves gave
0.280117 and 0.280725 ms. Grouping by which arm ran first
gave 0.280359 and 0.280484 ms. The packed carry increment
was 0.028062 ms measured directly, versus 0.026035 ms
inferred by subtraction. Wide added 0.360252 ms on average.
Packed won in all 24 rounds. Each layout beat the earlier
0.448 ms allowance in every round. These repeat measurements
describe one device session.

### Sensitivity to sustained clock speeds

Use the [archived crossover](mersenne_crossover_t4.md) at
389,151,821 to price the primary work at 371,326,717.
An average span includes 366,754.747 squares and 1,087
products. Counting products as 1.5 squares gives 368,385.247
equivalent squares against 233.616 s of margin after the
terminal charge. The packed measurement uses 103.303 s.
The table includes native PRP proof work and serial independent
replay for a clean negative. It assumes the earlier 10M and
11M timings transfer to the new exponent. The stress case
multiplies the whole increment by the ratio of the new full
arm's mean SM clock to the earlier 10M mean in each group.
Memory traffic, runtime power limits and fusion can change
this scaling. The two scenarios are sensitivity tests.

| Packed scenario | Increment ms | Standard days | Corrected days | Saving | Speed ratio |
|---|---:|---:|---:|---:|---:|
| Direct transfer | 0.280421 | 41.27072 | 39.72627 | 3.7422% | 1.03888× |
| Clock stress, pooled 715 MHz | 0.496198 | 41.27072 | 40.66837 | 1.4595% | 1.01481× |
| Clock stress, first half 721 MHz | 0.492006 | 40.40084 | 40.59484 | −0.4802% | 0.99522× |
| Clock stress, second half 709 MHz | 0.500463 | 42.14069 | 40.74225 | 3.3185% | 1.03432× |

The wide version costs 0.642180 ms in the pooled stress
case and loses 0.0848%. The packed version leaves 0.138 ms
for integration in that case. This motivated testing the
packed layout in the full driver.

The 57,954 exponents in this first band represent
21,479,729,580,588 of 306,578,550,867,069 eligible 10M
steps. At the earlier 41.79–41.93% share for 10M, this is
2.93–2.94% of modeled Mersenne main work. Dividing the
projected span savings of 130.313 or 50.824 s by the
3,189.509 s baseline gives 4.086% or 1.593% before common
proof costs. Uniform transfer within this band would save
about 0.120% or 0.047% of Mersenne main work at equal odds.
The separate reciprocal search uses different arithmetic.
The [subsequent integrated run](#integrated-t4-result)
lost all eight comparisons. Credit zero discovery savings.

### Carry interface

The [layout check](mersenne_lane_layout.py) found a way to
avoid a separate transpose when moving to native register
order. Store logical pair \(j\) at
\[
 (j\bmod5)2^{17}+128(j\bmod1024)+
       (\lfloor j/1024\rfloor\bmod128).
\]
This gives 128 consecutive slots per primary line. Native
register \(i\) advances the pair by \(5iM\bmod8M\), so
both phases advance by \(-i\bmod8\) from the first native
slot at this exponent. The timing harness uses \(+3i\bmod8\)
in its synthetic order. All 5,242,880 pairs passed.

For thread \(t=16h+s\) the forward first butterfly takes
lane \(\lfloor t/64\rfloor\) and index \(4s+(h\bmod4)\).
At the inverse last butterfly use frequency
\(2s+(h\bmod2)\) and column \(\lfloor t/32\rfloor\).
In the first shared exchange XOR the low four pair-address
bits with bits 2–5 of the shared row. In the last exchange
use row bits 4–7 instead. Each half warp accesses 16
consecutive global slots at the boundary and 16 distinct
bank pairs in the changed shared exchanges. The address
test exhausted all 32 tiles of a binary row and checked the
permutations on both sides. Device timing covers the earlier
natural-order interface. The [changing-input replay](#changing-input-replay)
checks the native ordering and final carries.

### Replay and cost

The [controller](mersenne_lane_t4.py) verifies the
[saved report](<../experiments/short-transform-332268407/race/cuda-371326717-lane/report.json>)
against SHA-256
`b206c026da34f79acb753e971af0ed5874850dbff34dfae0bbef14804b116595`,
compares all five archived sources to the
allocation receipt (local file `budget.json`),
rebuilds the independent CPU reference and checks the
schedule. An independent reconstruction from the raw packet
and prior visits agreed on the costs and timing splits.
Compilation with NVCC 13.0.88 and g++-13 took 8.075 s.
The trial process took 9.844 s. The assignment through
confirmed release took 36.312 s at 1.32 CU/h, an estimated
0.01331 CU. The observed balance delta was zero on release.
A fresh query confirmed zero assignments and zero CU/h.
The M4 offline verifier used 0.77 CPU seconds and 53.6 MB
peak RSS. The address check used 0.29 CPU seconds and
42.4 MB peak RSS.

~~~sh
rtk proxy nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_lane_t4.py --verify
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_lane_layout.py
~~~

## Changing-input replay

On December 20 the [CPU chain](mersenne_lane_chain.cpp)
tested \(p=371326717\), or 111,780,481 decimal digits.
For two independent streams of perturbations (seeds 391 and
57,954), put x near the negative endpoints and y near the
positive endpoints. Only odd positions use the extra slack.
Compute the [M31 and M61 planes](mersenne_lane_primary.hpp)
from the logical digits. The primary implementation multiplies
packed spectra and adds back the odd-odd term with a shift.
The [M19 code](mersenne_lane_rows.cuh) evaluates the even
and odd products separately. It uses the same row and carry
arithmetic as the device implementation, with a radix-two
CPU transform in the binary dimension.

The [native carry](mersenne_lane_native.cuh) accepts both
representations of field zero and scales by one or three
after recovering the missing multiples of \(Q\). Process
5,120 primary lines in order. Rotate incoming columns at every
multiple of 1,024 lines and redo the first two lines after
the cyclic carry arrives. Fold the final digits in native
order. Check the result against a separate sum in logical
order and feed the emitted plane directly into the next
operation. The [GMP oracle](mersenne_radix_integer.hpp)
checks all 371,326,717 bits after every operation.

| Operation in order | High positions beyond centered CRT | High digits using slack | Result low 64 bits |
|---|---:|---:|---|
| x ← xy | 5,242,880 negative | 473 | 5235c41ec4875242 |
| y ← 3y² | 5,242,880 positive | 1,334 | 99f11680abfd4d74 |
| y ← y² | 0 | 0 | cf0f41b1a8a82bf8 |
| x ← xy | 0 | 0 | e1f12f4a4026074e |

For scale \(s\), high width \(b\), temporary high digit
\(d\) and outgoing carry \(v\), count a definite alias if
\(\lvert 2^b v+d\rvert > sQ/2+2^{60}\). The intervening
low-to-high carry has magnitude below \(2^{60}\), so this
counts a lower bound. All wraparound carries were nonzero.
The main run took 11.46 CPU and 11.62 wall seconds, peak
RSS 997,851,136 bytes on one low-priority M4 thread,
excluding compilation. Small direct sums checked 28,320
primary coefficients. A separate signed 128-bit oracle
checked 65,536 digits and 32,768 outgoing carries with
undefined-behavior instrumentation.

~~~sh
rtk proxy nice -n 19 clang++ -std=c++20 -O3 -Wall -Wextra -Werror -isystem /opt/homebrew/include mersenne_lane_chain.cpp -o /tmp/mersenne_lane_chain -L/opt/homebrew/lib -lgmp
rtk proxy nice -n 19 /tmp/mersenne_lane_chain
~~~

## Matched PRPLL experiment

The [resident driver](mersenne_lane_integrated.py) runs
the previous 11M control and the corrected 10M plan on the
same T4 at exponent 371,326,717. Both use separate buffers,
one stream, CUDA graphs, two lines per carry group and one
ordinary Gerbicz check. The 10M plan uses the experimental
[five-row M31 transform](mersenne_radix_five.md) and a
[new carry kernel](mersenne_lane_patch.py). The [host code](mersenne_lane_host.py)
compiles the [auxiliary kernels](mersenne_lane_host.cu)
once and captures them with the primary transforms. It fits
four packed planes above the live 20 MiB of the carry buffer.
The root table costs another 1 MiB. Materialization writes the
final signed digits. Between ordinary squarings the fused
carry produces the next two primary transforms in the width
dimension and the next weighted M19 plane.

The [adversarial controls](mersenne_lane_controls.hpp)
take \(D_i=2^{b_i-1}-1\) at every digit. The inputs
\(-D\) and \(D-1\) make all raw coefficients have the
same sign in each operation, with absolute value at least
\(N(2^{34}-2)^2>Q/2+2^{31}-1\).
Centering the primary residues would miss a nonzero multiple
of \(Q\) at every position. These errors cannot all vanish
modulo \(2^p-1\). After dividing out the invertible \(Q\),
the absolute error is positive and bounded above by
\(18\sum_i2^{\lceil ip/N\rceil}<2^p-1\), even with
tripling. The four GMP comparisons check a square, a tripled
square, two consecutive squares and an unequal product.

From the common dense seed at step 30 each plan takes 128
steps, saves a product accumulator and completes eight
successive visits of 1,024 steps. The order of the leaders
is 11M, 10M, 10M, 11M, 10M, 11M, 11M, 10M. Over dispatch
indices 0 through 15 the two arms each have sums of powers
60, 620 and 7,200 for powers one through three. This balances
deterministic drift in visit index up to degree three. Visit
durations and actual device clocks can still differ.

For seed \(X_0\), let \(X_j=X_0^{2^{128+(j-1)1024}}\)
modulo \(2^p-1\), and \(J=\prod_{j=1}^8 X_j\).
Each arm checks \(J X_9=J^{2^{1024}}X_0^{2^{128}}\)
using 1,024 extra squares and two products. The main series
uses seven product updates. The measured total includes
seed upload, setup, visits, sampling, readback and that check.
Compilation, warmup, input controls, diagnostic reads, file
writes and cross-plan comparisons are outside the timed work.
The first timed visit includes the copy of a diagnostic
checkpoint. Extrapolations exclude its update timer from
the product price and keep the other six. The full PRP
test would reach step p and compare with 9. The benchmark
covers 0.002241% of those advances. The ordinary check can
miss compensating errors. A hit requires a deterministic
primality proof and independent verification.

## Integrated T4 result

On December 20, 2026 the [archived run](<../experiments/short-transform-332268407/race/cuda-371326717-integrated/report.json>)
used a Tesla T4, driver 580.82.07 and g++ 13.3.0. The
[verifier](mersenne_lane_integrated.py) pins report SHA-256
`d2723b071678b157b3a99ac389d02a42c7e99518c2f30d3da618f2f783062bac`.
Run the following offline to replay the checks and pricing.

~~~sh
rtk proxy nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_native_t4.py --lane --verify
~~~

Both plans passed the GMP warmup and unequal product,
agreed at steps 1,182 and 8,350 and on the product accumulator,
and passed their individual Gerbicz identities. The corrected
plan passed all four deliberately difficult controls.

| Quantity | 11M | 10M with M19 |
|---|---:|---:|
| Main step, ms | 7.564176 | 9.675317 |
| Regular accumulator update, ms | 10.951092 | 13.553192 |
| Setup and start, s | 1.52406 | 1.84740 |
| Eight visits, s | 62.07306 | 79.36921 |
| Terminal read, s | 0.25503 | 0.27103 |
| Ordinary check, s | 8.36860 | 10.53754 |
| Active total, s | 72.22075 | 92.02519 |
| Projected span, s | 2,757.33402 | 3,525.30823 |
| Projected serial negative with replay, days | 36.14231 | 45.24422 |

The active time ratio gives 0.784793× throughput. All eight
visits lost by 26.79–30.97%, with losses of 28.56% and
27.19% in the two halves. Splitting by leader gives losses
of 28.23% and 27.50%. A second calculation from the raw log
reproduced the totals. The projection charges a common
4,517.10 s proof and 294,668.28 s serial replay plus the
existing service allowance. That comparison costs 25.18%
more per negative. Credit zero discovery saving.

The fused carry used 127 versus 174 registers per thread,
zero local bytes and 17,280 shared bytes per 256-thread block.
At 256-register granularity per warp, this consumes 32,768
versus 45,056 registers per block. On a T4 with 65,536
registers per SM the register limit drops from 16 to eight
resident warps. The cause of the timing gap remains open.
Mean SM clocks were 911.72 and 1,200.47 MHz respectively
at a common 5,000 MHz memory clock. Isolating the correction
cost needs a third arm with the same plain 10M geometry.

Build and process times were 83.84 and 226.15 seconds.
The runtime receipt (local file `budget.json`)
records 327.265 s at 1.32 compute units per hour, implying
0.119997 units. The reported account balance fell from
283.231249 to zero. The receipt's `metered` field subtracts
these balances. The cause of the discrepancy is unknown.
The runtime was released. A fresh read showed zero balance,
zero assignments and zero hourly use.

## Two-plane range certificate

The [CPU replay](mersenne_lane_energy.cpp) omits M19 and
certifies the choice of representative of each raw coefficient
from the two primary residues. It uses a measured bound on
the actual input digits and one maximum over the raw CRT
quotients. Both tests must pass. This applies to squares and
unequal products, including redundant input digits.

### Deterministic bound

For \(p=35N+r\) put \(F_i=(-pi)\bmod N\) and define
\[
 w_i=2^{[F_i\ge r]+[F_i\ge N-r]},\qquad
 E(x)=\sum_i w_i x_i^2.
\]
For a term in coefficient \(k\), put \(j=k-i\bmod N\)
and \(m=2^{[F_i+F_j\ge N]}\). If \(m=2\), each threshold
missed by \(F_i\) forces \(F_j\) above the complementary
threshold. Hence \(w_iw_j\ge m^2\) in both cases. The map
from \(i\) to \(j\) permutes the digits, so Cauchy–Schwarz
gives
\[
 |c_k|\le\sum_i\sqrt{w_i}|x_i|\sqrt{w_j}|y_j|
 \le\sqrt{E(x)E(y)}\le\max(E(x),E(y)).
\]

The [FFT3161 code](<../experiments/short-transform-332268407/race/checked-prpll/src/cl/carryinc.cl#L258>)
reconstructs \(B=a+tP_{31}\) with \(0\le a\le P_{31}\)
including redundant zero. Take the maximum of
\(|\lfloor t/2^{32}\rfloor|\) **before** tripling or adding
incoming carries. If it is strictly below \(2^{23}\), then
\(-2^{55}\le t<2^{55}\) and \(|B|\le 2^{55}P_{31}\).
Require both energies at most
\(L=(P_{61}-2^{55})P_{31}-1\).
Now \(|B-c_k|\le Q-1\) and \(B-c_k\) is divisible by \(Q\),
forcing equality. The final unit matters. At \(t=2^{55}-1\)
and \(a=P_{31}\), the alternate lift \(B-Q=-L-1\) reaches
the first excluded magnitude.

For shift \(s=31\), put \(v_i=\lfloor x_i/2^s\rfloor\)
and \(u_i=1+\max(v_i,-1-v_i)\). Then
\(|x_i|\le 2^s u_i\). Accumulate \(U=\sum_i w_i u_i^2\)
and compare with \(\lfloor L/2^{62}\rfloor=1,056,964,607\).
Allow \(u_i\le17\) on 36-bit digits and \(u_i\le9\) on
35-bit digits. Reject larger values before squaring. For
the replay exponent \(r<N/2\), each summand is at most 324
and the total fits in 32 bits. The
[calibration](mersenne_lane_energy.py) checks the full
weighted sum limit separately when \(r>N/2\).

On a device this requires observing each input register,
including every final carry spill and any product accumulator.
Count each logical digit once when the final carry group
repeats the first lines. Check every raw quotient, including
materialized operations. Sampled roundoff statistics are
insufficient. Reject a failed interval before committing any
dependent checkpoint and repeat from a trusted state on 11M.
The argument assumes exact primary residues. Keep hardware
error checks, proof replay and independent confirmation on a hit.

### Full-width controls and exposure

At 371,326,717 the replay began with the exact integer
\(3^{2^{27}}\). Each input to the next square retained the
two-plane output digits. Each reduced result agreed with
GMP. The fixed-length big-endian hashes for step 30 and its
product with step 27 both matched the archived T4 report.

| Output | Input E/Q | Input U | Maximum absolute high word |
|---|---:|---:|---:|
| Step 28 | 0.435847357 | 549,141,984 | 637,838 |
| Step 29 | 0.760392366 | 939,141,173 | 871,144 |
| Step 30 | 0.760259402 | 938,959,768 | 935,217 |
| Step 30 times step 27 | 0.760631411 and 0.435847357 | 939,464,314 and 549,141,984 | 491,806 |

The four operations cover 41,943,040 coefficients. These
inputs produced zero high-digit spills. Both dense signed
endpoint controls exceeded the energy budget at 2,449,407,232.
The independent direct-sum test covered 717,500 weight pairs,
29,500 coefficients, redundant zero and the two distinct
failure modes. A constant input \(x_i=2^{33}\) clears the
energy test but trips the quotient test at coefficient zero.
An endpoint times zero triggers only the energy check.
Two M4 runs on one low-priority thread took 9.09 and 9.32 s
wall, 9.04 and 9.22 s CPU, with peak RSS 1,204,289,536 bytes.
The archive and small controls took 1.42 s wall and 1.31 s CPU.

For a **cost sensitivity** assume independent uniform balanced
digits within each input. For a half-base \(H\) the bin
\(u\) is uniform from 1 through \(b=H/2^s\). Its second
moment is \((b+1)(2b+1)/6\). Require the integer threshold
to exceed the expected sum by at least
\(\sqrt{18\sum_i w_i^2(b_i^2-1)^2}\). Hoeffding then bounds
the per-input energy tail by \(e^{-36}\). At the benchmark,
the [conditional coefficient calculation](mersenne_radix_five.md#conditional-range-calculation)
with radius \((2^{55}-2^{32}-1)P_{31}\) gives log base 10
bounds of −438.02 for \(p\) squares and −889.35 for \(p\)
independent products. These assumptions do not establish a
rejection rate along the actual recurrence.

| Shift | Mean rounded energy / Q at benchmark | Modeled through p | Archived candidates | Ideal Mersenne main saving |
|---|---:|---:|---:|---:|
| 31 | 0.87467 | 372,403,256 | 64,135 | 0.295–0.313% |
| 30 | 0.81655 | 372,783,679 | 71,588 | 0.329–0.350% |
| 29 | 0.78823 | 372,975,774 | 75,330 | 0.346–0.368% |
| 28 | 0.77425 | 373,072,339 | 77,218 | 0.355–0.377% |
| 27 | 0.76731 | 373,120,757 | 78,180 | 0.360–0.382% |

The 32-bit version covers 23,780,588,170,659 steps under
that model. The ideal comparison assumes free checks, zero
retries and the [two length-based prices](mersenne_radix_five.md#what-would-the-change-save)
against 11M. The [earlier interleaved T4 trial](mersenne_radix_five.md#interleaved-t4-comparison)
at 408,944,629 measured 7.70291 and 7.80136 ms per step for
plain 10M and 11M with the same single-stream configuration.
Transferring that difference leaves only 0.09845 ms per step
for all overhead and about 0.041% of Mersenne main work at
zero overhead for shift 31. Other stock plans, including the
8M hybrid, also need matched prices. The [reciprocal model](prime_norm_window_queueprice.md)
uses different arithmetic. Credit zero time saving.

~~~sh
rtk proxy nice -n 19 clang++ -std=c++20 -O3 -Wall -Wextra -Werror -isystem /opt/homebrew/include mersenne_lane_energy.cpp -o /tmp/mersenne_lane_energy -L/opt/homebrew/lib -lgmp
rtk proxy /usr/bin/time -l nice -n 19 /tmp/mersenne_lane_energy
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B mersenne_lane_energy.py --coverage
~~~
