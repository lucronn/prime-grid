# A candidate 10M transform for Mersenne tests

The [December 20 inventory](<../experiments/short-transform-332268407/race/common-power/folded-lucas/grid_inspector.md>)
contains **806,499 candidates** between the end of the 9M plan
and an interpolated 10M capacity. The fastest measured family
uses the moduli \(P_{31}=2^{31}-1\) and \(P_{61}=2^{61}-1\).
Its available sizes jump directly from 9M to 11M. Here M
denotes \(2^{20}\) words. A polynomial representation fills
the arithmetic gap on reduced CPU tests and in full-size
[two-channel M4 squares](#weighted-squares-and-stock-prpll).
At 409,909,919 the standalone implementation lost to stock
PRPLL. The [native version](#native-prpll-chains) saved
13.74% per square on eight-square M4 chains compared with
the separately linked stock build. A [second exponent](#checked-base-3-intervals)
gave an 11.79% saving including short-interval checks
and readback. On a [T4 with two checksum fields](#t4-replay-with-two-checksum-fields),
short intervals saved 7.93% through faster readback while
the arithmetic took 8.90% longer. The 3.89–4.14% main-loop
scenario below assumes equal efficiency per unit of work.
The [direct 2,048-step T4 comparison](#t4-comparison-at-2048-steps)
found no reproducible improvement over the standard plan.

## What would the change save?

The [schedule replay](mersenne_transform_schedule.py) checks
the refreshed export hashes and the digest of the sorted
2,329,787 distinct exponents. It credits 19,575 completed steps
on M332268407. It reproduces the constant-rate
schedule of 2,032,622 tests, 780,064,805,638,073 remaining
steps and 165,479.865 T4-years. The archived screen is free
in every comparison. This is the planned budget to reach the
probability threshold, conditional on having to continue that far.

With the same GIMPS heuristic and earlier screening, let
\(h_p=-\log(1-q_p)\) for the modeled success probability \(q_p\).
Assuming independent outcomes, minimize cost to accumulate
\(\log 2\) of \(h\). Sort by \(h_p/\text{cost}_p\). Allowing a
fractional last candidate gives a lower bound by exchange.
Rounding up gives the feasible figure. The stock time estimates
below include the main loop and the existing short-interval
checks. Only the 9M anchor, 6.689922 ms at exponent 337,223,773,
has a matched T4 price. The [10M CUDA sample](<../experiments/short-transform-332268407/race/broad-screen/cuda/summary.json>)
used a different arithmetic family with floating-point data.

| Exponent range | Available | Selected at constant price | Remaining steps in that selection |
|---|---:|---:|---:|
| Through 369,177,120 | 727,173 | 727,173 | 255,120,574,019,468 |
| 369,177,121–409,909,920 | 806,499 | 806,499 | 314,148,277,997,279 |
| 409,909,921–450,615,392 | 794,668 | 498,832 | 210,742,509,853,310 |
| 450,615,393–491,296,128 | 312 | 118 | 53,443,768,016 |
| Higher | 1,135 | 0 | 0 |

The [type-1 limits](mersenne_proof_power.md#how-much-of-the-search-can-use-a-shorter-transform)
come from the stock 9M, 11M and 12M configurations. The
hypothetical 10M cutoff uses the same float32 interpolation
between 8M and 16M. For the 1,135 highest entries grant the
12M price and check that none are selected. Within the query
domain, omitted entries without extra screening have depth
at most 77 from 450 million, or 82 from 480 million. The
available entries below 441,436,771 at depth at least 76
already exceed the target hazard. Each has better modeled
odds and lower cost than an omitted entry under monotone
prices. Any selection using an omitted entry can exchange it
for an unused stronger entry, or drop it if all were selected.

| Assumed step price | 11M ms | 12M ms | Original order, years | Reranked, years | With 10M, years |
|---|---:|---:|---:|---:|---:|
| Proportional to N | 8.177 | 8.920 | 190,227.701 | 190,226.571 | 182,821.885 |
| Proportional to N log₂ N | 8.279 | 9.080 | 191,928.436 | 191,927.210 | 183,990.567 |

Both rerankings change membership for 242 entries, with
2,032,628 selected and maximum exponent 450,000,029.
The fractional lower bounds are 190,226.469 and 191,927.107.
Reordering alone therefore saves less than 0.00070%. The
two pricing laws are sensitivity scenarios. The size penalty
can exceed the proposed saving. Comparing a new estimate
directly with 165,480 years would mix different price models.

Every member of the 10M window already outranks the marginal
test. Reducing its cost keeps it selected. The whole-prefix
crossing and membership were checked again by sorting at the
new prices. Under the second model the affected tests consume
42.969% of the original time. The ideal 10M price is 7.482 ms.
Relative to that price the new arithmetic has 10.65% overhead
available to break even with 11M and 5.50% to save 2% overall.
The corresponding limits under linear pricing are 10.00% and
4.86%. These limits include any extra transfers, errors,
verification and recovery needed to match the alternative.

| Extra cost above modeled 10M price | Main saving, N | Main saving, N log₂ N |
|---:|---:|---:|
| 0% | 3.89% | 4.14% |
| 2.5% | 2.92% | 3.16% |
| 5% | 1.95% | 2.19% |
| 7.5% | .97% | 1.22% |
| 10% | 0% | .25% |

At the smaller cutoff of 39 bits per word, 408,944,640,
788,011 candidates still qualify. The ideal projected main
saving is 3.80–4.04%. At 38 bits it is 2.76–2.93%.

For the full tentative range, the second cost law and zero
extra cost, the main-loop ratio is 1.0431×. Including the
[same power-10 proof work](mersenne_proof_power.md#serial-and-overlapping-schedules)
in both strategies gives 192,229.94 to 184,293.29 years with
overlap, or 211,748.31 to 203,811.67 years serially. Use the
old plan rate for the native proof, .789887 s per independent
folded square and 64.529 s per unit check, all extrapolated.
Even the slowest CPU stage in the selected list finishes
within the next GPU job in this model. The overlap total
therefore includes the final CPU drain. These calculations
assume no proof downgrade, no extra startup, no interruptions
and no contention. A probable prime requires a separate
deterministic Lucas–Lehmer proof, audit and independent replay.
The model grants no speed credit on that winning path. A
production comparison needs the fastest valid plan on each
input, including other transform families.

## How to multiply without a fifth root in the first field

The [stock kernel](<../experiments/short-transform-332268407/race/checked-prpll/src/cl/base.cl#L310>)
packs pairs of neighboring digits into one element of
\(K=\mathbb F_{P_{31}}[i]\) with \(i^2=-1\). Since
\(P_{31}\equiv2\bmod5\), \(5\nmid P_{31}^2-1\).
The usual scalar five-point transform cannot run in this
field. In contrast \(P_{61}\equiv1\bmod5\), so the
existing scalar fifth roots work on the other modulus.

Use \(N=10L\) digits with \(L\) a power of two. Pair \(j\)
has binary index \(j\bmod L\) and row \(j\bmod5\). These
coordinates give a bijection and carry addition in the
cyclic pair index to addition in each coordinate. For
\(e_j=\lceil pj/N\rceil\), weight digit \(j\) modulo
\(P_b\) by \(2^{e_j-jpN^{-1}\bmod b}\), interpreting the
whole exponent modulo \(b\). The inverse exists for both
\(b=31,61\). On removing the output weight, the product
of digits at \(j,l\) gains a factor
\(2^{e_j+e_l-e_{(j+l)\bmod N}-p\lfloor(j+l)/N\rfloor}\)
equal to one or two. This is exactly the shift needed to
reconstruct the Mersenne product.

The new [CPU reference](mersenne_radix_five.py) keeps the
ordinary binary transform. For the five-row dimension over
\(K\), use the polynomial factorization
\[
 z^5-1=(z-1)(z^2-b_+z+1)(z^2-b_-z+1),\qquad
 b_\pm=(-1\pm\sqrt5)/2 .
\]
The two \(b\)'s are conjugates. For \(v(z)=\sum_{j=0}^4 v_jz^j\)
store \(v(1)\) and the two remainders \(A_b+C_bz\), where
\[
 A_b=v_0-v_2+b(v_4-v_3),\qquad
 C_b=v_1-v_4+b(v_2-v_3).
\]
This uses five elements of \(K\) in total. The inverse
interpolates each linear function at \(b_+,b_-\) and uses
\(v(1)\) for the remaining constant. In a quadratic component,
the square is
\[
 (A-C)(A+C)+C(2A+bC)z.
\]
Multiplying by \(z\) maps \((A,C)\) to \((-C,A+bC)\).
The two coefficients of a component must be processed together.

At binary frequency \(y\), let the packed input be \(U=A+iB\)
with even part \(A\) and odd part \(B\). Recover \(B\) by
subtracting the conjugate partner at \(y^{-1}\) and dividing
by \(2i\). Conjugation exchanges the two quadratic components,
including at self-inverse binary frequencies. For \(V=C+iD\),
the packed product is
\[
 UV+(1+yz)BD.
\]
The odd times odd contribution shifts by one pair in both
coordinates. The inverse using a second forward transform
and the coordinate swap \(i\overline x\) must also exchange
the quadratic components. Omitting either permutation broke
all 24 negative controls for that permutation.

For \(L=2^{20}\), the 512-by-1,024 geometry has 1,024
binary lines. Pair line \(u\) in the plus component with
\(-u\bmod1024\) in the minus component. The inner index
maps to \(-v-[u\ne0]\bmod1024\). Each group consumes four
lines, 32 KiB of raw data. Transposing to width 1,024 and
height 512 reduces this to 16 KiB. The replay covers all
binary indices for both geometries. The [stock trig generator](<../experiments/short-transform-332268407/race/checked-prpll/src/TrigBufCache.cpp#L782>)
requests a scalar fifth root, and the [stock tail](<../experiments/short-transform-332268407/race/checked-prpll/src/cl/tailsquare.cl#L690>)
pairs a row with itself. A hardware implementation must
change both assumptions and preserve the weight and carry
layout. Raw line sizes exclude scratch and register pressure.

## Reconstruction limits

Set \(Q=P_{31}P_{61}\). The CPU oracle reconstructs a
signed coefficient exactly for \(|c|<Q/2\). For a square
all off-diagonal contributions are even. At even output
index \(k\), exactly one of \(j=k/2,k/2+N/2\) has a
diagonal contribution with shift zero, because \(p\) is
odd. That input bit fixes \(c\bmod 2\). Since \(Q\) is
odd, selecting the matching lift extends the interval to
\(|c|<Q\). Unequal products require their own checks.

There is a deterministic obstruction to relying only on
this range. All widths in the target band are at least 35.
Taking all digits equal to \(-2^{34}\) is legal. For
\(\gcd(p,N)=1\) the coefficient at zero is
\((2N-1)2^{68}>Q\) since every nonzero complementary
pair has shift one. Even parity cannot guarantee correct
reconstruction on arbitrary inputs. The archived 8M guard
is restricted to its original geometry. A real implementation
needs an independent error check, recovery with a trusted
larger plan, retention of the original proof records and a
separate deterministic confirmation for a potential winner.

### Conditional range calculation

For sensitivity only, assume independent uniform balanced
digits inside each square. For a product assume independence
within and between both operands. These assumptions have
no guarantee along a deterministic primality-test trajectory.
No independence between steps is required by the union bound.

Write \(w_i=e_{i+1}-e_i\), \(F_i=(-pi)\bmod N\),
\(t=F_{k+2}\), \(j=k-i\bmod N\). The absolute limit \(B_i\)
on one ordered contribution is
\[
 2^{w_i+w_j-2+\mathrm{shift}}
 =2^{\lfloor(2p+t)/N\rfloor-2+[F_{i+1}>t]}.
\]
The first equality follows by substituting the digit widths
and using the shift on the incremented index pair. Since
\(F\) permutes the residues, the sum of the squared limits
is \(S^2(4N-3(t+1))\) for
\(S=2^{\lfloor(2p+t)/N\rfloor-2}\).

For a square, combine symmetric off-diagonal entries.
Different pairs are independent under the model. Each
digit has mean \(-1/2\) and normalized second moment
\(1/3+1/(6\cdot2^{2(w_i-1)})\le v=1/3+10^{-14}\).
Let \(B=4\cdot 2^{\lfloor2p/N\rfloor-2}\). Reserve
\(2B\) for at most two diagonals and \(N\) for means.
The total variance is at most \(2v^2\sum B_i^2\), and
each centered term is bounded by \(2B+1\). For independent
products drop the diagonal reserve and replace both factors
of two by one. For remaining radius \(x\), variance bound
\(V\) and centered-term bound \(M\), the two-sided
Bernstein upper bound is
\[
 2\exp[-x^2/(2(V+Mx/3))].
\]
Split the \(t\) range where \(S\) doubles. Within either
part \(V+Mx/3=D-j\Delta\) decreases linearly. The tangent
\(1/D+j\Delta/D^2\) bounds its reciprocal from below.
Sum the resulting geometric series and multiply by \(p\)
operations.

| Exponent | Main squares, radius Q/2 | Main squares with parity, 15Q/16 guard | Independent products, 15Q/32 guard |
|---:|---:|---:|---:|
| 408,944,639 | \(2.57\times10^{-11}\) | \(3.92\times10^{-74}\) | \(1.90\times10^{-30}\) |
| 409,909,919 | \(1.19\times10^{-2}\) | \(3.46\times10^{-43}\) | \(4.70\times10^{-15}\) |

These are rounded conditional bounds over \(p\) operations
of the indicated kind. The guard columns subtract
\((2^{32}+2)P_{31}\) for high-word truncation and the CRT
low word, following the [earlier thresholds](<../experiments/short-transform-332268407/race/parity/carryinc.cl#L286>).
Biased or correlated inputs, extra iterations, noncanonical
carry digits, implementation faults and proof failures need
separate evaluation. No observed failure rate follows from
the table.

## Verification and next measurement

- All 20,160 coefficients across 96 reduced products agreed
  with independent integer sums and direct modular products.
  Four complete base-3 and Lucas–Lehmer chains at 607 and 769
  agreed at every step. The first gave the expected prime
  result and the second the expected composite result.
- A separate implementation checked 600 paired spectra
  including \(y=\pm1\) and random norm-one values. All 600
  squares and 600 unequal products matched direct cyclic
  convolution. The CPU replay checked 3,360 coefficient
  bounds, repaired 451 positive and 60 negative single wraps,
  and exhibited failures on all five deliberately excessive
  cases. The [layout test](mersenne_plan_coverage.py:131)
  covered all 5,242,880 target pair positions at 409,909,919.
- The final CPU arithmetic replay took 8.12 wall and 6.82
  CPU seconds on the M4 with 20,856,832 bytes peak RSS. The
  schedule took 10.88 wall and 8.28 CPU seconds with
  428,965,888 bytes peak RSS. No GPU or Colab use for this work.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_five.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B -c 'from mersenne_plan_coverage import check_layout; check_layout(10, 409909919)'
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u mersenne_transform_schedule.py
~~~

## Metal square measurements

The [M4 host](mersenne_radix_bench.mm) runs a complete packed
cyclic square modulo \(P_{31}\) using binary width transforms,
the [middle transform and transpose](mersenne_radix_middle.metal),
the [paired tail](mersenne_radix_tail.metal), and both inverse
stages. The baseline implements an 11-point scalar transform
with opposite slots sharing products. Both plans use the same
binary butterfly code. Stock PRPLL uses different kernels.

For the quadratic tail, let \(U\) be the plus remainder and
\(V\) the conjugated minus remainder at the opposite binary
frequency. With \(S\) denoting a square in this quotient, set
\[
 D=U-V,\qquad T=(1+yz)S(D).
\]
The two outputs before normalization are \(4S(U)-T\) and
\(\overline{4S(V)-T}\). The two linear forms \(2A+bC\)
already computed for \(U,V\) give the third by subtraction.
The normalized inverse divides by the extra four. These
kernels implement a direct inverse with conjugated phases.
For the scalar 11th roots the partner stays in the same
slot because the roots lie in the base field.

**Validation.** At both widths an [independent CPU
implementation](mersenne_radix_oracle.hpp) checked a dense
square by summing the small odd dimension directly. The CPU
implementation itself agreed with direct digit convolution
on 140 small squares, 81,280 components. A second input
isolated the self frequencies \(0,L/2\). Put \(3+2(-1)^j\)
and \(5-7(-1)^j\) in the even and odd digits of row \(R-1\)
and zero elsewhere. Writing \(s=(-1)^j\), the result is
\(L(9+4s,30-28s)\) in row \(R-2\) and
\(L(25-49s,0)\) in row \(R-1\). All other rows vanish.
All 88,080,384 output components in the eight checks per
run agreed exactly. The two widths share expected results.
Timed repetitions reuse the dense input and do not add new
correctness samples.

**Timing.** The pilot paused 100 ms after each square. GPU
times varied from 10.34 to 33.60 ms at 10M width 1,024.
The paired runs put all four plans in a balanced sequence
then its reverse, pausing 400 ms after each eight-square
block. Each run used two warmups and 24 timed squares per
plan, followed by four individually timed stage profiles.
The repeat changed the input seed from 332268407 to
409909919 and reversed block order. Timings include all
device transfers between the kernels. Input creation, CPU
packing, pipeline setup, CPU checks and pacing are separate.

| M4 plan | Width | Pilot mean GPU ms | Paired mean GPU ms | Repeat mean GPU ms | Repeat mean wall ms | Repeat tail median GPU ms |
|---|---:|---:|---:|---:|---:|---:|
| 10M | 512 | 22.567 | 13.400 | 11.304 | 11.787 | 4.119 |
| 11M | 512 | 20.322 | 13.691 | 13.455 | 13.994 | 5.301 |
| 10M | 1,024 | 21.351 | 12.546 | 11.509 | 12.031 | 3.585 |
| 11M | 1,024 | 22.909 | 14.371 | 14.104 | 14.642 | 4.723 |

The first paired run selected width 1,024 for 10M and 512 for
11M by mean time. The pilot had a 5.06% penalty for this
comparison. The paired run saved 8.37% of GPU time in aggregate,
winning 11 of 12 blocks. The slowest relative block took 36.78%
longer. With those widths fixed before the repeat, 10M saved
14.46% (1.169×) on GPU and 14.03% in wall time. It won 12 of
12 blocks with GPU savings from 2.67% to 22.21%. The faster
10M width switched in the repeat. Pooled over both paired runs
at the fixed widths, 12.027 vs 13.573 ms gives 11.39% lower GPU
time (1.129×) and 12.574 vs 14.148 ms gives 11.13% lower wall
time. These describe short runs on one shared machine. The
selection run and repeat have different roles, and consecutive
trials can share load and clock variation.

**Resources.** The three runs used 4.974 s of summed Metal GPU
timestamps, 7.42 CPU seconds and 34.73 elapsed seconds including
builds and pacing. Peak RSS was 353,501,184 bytes. Metal reported
294,338,560 bytes allocated. These memory figures may overlap.
The pilot built the host in 0.94 s and the four pipelines in
about 0.65 s total. The CPU dense oracles took 0.44–0.66 s at
10M and 0.55–0.57 s at 11M per run. All runs used the existing
worker lock and local temporary executables. Colab spend was zero.

The four-line coupling fit the budget in this component
comparison. The complete square results below supersede it
for implementation decisions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_bench.py
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_bench.py --paired
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_bench.py --replicate
~~~

## Weighted squares and stock PRPLL

At \(p=409909919\), the modulus \(2^p-1\) has 123,395,182
decimal digits. The test uses deterministic dense inputs and
the same modulus for every plan. It exercises arithmetic near
the proposed capacity. It supplies no primality result.

The [shared plan](mersenne_radix_plan.hpp) runs the binary
parts of both channels using the same geometry. The
[61-bit field](mersenne_radix_field61.metal) splits a product
into 32-bit limbs and folds at bit 61. Both odd radices use
[base-field roots](mersenne_radix_middle61.metal). Independent
CPU emulation of the field covered 28,561 edge tuples and
10,000 random tuples. Checks of the middle stage covered
6,594 forward and 6,594 inverse values. After sharing the plan,
the previous 31-bit-only harness again passed all 88,080,384
component checks at the four full layouts.

The [GPU reconstruction](mersenne_radix_carry.metal) applies
the weights, reverses them after both convolutions and writes
each signed coefficient as \(a+P_{31}u\), with \(0\le a<P_{31}\).
For the unweighted residues \(a,b\), compute
\(u=(b-a)(2^{31}+1)\bmod P_{61}\), since
\((2^{31}-1)(2^{31}+1)=2^{62}-1\equiv1\bmod P_{61}\).
Choose the centered representative of \(u\) and correct it
by \(P_{61}\) in the direction that matches the diagonal parity.
The guard fires at \(|u|\ge15\cdot 2^{57}\).
For a digit of width \(w\), the low \(w\) bits of \(u2^{31}\)
plus \(a-u\) and the incoming carry fit in a signed 64-bit
word. Add the quotient \(\lfloor u/2^{w-31}\rfloor\) to the
outgoing carry. A local pair pass, a pass adding the previous
pair's carry and a final pass for unit spills close the cycle.
Any remaining spill rejects the sample.

The [driver](mersenne_radix_square.mm) compares every balanced
digit at the first two steps of a feedback chain with a
[GMP integer reference](mersenne_radix_integer.hpp). It also
compares the restarted square and the final outputs from both
profiled runs per layout. All 110,100,480 digits checked in
each full session agreed across sizes and these five checks
per size. Several checks reuse the same expected output.
GMP folding previously matched generic division on 32,983
small tests. Recombination checked 221,915 small digit vectors.
The timed repetitions use the fixed first input and check the
device counters, with the additional checksum in the final run.

### A silent reconstruction error

The dense corner example at 10M triggered 10,485,760 parity
corrections and 2,097,152 near-limit flags. A second legal
input escaped both counters and both carry counters.

Let \(m=N/2\). For the full case set \(D=13\cdot 2^{31}\).
For the reduced case divide \(N\) by 64, use \(p=6404843\)
and multiply \(D\) by eight. Take \(x_{2t}=D s_t\) and
\(x_{2t+1}=0\) where \(s_t=s_{-t\bmod m}\) are signs,
with \(s_0=1\). The replay uses MT19937 seed 141421.
Because \(\gcd(p,N)=1\), every complementary nonzero
pair gains one shift at coefficient zero. Consequently
\[
 c_0=(2m-1)D^2,\qquad c_0/Q=1.650390468\ \text{at full size}.
\]
The incorrect representative \(c_0-2Q\) is centered, has the
right parity and lies below the guard threshold. Other
coefficients can stay small. For independent signs on the
orbits, a nonzero index has at most two diagonal terms in
expectation. A sign flip changes at most four ordered terms
by at most \(4D^2\) apiece. Bounded differences and a union
bound give
\[
 \Pr\{\exists k\ne0:|c_k|\ge Q/4\}
 \le 2m\exp\!\left(-\frac{2(Q/(4D^2)-4)^2}{256(m/2+1)}\right).
\]
The log bounds are approximately −7,503 and −105 for full
and reduced size. This calculation describes the constructed
sign distribution. The actual GPU result was checked directly.
At both sizes, every digit of the rejected result matched the
GMP square **minus exactly \(2Q\)**. The four original flags
all read zero.

### A single-coefficient check

Evaluate the same cyclic product at one in a third field
\(q=2^{13}-1=8191\). Set \(s=pN^{-1}\bmod 13\) and
\(v_j=2^{(e_j-js)\bmod13}\bmod q\). The digit shift identity
implies \(v_i v_j=2^{\mathrm{shift}}v_{(i+j)\bmod N}\bmod q\).
Before carry propagation, require
\[
   \left(\sum_j x_jv_j\right)^2=\sum_j(a_j+31u_j)v_j\bmod q .
\]
Here \(P_{31}\equiv31\bmod q\). Each SIMD group reduces
its subtotal modulo \(q\) before atomic addition. At most
\((11\cdot2^{19}/32)\cdot8190<2^{32}\) accumulates per sum.

With exact field operations, any isolated CRT alias differs
by a nonzero multiple \(hQ\). For the 10M layout
\(|c_j|\le2N\,2^{78}\), and the selected representative has
magnitude at most \(Q+P_{31}\), giving \(|h|<1282\).
The 11M bound is smaller because its maximum width is 36.
Since \(q\) is prime and \(q\nmid Q\), the checksum detects
every such single alias. The measured discrepancy in the
symmetric example was \(-2Q\bmod8191=1082\) at both sizes.
Multiple errors can cancel. The test precedes carry and
does not cover carry errors. Independent chain checks,
fallback and a separate proof remain necessary.

### Timings and decision

The [paired runner](mersenne_radix_square.py) alternates
10M, 11M, 11M, 10M with the reverse order in six blocks,
12 isolated timed squares per size. It pauses 300 ms between
blocks. The two pilots used seed 332268407 and the original
four counters. For the final run I selected width 512 for
both sizes by mean time, reversed order, changed seed to
409909919 and included the third-field check. The first two
rows record the earlier revision. The current runner includes
the new check in every configuration.

| M4 session | 10M / 11M widths | GPU ms 10M / 11M | Wall ms 10M / 11M | GPU saving |
|---|---:|---:|---:|---:|
| Pilot | 1024 / 512 | 49.668 / 51.989 | 50.583 / 52.653 | 4.46% |
| Alternate | 512 / 1024 | 49.159 / 52.584 | 49.610 / 53.203 | 6.51% |
| Fresh input with checksum | 512 / 512 | 48.023 / 51.262 | 48.534 / 51.780 | 6.32% |

All six final blocks favored 10M over the companion 11M
implementation, ranging from 3.47% to 10.04% GPU time saved.
Separate 10M profiles averaged 2.832 ms for weights, 9.242
for the first transform channel, 25.140 for the second and
10.847 for reconstruction and carries. These separate command
buffers include their own overhead.

The [stock control](mersenne_radix_stock.py) uses the pinned
PRPLL Metal bundle, variant 101 with 64-bit carries, and the same
inputs. Each run includes one warmup and eight synchronized
isolated squares with fresh writes and readback outside the
timer. All 27 outputs matched GMP including warmups. The
stock warmups took 3.073, 3.195 and .625 seconds, respectively.

| Stock 11M width | Seed | Mean wall ms | Median wall ms |
|---:|---:|---:|---:|
| 512 | 332268407 | 30.648 | 30.424 |
| 1024 | 332268407 | 30.328 | 30.388 |
| 1024 | 409909919 | 31.095 | 30.511 |

The fresh-input 10M implementation took **56.1% longer**
than the selected stock 11M control. The fastest stock repeat
sample took 27.33 ms and the slowest took 36.22 ms. Even the
fastest custom 10M sample took 46.97 ms. The programs ran
separately on one shared M4 with different pacing. This is
an isolated-square comparison. Production uses fused chains
and must also handle unequal products, error recovery,
checkpointing and proofs. No T4 timing follows from it.

The standalone path needs a 35.9% reduction to break even
against the repeat. Removing all external weights and
carry time from the measured stage profile would still leave
34.382 ms in the transforms. Retire this standalone layout
as a speed candidate and keep it as a reference for a native
implementation. The next experiment should reuse PRPLL's
blocked width, carry and 61-bit kernels, replacing the
31-bit five-row middle and coupled tail in an isolated build.
Require a successful GMP replay and a gain over stock before
testing long chains or revising the GPU-year estimate.

Across five two-channel sessions, three stock sessions and
the 31-bit regression, wall time totaled 78.05 s, CPU time
37.67 s and peak RSS 1,229,733,888 bytes. The custom sessions
reported 7.031 s of Metal timestamps. Stock supplied only wall
time, 7.629 s inside the square timers including warmups.
These totals exclude separate small helper checks and build
probes. The worker stayed stopped. Colab spend was zero.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_square.py --small --same --repeat
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_square.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_square.py --swap
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_square.py --same --repeat
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_stock.py --width 512
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_stock.py --width 1024
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_radix_stock.py --width 1024 --seed 409909919
~~~

## Native PRPLL chains

The [temporary build](mersenne_native_build.py) stages revision
`1f58cbc624bc8659f01ee556398bf164f32a500d`. For FFT3161 with
middle 10, GF31 uses a unit scalar phase in the odd direction.
The [middle](mersenne_native_middle.py) stores the sum and the
two coefficients of each quadratic remainder. Conjugation swaps
the two components. The [squaring tail](mersenne_native_tail.cl)
pairs four lines, reflects the high binary phases and applies
the native factor of four and SWAP_XY. The inverse emits five
times the recombined coefficients, canceled by pfaTwiddleInv.
The 61-bit path uses its normal scalar root. The [unequal
product](mersenne_native_product.py) supports ordinary modMul.
MUL_LOW is excluded. The 10M plan uses single-wide tails and
full tables, TAIL_KERNELS=0 and TAIL_TRIGS31=0.

The [probe](mersenne_native_probe.py) times a queue drain
after each chain, excluding input transfers and comparison.
The device is an Apple M4, using variant 101, CARRY64, with
the leading transform retained between squares. The exponent
409,909,919 gives 123,395,182 decimal digits. Each plan visit
includes a discarded warmup and four timed chains. All 95
chains across the five runs below, including warmups and
alternate plans, matched [GMP](mersenne_radix_integer.hpp)
at the final residue. The 20 product cases also matched at
the product register. These counts include repeated inputs.

| Work per chain | 10M ms/step | 11M ms/step | Time saved |
|---|---:|---:|---:|
| One square, fastest widths | 35.5897 | 35.4718 | −0.33% |
| Four squares | 19.8383 | 23.8311 | 16.75% |
| Product then four squares | 27.8765 | 31.5846 | 11.74% |
| Eight squares, second seed | 20.3273 | 23.4624 | 13.36% |
| Same eight-square 10M result vs original stock | 20.3273 | 23.5663 | 13.74% |

The product cost is included in the four-step average.
The isolated comparison selected widths 1024 and 512.
Both chain winners used width 1024, height 512, with stock
double-wide tails on 11M. The first seed was 332268407.
With seed 409909919 the order was 11M, 10M, 10M, 11M.
All eight timed 10M means per chain fell between 19.729 and
21.877 ms per square. The eight 11M values ranged from
23.109 to 24.051. Linking the original bundle separately
gave 23.5663 ms at width 1024, 24.0546 with a single-wide
tail and 24.5481 at width 512. The last row reuses the
same 10M data. Replication on another device is outstanding.

Five timed processes, including reference work, pacing and
the final stock build, used 104.17 s wall and 50.42 s CPU,
peak RSS 1,214,185,472 bytes. The separate initial native
build took 23.75 s and a cached rebuild 5.34 s. These totals
exclude exploratory checks. Both native sizes use stock
reconstruction. The [adversarial alias](#a-single-coefficient-check)
motivates an extra guard, recovery and independent verification
before deployment. The standalone checksum is absent here.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_probe.py --order 11x1024 10x1024 10x512 11x512
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_probe.py --chain 4 --order 10x1024 11x512 11x1024 10x512
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_probe.py --chain 4 --operation reuse --order 10x1024 11x1024s 11x512s 11x1024
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_probe.py --chain 8 --seed 409909919 --order 11x1024 10x1024 10x1024 11x1024
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_probe.py --stock --chain 8 --seed 409909919 --order 11x1024 11x1024s 11x512
~~~

## Checked base-3 intervals

The [resident test](mersenne_native_checked.py) used the
largest archived exponent below 39 bits per word, 408,944,629.
Its Mersenne number has 123,104,600 digits. The December 20
census records depth 77 and open LL and PRP fields. The
[replay](mersenne_transform_schedule.py) verified the digest
of all 2,329,787 exponents. A prime exponent leaves the
primality of its Mersenne number open.

**Check.** Start at step 5 with \(X=D=3^{32}\). For each
eight-step block, replace \(X\) by \(X^{256}\) and multiply
\(D\) by the new \(X\), modulo \(2^p-1\). If \(D_*\)
is the cumulative product immediately before the last
multiplication then \(D=3^{32}D_*^{256}\). This follows by
advancing every factor of \(D_*\) one block and restoring
the initial factor. Square the saved product three times,
multiply by three on the third square, then square five
more times. Compare the entire canonical output with \(D\).

The initial block through step 13 warmed the kernels and
matched both exact GMP powers. After resetting to step 5,
each process advanced to 69 and 133 without a restart.
The second interval kept the first product, counting the
shared endpoint once. Both intervals passed the cumulative
check in every visit. The original 11M binary recorded the
first pair of endpoints. Both 10M visits and a second 11M
visit matched every byte of both registers at both steps,
51,118,079 bytes per register. The two builds share substantial
code. GMP checked the warmup and the separate random chains.
The [independent replay](#independent-replay-and-weighted-checks)
below verified both checkpoints in a separate run.

**M4 results.** Both plans used width 1024, height 512,
variant 101. Each entry is active wall ms per main step.
The timer includes eight products, eight extra check squares,
queue drains, host transfers and cumulative verification per
64 advances. Leading transforms are reused within each block.
The timer excludes startup, the seed check, intentional sleeps
and the cross-run file comparison or reference write.

| Visit | Build | Steps 5–69 | Steps 69–133 | Startup with warmup, s | Seed reset, s |
|---|---|---:|---:|---:|---:|
| 1 | Original 11M | 34.0153 | 33.8640 | 4.973 | .201 |
| 2 | Native 10M | 30.1364 | 29.7507 | 4.360 | .146 |
| 3 | Native 10M | 29.4881 | 29.6159 | 2.842 | .150 |
| 4 | Original 11M | 33.4620 | 33.5567 | 3.020 | .163 |

The first pair saved 11.77% and the reverse pair 11.81%.
Across the two intervals and both visits per build, means
were **29.7478 vs 33.7245 ms**, saving **11.79%** (1.134×).
The second interval alone saved 11.95%. The four visits
repeat one 128-step trajectory. Timing by stage gives the
following means per interval.

| Stage, ms per 64 advances | 10M | 11M |
|---|---:|---:|
| Main squares | 1,303.56 | 1,509.73 |
| Products and staging | 310.50 | 326.65 |
| Verification squares | 164.36 | 193.19 |
| Read, normalize and check | 125.43 | 128.80 |
| Active total | 1,903.86 | 2,158.37 |
| Pacing outside timer | 4,884.55 | 5,557.02 |
| Files outside timer | 40.27 | 111.25 |

The first visit paid for the initial file writes. The whole
process including both links with cached host objects, pacing
and scratch comparisons used 84.73 wall and 14.74 CPU seconds,
peak RSS 503,873,536 bytes. A separate schedule replay used
5.13 wall and 4.96 CPU seconds, peak RSS 430,292,992 bytes.
The temporary run held the worker lock, used AC and normal
memory pressure, and consumed zero Colab time.

**Scope.** The observed difference allows **3.98 ms per
advance** for extra error protection and recovery to break
even on this short M4 test. A longer chain changes the mix
of squares, checks, products and transfers. The archive's
64-step blocks and 2,048-step intervals have a different cost.

The conservative window has 788,011 tests with
306,578,550,867,069 main advances. Multiply the full-window
cost share under each schedule by \(306578550867069 /
314148277997279\). This yields 41.79–41.93% of modeled main
cost at the same discovery odds. A net 10% reduction throughout
that window would save 4.18–4.19% of the main loop. Saving 5%
of the main loop requires 11.92–11.97% across the window.
These are sensitivity calculations. The T4 comparison, longer
runs, error guard and fallback, proof and independent replay
still determine how much total compute can be saved. Keep the
original estimates until those costs are measured.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_checked.py
~~~

## Independent replay and weighted checks

The [CPU reference](mersenne_native_reference.py) started from
\(3^{32}\) and used GMP 6.3.0 through gmpy2 2.3.2. It executed
128 integer squares and 16 cumulative products at exponent
408,944,629. It folded the upper bits into the lower 408,944,629
after every operation. Reduced controls compared 56 checkpoints
with direct modular powers. The replay needed 173.69 s wall,
171.73 s CPU and 1,426,112,512 bytes peak RSS. Its four independent
51,118,079-byte big-endian registers had these SHA-256 digests.

~~~text
residue-69    88777fb5b74106136d49248dc9518c439b65773c296252741f7125906be0a2a8
product-69    4e52d52f3e7015a4c1678ce1488de497e97a6f7d5588b038d30cdd9d3a742b51
residue-133   3c16bcab45d61d99c7fa9f03c489a34b13eda3d678584c6cdbf2b464ed4c0255
product-133   6fd67a014b09a3e53d15e2be403b6d8b994e2ef5b53b151a83458100a8f3c720
~~~

**First native guard.** The [Metal check](mersenne_native_guard.cl)
evaluates the inputs and raw product modulo 8191. For
\(F_j=(-pj)\bmod N\), the previous weight is \(2^{-F_j}\)
since \(N=10\cdot2^{20}\equiv-1\bmod13\). Recover \(F_j\)
from the high word of \(N\) times the complemented 32-bit
fraction counter. Each counter starts just below the ideal
fraction. The fixed-point step is rounded down, and each
subsequent truncated addition loses less than one further unit.
The fused pair calculation uses two truncated terms and one
odd-word step. The separate carry kernel uses at most 15
single-word increments. Even 32 lost units are below the
\(2^{32}/N=409.6\) spacing. At index zero the complemented
counter gives zero. For every other index the estimate lies
at or just above \(F_j\), less than one away.

The [kernel changes](mersenne_native_guard.py) take the
coefficient before any carry or multiplication by three, then
sample the next input after the final carry in a fused step.
Each operation has separate slots for its inputs and convolution.
At most 16 unreduced terms of at most 163,295,521 per thread
fit in 32 bits. A SIMD leader adds a subtotal reduced modulo
8191 and increments the count. Each slot requires 20,480
groups. The host checks every operation separately after each
interval. The Gerbicz comparison still covers the carried values.

All four visits matched the complete GMP registers at 69
and 133. Each 10M visit checked 17 warmup and 160 measured
operations. The timer includes clearing and reading the guard
slots, host checks and the same work as the preceding table.
These measurements are for the first version with only the
8191 check. The range check and second field came later.

| M4 visit | Plan | Steps 5–69, ms/step | Steps 69–133, ms/step |
|---|---|---:|---:|
| 1 | Stock 11M | 33.7124 | 33.5415 |
| 2 | Checked 10M | 30.3612 | 30.1375 |
| 3 | Checked 10M | 30.1138 | 29.9246 |
| 4 | Stock 11M | 33.7870 | 33.4289 |

The first pair saved 10.04%, the reverse pair 10.68%.
Means were **30.1343 vs 33.6175 ms per step**, saving
**10.36%** (1.116×). The remaining difference was 3.4832 ms.
This comparison used 72.02 s wall, 5.48 s CPU, peak RSS
503,644,160 bytes. The separate first links used 23.08 s wall
and 21.60 s CPU. The timed path experienced no retries.

**False negatives.** The earlier symmetric input produced
the predicted discrepancy 1082 for an isolated square, the
first square of a two-square chain, and \(x(x+1)\). Each
wrong first result was exactly \(2Q\) below the independent
answer. For the chain the final value was the square of
that wrong result. Replaying the original inputs on the
separate 11M build matched GMP in all three cases. Controls
including GMP took 22.02 s wall and 9.91 s CPU, peak RSS
1,116,258,304 bytes. A full checkpoint retry would also
pay for reloading and recomputing the lost interval.

The [paired control](mersenne_native_alias.hpp) exploits
\(p=39N-11\), so \(e_j=39j\) for \(0\le j<N/11\).
Let \(A=1+t+\cdots+t^{L-1}\), \(L=2^{17}\), \(a=2^{37}\)
and \(K\) either 262,145 or 262,158. In this prefix the
square of \(aA(-1+t^K/2)\) has three disjoint triangles with
peaks \(2^{91},-2^{91},2^{89}\). The two largest peaks lie
just beyond the centered reconstruction interval. The next
largest magnitude is at most \(2^{91}-2^{74}\). With
\(j=L-1\) the returned square differs by exactly
\[
 Q\,2^{39j}(2^{39K}-1).
\]
Both \(K\) are divisible by 13, hence the two errors have
equal weights and cancel in the 8191 check. **Both GPU
squares actually passed that check with this exact error.**
The two-case reproduction including relink used 7.54 s wall,
5.56 s CPU and 420,904,960 bytes peak RSS.

### A guard for two displaced coefficients

A near-limit signal at \(|n_{61}|\ge15\cdot2^{56}\) covers
the flat triangles, where the peaks wrap to just inside the
opposite boundary. It also rejects some valid values. Under
the earlier conditional balanced-digit model the excursion
bound over \(p\) squares at this exponent is about
\(2.98\times10^{-8}\). Requiring two simultaneous faults
does not justify squaring such a probability, since the
coefficients come from the same input.

**Signed control.** Choose \(C(t)\) with sixteen unit signs,
negative only at positions 1, 2, 13, 14. Now set
\[
 A(t)=\prod_{i=0}^{3}C(t^{16^i}),\qquad
 L=16^4,\qquad a=7\cdot2^{35}.
\]
For \(B=C^2\), \(B_{15}=16\), and for \(0\le b<15\),
\(|B_b|+|B_{b+16}|\le8\). The coefficient at index
\(16j+b\) of each next square uses the two neighboring
previous coefficients at \(j,j-1\) with these weights.
At \(b=15\) only the first term contributes. Induction
gives the middle coefficient \(L\), with all others at
most \(L/2\) in absolute value. Use the same two shifts
and the same input formula \(aA(-1+t^K/2)\). The two main
peaks have magnitudes \(49\cdot2^{92}/64\). They each wrap
by one \(Q\), leaving about \(0.234375Q\) in absolute value.
The other coefficients stay below \(0.383Q\). The paired
errors cancel modulo 8191 and also avoid the near-limit
signal.

**Second evaluation.** Reuse the archived unequal-product
field \(q=2^{32}-17\) with a [new weight table](mersenne_native_weights.hpp).
For \(\rho=2749435716\), \(\rho^N=2\bmod q\).
The small field uses \(\rho_0=4096\), with \(\rho_0^N=2\bmod8191\).
In either field take weights \(\rho^{F_j}\) as before. Each
native pair \(t\) is on line \(t\bmod5120\) and column
\(\lfloor t/1024\rfloor\bmod1024\). Independent checks covered
all 5,242,880 physical pairs and 3,500 sampled weights.
The new table costs 40 MiB. The GPU sums reduced 32-lane
subtotals in two halves. Even \(20480\cdot65535\) fits
in a 32-bit unsigned word.

**Finite guarantee.** Assume correct weights, exact modular
arithmetic and at most two incorrect CRT lifts before
multiplication by three and carry propagation. A single
displacement \(hQ\) with \(0<|h|<8191\) is visible in the
small field. For two displacements, \(F_j\) permutes all
\(N\) indices because \(\gcd(N,p)=1\). Divide out \(Q\)
and the lower phase weight, and choose the overall sign
to write the combined discrepancy as \(b\rho^d-a\), with
\(d=1,\ldots,N-1\) and \(b>0\). For each of 13 small-field
phases and \(1\le b\le1281\), the only possible \(a\)
of magnitude at most 1281 is the centered residue of
\(b\rho_0^d\) modulo 8191. Store \(a/b\) in the second field
and test every gap against that phase's table. Two equal
ratios modulo \(q\) must agree as rational numbers, since
the determinant is bounded by \(2\cdot1281^2<q\). Keeping
the first match in increasing order of \(b\) therefore
keeps the least-magnitude pair.

The [finite calculation](mersenne_native_guard_math.py)
has only three matching reduced triples \((d,a,b)\)
within this extended bound. They are
\((2153693,-1199,437)\), \((3239099,-877,1209)\) and
\((8332067,-874,1199)\). Consequently both checks together
detect every such pair with \(|a|,|b|\le1198\). This
includes opposite signs, equal signs and unequal amplitudes.

For example, suppose each width-\(w\) input digit has
absolute value at most \((65/64)2^{w-1}\). The earlier
width/shift identity gives an absolute term bound of
\((65/64)^2\cdot4\cdot2^{76}\) throughout the tentative
10M range because \(\lfloor 2p/N\rfloor\le78\).
Multiplying by \(N\), adding \(Q/2+P_{31}\) for the chosen
representative and taking the integer quotient by \(Q\)
bounds \(|h|\) by 660. The guarantee is conditional on
the stated input bound. Three or more displaced coefficients,
incorrect transforms, failures of the checks themselves and
carry errors remain separate issues. A winning candidate
still requires deterministic proof and independent replay.

The Python calculation visited all 10,485,759 positive
gaps in 1.51 wall and 1.48 CPU seconds, peak RSS 19,988,480
bytes. An independent JavaScript implementation retained
only coprime pairs and reproduced the three triples using
16-bit split products. Direct expansion of all 131,071
coefficients of the signed square gave 30,583 as the
largest off-center magnitude. The conservative bound at
the measured exponent alone is 330 because the exponent
of two in the preceding envelope drops by one.

**Input slack in the checked driver.** For the eligible
range a word has between 35 and 40 bits. The canonical
loader balances each digit with a possible unit correction
at the low end. In the native FFT3161 carry path the raw
representative has magnitude at most \(Q/2+P_{31}<2^{91}\),
including when it is the wrong lift. Even after the optional
tripling, a carry of magnitude below \(2^{58}\) produces
another below \(2^{58}\), since
\[
 (3\cdot 2^{91}+2^{58}+2^{40})/2^{35}<2^{58}.
\]
The last term allows for either a balanced remainder or the
temporary unsigned low word in the fused pass. Applying the
incoming carry to that low word produces a correction to the
high word below \((2^{58}+2^{41})/2^{35}<2^{24}\). Both
carryFinal and carryWordLast leave this last addition
unnormalized. The allowed extra magnitude at the narrowest
word is \(2^{34}/64=2^{28}\), larger than that correction.
This checks the digit-size hypothesis for the specified
balanced loader and carry formulas with exact arithmetic.
It supplies no hardware fault guarantee.

**Reproduction.** The default guarded run checks the
four archived digests on the first stock visit, then
compares full registers in each subsequent visit. With
the replay flag it first recomputes the reference from
the seed. Elevated memory pressure postponed the revised
Metal run. The CUDA results follow below.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_guard_math.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_checked.py --guard
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_checked.py --guard --replay-gmp
~~~

## T4 replay with two checksum fields

The [source package](mersenne_native_package.py) contains two
separately built trees from PRPLL commit
`1f58cbc624bc8659f01ee556398bf164f32a500d`.
The [controller](mersenne_native_t4.py) submits the source and
[worker](mersenne_native_t4_worker.py) to one supervised T4.
The worker derives both starting registers from \(3^{32}\).
It uses independent GMP arithmetic for the seven constructed
inputs and checks the four saved full-register digests for
the ordinary intervals against the prior independent replay.

Both plans use width 1024, height 512 and variant 101.
The 10M plan uses a single-wide polynomial tail. The
[device check](mersenne_native_guard.cl) sums warp subtotals
with shuffle instructions. It uses a warp vote to count
groups with at least one near-limit coefficient. The
experimental worker disables CUDA graph replay because a
captured launch would keep writing to the same operation's
checksum slot. It uses out-of-place transforms. The stock
11M plan retains its normal CUDA defaults. Both workers
cache compiled kernels. Each worker pauses for 1 ms between
blocks outside the active timer. The timing boundaries match
the [short M4 intervals](#checked-base-3-intervals).

**Arithmetic controls.** All seven 10M cases raised a
signal. The three symmetric controls gave discrepancies
1082 and 536870383 in the two fields. For the flat pairs,
the small-field discrepancy was zero. The wide field gave
2516069073 and 3557457959, with 2,050 near-limit groups
each. The signed pairs produced neither a small-field nor a
range signal. Their wide discrepancies were 2295840348 and
1605618879 as predicted. All seven raw results matched the
predicted incorrect values. Replaying the inputs in a
separate 11M process recovered all seven GMP results.
This exercised recovery from the original inputs. A live
retry would also have to restore the last trusted checkpoint.

Every ordinary 10M visit checked all 17 warmup operations
and 80 operations in each timed interval. Both 10M visits
and the final 11M visit compared both full registers at both
boundaries against the first 11M visit. All four recorded
digests matched the independent GMP reference.

| Visit | Plan | Steps 5–69, ms/step | Steps 69–133, ms/step |
|---|---|---:|---:|
| 1 | Stock 11M | 27.42764 | 23.14541 |
| 2 | Checked 10M | 23.28496 | 22.88940 |
| 3 | Checked 10M | 23.46472 | 23.11580 |
| 4 | Stock 11M | 23.40072 | 26.77229 |

The two visit orders saved 8.698% and 7.160% on this
repeated trajectory. The combined **23.18872 vs 25.18652
ms/step** gives 7.932% saved (1.086×). All four measurements
of arithmetic alone took longer on 10M than any of the four
11M measurements. The ranges were 10.90317–11.53580 and
9.93191–10.54590 ms per step, respectively.

| Mean stage time, ms per 64 steps | Guarded 10M | Stock 11M |
|---|---:|---:|
| Main advances and check initialization \(A\) | 530.40734 | 494.05192 |
| Products and staging \(P\) | 118.38309 | 101.56124 |
| Verification squares \(V\) | 65.88434 | 60.64471 |
| Readback, normalization and checks \(R\) | 769.40281 | 955.67854 |
| Active total | 1484.07805 | 1611.93697 |

The first three stages cost 11.16679 vs 10.25403 ms/step
combined, an **8.902% slowdown**. Readback saved
186.28 ms per interval and accounted for the entire net
gain. Stock readback varied from 823.90 to 1080.43 ms.
The run compares the two implementations as configured.
The tail, guards, graph capture and in-place layout all
differ. Their individual costs are unresolved.

**Sensitivity to check frequency.** Hold per-operation
costs fixed. For \(B\) advances per product and \(L\)
advances per check, the simplest estimate in ms per step is
\[
 A/64 + P/(8B) + ((B/8)V + R)/L .
\]
This spreads the staging copy across the products and
holds readback fixed. For \(B=8\), break-even occurs at
about 218 steps. At \(B=64,\ L=2048\), the estimate is
9.15188 vs 8.62146 ms/step, **6.15% slower**. Longer
fused chains, slot clearing, transfers and verification
can change the relative costs. This is a sensitivity
calculation. The tested driver uses \(B=8,\ L=64\).
Keep the earlier search budgets pending direct longer
comparisons with proof and retry costs.

**Evidence and cost.** The [saved report](<../experiments/short-transform-332268407/race/cuda-408944629-two-fields/report.json>)
has SHA-256
`026249e7a224a05956b22848817d0cfcdaa178eb34710630963d7caa8712a290`.
The source archive regenerated byte-for-byte with SHA-256
`3759ee789c68083431518bfd85f9fff6ac19485225a72a1e3671b4963aafef54`.
The T4 used driver 580.82.07 and g++ 13.3.0. The two
clean builds took 83.76 and 82.43 s. Both controls and
four visits took 107.55 s total. The full assignment
including startup, transfer, monitoring and confirmed
release took 326.45 s. At 1.32 CU/h the elapsed estimate
is 0.11970 CU. The balance had fallen by 0.05830 CU at
release and may update later. A fresh usage read showed
zero assignments and zero CU/h. Recheck the receipt offline
from the project directory with the Colab CLI interpreter.

~~~sh
rtk proxy ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_native_t4.py --verify
~~~

**Next test.** Check that the guarded plan can run in
place and time the main advances separately from reads.
Use the same 10M layout with and without the two checks on
the known GMP trajectory to measure their incremental cost.
Repeat the seven controls for every proposed guarded variant.
At these short-interval means, arithmetic alone must drop
8.17% from its current 10M cost to match stock.

## Two paired errors that also preserve parity

The [exact arithmetic tests](mersenne_native_guard_math.py)
add a third kind of paired input to the flat and signed
cases. Set \(A(t)=C_{256}(t) C_{512}(t^{256})\) with mirrored
unit signs. Starting at 3 and 1 respectively, iterate
\(s\leftarrow1664525s+1013904223\bmod2^{32}\) for the
first half of each sequence. Select the negative sign
when the high bit is one. Reflect to fill the remaining
half. Direct convolution of the short sequences and
recombination in radix 256 gave the exact off-center
maximum 26,692 across \(2^{18}-1\) coefficients of \(A^2\).
The center is \(2^{17}\).

Use the same two separations \(K\) as before and set
\(x(t)=229\cdot2^{30} A(t)(-1+t^K/2)\). The three
disjoint peaks of its square have magnitudes
\(1.6003723152Q,1.6003723152Q,0.4000930788Q\).
The two large peaks have opposite signs. The other
coefficients are at most \(0.326Q\) in magnitude.
Direct centered CRT reconstruction displaces the first
two peaks by \(-2Q,+2Q\). Both displacements preserve
parity and cancel in the 8191 field. Neither trips
the range signal. The predicted wide discrepancies
are 737170867 and 2819948639.

**Size constraint.** A single linear checksum in a prime
field of order \(q>2H\) with nonzero weights needs at least
\(2HN+1\) elements to catch every pair of displacements
with magnitudes \(1,\ldots,H\) in units of \(Q\).
For the same column all \(2H\) signed multiples are
distinct. A collision between two columns would cancel.
At \(H=330\) this requires 6,920,601,601 elements and
at \(H=660\) it requires 13,841,203,201. A single 32-bit
field cannot supply the full abstract guarantee under
these amplitude bounds alone. The count allows every
pair of positions and amplitudes, including pairs that
may be impossible for particular inputs.

**Weight compression.** The [group calculation](mersenne_native_group_math.py)
uses a single seed per group of sixteen terms.
For first phase \(F\) and relative phase \(d\), multiply
the seed \(\rho^F\) by \(\rho^d/2\) and double if
\((F+d)\bmod N\ge F\). This follows from \(\rho^N=2\).
The existing fractional counters give that decision by
one comparison. The group can reduce its sum before
multiplication by the seed. Two possible seed layouts
need 5 MiB or 21 KiB in place of the 40 MiB table.
Both matched direct powers for 10,416 terms, 4,873
wraps and 651 complete sums per field at six exponents
and three kernel orders. Timing these changes on a GPU
requires a new kernel. The T4 measurements below retain
the full table.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_guard_math.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_native_group_math.py
~~~

## Detecting two incorrect blocks with shared products

A second way to reduce checking cost is to check the
sampled powers with a small set of overlapping products.
It targets a different fault model from the two-field
coefficient guard. The following [implementation](mersenne_window_checks.py)
works with a trusted starting residue and independently
stored product accumulators.

**Derivation.** Use the earlier short first gap \(a\),
then \(T-1\) full gaps of \(B\) squarings. Number the
samples \(X_0,\ldots,X_T\), and assume all samples are
units modulo \(M\). Let
\[
 \epsilon_j=X_j / X_{j-1}^{2^{b_j}},\quad b_1=a,\quad b_j=B\ (j>1).
\]
A single product comparison sees only \(\prod_j\epsilon_j\).
Two opposite factors can pass with an incorrect endpoint.

Take a binary sequence \(s_j\) and give block \(j\) the
column of \(m\) consecutive bits beginning at \(s_j\).
For \(i=0,\ldots,m\), store
\[
 I_i=\prod_{j=1}^{T-1} X_j^{s_{j+i}}.
\]
Use separate accumulators. At the end, for each \(0\le i<m\)
compare
\[
 I_i X_T^{s_{T+i}}
 \quad\text{with}\quad
 \left(I_{i+1}^{2^{B-a}} X_0^{s_{1+i}}\right)^{2^a}.
\]
The bit shift on the right assigns exactly the same
label to the predecessor of each selected sample.
The ratio of the two sides is
\(\prod_j \epsilon_j^{s_{j+i}}\).
Read the finished products without modifying them in
the course of a comparison.

**Coverage.** If at most two transitions between samples
are wrong, distinct nonzero columns suffice. One row
includes exactly one wrong transition, so that row fails.
A single damaged accumulator can spoil at most two
adjacent rows. A failed comparison can spoil one. If
columns stay distinct and nonzero after deletion of any
adjacent pair, at least one intact comparison still fails
under either of those additional faults. For binary rows
this criterion needs \(m\ge2+\lceil\log_2(T+1)\rceil\),
since the intact bits must also distinguish the zero
column. This is a bound on this erasure criterion.

The calculation directly verified every adjacent deletion
over the full periods 63, 511, 1023 and 2047. The sequences
start with a one followed by \(k-1\) zeros. The parity
of the \(k\) current bits selected by the low \(k\) mask
bits gives the next bit. Here \(m=k+2\). The four masks
including the leading bit are 0x5B, 0x2DB, 0x56B and
0xAAB, respectively. For the 500-block case all eleven
rows are necessary under this criterion.

**Tests.** Moduli 31, 127 and 2047 with 32 blocks and
three schedules gave 288 single-error trials and 8,928
pairs. Each pair injected either two minus signs or
2 and its inverse. The usual single comparison cancels
both pairs. The endpoint was wrong in 3,630 of these
trials. Every pair triggered an intact comparison after
each adjacent erasure. Independent JavaScript arithmetic
checked the 500-block construction with first gaps 157
through 160 and spacing 800. All 16 tested pairs left
incorrect endpoints and all 192 choices of pair and
erased accumulator were detected.

A true prime makes every nonzero sample a unit. A
chain of interior zeros followed by a wrong nonzero
terminal can make all rows compare zero with zero.
The CPU test checks the trusted seed and takes one
GCD of \(X_T\prod_i I_i\) with \(M\). Every interior
sample occurs in multiple accumulators, since even
deleting two adjacent rows leaves its column nonzero.
One damaged accumulator cannot hide all the nonunit
factors. Zero modulo 127 and a multiple of 23 modulo
2047 were both rejected. Exact row and GCD arithmetic,
immutable samples,
independent accumulator updates and a trusted seed
are assumptions. A shared bad sample read, repeated
faults in several accumulator streams or three bad
transitions can exceed the guarantee. Intermediate
errors that heal before sampling can still spoil
an independently recorded proof point. End each span
at the required proof point. A candidate that passes
still needs its primality proof.

The same comparisons at each proof boundary reproduced
the six archived native proof digests for exponents 8179,
8191 and 9689 at powers 7 and 10. Each proof passed the
independent verifier with the expected base-3 outcome.
These controls used the existing [proof harness](mersenne_gerbicz_cadence.py).
Including the injection and price checks, they took
6.48 s wall, 6.34 s CPU and 33,832,960 bytes peak RSS.

**Arithmetic price.** At exponent 408,944,629, power 10
gives 1,016 spans of length 399,360 and eight shorter
ones, down to 399,357. The script compares spacings
256 through 1088 by 32 with a common block count
across these lengths and searches rotations of each
listed sequence. At a product price of 1.5 squares,
\(k=9, B=800, T=500\) and zero-based rotation 203 use
12 streaming products. Each span costs 8,800 verification
squarings and 2,966 multiplications after initializing
each accumulator by copy, plus twelve multiplications
before the final GCD. The extra arithmetic is 3.322%
of the main squares. At price ratios 1 and 2 the best
tested costs are 2.763% and 3.695%. The central schedule
needs 960 MiB for the twelve 10M word buffers alone.

The result measures operation counts. It excludes copies,
synchronization, validation, coprimality checks, restores, proof
construction and independent verification. The
[single-check schedules](mersenne_proof_power.md#matched-cost-comparison)
use substantially fewer operations. This route has value
when pair detection is needed and the cost of a guard on
each arithmetic operation exceeds the extra checks.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_window_checks.py --proofs
~~~

## T4 comparison at 2,048 steps

The [new experiment](mersenne_native_layout.py) compared
four configurations at \(p=408944629\). The main timing
uses a product every 64 steps and a single verification
after 2,048 steps. Every visit first ran the original
two short intervals and checked both registers at 69
and 133 against the prior independent GMP replay. It then
restored \(X=D=3^{32}\) at step 5. The long interval
checks \(D=3^{32}D_*^{2^{64}}\), using 59 squarings with
a tripling on the last, then five more squarings. The
starting exponent of the seed determines the five steps.
This is a replay from a small seed at full width.

The [package](mersenne_native_package.py) makes the 10M
local pointer declarations respect in-place aliasing.
The ordinary comparison binary enables the 10M size and
can also run the standard 11M path. The added transforms
are conditional on the 10M configuration. Both builds
share the same headers and arithmetic sources apart from
the per-operation checks. The second build reused verified
identical translation units and rebuilt the driver,
GPU dispatch and kernel bundle. The standard plan used
CUDA graphs and in-place storage. All 10M plans disabled
graph replay to keep operation indices explicit.
The plain 10M experiment still checks the cumulative
product and both endpoints. It omits the extra per-operation
checksum fields and range test.

**Checks.** Both guarded configurations rejected all nine
[constructed errors](mersenne_native_alias.hpp). The two
new cases gave zero range alerts and zero discrepancy in
the 8191 field. The wide discrepancies exactly matched
737170867 and 2819948639. The 11M plan recovered all nine
GMP values from the original inputs. Each guarded long
run checked all 2,048 main squares, 32 products and
64 verification squares. Every visit passed the cumulative
identity. The first standard visit recorded the long
registers at 2053 and all seven further visits compared
every byte. Their SHA-256 values are

~~~text
residue  b4f018e88ccf49ea1ce378d5447a3221b23ded515f1e134a6a56f14f6dd0ab9e
product  0e03210b1dbb83ae2975b5627ff8daf14c42017056d4686101b8822185e23d78
~~~

These long endpoints have cross-plan agreement. The
independent full-register GMP replay extends through
133. The 10M and 11M implementations share code.

**Timings.** Visits followed the table order and its
reverse. All entries are active ms per main advance.
Arithmetic includes squares, products, check initialization
and verification squares. The active total also includes
reading, normalizing and comparing registers on the host.
Startup, deliberate pacing and comparing saved files are
outside the active interval.

| Plan | Main squares | Products | Verify | Arithmetic | Read/check | Active |
|---|---:|---:|---:|---:|---:|---:|
| Standard 11M | 8.23672 | .20858 | .27087 | 8.71617 | .52656 | 9.24273 |
| Plain 10M in place | 8.18685 | .21549 | .25805 | 8.66040 | .42464 | 9.08504 |
| Guarded 10M in place | 10.48188 | .23987 | .33087 | 11.05263 | .42020 | 11.47282 |
| Guarded 10M separate | 8.63126 | .24895 | .27793 | 9.15813 | .44161 | 9.59975 |

| Plan | First arithmetic | Reverse arithmetic | First active | Reverse active |
|---|---:|---:|---:|---:|
| Standard 11M | 7.96249 | 9.46985 | 8.43271 | 10.05274 |
| Plain 10M in place | 8.48728 | 8.83352 | 8.91105 | 9.25903 |
| Guarded 10M in place | 10.94764 | 11.15761 | 11.36717 | 11.57847 |
| Guarded 10M separate | 9.25231 | 9.06396 | 9.67529 | 9.52420 |

**What survived reversal.** Adding both checks in place
raised arithmetic cost by 28.99% and 26.31% in the two
orders, 27.62% combined. The guarded in-place version cost
18.32% and 23.10% more arithmetic than the guarded version
with separate buffers. Retire the current guarded in-place
configuration. The check cost with separate buffers still
needs its own matched plain control.

The standard arithmetic rose 18.93% between visits.
Plain 10M arithmetic was first 6.59% slower and then
6.72% faster. Its mean 0.64% arithmetic saving and
1.71% active saving are unresolved at that variability.
Guarded 10M with separate buffers averaged **5.07% more
arithmetic and 3.86% more active time** than standard.
The active differences were +14.74% and −5.26%.
Neither comparison supports lowering the estimated
discovery work. All eight visits repeat one trajectory.

**Price of checking blocks.** As a sensitivity calculation,
take square, product and verification-square prices from
the preceding stage means. Convert the displayed products
by multiplying by 64 and the verification stage by 32.
At the mean proof span \(408944629/1024\), apply 8,800
verification squares and 2,978 products to the plain 10M
plan. That gives 8.472 ms per advance. At the same span,
a single check with 800 verification squares and 500
products gives 8.271 ms on 11M. To close the 2.43% gap
with other stage prices fixed, plain main squaring would
need to fall from 8.187 to 7.986 ms, about 2.45%.
The same multiple-check schedule on 11M gives 8.527 ms.
These arithmetic scenarios omit length-dependent fusion,
copy traffic, reads, GCD, recovery, proof assembly and
independent verification. The differences are well below
the observed between-visit spread.

**Cost and reproduction.** The [receipt](<../experiments/short-transform-332268407/race/cuda-408944629-layout/report.json>)
records driver 580.82.07 and g++ 13.3.0. Its SHA-256 is
`ccc61c567d6a6e001e42206427ddf48cefaf2f9ff3a7832064a2b7eff7528e4b`.
The 1,147,497-byte source package regenerated exactly with
SHA-256
`eee9a177210fe63e4e78cbc8ab2c720aecb66d14171a3c5221cf07cf7210f9c6`.
Building took 94.28 and 13.92 seconds, controls and trials
391.18 seconds. The assignment through confirmed release
took 518.12 seconds at 1.32 CU/h, 0.18998 CU by elapsed
time and 0.18800 CU by the balance difference at release.
A second usage read confirmed zero active assignments and
zero CU/h. The prior short test's exact source and worker
are preserved beside its receipt. The following command
verifies the long run offline.

~~~sh
rtk proxy ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_native_t4.py --layout --verify
~~~

**Next experiment.** In one persistent process, interleave
plain 10M with separate buffers and standard 11M over the
same dense inputs. Record clock rates and compare square
and product timings within each short pair. A faster
guard alone cannot recover a deficit in the underlying
transform. Price any positive result against an equally
tuned standard check schedule before a longer replay.

## Interleaved T4 comparison

At exponent 408,944,629 the selected 10M configuration
used **3.936% less arithmetic time** than the selected
11M configuration on 14 held-out blocks (1.041×).
A separate comparison within 11M found that changing
to separate buffers saved **2.011%** on those blocks
(1.021×). Both results need replication on new inputs.

**Design.** The [driver](mersenne_native_interleave.py)
kept eight plans resident on one Tesla T4 in one context.
Each plan used its own data, work buffers and queues.
The process warmed each plan on the two short 64-step
intervals with a product every eight steps. For the
long comparison it restored each plan independently to
\(X=D=3^{32}\) at step five. It advanced one plan at a time
by 64 squares and one cumulative product, draining the queue
after each stage. Every round used the same block index on
all eight plans. The first pair compared the original 11M
layout with plain 10M using separate buffers. Pairs rotated
through the order and alternate rounds ran in reverse.
The primary pair stayed adjacent. The selected pair could
have other plans between them.

Exclude the first two rounds through step 133. Choose
the lowest mean arithmetic time in each size on rounds
2–17, then compare on rounds 18–31. Each held-out mean
covers 896 main advances. The settings give in-place
or separate storage, lines per carry group and one stream
with CUDA graphs or two streams with graphs disabled.
Each rate includes one product per 64 squares. The timer
excludes the last product snapshot, clock samples, identity
check, downloads, host checks, files, setup and JIT costs.

| Plan | Size | Storage | Lines | Streams | Selection ms/step | Held-out ms/step |
|---|---:|---|---:|---:|---:|---:|
| 0 | 11M | In place | 2 | 1 | 7.68656 | 7.96144 |
| 1 | 10M | Separate | 2 | 1 | 7.61235 | 7.70291 |
| 2 | 11M | Separate | 2 | 1 | 7.46560 | 7.80136 |
| 3 | 10M | In place | 2 | 1 | 8.08742 | 8.24824 |
| 4 | 11M | Separate | 1 | 1 | 7.51348 | 7.89297 |
| 5 | 10M | Separate | 1 | 1 | 7.67042 | 7.77833 |
| 6 | 11M | Separate | 2 | 2 | 7.47458 | 7.85660 |
| 7 | 10M | Separate | 2 | 2 | 7.39738 | 7.49426 |

| Baseline → alternative | Saving | Baseline first | Alternative first | Held-out wins |
|---|---:|---:|---:|---:|
| 0 → 1, primary | 3.247% | 3.341% | 3.153% | 14/14 |
| 2 → 7, selected | 3.936% | 3.922% | 3.951% | 14/14 |
| 0 → 2, 11M layout | 2.011% | 2.008% | 2.013% | 14/14 |

Plan 2 beat plan 0 in all 30 scored rounds, saving
2.464% pooled. A separate sum over all 32 blocks plus
the final verification and host reads gives 8.373 vs
8.446 ms/step, a 0.864% saving. The read stage occurred
once per plan and took 1.086 s on plan 2 vs 0.817 s on
plan 0. Use plan 2 as the stronger 11M control in future
tests. The change requires no new transform or protection
against 10M coefficient overflow.

**Timing uncertainty.** An independent calculation from
the raw block records reproduced both main comparisons,
the seven reversed pairs, and the chosen plans. All 14
held-out measurements belong to one trajectory on one GPU.
The selected pair saved 0.914% in selection and 2.358%
pooled, with 26 wins in 30 rounds. The seven held-out
two-round savings ranged from 3.265% to 4.652%. Processor
clock samples at block boundaries averaged 1,014 MHz
in selection and 890 MHz in the holdout. Holdout samples
ranged from 630 to 1,485 MHz. All scored memory clock
samples were 5,000 MHz. Plan 2 averaged 1,024 MHz on entry
and 796 MHz on exit, plan 7 averaged 842 and 915 MHz.
These snapshots cannot determine integrated clock cycles.
A longer run at stable clocks could change the margin.
The second stream and disabling graphs changed together.

**Checks.** All eight plans matched all four independent
short GMP registers at 69 and 133, passed the cumulative
base-3 identity at 2053 and matched both prior long hashes.
The first plan wrote the registers and the next seven
compared every byte. The long check still depends on
cross-plan agreement. Each plan ran with the per-operation
checksum fields disabled. All 72 kernel resource records
showed zero reported local bytes per thread. Plan 7's
GF31 and GF61 square kernels used 102 and 128 registers
per thread, compared with 54 and 80 on plan 2. Their
product kernels used 168 and 182 vs 68 and 124. The
block sizes also differed, 64 vs 128 threads.

**Verification sensitivity.** Plan 7 saved 4.367% per
held-out square (7.29440 vs 7.62746 ms) but spent 14.94%
more per product (12.79143 vs 11.12915 ms). Use the
previous [overlapping checks](#detecting-two-incorrect-blocks-with-shared-products)
and one ordinary product check on 11M. For mean proof span
\(L=408944629/1024\), price \(s+(vs+um)/L\) with measured
square and product rates \(s,m\). The extra square and
product counts \((v,u)\) are (8,800, 2,978) on 10M and
(800, 500) on 11M. The measurements used a single check.
The following values model the cost of changing that schedule.

| Source of prices | Single 11M ms/step | Overlapping 10M ms/step | Saving | Margin per span |
|---|---:|---:|---:|---:|
| Selection | 7.326795 | 7.453967 | −1.736% | −50.79 s |
| Held out | 7.656678 | 7.550517 | 1.387% | 42.40 s |
| All scored rounds | 7.480741 | 7.499024 | −0.244% | −7.30 s |

The sign changes even before pricing additional buffers,
copies, GCD, failed checks, replays, proof construction
and independent verification. The two schedules also
have different fault guarantees. Keep the prior search
projections. The next test should compare fixed plans
0, 2 and 7 on new dense inputs with longer blocks, measure
the actual verification work, and record clocks within
each block. Give the 11M layout comparison its own timing
since it can stand on its own.

**Reproduction.** The [receipt](<../experiments/short-transform-332268407/race/cuda-408944629-interleave/report.json>)
has SHA-256
`30269e23e12845e6cde6bd742dea83fbff70ee51fff04b0722f0cd07831625d1`.
The stored 573,046-byte source package regenerated exactly.
Its digest and the worker digest matched the allocation
receipt. The T4 used driver 580.82.07 and g++ 13.3.0.
Building took 83.59 s, the resident trial 268.96 s and
the allocation through confirmed release 385.45 s. At
1.32 CU/h this estimates 0.14133 CU. The measured balance
fell by 0.10828 CU at release. A separate meter read
showed 284.11701 CU, zero assignments and zero CU/h.

The first local reader expected timing fields after the
exponent and size in READY. The resident driver ends that
record after the size. The reader now validates the three
identifying fields in both formats. All three saved runs
passed offline verification. Nine altered reports failed
the checks. Recheck the new receipt without allocating a GPU.

~~~sh
rtk proxy ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_native_t4.py --interleave --verify
~~~
