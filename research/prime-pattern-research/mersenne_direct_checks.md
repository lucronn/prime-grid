# Direct endpoint checks for a Mersenne screen

A base-3 test of \(M=2^p-1\) with odd \(p\) expects 9
after \(p\) squarings if \(M\) is prime. Since
\(M\equiv1\bmod 3\), 9 is invertible even when \(M\)
is composite. That one fact can replace the repeated
unit tests in the [three-product checker](mersenne_geometric_checks.md).
The [reference implementation](mersenne_direct_checks.py)
uses two direct comparisons and one ordinary comparison.
A hit still requires a deterministic primality proof and
independent confirmation.

## One known unit certifies the earlier points

For a span of \(L=a+nB\) squarings, take \(1\le a\le B\),
even \(B\ge2\), \(n\ge1\), and \(T=n+1\).
Let \(X_0\) be its seed, \(X_1,\ldots,X_n\) its interior
samples and \(X_T\) its saved endpoint. Each row starts
with \(J_k=X_1\) and updates \(J_k\gets J_k^{2^k}X_j\)
for \(j=2,\ldots,n\). Put \(h_k=a+kn\). Require **all
three** equalities modulo \(M\).

\[
\begin{array}{rl}
 k=0,1:&X_T=J_k^{2^B-2^k}X_0^{2^{h_k}},\\[3pt]
 k=2:&J_2^4X_T=J_2^{2^B}X_0^{2^{h_2}}.
\end{array}
\]

Use a trusted original seed, immutable samples and exact
shared boundaries. Assume at most two faulty transitions
and one arbitrarily damaged check row per span. The two
remaining rows must process the same samples correctly,
and the final acceptance decision must be reliable. For
a span of length at most \(B\) use a trusted direct replay.

**Backward step.** At least one direct row is intact.
Every input sample including the seed occurs on its right
with positive exponent. If any sample shares a prime
divisor with \(M\), the endpoint shares it too. A unit
endpoint therefore makes every input a unit. Start at the
last span and repeat backward. This argument works for
repeated prime factors and uses no modular division. Even
at \(B=2\) both direct exponents are positive. The third
row is kept in its ordinary form.

**Forward step.** Multiplying each intact direct equality
by \(J_k^{2^k}\) gives the ordinary equality. With units
established, the ratio of its sides is the weighted product
of transition errors \(F(k)\) in the
[geometric proof](mersenne_geometric_checks.md#why-the-three-checks-work).
For two errors it has the form \(x^{u^k}y^{v^k}\), so
\(F(k+2d)F(k)^{u^dv^d}=F(k+d)^{u^d+v^d}\).
Two intact passing rows propagate the value one by steps
of one or two to even \(B\). Thus \(F(B)=1\) and
\(X_T=X_0^{2^L}\). Starting at the trusted seed, every
saved boundary is correct. An interior error can heal
before that boundary.

**Use of the terminal.** For a hit, the reliable comparison
with 9 supplies the unit condition. For an exact negative
residue on an arbitrary modulus, check one terminal GCD.
A nonzero nonunit gives a proper divisor and leaves the
trajectory uncertified. Zero or a failed comparison calls
for recovery. In a screen that only needs to preserve
primes, any nonzero terminal would be a unit on a prime
modulus. The earlier method also had a conditional
screening option. The new guarantee on a hit covers
composite moduli too. Keep saved points provisional until
the final condition passes.

## Tests and limits

- At \(M=2047\), with \(B=4\), the exact first span is
  \(3,81,639\). The correct second span is \(639,968,929\).
  For \(639,623,9\), all three ordinary equalities pass with
  nonzero common values 1513, 979 and 1869. A reliable GCD
  in the previous design rejects this case. Both direct
  rows give **1780** and reject 9 even with one damaged row.
  Substituting 1780 for 9 passes all rows but fails the
  terminal unit condition. Both direct rows also reject
  the earlier modulo-35 example.
- Enumerate three transitions per span modulo 5, 7, 8, 10,
  11, 14 and 25 from seed 3 with spacing 4. The two first
  gaps independently take values 1 and 2. Allow arbitrary
  sample values including zero, at most two bad transitions
  per span and any one failed row masked in each span.
  Retain the first endpoint even if it is a nonunit.
  Of 120,512 paired trajectories with at least two passing
  equalities per span, 4,432 had a unit terminal. Every
  such trajectory had correct endpoints and invertible
  samples. Independent JavaScript BigInt enumeration agreed.
  Allowing two of three rows here models damage in testing
  only. The operational rule requires three passes.
- At actual proof spacings on five small moduli, 80 clean
  spans passed. In 640 inverse-error pairs the ordinary
  product at index zero would miss the pair. All 444
  wrong endpoints failed rows 1 and 2. Of 196 healed
  endpoints, 88 passed all rows. Odd spacing and a third
  erroneous transition each reproduced a wrong endpoint
  with only one failed row.
- Rebuilt all six small proofs at exponents 8179, 8191 and
  9689 with powers 7 and 10. Each matched its archived
  digest and passed the independent verifier, including
  a checkpoint round trip. These are test proofs of PRP
  computations.

## Arithmetic and pricing

Use \(R_m=J^{2^m-1}\). Construct a clean block by binary
doubling \(R_{2m}=R_m^{2^m}R_m\) and optional increments
\(R_{m+1}=R_m^2J\). For \(B-k=qm+r\), append \(q-1\)
copies of the clean block and \(r\) single ones, then
square \(k\) times. Inject the seed exactly \(h_k\)
squares before the end, splitting an append if needed.
When \(h_k>B-m\), first square the seed \(h_k-(B-m)\)
times separately. Each row has its own clean block.
Comparisons against direct modular powers passed on
33,908 combinations including zeros and surplus shifts.

At \(p=408944629,B=1056,n=378,a=189\ldots192\), the two
block widths are 528 and 211. The final direct evaluations
use 1,055 squarings each and 12 and 16 products respectively.
Including the third row and all updates gives 4,299 squares
and 1,161 products per span. At 1.5 squares per product this
is 1.5125% of main work. The prior GPU rows use 4,302 and
1,137 before the CPU product. The increment is 33 square
times, about **0.248 s** at 7.51772 ms per square.

The [previous T4 trial](mersenne_geometric_checks.md#full-width-t4-measurement)
ran 6,528 advances per plan and measured a separate
196.405 s CPU GCD. The final M4 proof and fault replay
used 11.08 s wall, 11.02 s user CPU and 34,045,952 bytes
peak RSS at low priority. The following estimates extrapolate
to a mean 399,359.989 advances per span. All rows below
are projections made before the [second T4 trial](#second-exponent-on-a-t4).

| Plan | Projected seconds/span | Saving vs separate 11M |
|---|---:|---:|
| Separate 11M, single check | 3,149.25 | reference |
| 10M, three products with eight-span unit batches | 3,092.82 | 1.792% |
| 10M, direct with unit hit | 3,051.64 | 3.100% |
| 10M, direct with one terminal GCD per 1,024 spans | 3,051.83 | 3.093% |

The last row saves 1.325% (1.0134×) against grouping eight
spans. Against 11M it gives 1.0319×, using a different
fault guarantee. Holding everything else fixed and using
only the first twelve timing segments changes that 3.093%
saving to a **0.227% loss**. The model reuses the previous
read and staging times and assigns the measured GCD price
to a different input. Direct kernel costs, buffer copies,
clock drift, recovery, proof generation and independent
replay need matched measurements. Transferring the mean
to the entire [788,011-test window](mersenne_radix_five.md#checked-base-3-intervals)
would save about 1.29–1.30% of modeled Mersenne main work.
This sensitivity is too uncertain to revise the discovery
estimate. The separate reciprocal search uses different
arithmetic.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_direct_checks.py --proofs
rtk proxy nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_direct_checks.py --price
~~~

## Second exponent on a T4

**Design.** The [new driver](mersenne_direct_t4.hpp) used
\(p=389151821\), giving \(117146371\) digits in \(2^p-1\).
The December 20 census records TF76 with no LL or PRP
status. This is the first recorded exponent congruent to
5 modulo 8 in \(389151744<p\le389152768\). The full
power-10 proof schedule has a first span of 380,032
steps, a convenient 128 plus 371 blocks of 1,024. The
choice fixed the exponent and the [three plans](mersenne_direct_t4.py)
before timing. No primality test completed at this size.

The build used the pinned PRPLL revision
`1f58cbc624bc8659f01ee556398bf164f32a500d`. The new
source package uses the same transform implementations
and effective settings as the previous paired test. All
three keep two lines per carry group. Plans 0 and 1 use
11M with one stream and graphs. Plan 0 works in place and
plan 1 uses separate buffers. Plan 2 uses 10M with separate
buffers, two streams and graphs disabled. The comparison
between plans 1 and 2 includes all three configuration
changes.

**Controls.** Compute \(X_{27}=3^{2^{27}}\) without
reduction. GMP then squares and reduces three times to
give \(X_{30}\), and separately computes \(X_{27}X_{30}\).
Each plan runs from \(X_5\) to both checkpoints and performs
the unequal product. Compare full canonical values before
reloading the common dense \(X_{30}\). A 128-step initial
gap then six blocks of 1,024 end at \(X_{6302}\). The
latter is a dense-input timing trial with the gap pattern
of a regular proof span. The first 30 steps are outside
the measured interval.

Each block contains four chunks of 256 squarings. Each
chunk position runs all six plan orders exactly once
over the six blocks. Sample clocks after draining the
queue every 64 advances. Every plan updates all three
accumulators on the first five block boundaries after
initialization. Record the first update and the combined
cost of the two others separately. Compare the complete
endpoint and the three interior products across plans.
Finally run direct rows 0 and 1, ordinary row 2 and a
separately timed ordinary row 0 on each plan. Rotate
which plan goes first for the three primary comparisons.
The 1,024 spacing uses clean blocks of 512 and 341. The
six-gap schedule and its 371-gap counterpart use the
same arithmetic counts for final checks, with the seed
injected at a different step for rows 1 and 2.

### Timing and accuracy

GMP reference generation took 13.091 s. All three plans
agreed with those values and each other on all four long
registers. Each register has 48,643,978 bytes in canonical
form. All six direct and six ordinary equalities passed.
The independent arithmetic reference stops at step 30.
The long agreement checks the implementations against
each other. It does not establish a final PRP residue.

| Plan | Main ms/step | Row 0 update ms | Extra two updates ms | Ordinary end s | Three checks end s |
|---|---:|---:|---:|---:|---:|
| 11M in place | 8.13210 | 13.188 | 51.732 | 9.386 | 27.755 |
| 11M separate | 8.14486 | 12.212 | 50.696 | 9.853 | 28.969 |
| 10M separate | 7.66802 | 12.924 | 48.845 | 8.687 | 26.259 |

The last two columns include the read and comparison
of each identity. Charge the terminal read once more.
The following totals sum measured stages from the same
run. They include the 128-step initialization, copies,
6,144 main steps, five updates, terminal read and the
specified final checks. They exclude setup, file writes,
extra diagnostics comparing the three accumulators and
the unused check stages. The single-check figures use the
timed first row of each update. The process actually ran
all three updates and all four final comparisons.

| Plan | One ordinary check s | One direct check s | Three checks s |
|---|---:|---:|---:|
| 11M in place | 60.679 | 60.297 | 79.309 |
| 11M separate | 61.332 | 60.554 | 80.703 |
| 10M separate | 57.058 | 57.026 | 74.875 |

With all three checks, 10M saved **7.222%** of measured
active time against separate 11M (1.0778×). With one
ordinary check on 11M and three on 10M, the shorter
transform cost **22.081% more**. The additional checks
protect against more faults. The separate-buffer 11M
layout lost 1.076% against in-place 11M with the ordinary
check. Its small gain in two earlier tests failed to
replicate at the second exponent.

**Clock sensitivity.** The 10M plan beat separate 11M on
20 of 24 main chunks and five of six gaps. Its mean main
saving was 5.855%, with 4.141% when separate 11M ran first
and 7.480% in the other order. Savings by 1,024-step gap
were −2.025%, 1.230%, 5.040%, 6.827%, 12.427% and 9.014%.
The 288 processor clock samples ranged from 435 to
1,170 MHz. Memory readings all gave 5,000 MHz. The mean
processor clocks of separate 11M and 10M fell from 928
and 1,036 MHz in the first half to 579 and 739 MHz in the
second. That leaves a large uncertainty about sustained
performance on a single plan. There is only one trajectory,
five updates and one timing for each final check per plan.

### Price at the native proof spacing

Of 1,024 spans, 512 start with 128 squarings. The other
initial gaps range from 121 to 127. Scale the first
squaring charge by \(127.0751953125/128\), keep the copy,
terminal and verification charges fixed, and price 371
main gaps and 370 updates at their measured means.
There are 4,182 extra squares and 1,138 products per
three-row span. An independent decimal summation of the
raw records matched both the short totals and the
following **projections**.

| Plan | One ordinary check s/span | Three checks s/span |
|---|---:|---:|
| 11M in place | 3,104.94 | 3,142.45 |
| 11M separate | 3,110.01 | 3,147.88 |
| 10M separate | 2,927.77 | 2,963.41 |

Three 10M checks project to 5.860% saved against three
separate-buffer 11M checks, 4.714% against one separate
11M check, or 4.558% against one in-place 11M check.
Using only the first and second halves of main timings
with the other prices fixed gives 0.272% and 8.480% for
the 4.714% comparison. By thirds it gives **−1.612%,
4.793% and 9.735%**. The timing windows share controls
and thermal history. These are sensitivity calculations.

With a 128-step first gap, relative to ordinary separate
11M, the 10M triple adds 16.175 s in fixed costs after
subtracting one update difference. Each 1,024-step gap
saves 0.439 s including the additional update. The first
predicted crossover is **37 gaps, or 38,016 steps**.
The short measurement ends at six. A measured comparison
above the crossover with long contiguous runs in both
orders would address the clock effect directly.

For a negative result charge one terminal GCD at the
earlier 196.405 s CPU price on 10M only. That gives 35.124
days against 36.859 days for separate 11M. In a model
with independent Poisson faults that force an entire
span to repeat, the 10M advantage vanishes at about one
such event per 7.88 million steps, with zero retries
on 11M. No measured fault rate is available. The 10M
transform still has [known reconstruction limits](mersenne_radix_five.md#reconstruction-limits).

Apply the [proof and replay model](mersenne_proof_power.md#serial-and-overlapping-schedules)
to both plans with power 10, 380,032 final squares,
1,013 combinations, seven odd levels and 1 s I/O per
temporary point. Price the native proof at the separate
11M square rate. Price the independent CPU verifier at
0.789887 s per folded square and 196.405 s per GCD.
Those CPU rates come from different exponents and hosts.
The projected shared proof costs 4,927 s, and independent
verification costs 308,431 s. On a clean composite:

| Scenario | Ordinary separate 11M days | Triple 10M days | Saving |
|---|---:|---:|---:|
| Native with proof | 36.916 | 35.181 | 4.700% |
| Serial with independent verification | 40.486 | 38.751 | 4.286% |

The native row would set steady throughput with perfect
overlap. Both scenarios omit recovery, contention and the
cost of independently proving and confirming a prime on
a hit. Transferring the pre-proof saving to all 788,011
eligible tests would save about 1.97% of modeled Mersenne
main work at the same odds. Full-span evidence and the
necessary transfer across that population are missing.
The [reciprocal model](prime_norm_window_queueprice.md)
uses a separate search strategy.

### Direct run evidence

The one-time [receipt](<../experiments/short-transform-332268407/race/cuda-389151821-direct/report.json>)
has SHA-256
`42116c98c33c9a07296a23de3578c1b60f3f316d3bd0dd30d9ee3c8b9cc57395`.
The 572,769-byte package regenerated exactly. Its digest
and the worker matched the preallocation record. Host
syntax checking, 192 small-field C++ comparisons and
16 malformed-log controls passed. All four older T4
receipts passed offline verification.

On December 20 the T4 used driver 580.82.07 and g++
13.3.0. The build took 85.18 s and the resident process
329.83 s. Allocation through confirmed release took
434.53 s, 0.15933 CU by elapsed time at 1.32 CU/h and
0.14268 CU by balance change. A fresh meter read showed
283.76897 CU, zero assignments and zero CU/h.

~~~sh
rtk proxy ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_native_t4.py --direct --verify
~~~

## Checking multiple proof points together

The [grouped checker](mersenne_batched_points.py) amortizes
the long final squarings while retaining a check on each
saved point. It assumes at most **two wrong transitions
and one damaged row in the entire group**. The earlier
checker allows that many in each span. This distinction
matters even when the terminal is a unit.

Take \(H=2^d\) spans for \(d\ge1\). For span \(i\) let
\(S_i\) be the seed, \(Y_i\) the endpoint, \(J_{i,k}\)
the interior accumulator, \(a_i\) the first gap and
\(n\) the common number of full blocks of even size
\(B\ge4\). Boundaries are immutable and \(S_{i+1}=Y_i\).
Keep every row independent. Require every equality to
pass. Use the same trusted start and terminal unit
condition as before.

**Two direct rows.** For each of \(k=1,2\), write
\(A_k=\prod_i J_{i,k}\), \(h_i=a_i+kn\). Check

\[
 Y_H=A_k^{2^B-2^k}S_1^{2^{h_1}}
       \prod_{i=2}^H S_i^{2^{h_i}-1}\pmod M.
\]

This is the multiplied direct expression with one copy
of each internal boundary removed from both sides as a
formal factor. The reduced equality is the one enforced.
It requires no cancellation in a ring with zero divisors.
In an intact direct row every input has positive exponent,
so a unit terminal certifies all inputs. At least one of
the two rows is intact. After establishing units, the
ratio of the two sides is \(\prod_i F_i(k)\) from the
[geometric identities](mersenne_geometric_checks.md#why-the-three-checks-work).

**Subset rows.** Label each span with the \(d\) bits of
its zero-based index and one extra bit making its weight
odd. For each bit check the product of the ordinary
\(k=0\) comparisons over the spans with that bit set.
There are \(d+1\) rows, each using half the spans. Each
span has at least one set bit. Two distinct labels differ
in at least two bits.

- When both errors are in one span, intact global rows
  give \(F_i(1)=F_i(2)=1\). If one global row is lost,
  every subset row is intact, giving \(F_i(0)=1\) as well
  as the surviving global equality. Either pair propagates
  to even \(B\). This reasoning includes a single error.
- With one error in each of two spans, at least one
  intact subset row contains precisely one of them. Its
  \(k=0\) comparison forces that error to equal one.
  For the other error \(e\), an intact global row gives
  \(e^{2^{kr}}=1\) where \(r\) is the number of subsequent
  transitions in its span. Since \(B\ge k\), this forces
  \(e^{2^{Br}}=1\), enough to certify its endpoint.

Starting at the trusted seed the saved endpoints are
therefore correct. To evaluate the seed product without
division, set \(m=\min_i a_i\), \(t_i=a_i-m\),
\(V=\prod S_i^{2^{t_i}-1}\), \(P=V\prod S_i\).
Then the seed factor in the direct equation is
\(P^{2^{m+kn}-1}S_1V\). Compute \(V\) by merging seeds
with equal offsets, keeping suffix products and scanning
positions from the highest offset down to one. At each
position square the running value and multiply by that
suffix. Build the two powers of runs of ones by binary
doubling and increment. In each subset row group seeds
by offset and use the shared trailing squarings from the
ordinary comparison.

### Tests of group limits

In four spans with \(n=2,B=4,a=(1,4,2,3)\), enumerate
every possible replacement at zero, one or two of twelve
transitions from seed 3. The moduli are 5, 8, 14 and 25.
Independent Python and JavaScript BigInt runs agreed on
54,040 trajectories, 38,116 with unit terminal. Of those,
36,432 had a wrong saved endpoint. All failed at least
two rows. Of the 176 trajectories that could pass with one
row damaged, all saved endpoints were correct and all
samples were units.

Modulo 14 a fault taking the penultimate sample to 7
gives a wrong terminal 7 that passes all five comparisons.
The terminal unit condition catches it. Modulo 31,
negating the first two saved endpoints affects two subset
checks. Dropping the parity bit would let one damaged
check hide both errors. Negating all four endpoints gets
past every check even with an invertible terminal. These
four errors are outside the group guarantee and within
the original per-span budget.

The full 1,024-span schedules at both large exponents
passed modulo 1,000,003 using independently computed
powers at each sampled position. Two sign errors gave the
expected two failed comparisons. The low-priority M4
replay took 1.14 s wall and 1.12 s user CPU with
24,969,216 bytes peak RSS.

### Arithmetic and retry tradeoff

Count a product as 1.5 squarings. Search multiples of
32 through 32,768 with a common full-block count for all
spans and charge the maximum first-gap spread. For the
389,151,821 schedule, the original three separate checks
at spacing 1,024 use 1.54961% extra arithmetic. The
group prices include product preparation and verification.

| Spans | Spacing | Overhead | Checking saved | Main plus checking saved | Retry threshold in steps |
|---:|---:|---:|---:|---:|---:|
| 4 | 1,696 | 1.11435% | 28.09% | 0.429% | 265 million |
| 8 | 2,208 | 0.88261% | 43.04% | 0.657% | 404 million |
| 16 | 3,040 | 0.68209% | 55.98% | 0.854% | 664 million |
| 64 | 5,504 | 0.41428% | 73.27% | 1.118% | 2.13 billion |
| 1,024 | 20,000 | 0.14247% | 90.81% | 1.386% | 27.86 billion |

With mean span length \(L\), overhead fractions \(c_1,c_H\)
and the same independent Poisson rate per main advance,
assume any detected fault requires replaying the entire
affected group. The break-even mean spacing between faults
is \((H-1)L/\log((1+c_1)/(1+c_H))\). More frequent
retries favor the original cadence. At 408,944,629,
groups of eight give 0.646% modeled main plus checking
savings at spacing 2,112. These counts exclude extra
live registers, transfers, error recovery, proof generation
and independent verification. The reductions overlap
the verification charges in the earlier T4 model.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_batched_points.py
~~~
