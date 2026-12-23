# How much annual time can a deeper sieve buy per aggregate?

## Protocol and outcome · December 21, 2026

On the slower proof schedule at .99 density, an evaluator could
spend **8.651801 T4 seconds per row** on the fixed 44-bit prefix
or **11.065623 seconds** after a projected 60-bit screen at
twice the inherited price. The latter assumes a model of how many
rows the screen removes. The calculation sets a runtime target.
An evaluator meeting it remains unknown.

Before sampling, select one extra depth, 60 bits. Require at
least 15% fewer aggregate inputs than the entire measured 44-bit
list and more than 9.50 s per remaining input on the slower
annual schedule, with a separate overflow allowance. Check the
same gates at both prime densities and both proof prices. Report
the original screen tariff and a doubled charge for sensitivity.
Compare total time at the 9.50 s threshold on **the same initial
prefix** with and without the extra sieve. Charge all rows up
to the budget cap even if a winner comes early.

The measured inventory comprises 3,271,642 distinct primitive D
for \(N=(16D)^{2^{23}}+1\). Use the ascending survivors of the
first 3,600,000 eligible 40-bit survivors after removing every
hit through 44 bits. The prior census gives the ascending
little-endian u64 SHA-256
fb4682404a96cc46b95fa832a144faee867c0e3721f05a592ad22e69f6d33c35.
The replay takes this count from the earlier work and samples
the underlying axes directly. [Inventory and holdout](gfn_progression_holdout.md#holdout-results)

## Matching discovery odds

For each density \(s=1,.99\), use the prior
\(p\simeq s\,44e^\gamma/333192839\) and independent occupancy
\(P(n)=1-(1-p)^n\) on the original 44-bit list. The replay uses
the finite error enclosure in [the size model](gfn_size_conditioning.py).
Here .99 multiplies the probability. Actual prime prevalence and
dependence in this fixed family remain unmeasured.

Use the [all-positions coefficient](gfn_all_positions.md#one-random-64-bit-prime)
\(C_X(N)=\tau(N)/2-1\), where \(X=(16D)^{2^{22}}\).
Every divisor of N is one modulo \(2^{24}\), and N lies strictly
between consecutive squares. Pairing complementary divisors gives
this count of divisors from \(2^{44}\) through X on the measured
list. Use one uniformly drawn odd prime below \(2^{64}\) as the
shared modulus. A zero residue nominates a candidate. A prime
always qualifies. Deduct the original .000085955 union bound for
any composite nomination on the entire list. Send the first
nomination for deterministic proof and independent verification.

Keep the annual implementation allowance .0040042001 and gross
target .504091771761, leaving a required net .500087571661.
Reserve another \(5\cdot10^{-9}\) for sampling and overflow.
Use the same conservative deductions on each side of the
cost comparison. Select the first
\[
 n=\left\lceil
 \frac{\log(1-.504091771761-.000085955-5\cdot10^{-9})}
      {\log(1-p)}
 \right\rceil
\]
rows before looking at later hits. The replay brackets each
integer with 200-bit ball arithmetic.

| Density | Full list occupancy | n | Prefix occupancy | Net at n−1 | Net at n |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .536751917818 | 2,982,720 | .504177803510 | .500087526792 | .500087643410 |
| .99 | .533173507761 | 3,012,848 | .504177747124 | .500087471573 | .500087587024 |

Keep this prefix frozen. Every deletion must furnish a proper
divisor verified by directly squaring the original base 23 times
modulo q. Removing these composites preserves the first prime
and its original index. Stop and count failure on overflow.
The probability calculation uses a union bound and requires the
occupancy and count models to hold jointly. It needs neither
independence of these failure events nor a new per-survivor
prior after the sieve. The smaller input count reflects
certified composite removal under the modeled budget. There is
no trained ranking model or new target-size prime label.

## Fresh harmonic sample

For prime \(q=1+2^{24}k\) in the added range, \(2^{20}\le
k<2^{36}\), let \(H=\sum_q 1/k\). Use sixteen dyadic bands
with [the existing proposal law](gfn_progression_holdout.md#exact-distribution-of-the-sample).
Choose uniformly a band starting at b, an allowed residue of k
modulo 255255, and a turn among \(M=\lceil b/255255\rceil\).
Start at the first such residue at or above b and add the turn
times 255255. Reject excess positions at or above \(2b\).
Retain with probability \(209715M/k\) and require q prime.
Each prime position has unconditional mass
\(209715/(16\cdot92160k)\). Conditional on the count, accepted
columns follow the harmonic law under iid random draws.

Use Python 3.12 Random(20261229181) for 262,144 proposals. Draw
32,768 ordered pairs independently with replacement by a single
NumPy PCG64(20261229182) integers draw of shape (32768, 2)
on [0,2400). Form D as the corresponding left and right axis
product. Preserve repeats. The 5,760,000 raw pair occurrences
cover every distinct row in the 44-bit list. Choose any one
occurrence of each distinct row to embed any eligible prefix.
This permits a uniform lower bound without recomputing the
census. [Shift-four axes](gfn_shift_four.md#inventory-and-the-shared-calculation)

Write \(Y_i(q)=1\) if \((D_i/q)=(-1)^k\), and \(-1\) otherwise.
For each row sum these signs over the m accepted columns.
Accumulate the negative and positive parts separately. Sum the
squared inner products of the sign vectors on disjoint adjacent
row pairs. The [replay](gfn_tag_prefix.py) measured

| m | Negative sum | Positive sum | Paired squares |
| ---: | ---: | ---: | ---: |
| 22,758 | 1,998,854 | 1,945,332 | 375,299,028 |

SHA-256 of the accepted k stream and the row-major index pairs
respectively, in little-endian u64 draw order

~~~text
7aaeedcecbe1a86a03a4b29adbbb7e22afe74359e1a1c1153d9889c3fda28e22
2358bc19aeb8437cc0eff5094d19f2056eb2e8804e09eedef9c9facaf532608a
~~~

## From signs to a conditional count cap

Use one-sided Bernoulli KL endpoints at \(\delta=10^{-9}\)
for the proposal fraction, the mean negative part divided by
m, and the mean paired square divided by \(m^2\). The latter
two are bounded observations conditional on the columns.
Multiply the lower proposal endpoint by \(16\cdot92160/209715\)
to bound H. The resulting lower mass and two upper moments,
rounded outward, are
\[
 H_0=.585830589618723,\quad B=.004959630726750,\quad
 U=.001462808699649.
\]
With \(\rho=2900000/5760000\) and \(a=.10\), the
[worst-subset inequality](gfn_progression_holdout.md#one-fixed-worst-subset)
gives a fourth one-sided bound at the same risk. For every
subset of at least 2,900,000 rows the average shortfall of
true harmonic compatibility below one half is at most
\[
 d=\frac{1-\exp\{[-aB+(\log(1-a)+a)\sqrt U]/\rho+
                      \log(\delta)/m\}}{2a}
 \le .011501221070874 .
\]
This uses the fixed worst set defined by true compatibility
before sampling. The four bounds cover both prefixes and all
prices simultaneously. Only the negative direction enters.

Under the [prescribed-sign model](gfn_sign_prefix.md#conditional-law-and-variance)
each q gets fresh, independent uniform higher logarithm lifts
of the odd axis primes with their actual quadratic signs.
Primitivity gives strike probability \(1/k\) on a match and
zero on a mismatch. For harmonic match fraction f, removal
probability is at least \(1-e^{-Hf}\). Use its chord through
one half and a constant thereafter. Evaluating with unrounded
endpoints gives mean removal at least
\[
 R=(1-2d)(1-e^{-H_0/2})\ge .24807400729549 .
\]
This is a lower bound within the model. The signs alone give
no proper-divisor witness.

For \(K=2^{20}\), use the existing covariance bound of 34,912
on the row sums of the gcd-of-minors excess. For the surviving
count this bounds the predictable variance by
\(n(1+34912/(K-1))/2<.517n\), and each positive increment
by \(n/K\). The proof applies to the shorter sequence ending
at 60 bits. With \(\lambda=\log(10^{10})\) and
\(z=n\lambda/(3K)\), charge
\[
 T=\left\lfloor n(1-R)+z+\sqrt{z^2+2(.517n)\lambda}\right\rfloor .
\]
Freedman gives overflow probability at most \(10^{-10}\)
per prefix. Even charging both prefixes, the four sampling
and two overflow debits total \(4.2\cdot10^{-9}\).
[Joint count bound](gfn_progression_holdout.md#joint-count-width-and-recovery-budget)

| Density | 60-bit cap T | Fewer than full 44-bit list | Fewer than matched prefix |
| ---: | ---: | ---: | ---: |
| 1 | 2,251,233 | 31.189507% | 24.524159% |
| .99 | 2,273,930 | 30.495757% | 24.525565% |

## Annual charges

Use \(Y=31557600\) T4 seconds per year. The
[one-primary policy](gfn_single_tag.md#annual-sensitivity-for-one-deterministic-proof)
charges 10,800 seconds for setup and the shallow
census and 2,911,279.907665 for one independent windowed replay.
Include the full primary and eight retries over 318 protected
intervals. Stop on a dispute, quarantine or exhausted retries.
The replay checks the padded retry tail. The proof rates and
incident assumptions come from the [annual schedule](gfn_late_window.md#one-independently-verified-winner).

| Rates | Primary s | Eight retries s | Total fixed F including setup and replay s |
| --- | ---: | ---: | ---: |
| Historical | 2,196,360.017812 | 95,288.511085 | 5,213,728.436563 |
| Slower | 2,466,600.222757 | 102,359.263459 | 5,491,039.393882 |

Price all 68,718,428,160 added raw positions over the full
grid, including rejected proposals, direct confirmation,
output handling and recovery. Prorate the [early tariff](gfn_doubled_screen.md#projected-50-price)
rounded up from 58.67499813 to 58.675 T4-years. That tariff
starts at k = 256. The incremental charge is
\[
 S=58.675Y\,\frac{2^{36}-2^{20}}{2^{48}-256}
  =452054.181197\ {\rm seconds}.
\]
The doubled sensitivity reserves 904,108.362395 seconds.
Linear transfer is a pricing assumption. The original
[62-bit calibration](gfn_screen.md)
used a different workload. The same shift-four grid had
confirmed hits at 41–42 bits and timed T4 windows at 73–86
bits with zero ordinary high hits. The 43–44 census was on
the CPU. This evidence leaves the full 45–60 hit count,
recovery and throughput untested on this setup.
[T4 observations](gfn_progression.md#t4-receipts)

For an aggregate cost t, charge \(F+nt\) on the matched prefix
and \(F+jS+Tt\) at \(j=1,2\) after screening. Include every
additional acquisition, setup, data read, modulus draw, feature computation,
training, inference, coefficient evaluation, transfer and
selection in the aggregate allowance. The proposed exact
coefficient filter itself uses no training. The table gives
the largest amortized seconds per aggregate fitting Y.

| Density | Rates | Whole 44-bit list | 44-bit prefix | 60 bits, S | 60 bits, 2S |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | Historical | 8.052187 | 8.832164 | 11.501172 | 11.300369 |
| 1 | Slower | 7.967424 | 8.739191 | 11.377990 | 11.177187 |
| .99 | Historical | 8.052187 | 8.743844 | 11.386374 | 11.187575 |
| .99 | Slower | 7.967424 | 8.651801 | 11.264422 | 11.065623 |

At .99 and slower rates the two per-row allowances break even
at \(j=(Y-F)(1-T/n)/S=14.142047\). This compares allowable
prices. At the specified hypothetical **9.50 s** and **2S**
the full matched totals are

| Density | Rates | 44-bit prefix years | 60-bit years | Saved | Speedup |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | Historical | 1.063122 | .871567 | 18.0182% | 1.21978× |
| 1 | Slower | 1.071909 | .880354 | 17.8705% | 1.21759× |
| .99 | Historical | 1.072191 | .878399 | 18.0744% | 1.22062× |
| .99 | Slower | 1.080979 | .887187 | 17.9275% | 1.21843× |

Both conditional gates pass. The largest uncertainty is the
cost of evaluating the coefficient at a single target index.
The sample bounds cover neither this cost nor the prime prior,
the lift model or the hardware extrapolation. Keep the
[campaign estimates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
until an actual evaluator and an independently checked timing
support a replacement. The next decisive test is to count the
operations and memory of a single-index method, including all
auxiliary values it requires, against the 11.065623 s allowance.

## Optional restriction on the random modulus

Restrict the draw to primes strictly between \(2^{56}\) and
\(2^{64}\). For \(E=\lfloor333192839/44\rfloor\), a composite
has \(0<C_X(N)<2^{E-1}\) and hence at most
\(\lfloor(E-1)/56\rfloor\) distinct prime divisors in this
range. The [central binomial bound](gfn_all_positions.md#one-random-64-bit-prime)
leaves at least \((2^{64}-65)/64-2^{56}\) choices. A union
bound over the full inventory gives risk below .000002046533.
The main comparison keeps .000085955 throughout.

## Reproduction

Run from the project directory with the prior local archive
dependencies available.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_tag_prefix.py
~~~

On the M4, the initial sample and pricing calculations took
1.64 CPU / 1.74 wall seconds combined, peak RSS 86,245,376
bytes. The integrated replay took 1.10 CPU / 1.17 wall seconds.
The final replay with 2,048 whole-base Euler checks took
1.16 CPU / 1.27 wall seconds. Total 3.90 CPU / 4.18 wall
seconds, peak RSS 88,129,536 bytes. It uses the original tariff's
\(2^{48}-256\) denominator, correcting the preliminary
\(2^{48}-512\) by under half a microsecond per screen.
FLINT checked every retained q and GMP rechecked each one.
The bitset signs were checked by direct Jacobi symbols on
the first row and one position on each later row. The replay
reuses the original sign routines. Full independent replication
of this new sample and physical transfer to 60 bits remain
open. No GPU, cloud allocation or full prime test was used.

## Independent replay protocol

Reconstruct the proposal wheel by iterating ordinary gcd, use
GMP's primality screen, and require the recorded hash of all k.
Reconstruct the axes by a largest-prime-divisor sieve and form
their sign vectors separately by Euler's criterion after quadratic
reciprocity. Require identical raw pair hashes and all four integer
statistics without using the existing population or sign routines.
Use direct KL inequalities at the printed outward decimal endpoints,
verify both prefix minimality tests, survivor caps and the slower
doubled-price allowances. This checks the sample calculation on
the same draws. A later-factor census and a target evaluator would
require different experiments.

The [second implementation](gfn_tag_prefix_check.py) matched both
hashes and all four counts. Even using the outward printed endpoints
the removal floor was .2480740072954979. Both n and T pairs agreed.
The slower doubled-charge allowances were 11.177187010 and
11.065623060 seconds. The stressed matched saving at a hypothetical
9.50 seconds per evaluation was 17.927463242%. This run took
.67 CPU / .74 wall seconds on the M4, peak RSS 66,617,344 bytes.
To reproduce, substitute gfn_tag_prefix_check.py in the command above.
