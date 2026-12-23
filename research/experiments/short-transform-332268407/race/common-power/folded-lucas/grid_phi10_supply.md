# How much does a larger supply of candidates help?

Two independent searches through \(2^{44}\) found divisors for **3,641,102 of 8,214,570** numbers with at least 100 million digits. The other **4,573,468** still need primality testing. The larger supply makes a second search schedule possible. Its estimated saving depends on the prime-density model and on transferring timings from a different arithmetic implementation.

## Do the densest rows keep their lead?

In the [Prime Grid viewer](<../../../../../../Explore Prime Grid.html>), the column and diagonal shift of 2,310 and the row shift of 330 at width 32,767 preserve residues modulo 2, 3, 5, 7 and 11. Replaying two disjoint samples in the viewer produced **1,160,099 double primes in 90,176,000 pairs**. Matching by position and small divisors predicted 1,160,334.14, a difference of −0.58 reference standard deviations. The two halves display the same integers in reverse directions. The replay uses the upper half once. [Viewer replay](grid_scan_viewer_check.cjs) · [Detailed controls](grid_scan_sanity.md)

I also tested a row rule directly on the new candidate list. Each row holds the three largest input indices fixed and varies the smallest. A row qualifies if it has at least 16 positions and at least 75% of them survive through \(2^{40}\). The next round uses only divisors between \(2^{40}\) and \(2^{44}\). For comparison I used the overall second-round survival rate at each row length, weighted by the number of selected positions at that length.

| Selection | Passed through 40 bits | Passed through 44 bits | Retention |
|---|---:|---:|---:|
| All rows | 5,032,167 | 4,573,468 | 90.885% |
| 10,272 dense rows | 224,691 | 204,312 | 90.930% |
| Reference matched by row length | 224,691 | 204,206.95 expected | 90.883% |

The difference of 105 positions is 0.047 percentage points. Both sieve implementations reproduced the counts. The candidates share inputs and the endpoint measures further trial division. I give the dense rows no extra weight in the discovery estimates.

## Candidate construction and sieve

Let \(M=2^{20}\). Take the first 120 even integers \(a\ge912988\) with \(a\bmod11\in\{3,8\}\) and odd part a prime greater than three. They run from 913,058 to 919,916 and have distinct odd parts. For each \(i<j<k<l\), set

\[
 B=a_i a_j a_k a_l,\quad X=B^M,\quad N=\Phi_{10}(X)=X^4-X^3+X^2-X+1.
\]

The odd prime factors identify the four indices uniquely. The polynomial increases over this range. Interval arithmetic gives **100,001,028 to 100,053,547 digits** from the endpoint products, using \(1-1/X<N/X^4<1\). All bases are even, coprime to 3 and below \(2^{80}\).

Every prime divisor \(q\) must be 1 modulo \(10M\). The exceptional primes 2 and 5 are excluded directly since \(X\) is even and \(X\bmod5\in\{0,1\}\). Otherwise \(X\) has order 10 modulo \(q\), so \(B\) has order \(10M\). The sieve processes 142,707 possible trial primes. It matches pairs of input products whose combined \(5M\)-th power is −1, then checks the polynomial to exclude \(X=-1\).

The primary implementation checks the first divisor recorded for each eliminated candidate with a fresh GMP evaluation. The independent implementation generates its own axes and trial primes, pairs the outer inputs against the inner ones and directly evaluates the polynomial at matches. Both counted **4,793,307 divisor incidences**. The primary replay took 21.05 seconds in the search and 1.40 seconds in GMP verification under load. The independent replay used 6.53 CPU seconds including the row control. Both ran at low priority, one at a time. [Primary driver](grid_phi10_supply.py) · [Pair search](<../../../../../eff-prime-search/quartet_cyclotomic.cpp>) · [Independent replay](grid_phi10_check.cpp)

The survivor mask uses zero-based rank \(r=i+\binom j2+\binom k3+\binom l4\), least significant bit first. Both implementations agreed on all 1,026,822 bytes. The rank sum is 18,785,133,887,506. The first rank is 0, with \(B=695188946579838621618272\). The last is 8,214,563. The SHA-256 digest is ea318612c16e07f0d50f324479e9093d08408c1703ab3f37916bfd199e9f82b4. [Saved mask](grid_phi10_survivors.bits)

For eligible \(q\) there are \(4M\) primitive roots of order \(10M\). Treating the products as independently uniform in the nonzero classes across these primes predicts \(8214570\prod_q(1-4M/(q-1))=4,572,309\) survivors, or 4,572,556 starting from the observed 40-bit count and applying just the later terms. This checks the attrition model inside the sieve range. The density of primes far beyond that range is an extrapolation.

## Proof path and inconclusive witnesses

Here \(B\equiv\pm4\bmod11\), giving \(X\equiv4\) and \(N\equiv7\bmod11\). Since \(N\equiv1\bmod4\), quadratic reciprocity gives Jacobi symbol \((11/N)=-1\). Let \(d\) be the product of the four odd prime inputs. Put \(H=11^{(N-1)/(2d)}\bmod N\).

* If \(H^d\ne-1\bmod N\), Euler's criterion proves compositeness.
* Otherwise check \(\gcd(N,\prod_{p\mid d}(H^{d/p}+1))\). A proper nontrivial divisor proves compositeness. A gcd equal to \(N\) calls for checking components individually and retrying an inconclusive witness.
* A gcd of one together with the sign gives \(w=11^{(N-1)/X}\) exact order \(X\) at every prime divisor. The [descent theorem for this exponent](../../phi10/uniform.md) then proves primality. An alternate base with Jacobi symbol −1 can use the same test. [Certificate verifier](../../phi10/uniform.py)

The reduced replay uses exponent 16. FLINT independently identified seven primes among 640 examples. All 633 composites failed the Euler sign. Three primes passed the full order check with 11. The other four passed on retry.

| Base B | Missing odd component with 11 | Successful alternate |
|---:|---:|---:|
| 4,807,040 | 37 | 19 |
| 100,937,984 | 7 | 22 |
| 187,440,224 | 103 | 22 |
| 394,652,416 | 29 | 22 |

The [extended proof](../../phi10/uniform.md) covers both the reduced examples and the prize-size range. It also allows a nonzero product check in place of the gcd. The replay checks both criteria. Conditional on primality, a uniformly random nonresidue passes all four odd components with probability \(\prod_{p\mid d}(1-1/p)\ge0.999195866\) for the large family. The fixed base 11 has a guaranteed sign on primes and an unknown order success rate.

## Arithmetic verification

The six transform primes have product \(Q\). Across the new bases, the [coefficient bound](../../phi10/packed.py) is at most \(0.475033Q\), allowing unique signed recovery. Only 34 bases from the earlier population fit the arithmetic range and survived the same cutoff. [Earlier counts](../../phi10/deeper.json)

The previous GPU implementation specialized to \(79200457\cdot2^{53}\). The new bases have \(4\le v_2(B)\le27\). For a coefficient c and multiplier 1 or 11, the new splitter adds a bias to obtain a positive integer below \(2^{24}B^2\). It estimates successive quotients by \(B^2\) and \(B\) with precomputed reciprocals, corrects each by at most one and removes the bias to give two centered digits and a small high part. [Splitter and bounds](grid_phi10_carry.h)

The host comparison matched 840,960 output words in 360 reduced cases across 30 surviving base selections and both multipliers. At the last surviving base one full-width square of eight constant blocks followed by multiplication by 11 took 5.628 CPU seconds including verification. Direct triangular sums checked all 4,194,304 coefficients, including 1,514,610 negative values. GMP checked their splits. A separate reconstruction from three unscaled output fields checked all 25,165,824 words, the exact integer carry equation at each digit and the four wrap conditions. This covers one structured full-size step. Chained full-size runs and GPU timings for this carry implementation remain unverified. [Host implementation](grid_phi10_step.cpp) · [Driver and witness retries](grid_phi10_step.py)

## How sensitive is the time estimate?

The rough-number model gives \(u=44e^\gamma/\log_2 N\) per survivor. With independent outcomes the chance over n tests is \(1-(1-u)^n\). The endpoints give **2,938,231 to 2,939,774 tests for 50%**, or 65.98% to 66.00% for the whole list. Shared inputs could affect independence. The schedules charge 332,370,688 steps per new test and use the lower endpoint probability. At 5.20 ms a test takes 20 days. A one-year search confined to this family would have 10.73 seconds per test.

For the first comparison, take all 727,184 Mersenne candidates within the fastest measured transform's size range, then enough new candidates to reach 50% modeled odds. The [census model](grid_census.md) uses \((b-1)/(\gamma p s)\) for a Mersenne exponent p screened to b bits with estimated P−1 survival s. The second comparison applies \(be^\gamma/(p s)\) to the same records to match the new family's rough-number assumption. Each comparison recomputes its own Mersenne-only reference.

| Model for Mersennes | Mersenne only, T4-years | Extra new tests after 727,184 | Break-even step | At 5.20 ms | At 5.55 ms |
|---|---:|---:|---:|---:|---:|
| Census | 165,479 | 1,793,962 | 5.890 ms | 152,439 years, 7.88% saved | 159,057 years, 3.88% saved |
| Same rough-number model | 156,987 | 1,746,134 | 5.590 ms | 149,818 years, 4.57% saved | 156,259 years, 0.46% saved |

At 5.55 ms with the same rough-number model, a 0.71% drop in the new candidates' assumed \(-\log(1-u)\) removes the saving for this schedule. At 6.00 ms the fixed order costs 167,565 or 164,540 T4-years respectively.

Allowing the full census and ranking by \(-\log(1-u)\) per second gives the following projected schedules. They extend the fastest measured Mersenne rate to larger exponents. The final count rounds up to a whole test.

| Model | Assumed new step | Mersenne tests | New tests | T4-years |
|---|---:|---:|---:|---:|
| Census | 5.20 ms | 888,777 | 1,555,353 | 152,157 |
| Census | 5.55 ms | 1,137,208 | 1,198,346 | 157,229 |
| Same rough-number model | 5.20 ms | 1,043,466 | 1,264,579 | 148,732 |
| Same rough-number model | 5.55 ms | 1,298,121 | 890,997 | 152,697 |

The two previous fixed-base GPU samples give weighted times of 5.1811 and 5.5331 ms if the old mixed and plain steps transfer to the new exponent mix. The final \(M v_2(B)-1\) bits of \((N-1)/(2d)\) are zero. The calculations use the more expensive endpoint for the suffix length. New carry costs, error checks, transfers, restarts, proof and independent verification require further measurement. The estimates concern discovery. EFF also requires priority and peer-reviewed publication. [Calculation](grid_phi10_schedule.py) · [First GPU sample](../../phi10/cuda/summary.json) · [Second GPU sample](../../phi10/tf/hybrid/summary.json) · [EFF rules](https://www.eff.org/awards/coop/rules)

## Offline replay

Run from this directory with assertions enabled, the existing project checkout, Homebrew GMP and the cached Python packages. The default supply run compares the saved mask. The optional record mode creates a new mask only when the destination is absent.

~~~sh
rtk proxy nice -n 19 node --v8-pool-size=1 --single-threaded grid_scan_viewer_check.cjs
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_phi10_supply.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_phi10_step.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_phi10_schedule.py
rtk proxy nice -n 19 python3 -B - <<'PY'
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
with TemporaryDirectory() as tmp:
    path = Path(tmp)/'check'
    run(['rtk','proxy','clang++','-std=c++17','-O3','-Wall','-Wextra','-Werror','grid_phi10_check.cpp','-o',path],check=True)
    run(['rtk','proxy',path,'grid_phi10_survivors.bits'],check=True)
PY
~~~
