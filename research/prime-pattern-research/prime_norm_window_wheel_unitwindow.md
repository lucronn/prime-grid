# Testing the actual 683 Lucas multipliers

## Protocol · December 20, 2026

The [complete-period forecasts](prime_norm_window_wheel_unitlaw.md)
were frozen before inspecting the eight strata. Test them
on every TF17 to TF18 and TF18 to TF19 position, including
the first census of the latter band. Adjust a competing
model for the actual finite multiplier list. Separate a
change due to multiplier weights from effects of the
earlier sieve on exponent phases.

1. Derive the exact periodic hit rate at each fixed \(m\)
   and parity, conditioning on \(\gcd(r,m)=1\), then
   \(3\mid r\) and the sign \(\lambda\). Compute the
   product of conditional misses separately per multiplier
   and stratum. Weight removal predictions by actual
   pre-band survivor counts. Use both products of
   parity-specific rates and products in all eight strata.
   The primary metric is maximum absolute relative error
   across the two parities in the new TF19 band. Require
   less than 2% and an improvement over the previous
   full-period parity predictions. Also report the eight
   individual errors and exposure-weighted absolute error.
   Reject the simple explanation of the TF18 discrepancy
   if either parity still misses by more than 2%.
2. Use the order of two for each prime. For split primes
   make a single target from \(-t^{2m}\) and also strike
   its reflected exponent. For inert primes enumerate
   the exact overlap. Check all counts by an independent
   direct period enumeration at small primes, including
   odd periods and absent rows. Include TF17 and TF18
   aggregate checks against the earlier census, and verify
   a sample of TF19 flags by independent modular powers.
   Every negative must have a proved exclusion. Skip
   periods only for exact impossibility conditions.
3. Compute a matched TF18 and TF19 calendar on identical
   bins under a sensitivity assigning \(19e^\gamma/(2r+1)\)
   only to the final list with the same execution debit,
   preparation and phase allowances, exact correction
   counts and independent base-six replay. Do not multiply
   the timing ratios across different prime populations.
   Avoid new GPU work, target powers and cloud. Use one
   low-priority M4 thread. Target under ten CPU seconds
   including compilation and controls.

### Added validation

The 103 initial direct probes included three positives
in TF18 and no first strike in TF19. The independent
agent supplied counts on all 1,056 positions with
\(166096405\le r\le166096452,\ 1\le m\le65\)
coprime to six, and six first strikes in the last
band. Add those positions to the full C census,
check the histogram against the independent totals
and verify the six witnesses by direct modular powers.
Keep the original hypotheses, estimates and probes.

## Exact fixed-multiplier rate

Use [the order notation](prime_norm_window_wheel_unitlaw.md)
\(D=\mathrm{ord}(2), E=\mathrm{ord}(t^2)\), with
odd parts \(D_0,E_0\) and two-adic valuations \(x,y\).
At fixed \(m\) the odd order of either target
\(-t^{\pm2m}\) is \(s=E_0/\gcd(E_0,m)\).
For a split prime and \(\sigma=\nu_2(r)\) the following
are necessary and sufficient for each branch to have
some admissible exponent.
\[
 s\mid D_0,\qquad \gcd(m,D_0/s)=1,\qquad
 \max(x-\sigma,0)=
 \begin{cases}1-y&y=0,1,\\y&y\ge2.\end{cases}
\]
The first and last conditions put the target in the
cyclic subgroup with the right two-part for that
exponent class. Once it is in the subgroup, every
solution has \(\gcd(r,D_0)=D_0/s\), so the middle
condition handles every shared prime of \(m,D\).
All other restrictions on \(r\) from \(m\) cancel
by CRT. Before conditioning on coprimality the
progression has relative frequency
\(\gcd(D,2^{\sigma+1})/D\) within this parity class.
The rate among admissible exponents is therefore
\[
 h_{p,m,\sigma}=b\,\frac{\gcd(D,2^{\sigma+1})}{D}
 \frac{g}{\varphi(g)},\qquad g=\gcd(m,D_0).
\]
Use \(b=2\) for distinct targets, \(b=1\) if
\(s=1,\ y\le1\), and zero for any failed condition.
Only the coincident case is possible at inert primes,
where the target is \(1\) for even \(E\) or \(-1\)
for odd \(E\). The factors for \(3\mid r\) and
\(\lambda\) from the earlier law remain valid since
the odd \(m\) is coprime to three. These are complete
period rates for one prime. Their use in a product
still assumes independence across primes.

The [reflected pass](prime_norm_window_wheel_unitwindow.c)
uses the exact integer conditions to identify impossible
rows. For each remaining split row it buckets just
\(-t^{2m}\). A hit at \(j\bmod D\) also strikes
\(-j\bmod D\), since the second target is its reciprocal.
This covers odd periods as well. Repeated targets
are marked once. The walk visits 334,159,190 steps
at 2,426 primes in the first band, then 1,290,442,603
steps at 4,603 primes in the second. The [driver](prime_norm_window_wheel_unitwindow.py)
charges all input primes, including those skipped.
The independent agent confirmed the algebra of the
zero tests and the conditional normalization.

## Validation

The small census tested 30 primes, 13 multiplier
indices \(m\) each and ten conditional rates per pair,
including the marginal parities. All 3,900 rates
agreed with direct integer-norm enumeration.
The earlier TF17 and TF18 counts matched by residue
and total correction weights. The 103 direct probes
and the full independent grid agreed. Of 1,056 grid
positions, 714 passed algebra, 141 passed TF17, 133
passed TF18 and 127 passed TF19. The first TF19
prime divisors in the other six cases were 278489,
325901, 366419, 373969, 420569 and 474049.
The agent used \(V_m^2+2\) and direct checks of 35
new-band contacts. Both full runs agreed on counts,
forecasts and prices.

## Prediction results

The first and second error columns below are the
signed relative errors of the frozen eight-cell
forecasts and the fixed-multiplier eight-cell model,
respectively. Each cell uses its own actual pre-band
multiplier counts. Values for each band are percentages.

| Parity | \(3\mid r\) | \(\lambda\) | TF18 actual | First error | Second error | TF19 actual | First error | Second error |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Odd | No | +1 | 5.24468 | +3.514 | +3.043 | 4.98035 | +2.914 | +2.917 |
| Odd | No | −1 | 5.32783 | +.063 | −1.287 | 4.98456 | +2.956 | +3.010 |
| Odd | Yes | +1 | 5.13038 | +2.069 | +.618 | 4.74442 | +.540 | +.009 |
| Odd | Yes | −1 | 5.43493 | −1.048 | −2.386 | 4.77106 | −1.147 | −.915 |
| Even | No | +1 | 5.00013 | +5.604 | +5.677 | 5.10464 | −1.862 | −1.187 |
| Even | No | −1 | 5.01422 | +3.758 | +3.660 | 5.32038 | −2.527 | −1.929 |
| Even | Yes | +1 | 4.97212 | +.087 | −.021 | 5.14354 | −.136 | −.244 |
| Even | Yes | −1 | 5.11127 | +.567 | +.381 | 5.11937 | −2.595 | −2.456 |

| Band and parity | Actual removal | Prior parity error | Fixed \(m\) parity error | Fixed \(m\) with both splits |
|---|---:|---:|---:|---:|
| TF18 odd | 5.28758% | +1.289% | +.083% | −.071% |
| TF18 even | 5.01842% | +3.227% | +3.174% | +3.140% |
| TF19 odd | 4.88187% | +2.426% | +2.460% | +1.472% |
| TF19 even | 5.18270% | −1.873% | −1.477% | −1.477% |

At TF19 the fixed-multiplier parity model fails
the primary limit with a maximum error of 2.460%.
Adding both prespecified splits passes at 1.477%.
Both variants fail to explain the earlier even
discrepancy. The two parities reverse their ordering
between bands. For cell counts \(n_i\) and observed
and predicted removals \(H_i,P_i\), the exposure-weighted
absolute error \(\sum|P_i-H_i|/\sum n_i\) changes
from .12337 to .12860 percentage points at TF18 and
from .09868 to .08370 at TF19. The original display
divided by total hits, giving 2.397% to 2.498% and
1.958% to 1.661%. The driver now prints both denominators.
Actual multiplier weights leave correlations with
prior sieve phases unmodeled. There is no validated
terminal prime-ranking result.

## Matched price

At TF19 there are 5,462,930, 11,892,618 and 5,463,910
survivors at residues 1, 2 and 3 modulo four. Together
the 22,819,458 positions need 16,268,755,034 sparse
correction products. The conditional final-list
model yields .899984 over all positions and crosses
.494204 to .511184 through bin 20, ending at
\(166182419\). With one T4 and one M4 thread use
the [same preparation, phase, reserve, execution
and I/O prices](prime_norm_window_wheel_unitsieve.md).
The TF18 arm charges 7,443,746 primary proofs.
The TF19 arm charges 7,068,535 primaries with
5,039,267,364 corrections and 2,348,753,814,919,256
squares including one independent base-six replay.

The matched 6M comparison gives **461,834 versus
486,349 years**, 5.041% saved or 1.05308 times.
At 6.3125M the projections are 485,888 and 511,680
years. These charge the entire queue to a common
probability threshold. No target device price has
been measured. The [leading direct projection](prime_norm_window_queueprice.md)
remains near 138,000 years.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_unitwindow.c -o /tmp/prime_norm_window_wheel_unitwindow
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_unitwindow.py
~~~

Compilation and both runs used 9.96 CPU and 10.17
wall seconds on one M4 thread, peak RSS 58,474,496
bytes. The independent computation used .58 CPU
and .59 wall seconds, peak RSS 19,578,880 bytes.
No GPU, cloud or production powers.
