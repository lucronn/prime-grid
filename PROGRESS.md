# Prime search and grid experiments

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [Main search tracker](research/README.md) · [Try the dashboard](https://lucronn.github.io/prime-grid/) · [Latest changes](https://github.com/lucronn/prime-grid/commits/main/) · [Dashboard verification runs](https://github.com/lucronn/prime-grid/actions/workflows/pages.yml)

## Prime shortcut research

The search aims to find and prove a prime with at least 100 million decimal digits. The working benchmark is a 50% chance within one year on a single NVIDIA T4. The public tracker follows two research journals. Git history for the grid began on December 20, 2026. The December 21 research import includes earlier entries under their original dates. [Browse the research chronology](research/INDEX.md)

### Matched search cost

**December 21, 2026.** A first trial of cooperative GPU squaring won 48 of 48 comparisons. Its 3.795% drift between halves exceeded the 2% limit. A longer experiment compared two implementations of the same arithmetic on two T4 allocations. Each scored interval used the faster of two control timings as the reference.

| Input digits | Control ms/step | Cooperative ms/step | Time saved | Wins | Maximum drift |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 100,251,899 | 6.920464 | 5.851803 | 15.44% | 144/144 | 0.38% |
| 100,076,932 | 5.578650 | 4.999562 | 10.38% | 144/144 | 1.57% |

Each method completed 9,360 scored steps across the two inputs. Independent arithmetic, recovery and endpoint checks passed. The combined timing saving was 13.18%. The search model uses the weaker of the measured improvements and includes screening, retries, proof and independent replay.

At a modeled **50.009%** chance of discovery and proof, the same schedule costs 125,907.976 T4-years with the matched control and 113,261.547 with cooperative squaring. Dividing the difference by the control gives **10.04%**. An earlier estimate using faster baseline timings was lower at 112,353.623 T4-years. The model assumes sufficient candidates, a prime density and sustained performance on full tests. A T4-year is a year of continuous work by one NVIDIA T4. [Ledger entries 1,165 and 1,179](research/INDEX.md#2026-12-21) · [Interactive comparison](https://lucronn.github.io/prime-grid/milestones/#search-cost)

### Candidate selection

**December 21, 2026.** Does a neighboring shift help rank candidates?

After an initial screen, the experiment ranked candidates by how often nearby shifts were divisible by small primes. It kept a quarter of each row. The two small test sets gave opposite signals. One returned 137 primes against 131.51 expected, the other 43 against 47.66 expected.

On the larger panel, both methods selected 255,566 candidates from 1,024,462 survivors of a common screen. The outcome was survival through another 64 primes. The timings cover the extra scoring or sieving step.

| Selection method | Survivors at the next screen | Extra CPU seconds |
| --- | ---: | ---: |
| Score nearby shifts | 241,397 | 0.1319 |
| Screen with 24 more primes | 248,707 | 0.0822 |

The direct sieve retained **7,310 more candidates** and used about **38% less CPU time** for that step. The research ledger reports an independent calculation that reproduced the counts. Survival here means that a number passed more small-factor checks. It still needs a primality test.

### Full-size squaring

**December 20, 2026.** A data layout change and two combined GPU operations reduced the time to square a 100,000,022-digit input. Each row compares the same arithmetic on the same input. The new program won 30 of 30 paired visits, and 45 full checkpoints matched a separate GMP calculation. [Ledger entries 866 and 870](research/INDEX.md#2026-12-20)

| T4 run | Original ms/square | Revised ms/square | Time saved |
| --- | ---: | ---: | ---: |
| Pilot | 22.679805 | 13.236806 | 41.64% |
| Repeat | 22.813614 | 13.627308 | 40.27% |
| Stress test | 22.728844 | 13.288148 | 41.54% |

### Search estimates

The December 20 Mersenne report projects 2,032,622 tests and 165,480 T4 GPU-years for a 50% chance before confirmation. It extrapolates a measured rate to larger inputs. A model that ranked historical candidates placed zero of twelve known winners in its first fourteen guesses.

The December 21 generalized Fermat model estimates 110,115.26 T4 GPU-years for 1,659,085 jobs including proof, capped retries and independent replay. It assumes that shorter surviving candidates are more likely to be prime in inverse proportion to bit length. That assumption saves about 0.104% against the same model at constant bit length. A relative drop of 1,066 parts per million in the assumed prime rate erases the gain.

These are projections for different candidate families and cost models. The one-year target remains open. [Follow subsequent research](research/README.md)

### Early experiments

| Date in 2026 | Experiment | Outcome |
| --- | --- | --- |
| [Dec 19](research/INDEX.md#2026-12-19) | Two filters on 42 positions | Trial division through 33,554,432 eliminated 35. Two of seven survivors matched the sign pattern. The proposed test agreed with all 360 small controls. |
| [Dec 18](research/INDEX.md#2026-12-18) | Locating a known prime | Of 3,060 overlapping replays, 2,160 retained at least one known prime. The procedure found one in each nonempty case given exact answers to group queries. The cost of obtaining those answers remained unresolved. |
| [Dec 17](research/INDEX.md#2026-12-17) | Repeating the same binary prediction rule | The first batch found 48 primes in 383 picks against 39.02 expected. The repeat found 28 in 384 against 29.60 expected. |
| [Dec 16](research/INDEX.md#2026-12-16) | Ranking small Proth numbers | In 882 tests per method, binary ranking found 213 primes, a random draw found 227 and sieving through 997 found 317. The random expectation was 217.83. |

### T4 baseline

**December 15–16, 2026.** Two T4 implementations of a Mersenne probable-prime test ran steps 15,479–17,527. PRPLL CUDA took 25.70 seconds and cuFFT took 89.86 seconds, including startup and file access. Their results matched the Mac calculations.

The next day five configurations ran two intervals of 2,048 steps each, excluding startup and warmup. The three fastest totals were 27.585 seconds for the original 9M plan, 28.834 for parity 8M and 29.159 for transform reuse. All ten endpoints matched the CPU results. The best rate of **6.735 ms per checked update** projects to 25.9 days before restarts, proof or confirmation. [Compare the timings](https://lucronn.github.io/prime-grid/milestones/#t4-baseline)

### Initial search

**December 9, 2026.** Of 2,409 prime exponents near the size threshold, the search verified divisors for 1,603 Mersenne numbers. PrimeNet marked another 299 composite and listed 212 unconfirmed composite reports. The remaining 295 had no known factor or recorded primality test at that time. The selected exponent 332,268,407 gives a 100,022,758-digit number. [PrimeNet record](https://www.mersenne.org/report_exponent/?exp_lo=332268407)

For an earlier candidate with exponent 344,700,023, an A100 averaged 2.3335 ms per Lucas–Lehmer step across 15,948 steps, compared with 56.211 ms on an M4 GPU. The A100 reached step 24,000. Five checkpoints through step 16,000 matched independent calculations, and the Mac resumed through step 24,002. [Explore the benchmark](https://lucronn.github.io/prime-grid/milestones/#a100)

## Prime Grid experiments

The December 18–19 entries draw on saved figures and the original dashboard.

## December 20, 2026 · A reproducible width scan

The browser test searches around 332,268,407. It checks that the same six numbers form a line at two adjacent widths, and verifies every prime in the longest runs and the twelve shared groups shown in the interface.

### Checking a pattern on new numbers

The longest run found in the eight test windows contains nine primes at width 510,510. They are seven rows apart, so the absolute step Δ is 3,573,570.

To test a step, take the 500,000 integers from 500,000,000 through 500,499,999. Remove every integer with a prime factor at most 997. The baseline is the fraction of survivors that are prime. For each step, keep only survivors n for which n + Δ, n + 2Δ and n + 3Δ are all prime. Then check n.

| Sample | Primes | Eligible integers | Prime rate |
| --- | ---: | ---: | ---: |
| All sieve survivors | 24,975 | 40,832 | 61.17% |
| Nine-prime run, Δ = 3,573,570 | 469 | 782 | 59.97% |
| Six-prime shared run, Δ = 262,140 | 119 | 193 | 61.66% |

The longest run fell 1.19 percentage points below the baseline using unrounded counts. The shared run finished 0.49 points above it with only 193 eligible integers. These are descriptive results from one interval. Seeing the same primes at two widths gives one observation of that sequence.

The test recomputes the counts with an independent ascending sieve in Python. [Reproduction code](tests/check_dashboard.py)

## December 19, 2026 · Thirteen primes in a column

At width 30,030, a vertical run passes through 15,113,803. Its members are 14,933,623 + 30,030k for k from 0 through 12. The previous term, 14,903,593, is divisible by 29. The next, 15,324,013, is divisible by 19.

The step is the product of 2, 3, 5, 7, 11 and 13. Every term shares the starting value’s remainder modulo each of those primes. This makes some long runs easier to find and motivates the sieve comparison above.

[View the original pattern finder result](docs/thirteen-primes.png)

## December 18, 2026 · Mirror pairs and small factors

An early experiment compared pairs at equal offsets from a center. At center 8,211, 158 of 2,600 pairs were both prime. The two numbers had the same remainders modulo 7, 17 and 23. Screening those factors reduced the apparent lead over other centers from 2.81 percentage points to 0.42 in the first grid.

![Mirror-pair counts across centers, with a second grid and a comparison after screening small factors.](docs/mirror-pairs.png)
