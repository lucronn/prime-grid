# Prime search and grid experiments

[Main search tracker](research/README.md) · [Try the dashboard](https://lucronn.github.io/prime-grid/) · [Latest changes](https://github.com/lucronn/prime-grid/commits/main/) · [Dashboard verification runs](https://github.com/lucronn/prime-grid/actions/workflows/pages.yml)

## Prime shortcut research

The search aims to find and prove a prime with at least 100 million decimal digits. The working benchmark is a 50% chance within one year on a single NVIDIA T4. The public tracker follows two research journals. Git history for the grid began on December 20, 2026. The December 21 research import includes earlier entries under their original dates. [Browse the research chronology](research/INDEX.md)

### December 21, 2026 · Does a neighboring shift help rank candidates?

After an initial screen, the experiment ranked candidates by how often nearby shifts were divisible by small primes. It kept a quarter of each row. The two small test sets gave opposite signals. One returned 137 primes against 131.51 expected, the other 43 against 47.66 expected.

On the larger panel, both methods selected 255,566 candidates from 1,024,462 survivors of a common screen. The outcome was survival through another 64 primes. The timings cover the extra scoring or sieving step.

| Selection method | Survivors at the next screen | Extra CPU seconds |
| --- | ---: | ---: |
| Score nearby shifts | 241,397 | 0.1319 |
| Screen with 24 more primes | 248,707 | 0.0822 |

The direct sieve retained **7,310 more candidates** and used about **38% less CPU time** for that step. The research ledger reports an independent calculation that reproduced the counts. Survival here means that a number passed more small-factor checks. It still needs a primality test.

### December 20–21, 2026 · How much work would discovery take?

The December 20 Mersenne report projects 2,032,622 tests and 165,480 T4 GPU-years for a 50% chance before confirmation. It extrapolates a measured rate to larger inputs. A model that ranked historical candidates placed zero of twelve known winners in its first fourteen guesses.

The December 21 generalized Fermat model estimates 110,115.26 T4 GPU-years for 1,659,085 jobs including proof, capped retries and independent replay. It assumes that shorter surviving candidates are more likely to be prime in inverse proportion to bit length. That assumption saves about 0.104% against the same model at constant bit length. A relative drop of 1,066 parts per million in the assumed prime rate erases the gain.

These are projections for different candidate families and cost models. The one-year target remains open. [Follow subsequent research](research/README.md)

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
