# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? We measure how much GPU time each method saves at a 50% chance of finding and proving a qualifying prime. The search compares candidate ranking, shared calculations and faster primality tests.

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [13 primes in a line](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes) · [Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,764 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-24 05:09:16 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-23 model projects 93,490.705158 T4 GPU-years for a 50.00891% chance of discovery and proof with 1,582,313 primary tests. [Screening and verification costs](../PROGRESS.md#current-search-estimate)

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-24 | Limits on all 13-point ranking cutoffs and a 3.62% M4 saving on checked prime-test prefixes | 3 | 7 | 52.04 / 52.52 · 49.42 / 49.75 · 158.58 / 161.21 · 130.21 / 132.34 · 24.97 / 30.38 |
| 2026-12-23 | Six small primes explain all 232 zero readings and 13-point spacing reverses on transfer | 7 | 6 | 30.06 / 30.12 · 38.78 / 38.81 · 19.24 / 19.40 · 1.27 / 1.30 · 1.79 / 1.81 |
| 2026-12-23 | Testing prime yield around 13 by 13 squares and the cost of exact M4 arithmetic | 5 | 10 | 37.28 / 37.74 · 45.53 / 46.13 · 38.51 / 39.28 · 0.16 / 0.19 · 1.12 / 1.21 · 1.19 / 1.21 |
| 2026-12-23 | Vector arithmetic cuts M4 square time 29% at full size and verifies a million steps at reduced size | 4 | 8 | 31.96 / 32.76 · 19.53 / 19.93 · 1.47 / 1.48 · 0.19 / 0.22 · 1.31 / 1.33 |
| 2026-12-23 | Thirteen-cell density reverses and reusing a point saves 40 to 45% in small proof checks | 6 | 7 | 8.19 / 8.41 · 9.47 / 9.51 · 8.61 / 8.80 · 5.47 / 5.51 · 1.11 / 1.14 · 0.76 / 0.78 · 2.94 / 2.98 |
| 2026-12-23 | Twelve connected squares with a seven-plane restart take about half the M4 time | 4 | 7 | — |
| 2026-12-23 | 13-cell scores tie random selection while field reuse halves M4 step time | 6 | 11 | — |
| 2026-12-23 | Connected quadratic squares use 29 to 32 percent less M4 time with packed conversion | 5 | 10 | — |
| 2026-12-23 | Five million signed candidates and a 32-product inverse scale | 5 | 8 | — |
| 2026-12-23 | Coupled Euler powers fit 125,683 sign pairs under a joint precision bound | 2 | 2 | 7.17 / 7.23 · 3.21 / 3.26 · 6.73 / 6.76 · 7.97 / 7.99 |

## From the direct search report

- Current GPU estimate, December 20
- Faster evaluation of the neighboring-address screen
- Which terms can be skipped?
- One sum over neighboring addresses
- One interval per draw
- Exact dyadic tests
- Counting square residues
- Shared subset calculation

## Daily record

| Ledger date | Entries | Distinct reports cited | Distinct code files cited |
| --- | ---: | ---: | ---: |
| [2026-12-24](INDEX.md#2026-12-24) | 1 | 3 | 7 |
| [2026-12-23](INDEX.md#2026-12-23) | 219 | 285 | 669 |
| [2026-12-22](INDEX.md#2026-12-22) | 104 | 46 | 215 |
| [2026-12-21](INDEX.md#2026-12-21) | 485 | 416 | 541 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
