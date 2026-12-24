# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? We measure how much GPU time each method saves at a 50% chance of finding and proving a qualifying prime. The search compares candidate ranking, shared calculations and faster primality tests.

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [13 primes in a line](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes) · [Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,790 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-24 09:20:43 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-23 model projects 93,490.705158 T4 GPU-years for a 50.00891% chance of discovery and proof with 1,582,313 primary tests. [Screening and verification costs](../PROGRESS.md#current-search-estimate)

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-24 | Three bitmap bits save 7.04% of screening time on two T4 runs and 13-cell rankings miss primes | 2 | 4 | 20.97 / 22.52 · 24.26 / 24.77 · 40.05 / 40.90 · 105.23 / 106.57 |
| 2026-12-24 | Deeper screening saves 6.51% on smaller inputs and a GPU trial misses its target | 2 | 6 | 22.94 / 23.56 · 27.63 / 28.10 · 23.12 / 23.59 · 11.48 / 13.00 |
| 2026-12-24 | Full proof exponents reverse a prefix ranking and 65.38% of measured T4 time goes to columns and carry | 1 | 5 | 9.90 / 11.56 · 8.06 / 8.20 · 7.08 / 7.32 |
| 2026-12-24 | Wider transforms and a shorter folded square tested on the 100-million-digit chain | 1 | 4 | 31.14 / 31.96 |
| 2026-12-24 | Periodic spacing skips 3,417,324 preliminary checks in the archived grid | 1 | 5 | — |
| 2026-12-24 | Fresh prime labels test the four grid directions and every single band | 1 | 4 | 88.62 / 89.59 · 79.15 / 80.16 |
| 2026-12-24 | Reflected grid patterns, 859 overlapping groups and three prime count tests | 1 | 8 | — |
| 2026-12-24 | A warmed T4 comparison and how fast mixed squaring must be to save 5% | 1 | 6 | — |
| 2026-12-24 | Testing 945 reflected pixel patterns against 43,080 known primes | 1 | 1 | — |
| 2026-12-24 | Shared starts lose all 32 T4 visits and the grid has little power to measure a 1% yield gap | 1 | 5 | — |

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
| [2026-12-24](INDEX.md#2026-12-24) | 27 | 52 | 121 |
| [2026-12-23](INDEX.md#2026-12-23) | 219 | 285 | 669 |
| [2026-12-22](INDEX.md#2026-12-22) | 104 | 46 | 215 |
| [2026-12-21](INDEX.md#2026-12-21) | 485 | 416 | 541 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
