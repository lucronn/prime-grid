# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? We measure how much GPU time each method saves at a 50% chance of finding and proving a qualifying prime. The search compares candidate ranking, shared calculations and faster primality tests.

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [13 primes in a line](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes) · [Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,777 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-24 07:14:48 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-23 model projects 93,490.705158 T4 GPU-years for a 50.00891% chance of discovery and proof with 1,582,313 primary tests. [Screening and verification costs](../PROGRESS.md#current-search-estimate)

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-24 | On a T4 the local handoff loses five of six rounds to the current prime test | 1 | 2 | 6.81 / 7.52 · 7.50 / 8.06 |
| 2026-12-24 | Six possible 13-prime row patterns and a test with the center hidden | 1 | 1 | 3.91 / 3.96 |
| 2026-12-24 | A cheaper last screen misses its cost target in all 40 grid comparisons | 1 | 1 | 7.04 / 7.21 |
| 2026-12-24 | Two local waits fit the native worker with a small instruction margin | 1 | 2 | 10.78 / 12.60 · 15.44 / 15.93 · 3.59 / 3.65 |
| 2026-12-24 | 26 signal patterns encode a 40-block square with one grid barrier in the prototype | 1 | 4 | 2.23 / 2.25 · 7.92 / 8.56 · 1.24 / 1.27 |
| 2026-12-24 | Equal-price swaps recover 1,569 grid positions and later screening limits lossless row cuts | 2 | 2 | 6.94 / 6.96 · 9.73 / 10.03 |
| 2026-12-24 | The cheapest 1,548,532 inputs fit 16.25% fewer grid cells, but deeper screening needs extra supply | 2 | 7 | 6.25 / 6.73 · 6.92 / 7.08 · 3.93 / 6.95 · 92.30 / 95.63 · 4.60 / 5.20 |
| 2026-12-24 | All 3,072 line patterns have both screen outcomes and consecutive carries save 3.95% on two checked prefixes | 2 | 14 | 9.59 / 10.06 · 7.83 / 8.72 · 7.87 / 8.31 · 72.32 / 74.69 · 77.37 / 79.66 |
| 2026-12-24 | Sharing quadratic powers cut elapsed time by 61.85% on the selected 38-bit screen | 7 | 12 | — |
| 2026-12-24 | The 13 by 13 grid saves zero tests at modeled 50% odds and faster carries cut two reduced M4 replays by 42.22% | 4 | 5 | 1.57 / 1.81 · 1.47 / 1.49 · 2.35 / 2.41 · 38.03 / 38.53 · 51.73 / 51.80 · 104.91 / 104.99 |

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
| [2026-12-24](INDEX.md#2026-12-24) | 14 | 35 | 66 |
| [2026-12-23](INDEX.md#2026-12-23) | 219 | 285 | 669 |
| [2026-12-22](INDEX.md#2026-12-22) | 104 | 46 | 215 |
| [2026-12-21](INDEX.md#2026-12-21) | 485 | 416 | 541 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
