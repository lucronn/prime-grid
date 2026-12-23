# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? We measure how much GPU time each method saves at a 50% chance of finding and proving a qualifying prime. The search compares candidate ranking, shared calculations and faster primality tests.

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [13 primes in a line](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes) · [Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,540 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-23 04:34:40 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-22 model projects 93,923.732479 T4 GPU-years for a 50.00891% chance of discovery and proof with 1,582,313 primary tests. [Screening and verification costs](../PROGRESS.md#current-search-estimate)

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-22 | The 130-round schedule wins 10 of 12 short T4 pairs in each phase | 1 | 2 | — |
| 2026-12-22 | A 130-round GPU schedule passes arithmetic checks with 12 fewer synchronizations | 1 | 4 | — |
| 2026-12-22 | Restored column offsets pass native checks but lose mixed timing consistency | 1 | 3 | — |
| 2026-12-22 | Eliminating 48 column selects raises compiled instruction counts | 1 | 1 | — |
| 2026-12-22 | Moving a layer preserves all signed words but spills on the T4 | 0 | 2 | — |
| 2026-12-22 | Wider rows halve column line touches at a higher memory cost | 0 | 1 | — |
| 2026-12-22 | Two words per column access miss the T4 repeat threshold | 0 | 2 | — |
| 2026-12-22 | More full intervals per test save 109 projected T4-years | 0 | 2 | 123.09 / 126.44 · 12.02 / 12.29 |
| 2026-12-22 | Shared memory wins both sustained trials and saves 1,379 projected T4-years | 0 | 6 | 1.87 / 1.97 |
| 2026-12-22 | Offline checks for the sustained shared memory comparison | 0 | 3 | 3.51 / 4.41 |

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
| [2026-12-22](INDEX.md#2026-12-22) | 100 | 43 | 209 |
| [2026-12-21](INDEX.md#2026-12-21) | 485 | 416 | 541 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
