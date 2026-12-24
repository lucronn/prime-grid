# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? We measure how much GPU time each method saves at a 50% chance of finding and proving a qualifying prime. The search compares candidate ranking, shared calculations and faster primality tests.

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [13 primes in a line](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes) · [Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,743 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-24 01:30:17 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-23 model projects 93,490.705158 T4 GPU-years for a 50.00891% chance of discovery and proof with 1,582,313 primary tests. [Screening and verification costs](../PROGRESS.md#current-search-estimate)

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-23 | Most of a 21.6 percent survival gap comes from 17 and 97 | 1 | 4 | 45.43 / 46.14 · 6.16 / 6.25 · 23.88 / 24.32 · 5.71 / 5.86 |
| 2026-12-23 | Full-size carry recovery catches both coherent waves and misses an injected pattern | 4 | 6 | — |
| 2026-12-23 | A shifted radix-four square fits six witness panels and fails on a coherent wave | 4 | 6 | 4.22 / 4.76 · 0.19 / 0.21 · 58.81 / 59.70 · 0.93 / 0.96 |
| 2026-12-23 | One randomized endpoint check covers 312 million scheduled steps on a small modulus | 3 | 5 | 0.85 / 0.88 · 7.87 / 7.94 · 3.62 / 3.66 · 0.95 / 0.98 |
| 2026-12-23 | Sharing a carry reduces sparse checking costs but a full scalar check exceeds the saving | 5 | 5 | 1.72 / 1.75 · 2.56 / 2.60 · 1.55 / 1.57 · 2.09 / 2.32 · 0.42 / 0.44 |
| 2026-12-23 | A quarter field suffices on two witness prefixes but coherent inputs defeat the cheap checks | 5 | 5 | 35.86 / 36.13 · 3.17 / 3.24 · 1.33 / 1.36 · 3.74 / 3.85 |
| 2026-12-23 | A real square recovers a full field and a quarter at a high T4 arithmetic cost | 5 | 5 | 8.82 / 8.99 · 3.89 / 3.99 · 0.42 / 0.49 |
| 2026-12-23 | Nine bits restore a missing quarter transform but the extra square costs more than it saves | 4 | 4 | 8.59 / 8.80 · 4.25 / 4.28 · 1.06 / 1.09 · 1.37 / 1.39 |
| 2026-12-23 | Base 3 rejects the grid example and every two-branch omission loses square information | 5 | 5 | 0.42 / 0.44 · 2.86 / 2.92 · 8.76 / 8.79 · 1.78 / 1.80 · 0.21 / 0.24 |
| 2026-12-23 | Cubing passed 113,246,208 checks and exceeded the best squaring instruction budget by 12% | 5 | 8 | 12.31 / 13.69 · 2.61 / 2.63 · 2.29 / 2.34 · 0.15 / 0.16 |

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
| [2026-12-23](INDEX.md#2026-12-23) | 199 | 212 | 557 |
| [2026-12-22](INDEX.md#2026-12-22) | 104 | 46 | 215 |
| [2026-12-21](INDEX.md#2026-12-21) | 485 | 416 | 541 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
