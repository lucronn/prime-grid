# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? We measure how much GPU time each method saves at a 50% chance of finding and proving a qualifying prime. The search compares candidate ranking, shared calculations and faster primality tests.

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [13 primes in a line](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes) · [Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,857 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-24 13:35:23 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-23 model projects 93,490.705158 T4 GPU-years for a 50.00891% chance of discovery and proof with 1,582,313 primary tests. [Screening and verification costs](../PROGRESS.md#current-search-estimate)

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-24 | The degree-4,194,304 prime-density constant and an archived transfer check | 2 | 3 | 6.71 / 7.28 |
| 2026-12-24 | Scalar parity rank persists after matching both ends of a power | 0 | 1 | — |
| 2026-12-24 | Conjugate Jacobi orientations reverse on transfer | 1 | 1 | 2.23 / 2.32 |
| 2026-12-24 | Screening and sampling the ten million five-adic candidates | 1 | 3 | 8.51 / 10.52 · 92 / 1.03 |
| 2026-12-24 | One inverse floor across the released grid and a paired T4 benchmark | 1 | 7 | 39.32 / 42.15 |
| 2026-12-24 | Sharp random-prefix odds from whole-list counts | 2 | 1 | — |
| 2026-12-24 | Protect one middle power and triple only the final decision | 1 | 1 | 1.00 / 1.11 |
| 2026-12-24 | The table allowance changes the winning proof comparison | 1 | 1 | 84 / 1.29 |
| 2026-12-24 | A single low-width recurrence can store arbitrary answers | 1 | 1 | — |
| 2026-12-24 | Scalar rank on the progression and the matching-power exception | 2 | 1 | — |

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
| [2026-12-24](INDEX.md#2026-12-24) | 94 | 146 | 269 |
| [2026-12-23](INDEX.md#2026-12-23) | 219 | 285 | 669 |
| [2026-12-22](INDEX.md#2026-12-22) | 104 | 46 | 215 |
| [2026-12-21](INDEX.md#2026-12-21) | 485 | 416 | 541 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
