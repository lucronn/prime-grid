# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? We measure how much GPU time each method saves at a 50% chance of finding and proving a qualifying prime. The search compares candidate ranking, shared calculations and faster primality tests.

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [13 primes in a line](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes) · [Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,808 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-24 11:54:24 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-23 model projects 93,490.705158 T4 GPU-years for a 50.00891% chance of discovery and proof with 1,582,313 primary tests. [Screening and verification costs](../PROGRESS.md#current-search-estimate)

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-24 | Changing affine moduli and a four-position bound for each joint sign | 1 | 1 | — |
| 2026-12-24 | Whole-input quartic marks identify every grid product but fail to predict even hit counts | 1 | 6 | — |
| 2026-12-24 | Two-column arithmetic matches 23,068,672 middle words and models 18.05% fewer memory requests | 1 | 3 | 5.18 / 5.51 |
| 2026-12-24 | Sustained T4 screening saves 10.18% in 256 paired visits across 32 windows | 1 | 4 | 21.91 / 23.92 |
| 2026-12-24 | A joint parity signal clears 54% in an oracle model but its explicit screen is infeasible | 1 | 3 | — |
| 2026-12-24 | Repeated pooled queries need identifiable hits to reach half odds | 3 | 3 | — |
| 2026-12-24 | A perfect decision at the first temporal sign still needs at least 2,910 T4-years | 2 | 1 | 5.57 / 5.63 |
| 2026-12-24 | Shared higher coordinates still exclude a 0.1% saving from selective screening | 1 | 2 | 4.00 / 4.01 |
| 2026-12-24 | A selective extension through 85 bits saves at most 0.052% under the fitted cost model | 2 | 4 | 16.69 / 17.06 |
| 2026-12-24 | Deferring one lookup per lane cuts synthetic T4 screening time by 10.13% in two trials | 1 | 3 | 21.47 / 22.92 · 20.05 / 20.53 · 19.28 / 19.66 |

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
| [2026-12-24](INDEX.md#2026-12-24) | 45 | 90 | 171 |
| [2026-12-23](INDEX.md#2026-12-23) | 219 | 285 | 669 |
| [2026-12-22](INDEX.md#2026-12-22) | 104 | 46 | 215 |
| [2026-12-21](INDEX.md#2026-12-21) | 485 | 416 | 541 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
