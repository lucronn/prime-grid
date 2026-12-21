# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? The target is a 50% chance of finding and proving a qualifying prime within a year on one T4 GPU. The search compares candidate ranking, shared calculations and faster primality tests.

[Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,028 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-21 07:09:16 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-21 entry “Neighboring shifts on private GFN axes” retained 110,115.26 T4 GPU-years for 50% under its inverse-height assumptions.

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-21 | Dropping 1,000 private left GFN seeds | 1 | 1 | — |
| 2026-12-21 | Two-position sign bounds for weighted GFN height | 1 | 1 | — |
| 2026-12-21 | Full GFN transitions with validated wide checkpoints | 2 | 2 | 2.78 / 3.05 · 2.72 / 3.03 |
| 2026-12-21 | Reassigning shared GFN states at every square | 1 | 1 | 2.82 / 2.94 · 3.62 / 3.71 |
| 2026-12-21 | Enlarging the first four valuation prefixes | 0 | 1 | 3.18 / 3.33 |
| 2026-12-21 | Eleven-field phase budgets on the original GFN order | 1 | 1 | 1.45 / 1.47 |
| 2026-12-21 | Matching high and low bits with formal product symbols | 1 | 1 | 1.38 / 1.53 · 22.09 / 23.17 |
| 2026-12-21 | Eleven-field generalized Fermat arithmetic replicated on two T4 runs | 1 | 1 | 2.67 / 2.94 |
| 2026-12-21 | Aggregate oriented symbols and formal factor counts | 1 | 1 | — |
| 2026-12-21 | First-prime blocks and nested GFN recovery caps | 1 | 1 | 1.83 / 1.85 · 3.24 / 3.35 |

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
| [2026-12-21](INDEX.md#2026-12-21) | 73 | 71 | 93 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
