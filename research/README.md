# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? The target is a 50% chance of finding and proving a qualifying prime within a year on one T4 GPU. The search compares candidate ranking, shared calculations and faster primality tests.

[Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,038 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-21 07:29:01 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-21 entry “Neighboring shifts on private GFN axes” retained 110,115.26 T4 GPU-years for 50% under its inverse-height assumptions.

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-21 | A matched test of quadratic signs on individual primes | 2 | 0 | 1.78 / 1.91 |
| 2026-12-21 | Native four-arm comparison and stack-frame repair | 2 | 2 | — |
| 2026-12-21 | Error tolerance of one predicted bit per class | 1 | 0 | 5.31 / 5.40 |
| 2026-12-21 | Compact twelve-bit independent proof replay | 1 | 0 | 6.58 / 6.67 |
| 2026-12-21 | Full 40-bit census and one-year cost of acting on a hint | 1 | 0 | 9.42 / 10.08 |
| 2026-12-21 | Exact resolution of the full dyadic panel | 1 | 0 | 2.78 / 2.83 |
| 2026-12-21 | Exact collapse of all oriented conjugate symbols | 1 | 0 | 96 / 1.03 |
| 2026-12-21 | Preserving short jobs while cutting both private axes | 1 | 1 | 16.16 / 16.91 |
| 2026-12-21 | Single-transpose GFN squares and unreduced narrow words | 2 | 1 | 28.80 / 31.03 |
| 2026-12-21 | Joint replay after both protected T4 receipts closed | 3 | 0 | 6.79 / 6.93 · 31.08 / 34.79 |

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
| [2026-12-21](INDEX.md#2026-12-21) | 83 | 84 | 97 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
