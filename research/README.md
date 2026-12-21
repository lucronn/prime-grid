# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? The target is a 50% chance of finding and proving a qualifying prime within a year on one T4 GPU. The search compares candidate ranking, shared calculations and faster primality tests.

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,285 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-21 19:02:59 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-21 entry “Neighboring shifts on private GFN axes” retained 110,115.26 T4 GPU-years for 50% under its inverse-height assumptions.

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-21 | Adaptive rank masks on merged Gaussian sections | 3 | 3 | — |
| 2026-12-21 | Removing 48 selections and checking the 50% estimate | 5 | 3 | 8.58 / 8.67 |
| 2026-12-21 | Two binary replies and the cost of the hidden coefficients | 3 | 4 | — |
| 2026-12-21 | Recovering the coefficient in two final inverse roots | 2 | 5 | 15.88 / 16.92 · 1.64 / 66.60 |
| 2026-12-21 | Signed coefficients and fourteen queries for one nomination | 2 | 6 | — |
| 2026-12-21 | A microsecond in mixed steps is worth 5.33 times as much | 1 | 3 | — |
| 2026-12-21 | Compact parity row passes native arithmetic and interval preflight | 0 | 5 | 8.69 / 8.79 · 2.97 / 3.59 |
| 2026-12-21 | One ordinary circle with a five-bit terminal sum | 1 | 1 | — |
| 2026-12-21 | A bound on surviving composites and the cost of one nomination | 3 | 4 | — |
| 2026-12-21 | One 32-bit predecessor passes the parity-assisted carry checks | 1 | 3 | — |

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
| [2026-12-21](INDEX.md#2026-12-21) | 330 | 294 | 389 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
