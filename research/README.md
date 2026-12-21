# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? The target is a 50% chance of finding and proving a qualifying prime within a year on one T4 GPU. The search compares candidate ranking, shared calculations and faster primality tests.

[Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,079 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-21 09:06:32 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-21 entry “Neighboring shifts on private GFN axes” retained 110,115.26 T4 GPU-years for 50% under its inverse-height assumptions.

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-21 | Streaming a corrected GFN power across the last mixed bit | 3 | 1 | 15.48 / 16.51 |
| 2026-12-21 | Rounded signed roots win two interleaved T4 comparisons | 2 | 4 | 16.97 / 18.43 |
| 2026-12-21 | Rectangular mixed checks with a terminal correction | 2 | 1 | 6.39 / 6.58 |
| 2026-12-21 | Constant terms on every binary prefix stream | 2 | 1 | 6.57 / 6.65 |
| 2026-12-21 | Four-term duplicates and longer sums of power prefixes | 2 | 1 | 11.24 / 12.00 |
| 2026-12-21 | Three-term signs, independent phases and an exact duplication | 2 | 3 | — |
| 2026-12-21 | Signed square loses in both T4 execution orders | 3 | 1 | 3.07 / 3.16 |
| 2026-12-21 | Simultaneous signs and full dyadic symbols across a power chain | 2 | 2 | 13.49 / 14.62 |
| 2026-12-21 | Signs at the checkpoint before the odd part | 2 | 1 | 1.45 / 1.81 |
| 2026-12-21 | A parity-free signed square under the existing recovery caps | 3 | 2 | — |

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
| [2026-12-21](INDEX.md#2026-12-21) | 124 | 125 | 141 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
