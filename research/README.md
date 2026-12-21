# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? The target is a 50% chance of finding and proving a qualifying prime within a year on one T4 GPU. The search compares candidate ranking, shared calculations and faster primality tests.

[Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,132 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-21 11:19:59 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-21 entry “Neighboring shifts on private GFN axes” retained 110,115.26 T4 GPU-years for 50% under its inverse-height assumptions.

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-21 | Two released T4 comparisons of direct four-term squaring | 0 | 5 | — |
| 2026-12-21 | Phase timing sensitivity on the revised discovery budget | 0 | 0 | — |
| 2026-12-21 | Warp scheduling and table-free progression residues | 1 | 1 | 3.66 / 3.72 |
| 2026-12-21 | Shared inverse powers in one wave for the grid screen | 0 | 2 | 3.50 / 3.90 |
| 2026-12-21 | Testing a tenfold ranking gain against the observed sieve | 0 | 1 | 1.83 / 1.97 |
| 2026-12-21 | Counting sign and mass uncertainty in one likelihood | 1 | 1 | 3.43 / 3.54 |
| 2026-12-21 | A partial 84th divisor band at matched cyclic odds | 0 | 3 | 12.10 / 12.54 |
| 2026-12-21 | Random selection on overflow lowers the matched budget | 0 | 1 | 3.97 / 4.20 |
| 2026-12-21 | Persistent intensity shifts under fixed physical signs | 0 | 1 | 4.66 / 4.90 |
| 2026-12-21 | Conditioning the GFN prime rate on the full candidate size | 0 | 1 | 1.82 / 1.87 |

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
| [2026-12-21](INDEX.md#2026-12-21) | 177 | 161 | 228 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
