# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? The target is a 50% chance of finding and proving a qualifying prime within a year on one T4 GPU. The search compares candidate ranking, shared calculations and faster primality tests.

[Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,017 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-21 06:45:49 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-21 entry “Neighboring shifts on private GFN axes” retained 110,115.26 T4 GPU-years for 50% under its inverse-height assumptions.

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-21 | Neighboring shifts on private GFN axes | 1 | 1 | 2.94 / 2.97 |
| 2026-12-21 | Connected eleven-field CUDA arithmetic and device trial | 1 | 5 | 8.00 / 8.68 · 15.92 / 16.81 |
| 2026-12-21 | All small-prime-power characters on every GFN axis | 1 | 1 | — |
| 2026-12-21 | Inverse-height credit on the cost-ordered GFN list | 1 | 1 | 1.51 / 1.53 · 2.86 / 2.91 |
| 2026-12-21 | How many prime-label moments support the GFN projection? | 1 | 1 | 1.95 / 2.14 |
| 2026-12-21 | Eleven-field square with randomized rounding | 2 | 3 | 10.38 / 10.93 |
| 2026-12-21 | Expected price-prefix supplies with arbitrary internal dependence | 1 | 1 | 3.32 / 3.38 |
| 2026-12-21 | Fixing all quadratic characters on the doubled grid | 1 | 1 | 2.38 / 2.42 · 6.31 / 6.48 |
| 2026-12-21 | Simultaneous moments for fixed GFN price prefixes | 1 | 1 | 1.85 / 1.97 |
| 2026-12-21 | Cheapest surviving powers with price-prefix supply moments | 1 | 1 | 3.64 / 3.84 · 1.56 / 1.61 |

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
| [2026-12-21](INDEX.md#2026-12-21) | 62 | 60 | 82 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
