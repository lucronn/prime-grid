# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? We measure how much GPU time each method saves at a 50% chance of finding and proving a qualifying prime. The search compares candidate ranking, shared calculations and faster primality tests.

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [13 primes in a line](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes) · [Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,559 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-23 06:50:25 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-23 model projects 93,490.705158 T4 GPU-years for a 50.00891% chance of discovery and proof with 1,582,313 primary tests. [Screening and verification costs](../PROGRESS.md#current-search-estimate)

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-23 | Four neighboring primes limit the 13-prime line and ten locate it | 0 | 2 | — |
| 2026-12-23 | Three 13-prime squares share three neighboring prime positions after reflection | 3 | 1 | 32.48 / 48.38 |
| 2026-12-23 | Four launches for a twelve-field square pass full-length host checks | 3 | 2 | 48.04 / 55.44 |
| 2026-12-23 | The 13-prime square leads through a trillion starts and two columns reach nine pairs | 1 | 8 | — |
| 2026-12-23 | The 13-prime line forces four breaks and seven aligned pairs give 14 primes | 0 | 5 | 9.85 / 10.63 |
| 2026-12-23 | Correcting a skipped leading term and testing 171 interrupted scans | 0 | 4 | 1.87 / 2.25 · 5.31 / 6.92 |
| 2026-12-23 | One shared final check for four spans at 3,102 steps | 1 | 4 | 21.25 / 22.44 · 40.72 / 42.62 |
| 2026-12-23 | Wider checkpoints cut 232 transfers per mixed span in a host replay | 1 | 3 | 2.03 / 2.44 · 5.69 / 6.32 · 2.27 / 3.42 |
| 2026-12-23 | Counting checkpoints by candidate removes 21.55 T4-years of excess reserve | 1 | 1 | 11.89 / 12.58 |
| 2026-12-23 | Packing four GPU jobs costs 45 memory requests instead of 32 | 1 | 1 | 0.75 / 0.85 |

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
| [2026-12-23](INDEX.md#2026-12-23) | 15 | 15 | 40 |
| [2026-12-22](INDEX.md#2026-12-22) | 104 | 46 | 215 |
| [2026-12-21](INDEX.md#2026-12-21) | 485 | 416 | 541 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
