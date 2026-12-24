# The search for a 100-million-digit prime

Can a cheap screen improve the odds of finding a prime enough to justify its own cost? We measure how much GPU time each method saves at a 50% chance of finding and proving a qualifying prime. The search compares candidate ranking, shared calculations and faster primality tests.

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [13 primes in a line](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes) · [Research index](INDEX.md) · [Worked results](../PROGRESS.md#prime-shortcut-research) · [Update history](https://github.com/lucronn/prime-grid/commits/main/research/) · [Interactive grid](https://lucronn.github.io/prime-grid/)

## Research activity

The pattern research ledger contains **1,819 dated entries**. The direct search report has **220 update headings**. These counts include experiments, proofs, corrections and negative results.

| Source | Last saved |
| --- | --- |
| Pattern research ledger | 2026-12-24 12:30:06 UTC |
| Mersenne search report | 2026-12-20 14:12:04 UTC |

## Reported projections

- **Direct Mersenne search** · 165,480 T4 GPU-years across 2,032,622 tests for a modeled 50% discovery chance before confirmation. The report extrapolates a measured step rate.
- **Generalized Fermat search** · The 2026-12-23 model projects 93,490.705158 T4 GPU-years for a 50.00891% chance of discovery and proof with 1,582,313 primary tests. [Screening and verification costs](../PROGRESS.md#current-search-estimate)

These models use different assumptions and accounting for proof and verification. A T4 GPU-year represents one NVIDIA T4 working continuously for a year.

## Latest ledger entries

Timings show individual runs recorded in each entry, in CPU seconds / elapsed seconds. An em dash marks an entry without a paired timing.

| Date | Research topic | Reports cited | Code files cited | CPU / elapsed (s) |
| --- | --- | ---: | ---: | --- |
| 2026-12-24 | Seven words for exact signed digits and six for the same prime-test value | 1 | 5 | 6.96 / 8.59 |
| 2026-12-24 | Two moving unit indices lose both reduced comparisons and limit candidate supply | 2 | 2 | — |
| 2026-12-24 | Reciprocal unit signs and the limiting law at moving auxiliary primes | 2 | 1 | — |
| 2026-12-24 | Pooling roots across arbitrarily long sign sequences | 2 | 2 | — |
| 2026-12-24 | Polynomial Jacobi signs at every dyadic power of a short seed | 2 | 1 | — |
| 2026-12-24 | Exact class counts and a second moment release 16 more fourth-power tests | 1 | 4 | 24.22 / 24.68 |
| 2026-12-24 | Sign frequencies and survival covariance release 54 fourth-power tests | 1 | 4 | — |
| 2026-12-24 | Seven words for the exact carry and six for the output on a zero strip | 1 | 2 | 3.11 / 3.66 |
| 2026-12-24 | Padded paired squares cut request traffic but miss the instruction target | 1 | 6 | 20.68 / 21.44 · 28.49 / 30.00 |
| 2026-12-24 | Shared divisors and the lower tail of a sign class | 1 | 4 | — |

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
| [2026-12-24](INDEX.md#2026-12-24) | 56 | 101 | 206 |
| [2026-12-23](INDEX.md#2026-12-23) | 219 | 285 | 669 |
| [2026-12-22](INDEX.md#2026-12-22) | 104 | 46 | 215 |
| [2026-12-21](INDEX.md#2026-12-21) | 485 | 416 | 541 |
| [2026-12-20](INDEX.md#2026-12-20) | 449 | 584 | 646 |
| [2026-12-19](INDEX.md#2026-12-19) | 235 | 748 | 617 |
| [2026-12-18](INDEX.md#2026-12-18) | 109 | 193 | 216 |
| [2026-12-17](INDEX.md#2026-12-17) | 72 | 301 | 64 |
| [2026-12-16](INDEX.md#2026-12-16) | 90 | 95 | 177 |

The tracker checks both journals every ten minutes while the Mac is awake and signed in. It publishes headings, citation counts, reported timings and selected numerical projections. File counts refer to distinct links within each entry or day. The first import preserves the original dates of earlier work.
