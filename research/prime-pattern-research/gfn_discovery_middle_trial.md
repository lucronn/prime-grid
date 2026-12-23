# Matched middle kernels on the high endpoint

## Protocol before checking representations and rates · December 21, 2026

The [offline placement comparison](gfn_discovery_middle_seven.md#joint-cost-and-choice-of-placement)
selects fixed mixed R across a range of middle weights. X uses
the same arithmetic with a padded transpose. Test both against
the integrated original C and its duplicate D. Share the
142-epoch table, roots, columns, multipliers, carry, exit and
input. Only the middle kernel changes. Use the [four-arm
schedule](gfn_discovery_shift_pair.cu) with all 24 permutations
in the four scored rounds after two warmups. Rotate image
allocations and carry C forward. Keep separate fixed midpoint
tables for 33-step mixed and 32-step plain slices.

First challenge byte equality using legal representatives
of identical coefficients at both multipliers and endpoints.
Check exact integer equality in reduced rings against a local
carry verifier. Include adversarial changes of a whole radix,
a reversed wrap, altered scales, damaged words in all planes
and an out-of-envelope residue. Reject any disagreement with
the independent oracle. Require exact C/D and R/X replicas,
and equivalent C/R digits at every prefix and slice. Test
the cubic oracle at all 23,068,672 words on each distinct path.
Require the full device launch and residency checks, zero local
storage and spills, correct timing order and independent exponent
reconstruction. Pin the package before one 180-second supervised
zero-balance T4 request. Require an idle release and zero metered CU.

Use [the chain gate](gfn_ring_chain_replay.py) separately for R
and X. Require at least 1% pooled saving against C, D and the
faster duplicate per slice, a positive saving for each phase,
half and relative order, at most 2% drift and duplicate gaps,
and failed duplicate nulls. R is primary. X is exploratory.
For each, price measured means and the adverse phase rates
(maximum of four rounds and two halves) including the slower
phase for retries. Require both protected adverse budgets to
pass for a campaign candidate. Report a stable relative saving
even if the absolute price fails. Require new independent runs
for any elapsed credit. Use one low-priority local CPU thread
per check. No new primality labels or exclusions.

## Local carry identity

Write \(B=512S\), \(n=2^{21}\), and let \(J\) shift up by
one with a sign flip at wrap. Two bounded digit vectors with
difference \(\Delta=e_R-e_C\) represent the same integer
modulo \(B^n+1\) exactly when

\[
\Delta=Jk-Bk,\qquad k\in\mathbb Z^n.
\]

Indeed evaluation at \(B\) kills the image of \(J-BI\) modulo
\(B^n+1\), and its determinant has magnitude \(B^n+1\).
The evaluation map is onto by the constant digit, giving the
same index. For \(|e|\le B\), the largest carry satisfies
\((B-1)\|k\|_\infty\le 2B\), hence \(|k_i|\le 2\).
The first variable field divides B. Undoing its scale on the
difference recovers \(u_i=(Jk)_i\) uniquely by centering.
Then \(k_i=u_{i+1}\) except \(k_{n-1}=-u_0\). Verify
\(\sigma_j(u_i-Bk_i)\) in all eleven fields, plus both
signed envelopes. Even the first six moduli have product
greater than \(4B+2\), proving equality of the bounded
integer differences. This is a differential check under the
[proved digit bounds](gfn_discovery_direct_short.md).
A common arithmetic fault still needs an independent oracle.

## Arithmetic and preflight results before allocation

The [host check](gfn_discovery_middle_equal.py) used the two
endpoint plans and both multipliers with 256 coefficients per
case, seed 20261221733. Draws were identical between two
legitimate choices of signed inverse words. For random guard
inputs, 164 stored words changed among 1,024 digit positions,
with every digit equal. With
\(c_i=\operatorname{round}(S(65536-u_i)/(65536a))\) for raw
draw \(u_i\) and multiplier \(a\), the ideal fractional
projection was close to a rounding boundary. Here 2,627
words and 280 digits changed with 172 nonzero outgoing
carries. In all cases direct large integer evaluation agreed
with \(512a\sum_i c_i B^i\bmod(B^{256}+1)\). These are
synthetic legal inputs to the carry. The rate of such changes
on full trajectories is unknown.

The [device comparator](gfn_discovery_middle_equal.cuh)
under host UBSan accepted all 82 valid packets and rejected
all 996 damaged or out-of-envelope packets. It uses signed
64-bit differences. Even for arbitrary signed words, each
centered recovered carry is at most \(q_0/2\) in absolute
value before checking its bound, so its products with the
signed scale and scaled radix fit. On the actual shared draws
one can tighten the carry bound to one. The projection
gives \(e_i/B\) between \(-u_i/65536-\epsilon\) and
\(1-u_i/65536+\epsilon\), with
\(\epsilon=4/65536+10034966/B\). The maximum difference
is at most \(B(1+2\epsilon)\), strictly below \(2(B-1)\).
The deployed verifier uses the general bound of two.

[Clang preflight](gfn_discovery_middle_trial.py) matched
all nine arithmetic kernels to their standalone opcode
histograms. Original, mixed and padded middle counts were
2,340, 2,304 and 2,167, each with two block and two warp
barriers. The [host launch recorder](gfn_discovery_middle_launch.py)
checked 84 schedules, 11,184 launches and 168 events with
40 rejected controls. The [reader](gfn_discovery_middle_receipt.py)
matched 24 permutations, rejected 18 malformed records and
six drift, duplicate or ordering failures. Nine additional
native report mutations failed, including a switched shared
size and nonzero spills. The older schedule reader accepted
its prior format and its package hash was reproduced.

Pin the 64,368-character package by the SHA-256 of the sorted
JSON source hash map before allocation.

~~~text
b282bc1df2ebd5a20a3ae315e570f6dcb09fd455039b688ef267185aade9175d
~~~

Run the four Python drivers above with the [offline
environment](gfn_discovery_middle_seven.md#native-reproduction).
The receipt driver with no argument exercises the synthetic
checks. Use the trial driver with `--run` for one supervised
free request and pass the resulting attempt ID to the receipt
driver for offline verification. Use the [whole-slice
thresholds](gfn_discovery_middle_rates.md#campaign-inversion)
with 2 ms per extra partial exit. For each set of phase rates
the candidate must also beat the faster duplicate per slice.

## Allocation result

Colab returned Service Unavailable before assigning a T4 to
attempt `25874089a3f749b38ae7709989a6c9cb`. The archive
under the [race root](mersenne_guarded_replay.py) has all
20 source files matching the pin. The controller cleared
its reservation in 64.449 s. The initial and closing meters
both showed zero balance, zero assignments and zero rate.
Metered charge was zero. The .023631 CU elapsed allowance
is the controller's estimate for the reservation window.
The archive contains only source and budget. The device
comparison awaits a free assignment.

Parent checks, preflights, controller and receipt review
used 22.08 M4 CPU / 90.11 summed elapsed seconds, peak
190,283,776 bytes. The separate verifier review, launch
recorder and price calculation used 3.80 CPU / 4.52 elapsed
seconds. No target labels or elapsed savings. Keep the
[bounded-retry conditional budget](gfn_wave_grant_limit.md#result)
of 112,535.807783 / 113,653.136004 T4-years for nominal and
.99 density including proof and independent replay.
