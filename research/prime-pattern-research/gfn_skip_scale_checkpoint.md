# Keeping the scaled state across protected intervals

The [two-group square](gfn_skip_scale_split.md#scaled-invariant) represents
an ordinary state \(X\) by \(Y=SX\bmod M\), for \(M=C^{2^{21}}+1\).
The first six transform primes have product S. They are odd and their
predecessors are indivisible by \(2^{22}\), so \(S\) is a unit modulo M.
Write \(U=S^{-1}\bmod M\).

A whole protected span can use **seven extra ordinary products** to
accommodate this scale. All 663 or 684 wide sample exports in a full
span still run, and all carry, parity, range and wrap checks still apply.
The [conventional host conversion](gfn_skip_scale_bridge.md) is only
needed at a boundary requiring ordinary digits. The cost here concerns
the [inherited two direct rows](gfn_warp_checks.md#optimizing-the-matched-control)
used by the [interval tariff](gfn_skip_slope_price.md#pricing-both-orders).

## State and equalities

Start with the two signed digits of \(3S\), including their actual
parities and field encodings. A primary step with multiplier \(a=1,3\)
returns \(aY^2U=S(aX^2)\). Keep Y in every checkpoint and refresh,
including at mixed-to-plain crossings and on recovery. Bind the encoding,
scale, modulus, field order, exponent position and job identity to the
trusted input and checkpoint chain. Validate a complete staged image
before commit. Restore it on rejection and draw fresh randomness after
freezing the actual input. An ordinary checkpoint needs an explicit
checked import before joining this path.

Let \(f,B,\ldots,B\) be the widths of \(n+1\) transitions, with chunks
\(c_1,\ldots,c_{n+1}\). For \(k=0,1\) the [ordinary equations](gfn_discovery.md#two-intact-equations-or-one-good-equation)
use
\[
 J_k=\prod_{i=1}^n X_i^{2^{k(n-i)}},\quad
 D_k=\sum_{i=1}^{n+1}c_i2^{k(n+1-i)},\quad
 R_k=J_k^{2^B-2^k}X_0^{2^{f+kn}}3^{D_k}.
\]
Reject a zero endpoint separately. In each independent row, use the
immutable exported observations and ordinary wide multiplication.

- **Row zero.** Accumulate the product of all interior \(Y_i\). Multiply
  by \(U^n\) once at the end to get \(J_0\).
- **Row one.** Load \(U^2Y_1=UX_1\). For each subsequent interior,
  replace \(A\) by \(A^2Y_i\). The factor U persists since \(U^2S=U\).
  Multiply by S once at the end to get \(J_1\). This also works at \(n=1\).
- **Both rows.** In private scratch form \(UY_0\), run the
  [ordinary joint scan](gfn_joint_rows.py) with literal three, then
  multiply the right side by S. Compare \(Y_{n+1}\) with \(SR_k\).

This costs \(1+2+2\cdot2=7\) extra wide products per attempted span.
The published spare product is still charged. It avoids precomputing
the large exponent \(2^n-1\) for the dyadic accumulator. Equivalently, a
fully raw row would need a factor of \(S^{(2^B-2^k)L_k+2^{f+kn}-1}\)
on the endpoint, where \(L_0=n,\ L_1=2^n-1\).

For **every** observed sequence, multiplication by S preserves each
equality and the zero decision separately. No observed value needs an
inverse. This includes nonunits and contaminated checkpoints. Each
row has its own mutable state, corrections and decision. Protect the
common constants as strictly as the exponent schedule. A wrong shared
scale, table, sample or comparator is a common failure outside the
two-row argument. The incident assumptions must still cover the extra
work. The [live trial](gfn_live.cu) implements short schedules.
The changes above concern its accumulation and comparison logic, with
production-width correction buffers required for long intervals.

## Setup and terminal work

At each initial start and retry generate U using
\[
 z=-M^{-1}\bmod S,\qquad U=(1+zM)/S.
\]
Only \(M\bmod S\) enters the short inverse. The quotient needs one
full-sized value. Use the protected schedule to enumerate the required
interior counts \(n=\lfloor(\text{length}-1)/B\rfloor\). The first 316
spans have at most two distinct values, 661 and 682 at widths 1,584
and 1,537. The two possible remaining pure spans, including rebalanced
tails, each have \(1\le n\le682\). Use a private table per dispatch.
Rebuilding on every reserved retry also covers a cancelled prepared
start.

There are at most six powers indexed by \(j\in\{1,2,661,682,n_1,n_2\}\).
Produce the reference \(S^j\) exactly on the trusted host. Even
\(S^{682}\) has fewer than 124,001 bits. Encode these and U as full
wide images. A single-word constant loader cannot represent S. Use
binary powering of U, with independent checks \(S^jU^j=1\bmod M\)
before sealing the table. Fail closed on a bad relation, identity,
schedule or stale power. The table keys and values require integrity
through use. In particular a common bad n must be caught against the
trusted schedule.

| Additional operations per start | Squares | Products | Conversions | Comparisons |
| --- | ---: | ---: | ---: | ---: |
| Load U and at most six positive powers | 0 | 0 | 7 | 0 |
| Build \(U^2\) | 1 | 0 | 0 | 0 |
| Build \(U^{661},U^{682}\) | 18 | 8 | 0 | 0 |
| At most two arbitrary tails | 18 | 16 | 0 | 0 |
| Verify all reciprocal pairs | 0 | 6 | 0 | 6 |
| Total | 37 | 30 | 7 | 6 |

The [terminal computation](gfn_symmetric_carry.md#complementary-powers-and-costs)
uses three independent complementary power trees. Each copy first
multiplies the final observation by U in separate scratch. Require the
ordinary full power to equal minus one, each required side to differ
from minus one, and all copies to agree. Raising the raw observation
to W introduces \(S^W\). A comparison with \(-S\) would therefore be
wrong in general. Retain all original proof, escalation, recovery,
audit and independent replay charges. Those ordinary paths start
independently from the original witness.

## Cost sensitivity

Use the inherited nanosecond rates of 6,885,231 per square, 11,020,750
per product, 917,122 per conversion and 803,926 per comparison. The
additional arithmetic allowances in seconds are \(A=0.596619457\)
per start, \(B'=0.077145250\) per attempted span and \(D=0.033062250\)
per terminal. For the [32-way quotas](gfn_wave_quantile.md), with
C jobs and J retry starts, add
\[
 C(A+318B'+D)+1.05[J(A+B')+12000D]
\]
seconds. This charges every initial job up to 318 spans and includes
the 12,000 terminal retries. All new retry expenses take the premium,
even setup. The prior 4,625 seconds per start, original draws, exports,
checks, proof and recovery reserves are still charged.

| Density | Starts | Maximum attempted spans | Extra T4-years | T4-years per extra second per start |
| --- | ---: | ---: | ---: | ---: |
| Nominal | 4,696,886 | 502,314,610 | 1.321745 | .153790 |
| .99 | 4,744,276 | 507,390,888 | 1.335101 | .155342 |

These are arithmetic projections at the archived rates. Host generation,
encoding, transfer, protected storage, cache residency and launch costs
need measurements. The final column permits a separate serial
per-start charge for those costs. An elapsed comparison must still
cover full signed scaled exits, fresh refreshes, every full and short
span, independent terminal copies and retry handling. There is no
campaign speed credit from the algebra.

## Controls · December 21, 2026

The [integer replay](gfn_skip_scale_checkpoint.py) used reduced moduli
and the actual S. It compared the inherited joint scan on scaled
observations to an ordinary direct product of powers.

- All 42,564 arbitrary transcripts modulo 5, 8, 9 and 10 gave identical
  row decisions and right sides after scaling. These included 38,436
  with a nonunit and 4,732 with zero endpoint. The four mismatch masks
  occurred 3,464, 1,268, 1,268 and 36,564 times.
- All 28 full-width and tail schedules passed on two reduced moduli.
  Replacing each distinct first, first interior, last interior or
  endpoint sample by zero produced both row mismatches in 110 checks.
  All 56 zeroed accumulator powers caused mismatches.
- All 5,805 terminal copies for one through nine components matched
  direct full and side powers, including zero and nonunits. Using
  \(-S\) on the raw powered image gave 96 wrong full-sign decisions.
- The Python driver checks physical scale invertibility from short
  remainders. It does not execute a physical-length protected interval.

The replay took 3.35 user and .10 system seconds, 3.60 elapsed, peak
RSS 80,494,592 bytes, on a low-priority M4 lane.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --python 3.12 --with gmpy2==2.3.2 \
  --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 \
  python -B -u gfn_skip_scale_checkpoint.py
~~~
