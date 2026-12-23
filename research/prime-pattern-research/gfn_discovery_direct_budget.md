# Pricing and checking a scaled protected export

## Protocol · December 21, 2026

Measure the room for a replacement protected boundary at the
[shifted carry prices](gfn_discovery_direct_stress.md). Retain the
two published quotas and recovery caps. Compare the charged count
of 683 draws and 684 publications per span with the counts at every
change of span geometry and phase in the actual step envelope.
Preserve the full late screen, standalone exit, all earlier checking
and verification charges, and assume zero middle credit. Reconstruct
the primary, retry and proof bill. Reject any budget result that
does not recover both published controls within .001 T4-year.
Charge an extra second at each plan start as a sensitivity. Require
positive savings even after tightening the proposed allowance by
the adverse .660279 µs per trial wait, and a separate stress with
.5 ms additional time per short exit. Keep every timing claim
conditional on a measurement at the changed radix.

Hypothesis for verification: one small signed carry per position
lets the checker reconstruct the ordinary digit alone. Six ordinary
residues should suffice for a rounded low-word check with exact
fallback confined to the extreme carry signs. With Random(20261221496),
test both survival endpoints and the four-field overlap cell, extreme,
adjacent, zero and random signed inputs, wider representatives, both
wrap signs, every input and output plane, damaged carries, range,
integrality and opposite signs. Require agreement with integer
decoding from the **last** six ordinary fields and direct division.
A false acceptance, a rejected honest sample, or a failed control
disqualifies the checker. Include a coherent out-of-range input and
a fractional input passing modular comparisons when their respective
tests are disabled. This checks arithmetic, with no use of primality
labels, predictor fitting, added sieve or accelerator time.

## When a conversion is needed

The [two-halo carry](gfn_discovery_direct_exit.md) ends a short
33/32-step slice in eleven natural-order signed planes. These
remain scaled by \(\sigma_q\). A separate export is due only at
a protected sample. Keep that signed image immutable while
staging twelve ordinary planes and checking them in reverse.
Publish after the sticky status and host fence pass. Both
independent checking rows may consume the same frozen ordinary
sample. Consume or copy it before reuse. Generate fresh draws
after acceptance and refresh **directly from the signed image**
into disjoint storage. The refresh is the first operation of
the next transition under the [existing fault assumptions](gfn_dither_export.md).
A distinct import is needed if restoring an ordinary checkpoint.
One can allow a checked import at every span start, including a
retry. A cold start from an ordinary image after every transition
would require a different price.

The [prior clock](gfn_pair_trial.cu) times generation, upload
and the signed refresh separately from the staged conversion,
reverse check, status reset and readback. The clock includes
the completion fence. Whole-image download, independent host
comparison against the six-field reference, and a further test
audit after refresh occur outside those timers. Durable checkpoint
storage and a protected restart must be charged where used.
The draw floor of [23.203218 ms](gfn_dither_columns_trial.md#sensitivity-of-the-incumbent-price)
includes the 4 MiB random table. The [7.853344 ms export floor](gfn_grid_trial.md#updated-50-cost-projection)
uses the maximum combined startup publication of two engines as
one charge. The older [product control](gfn_product.md#full-width-trial)
also charged .917122 ms per widening inside the two direct rows'
schedule, once per sample shared by the rows. Keep that full
provision when testing the new export. It prices 310 mixed and
eight plain or tail caps, \(310\cdot663+8\cdot684=211002\)
widenings per initial job. The 58.055971 s retry checking cap
uses the higher plain-tail price. Its 684 conversions exceed
the mixed count. These charges price previous implementations.

## A reverse check from one digit

Let B be \(512S\), e a signed digit with \(|e|\le B\),
\(w_q=\sigma_q e\bmod q\), and x the ordinary output of
the [scale bridge](gfn_discovery_scale_bridge.md#export-to-twelve-ordinary-planes).
Store its signed correction c in a 16-bit plane. Each lane reads
its own c and \(v=(Jc)_i\), the previous word with wrap negation.
Promote to 32 bits before negating. Require both magnitudes at
most 512. The producer gives
\[
 x=512e-Bc+v,\qquad |x|<.991456 B+512.
\]
The checker derives x from the first six ordinary words, independent
of the producer's lifting of the five compact variables. Check
the ranges of all twelve ordinary and eleven signed words,
including the widened five. Check the remaining six ordinary
residues and require \(|x|<B\). Require \(x-v=0\bmod512\), then test
\[
 x-v+Bc-512\sigma_q^{-1}w_q=0\bmod q
\]
for every compact field. The coefficients including each inverse
scale fit precomputed centered rows. The implied integer
\(e=(x-v)/512+Sc\) has \(|(x-v)/512|\le S\). The only additional
bound is \(c(x-v)\le0\) at \(|c|=512\). Every accepted row then
represents an in-range digit, uniquely since the product of the
compact primes exceeds \(2B\). The identity telescopes modulo
\(B^{2^{21}}+1\). The producer can thus export and the checker
can undo the scaling without constructing a second large digit.
A consistently replaced input remains subject to the direct
transition checks and trusted checkpoint identity.

At physical length a buffered forward pass reads 88 MiB and
writes 96+4 MiB. The reverse pass reads those 188 MiB, before
halo traffic and status. A separate redraw needs at least
88+4+88 MiB. Use a prior-carry halo on the read-only witness,
check the raw input interval before any narrowing and fold
the scale into [existing lift and redraw constants](gfn_discovery_direct_short.md#boundary-and-tests).
Keep the exact import check and fresh redraw on an actual restart.

### Bound and edge sign with small products

Let P be the product of the first six ordinary primes \(p_j\)
and \(P_j=P/p_j\). Form \(a_j=[x_j/P_j]_{p_j}\) centered
and \(\ell=-b(a)\) by the [half shifts](gfn_discovery_scale_bridge.md#restart-from-twelve-ordinary-planes).
Set \(x=\sum a_jP_j+\ell P\). This lift gives the correct x for
honest exports. Even for arbitrary ordinary words the half-shift
error bound below .4 and nearest-integer rounding imply
\(|x/P|<.9\). Require \(|\ell|\le3\). Since all \(p_j\) equal
one modulo 512, the low-nine-bit check uses the masked sum of
the six terms and the level, minus the incoming signed carry.

For \(Q=2^{64}\), put \(W_j=\operatorname{round}(Q/p_j)\),
\(z=[\sum a_j W_j]_Q\) signed, and
\(E=\lceil\sum\lfloor p_j/2\rfloor/2\rceil=1419771904\).
The six high words after centering the low words of W are
4, 4, 5, 5, 5, 5. Use six signed 32-by-32 products, unsigned
accumulation, and add the low 32 bits of \(4\sum a_j+\sum_{j=3}^6a_j\)
shifted left by 32, indexing j from one. Require
\[
 E-L<z<L-E,\qquad L=\lfloor BQ/P\rfloor .
\]
Use signed comparisons to cover the minimum signed 64-bit value.
The true \(Qx/P\) is within E of z modulo Q. The .9 bound and
\(L/Q<.1\) exclude any other period, giving the claimed digit
range. For every honest output, \(|z|+E<.991456L+2+2E<L\)
since \(512Q<P\), and the smallest L is 12,436,139,523,560.

Only at \(|c|=512\), if \(|z|>E+1\), the sign of \(x-v\) equals
that of z. Otherwise accumulate the sign of
\(-\operatorname{sgn}(c)(\sum a_jP_j+\ell P-v)\) in six
least-first columns of 31 bits, shifting the signed carry right
by 31 at each column. The term mass \(A=\sum\lfloor p_j/2\rfloor\)
gives \((A+4)2^{31}<2^{63}\). The incoming magnitude bound
\(A+4\) is inductive, including the initial \(|v|\le512\).
Since \(P<2^{186}\) and \(|x|+512<P\), the last carry is
zero or minus one. Require zero. A whole image of extreme
digits can need the fallback everywhere.

The [checker](gfn_discovery_direct_budget.py) accepted all
3,138 positions, including 2,132 widened words, and rejected
186 faults. Across accepted and damaged inputs it executed 30
fallback and 13 fast sign checks. The control reconstructed
each accepted x by successive lifts from the other six ordinary
fields. Omitting the edge test accepted \(e=\pm(B+1)\) with
\(c=\pm512,\ v=0,\ x=\pm512\). Omitting the low-nine-bit test
accepted fractional \(e=\pm1/512,\ c=v=0,\ x=\pm1\) in all
eleven fields. A physical kernel and independent timing are open.

## Tight count and price test

Use the [span rule](gfn_checks.py) on \(332192506\le T\le332756650\)
steps with a plain suffix of \(18\cdot2^{20}-1\). For a span of
length s take \(\lceil s/b\rceil\) draws and one more publication.
Use b=1,584 when the span starts mixed, 1,537 otherwise. The
mixed count changes from 299 to 300 at \(T=317\cdot2^{20}\).
At offsets 1 through 1,537 split the final full span and tail
evenly. Between these changes the affected lengths are
nondecreasing. The seven endpoint checks give maxima at the
upper length of **210,444 draws and 210,762 publications**.
The [previous caps](gfn_cell_budget.py) were 217,194 and 217,512.
Retain their full fees of 344.370497 / 347.849439 T4-years,
including 683 draws and 684 exports per retry with a 5% premium.
Credit zero of the 10.628549 / 10.735924 years of excess provision.

Keep [4,301,440 of 5,312,089 after the 32-bit screen](gfn_aligned_octet_quota.md#quota-at-81773-bits)
and the modeled mean floor 1,632,829.50 at 81.773 bits. The two
[matched quotas](gfn_discovery_scale_bridge.md#prices-at-matched-discovery-odds)
have 1,600,003 / 1,616,167 jobs, 3,187,191 / 3,219,313 retry
starts and modeled scores .5000883668069 / .5000887236915.
Each primary pays for 313,882,283 mixed and 18,874,367 plain
steps, 4,625 s setup, 22,065.334428 s historical premium,
18,316.878550 s checking, three terminal copies at 18.919517 s
and the boundaries. A retry pays 4,625 s and 1.05 times the
slower full span, checking and boundaries. The nested 12,000
terminal retries get three copies at the same premium.
The [164 independent replays](gfn_aligned_octet_price.md#certificate-and-charges)
each use ordinary arithmetic throughout, 8,225 s setup and
1.10 times all squares, 26,160,953 window products and three
terminal copies. This costs 2,895,175.813121 s each. Their
independent ordinary seed and schedule require zero scaled
exports. Retain 41 wide recovery paths, 100 audit years,
7,200 s generation and ordering, and all other fixed payments
for 119.026022 years, plus three days and both full screens.
Any increase on the ordinary proof and verification path must
be paid separately.

| Additional charge | Nominal T4-years | .99 density T4-years |
| --- | ---: | ---: |
| 1 ms per export | 10.758387 | 10.867072 |
| 1 ms per redraw | 10.742158 | 10.850679 |
| 1 ms per span start | .016228975 | .016392925 |
| 1 ms per retry start alone | .000106046 | .000107115 |
| 1 s per plan start including retries | .156747 | .158328 |

Add one second per plan start and the [forced cut stress](gfn_discovery_direct_stress.md#standalone-exits)
at 13,959 extra cuts per job and 683 per retry. Include
160.2131 ms per span start for a checked import as a
sensitivity using the [old single-thread host conversion scale](gfn_dither_export.md#host-results).
This last charge adds 2.600094 / 2.626361 years. Treating that
time as a device price requires measurement. Let e and d be
**nonnegative excess** milliseconds above 7.853344 for a
complete checked export and 23.203218 for a complete redraw.
Keep the higher floor independently. With .660279 µs extra
per trial wait and another .5 ms per short exit, require
\[
 10.758387e+10.742158d+z<207.242657,\qquad
 10.867072e+10.850679d+z'<217.880369 .
\]
Here z and z′ include any further campaign costs in T4-years.
Both tests must pass. A sufficient cap under this stress,
for zero further costs, is 50.3199 ms on the sum of the two
charged rates. A whole-slice device price replaces all
modeled internal and short-exit effects inside its timers.

| Extra µs per trial wait | Extra ms per short exit | Equal increment limit per export and redraw, nominal / .99 ms |
| ---: | ---: | ---: |
| 0 | 0 | 92.94696 / 93.34037 |
| .660279 | 0 | 21.64811 / 22.04152 |
| .660279 | .5 | **9.63895 / 10.03236** |

Under both stresses a 5 ms increment each costs **112,425.140 /
113,532.915 T4-years**, saving .088638% / .096172%, or
1.000887× / 1.000963× against 112,524.879600 / 113,642.206628.
At 10 ms each the nominal result misses by 7.763 years while
the stressed density has .703 years left. These are conditional
projections at transferred rates. Actual elapsed credit is 0%,
1×. Next measure the whole protected path, including generation,
status, disjoint refresh, consumer and restart costs, with
matched inputs. Test simultaneous extreme carries and coherent
fractional substitutions against an independent full-width check.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_budget.py
~~~

Final M4 run 1.04 CPU / 1.21 elapsed seconds, peak 80,871,424
bytes. Including earlier checks and price pilots, 4.85 CPU /
5.34 elapsed, peak 82,526,208. The first price replay compared
all intermediate Decimal digits and differed by less than
\(10^{-49}\) s in primary overhead. The final independent price
uses the historical premium to 18 fractional digits and checks
absolute overhead agreement within \(10^{-19}\) s, exact replay,
retry and fixed charges, and both total prices to .001 year.
No accelerator, cloud, candidate search or proof run.
