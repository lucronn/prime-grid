# Restarting inside a rejected proof span

The [replay experiment](mersenne_prefix_recovery.py) keeps
two product registers and the current residue at each
internal checkpoint. At the first proof spacing of
389,151,821 it repeated **53.126% of a failed span** under
a uniform single-error model. The calculation used the
full spacing on a small prime. Total throughput depends
on how often the [10M plan](mersenne_crossover_t4.md)
actually rejects a span and how often a retry also fails.

## Which work can be reused

Use the [two direct and one ordinary comparisons](mersenne_direct_checks.md#one-known-unit-certifies-the-earlier-points)
at each scheduled proof point. Keep the start and all
position metadata immutable, and use the same samples
for all comparisons. Within an attempted span allow up
to two incorrect transitions between samples. At most
one fixed channel can give arbitrary results at the
endpoint and any of its probes. A fresh checked retry
has its own fault budget. The original seed, control
flow, final GCD and last-resort arithmetic must be reliable.

For spacing \(B\) even and first gap \(a\) in \([1,B]\),
a span has length \(a+nB\). At selected positions
\(a+jB\), \(1\le j<n\), save the value \(X\) there and
the two direct products \(J_0,J_1\) **before** updating
with \(X\). That prefix ends at \(X\) with \(j\)
interior samples. The in-memory pilot computes its own
positions. Stored records would need protection against
substitution, including their run, seed, position and
spacing. A stale valid checkpoint can verify at another
position in a short cycle.

1. Keep a nonzero endpoint when all three comparisons
   pass. Every kept proof point remains provisional.
2. On rejection, allow a partial restart if the endpoint
   is zero, both direct comparisons fail, or the ordinary
   comparison passes. Otherwise replay the full span.
3. Bisect the saved positions using the nonzero test and
   direct row 0. Retain a lower position only after it
   passes. Also require direct row 1 there. With no such
   point replay the full span. Bisection can miss usable
   checkpoints when results are nonmonotone. Safety
   depends only on the checks at the selected position.
4. Recompute the suffix from that checkpoint, or the
   whole span from its previous provisional boundary.
   Recheck before advancing to the next proof span.
   Keep only the original required proof point.
5. A reliable replay returning zero from a nonzero
   residue supplies a proper divisor by taking the GCD
   of its starting residue with the modulus. At the end
   a nonzero nonunit likewise supplies a proper divisor.
   Otherwise the final unit certifies every retained
   boundary. A PRP hit still requires deterministic
   primality proof and independent confirmation.

### Proof of the partial restart rule

Let the retained final boundary of this span be a unit.
Any exact suffix replay starts from a unit. So does a
checked replacement that passes all three comparisons,
by the [backward unit argument](mersenne_direct_checks.md#one-known-unit-certifies-the-earlier-points).
The replacement also equals the exact power of its own
seed. Thus the selected prefix ends at a unit. At least
one intact direct row passed there, forcing every earlier
sample and the provisional seed to be units.

If any transition **after** the chosen prefix was wrong,
at most one earlier transition was wrong. One intact direct
row suffices. For an earlier error \(e\) with \(r\)
transitions left in that prefix, passing row \(k\) gives
\(e^{2^{kr}}=1\). Since \(k\le B\), its effect
\(e^{2^{Br}}\) on the selected value is one.

If every subsequent transition was correct, the original
endpoint is already the exact continuation of the
selected prefix and is nonzero. An intact passing direct
row continues to pass on each exact transition. Indeed
for \(q=2^k,\ d=2^B\), the predicted right side \(R\)
updates to \(R^q X^{d-q}\). When \(R=X\) this is
\(X^d\). Both direct rows therefore cannot have failed
at the end. Partial restart in this case requires an
ordinary pass. If that row was damaged, both direct rows
are intact. Otherwise the ordinary and at least one
direct row are intact and pass at the original end.
Either pair gives the exact required endpoint by the
[geometric recurrence](mersenne_geometric_checks.md#why-the-three-checks-work).
Only the required endpoint needs to be correct.

Across any number of spans a final unit now implies
a unit previous boundary on every retained edge, including
checked or exact replacements. Starting at the original
seed, forward induction proves all required points exact.
When a proper divisor establishes compositeness, discard
the provisional trajectory. Earlier wrong nonunits can
persist. Finding the earliest faulty transition is
unnecessary for this outcome.

### Limits and counterexamples

- Modulo 7 at \(a=1,B=4\) the samples \(1,2,4,4\)
  have two wrong transitions. Direct row 1 passes at
  the internal checkpoint and at the end. A damaged
  row 0 can report a pass at the checkpoint and a
  failure at the end. The ordinary row fails. Replaying
  from 4 yields 4 while the correct result is 1.
  The eligibility test forces a full replay.
- Modulo 127 at the same spacing, take samples
  \(3,116,18,98,74\). At the end change \(J_1\) from
  72 to 89, making both direct rows fail. At the first
  checkpoint change \(J_0\) from 116 to 38 instead.
  Both rows now predict 18, and the replay returns 74
  instead of 9. This switches the damaged channel.
  If the fixed-channel condition cannot be met, use
  all three comparisons at the selected prefix or
  revert to the previous boundary.
- Zero can result from a hardware fault on a prime.
  The modulo-7 test replays from 3 and restores its
  exact nonzero boundary. Modulo 8, replay from 4
  correctly returns zero with a proper GCD of 4.

## Experiments

Python and independent JavaScript BigInt implementations
agreed on 116,546 paths of three transitions from every
nonzero seed modulo 5, 7, 8, 10, 11, 14 and 25. Use first
gap 1 or 2, spacing 4 and up to two arbitrary transition
replacements. For each choice of damaged row force either
verdict independently at the end and checkpoint. Count
the unused checkpoint bit twice for the ordinary row
to weight all channels equally.

| 1,398,552 variants | Unit | Nonzero nonunit | Reliable zero |
|---|---:|---:|---:|
| Kept | 3,808 | 4,248 | 0 |
| Suffix replay | 12,072 | 5,928 | 16 |
| Full span replay | 1,067,652 | 119,780 | 185,048 |

Every unit endpoint was exact and had a unit input.
Every zero replay yielded a proper divisor. The ordinary
pass with exactly one failed direct row occurred in
1,728 suffix replays. Removing the eligibility test
allowed **1,792 wrong units**.

At \(a=128,B=1024,n=371\), inject doubling, a zero or
a sign error at each of 372 transition ends modulo
1,000,003. With 15 internal snapshots all 1,116 outputs
were correct. Weight each transition by its length.
Each family needed 24,576 to 380,032 repeated steps,
averaging 201,895.318. This models a fault reaching
the sample. For example, a sign error before a square
can disappear before sampling.

For each of the 16 possible restart positions, exercise
a clean checked replacement, one rejected replacement,
and two rejected replacements followed by reliable
arithmetic. Inject opposite errors that cancel on row 0
and then a zero. All 48 outcomes matched the reference
after 80 checked attempts and 16 exact fallbacks.

At exponents 8,179, 8,191 and 9,689 and proof powers
7 and 10, inject a zero, doubling or paired inverse
errors in successive proof spans. Of 3,456 rejections,
2,304 used a suffix and 1,152 used a complete span.
The final replacement lengths totaled 25,989 of 52,118
steps. An additional intentionally rejected replacement
preceded 1,410 of them. The remaining replacements were
short enough for exact arithmetic. Each native midpoint
round-tripped through the point codec. All six complete
PRP proofs matched their archived digests and passed
the independent proof verifier.

## How much a restart can save

For a span of length \(L\), put checkpoints at times
\(t_i\), including \(0,L\). Assume a single uniformly
located error and a last passing checkpoint just before
the error. With \(w_i=t_{i+1}-t_i\), the expected
suffix length is

\[
  \frac{\sum_i w_i(L-t_i)}{L}
    = \frac L2 + \frac{\sum_i w_i^2}{2L}
    \ge \frac L2\left(1+\frac1H\right),
\]

where \(H\) is the number of parts. Equal widths attain
the minimum. The 16-part lower bound is 53.125%.
Across the 1,024 power-10 spans the step-weighted ratio
of suffix to complete replay is
\(78567739645459/147889784950291=53.1258732\%\).
The selected positions use \(j=\lfloor371i/H\rfloor\).
Denser snapshots alone can save at most another 3.126
percentage points of replay work in this model.

### Conditional prices from the archived T4

Reuse the [paired timing](mersenne_crossover_t4.md#full-test-projections)
at the same 117,146,371-digit operand. A clean 11M span
costs \(A=3342.1104\) s and a triple 10M span including
the amortized terminal check costs \(C=3096.4783\) s.
Use the measured 2.157505 ms initial three-register copy
as the price of each snapshot. Each occupies 240 MiB
before scratch. Charge one endpoint read with each
direct row probe. For 16 parts that gives \(D=0.03236\)
s of copies on every span and \(P=44.9781\) s for
four row-0 probes and one row-1 probe on a rejection.

First suppose a reliable fallback costs the ordinary
11M time. Keep \(F=10.7360\) s of setup, final reading
and checking fixed. With replay fraction \(r\) the cost
per rejection is \(R=P+F+(A-F)r\). The break-even
rejected fraction of spans is \((A-C-D)/R\).
Independent Decimal calculations agreed.

| Parts | Added MiB | Replay fraction | Seconds per rejection | Break-even |
|---:|---:|---:|---:|---:|
| 1 | 0 | 100.00% | 3,342.11 | 7.35% |
| 2 | 240 | 75.00% | 2,527.43 | 9.72% |
| 4 | 720 | 62.50% | 2,119.95 | 11.59% |
| 8 | 1,680 | 56.25% | 1,920.69 | 12.79% |
| 16 | 3,600 | 53.13% | 1,825.54 | 13.45% |
| 32 | 7,440 | 51.57% | 1,782.48 | 13.78% |

At 16 parts, if half the alarms instead require the full
span after probing, the threshold is 9.42%. Repricing
from the earlier and later halves of the T4 timing gives
9.72% and 17.02% for the fully localized case. At
0.789887 s per trusted CPU folded square the break-even
rate falls to 0.154%.

### When retries also fail

For a second pricing scenario allow two checked 10M
attempts before trusted CPU recovery. A retry starts
with fresh products, one immutable starting value and a
fresh error budget. Require all three rows and a nonzero
endpoint, otherwise discard that attempt. Use exact
arithmetic directly for lengths at most one block.
The earlier GPU benchmark used a short initial gap.
Suffixes can start with a full 1,024 steps, so they need
the [general direct power evaluation](mersenne_direct_checks.py)
with larger seed shifts. The existing fixed CUDA trial
does not implement these retries.

Charge setup and readbacks at 2.2031 s per attempt and
price a product at 1.5 squares. Fit 8.01742 ms per
square equivalent to the full span. The suffix averages
207,120.73 square equivalents, \(G=1662.78\) GPU seconds
or \(U=159476.32\) s for exact CPU replay of its main
steps. At conditional rejection probability \(t\) on
each checked attempt the extra charge per alarm is
\(P+(1+t)G+t^2U\). A separate arithmetic reconstruction
reproduced these prices. Serial days below include the
same proof and independent replay costs on both paths,
assuming **5% of original spans** require recovery.

| Conditional rejection on retry | Whole span days | Suffix days | Time saved | Break-even original alarm rate vs 11M |
|---:|---:|---:|---:|---:|
| 0% | 42.164 | 41.342 | 1.95% | 14.38% |
| 1% | 42.200 | 41.361 | 1.99% | 14.11% |
| 5% | 42.700 | 41.627 | 2.51% | 11.22% |
| 10% | 44.126 | 42.385 | 3.95% | 7.08% |
| 100% | 221.886 | 136.831 | 38.33% | 0.15% |

The reference ordinary 11M screen is 43.240 days. The
last row illustrates systematic failure. Both shorter
plans would lose to 11M. No alarm rate was measured.
These estimates omit extra memory pressure, scheduling
delays, contention, durable snapshot I/O, and the
deterministic proof of a hit. They cannot be added to
the earlier transform savings. At zero alarms the 16-part
copies alone cost about 33 s per test.

The next useful measurement is whether the archived
full-width implementation can produce and verify the
long first-gap suffixes at these prices. With the small
remaining gain from denser storage, start at eight parts
and compare against eight-part resets that check each
part immediately. Earlier detection could cut the time
spent advancing a broken trajectory.

## Reproduction

The final M4 proof and injection run took 8.79 s wall,
8.74 s user CPU and 0.02 s system CPU with peak RSS
35,340,288 bytes. Pricing reads the existing archive.
This experiment used zero additional Colab time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B -u mersenne_prefix_recovery.py --proofs
rtk proxy nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_prefix_recovery.py --price
~~~
