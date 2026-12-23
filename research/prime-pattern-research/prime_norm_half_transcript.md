# How much can every public strike reveal?

## Protocol · 2026-12-19

Give a selector the complete set of indices struck by
each prime \(2^{25}<p\le2^B\) on **all three** independent
[fixed-wheel rows](prime_norm_half.md), even before choosing
the first root. Include empty, single and whole-row
reports. Hide the raw anchor and slope words. Add arbitrary
independent coins and up to 21 adaptive yes/no answers
about anything in the three rows. Test whether one proposal
can reach half, granting the entire procedure for free.
Compare one, eight, ten and \(2^{21}\) guesses with no
extra bits. Charge exceptional transcripts, even if the
algorithm rejects them. This is one draw of three rows.
No independence of actual prime events is assumed.

* Use \(B=32,35\), per-row cap 1,000,000 on nonempty
  reports, inclusion-exclusion orders 3,499,999 and
  3,500,000 on the empty reports. A preliminary calculation
  and an independent prime-researcher audit indicate
  ceilings below .362 and .396 for the 21-answer plans.
  Compare the full two-dimensional CRT law with the
  one-dimensional slope law at a fixed prime anchor. Sum
  over clipped slopes, including those of length one.
* Attempt \(B=36\) by replacing the largest possible
  CRT product on empty reports with the sum of actual
  class-count errors, using a prime-count bound and
  binomial coefficients. Test a cap of 1,020,000,
  Bonferroni orders 3,699,999 and 3,700,000, and use
  20,000th factorial moments for the exceptional tail.
  Keep the original cap and order as a stress test.
  Require a net ceiling below .41 with outward bounds.
* Test width four at primes 5, 7 and 11. Compare the
  entire joint ideal law on one CRT period against
  direct enumeration and the fixed-unit slope law for
  each possible target. Include a zero slope and a
  whole-row hit. On the three reduced rows with lengths
  4, 3, 3 take \(N_i=31+12(a+i\Delta)\) with
  \(0\le a<83,\ 9\le\Delta<46\). For every full record
  and target independently verify the clipped count at
  actual prime labels, the error inequalities and both
  Bonferroni signs. Check a failure from dropping the
  clipping. For two tiny independent rows enumerate all
  public histories, comparing best menus against an
  exhaustive choice of outputs. No physical labels,
  fitting or production-scale screening.

## Result

**Exactly 22 additional binary answers are needed for half
odds in this information model**, assuming Dirichlet GRH.
The [prime-only construction](prime_norm_single.md) and
[paired version](prime_norm_half.md) suffice with 22 at
TF32. They can ignore any additional reports. Even if the
selector sees all public strikes through TF36 and pays
nothing for computation, 21 answers and one proposal fall
short. A [squared upper bound](prime_norm_half_square.md)
extends this conclusion to TF44. The positive direction
counts the answers from a
hypothetical exact interval evaluator. Its physical cost
remains the main obstacle.

| Last public bit | One guess | Eight guesses | Ten guesses | \(2^{21}\) guesses | Necessary menu size for half |
|---:|---:|---:|---:|---:|---:|
| 32 | .000000171835 | .000001374677 | .000001718346 | .360364 | 2,909,777 |
| 35 | .000000187913 | .000001503302 | .000001879127 | .394082 | 2,660,811 |
| 36 | .000000193273 | .000001546182 | .000001932727 | .405323 | 2,587,020 |

These are upper probabilities for one uniform draw of the
three rows. Grant every guess free proof and verification.
For the 21-answer case, fix the public reports and independent
coins. The tree has at most \(2^{21}\) leaves, so at most
that many positions can be output. Apply the menu bound to
the union of those positions, regardless of how the answers
are computed. The eight- and ten-guess columns also cover
repeated binary tests of primality with no other private
feedback, since until the first success one follows a fixed
all-negative path. Revealing a raw slope, anchor or extra
arithmetic response can enlarge the information available
to the selector.

## Local law

Use the [same rows](prime_norm_prefix.md) of lengths
2,676,000, 1,338,000 and 1,338,000, with
\(K=2^{166096820}\), \(J=K/2^{32}\), and
\(N_i=A_0+m(a+i\Delta)\). The independent anchor \(a\)
and slope \(\Delta\) run over consecutive intervals of
lengths \(K,J\). Both row residue choices at seven are
allowed. At \(p>Y=2^{25}\) in the public sieve, the step
multiplier \(m\) is a unit and \(p>n\), the row length.

First take \(a,\Delta\) independent uniform modulo \(p\).
For a given slot \(i\), also calculate the law with
\(N_i\) fixed at an arbitrary unit and \(\Delta\)
uniform. The probabilities are as follows.

| Report | Original | Given the unit at \(i\) |
|---|---:|---:|
| Empty | \((p-1)(p+1-n)/p^2\) | \((p+1-n)/p\) |
| Single \(j\ne i\) | \((p-1)/p^2\) | \(1/p\) |
| Single \(i\) | \((p-1)/p^2\) | 0 |
| Whole row | \(1/p^2\) | 0 |

For nonzero slope each slot hits at one distinct anchor
residue. A zero slope hits the whole row or none. For
fixed \(N_i\), the \(n-1\) companion hits specify distinct
nonzero slope residues. Hence at **every** compatible
report, even an empty one, the likelihood ratio is
\(p/(p-1)\). On a complete independent CRT period the
posterior multiplier for any surviving slot is exactly
\[
 R_B=\prod_{Y<p\le2^B}p/(p-1).
\]
The finite calculation below shows why this remains
an upper bound up to negligible error for the actual
draw and actual prime labels. In particular, it avoids
assuming a full period fits in the experiment.

## Full histories on the finite progression

Consider a row record with no whole-row hit and no hit
on \(i\). Let \(H\) be the primes with specified single
hits, \(E\) those with empty reports and \(h=|H|\).
For either column let \(S\) be the product of its specified
single-hit probabilities and \(F=\prod_{p\in E}(1-d_p)\),
where \(d_p\) is the probability of a nonempty report.
Use stars for the column given a unit at \(i\). Thus
\(S^*F^*=R_B SF\). Each \(d_p\le n/p<.08\).
Using \(\varphi(m)/m<.03240017180909\) from the
[wheel computation](prime_norm_split.md) and the
[explicit product bound](quadratic_line_radius_strip_square_budget.md),
\[
 R_B<.03240017180909\cdot1.782 B(.69315)
        \left(1+\frac1{2(B\cdot .69314)^2}\right).
\]
This gives \(R_B<1.281957,1.401907,1.441895\)
respectively. In either column \(\sum d_p\le n\log R_B\).
Use the following common ceilings \(\mu\), report caps
\(H_0\) and even orders \(b\), so \(F\ge e^{-\mu/.92}\).

| \(B\) | \(\mu\) | \(H_0\) per row | \(b\) | Tail moment \(f\) |
|---:|---:|---:|---:|---:|
| 32, 35 | 912,516 | 1,000,000 | 3,500,000 | 50,000 |
| 36 | 987,444 | 1,020,000 | 3,700,000 | 20,000 |

Hold all reported single hits fixed. Apply the odd
and even Bonferroni truncations through \(b-1,b\)
on the remaining empty reports. For the ideal law the
relative gap after division by \(SF\) is at most
\[
             e^{\mu/.92}(e\mu/b)^b<2^{-160000}.
\]
The same holds with stars. A row with a whole-row hit
already contains no primes. Only \(h\le H_0\) needs
the following estimate.

### Integer and prime errors

For \(T\subset E,\ |T|\le b\) use
\(Q=Q_H\prod_{p\in T}p\) with \(Q_H=\prod_{p\in H}p\).
The event of all specified hits and a nonempty hit
at each \(p\in T\) has CRT density
\(D_T=S\prod_{p\in T}d_p\). Each pair of residue classes
has count within \(K/Q+J/Q+1\) of \(KJ/Q^2\).
Thus the absolute error in its probability, summed
over the \(Q^2D_T\) pairs, is at most
\[
              D_T(Q/J)(2+Q/K).
\]
The quadratic term matters in the TF36 calculation.

For an actual prime at slot \(i\), freeze
\(z=a+i\Delta\), hence \(N_i=A_0+mz\). The possible
slopes are an interval of length \(T_z\). For each prime
label the ideal count for the intersection is
\(T_zD_T^*\), with absolute error at most \(QD_T^*\)
since the required set contains exactly that many
residue classes modulo \(Q\). Sum the main terms over
prime \(z\)-labels and divide by \(KJ\) to obtain
\(\Pr(N_i\text{ prime})D_T^*\). There are fewer than
\(2K\) possible \(z\) since \(nJ<K\). The summed
probability error is at most \(2QD_T^*/J\).
This clipping argument works for the shortest slope
intervals and uses no prime distribution estimate
in the enlarged modulus.

Put \(U=2^{B(H_0+b)}\). After summing the absolute
errors for the two truncation orders separately,
divide by \(SF\) for ordinary records and by \(S^*F^*\)
for prime intersections. A common upper bound is
\[
 (2+U/K)\frac UJ\exp(\mu+\mu/.92).
\]
At 32 and 35 bits this is below \(2^{-5000000}\).
At 36 the crude estimate exceeds one. Instead use
\(p d_p\le n\) in both columns. With
\(C=1.25506\cdot2^B/(B\cdot.69314)\) an upper bound
on the [prime count](https://doi.org/10.1215/ijm/1255631807),
\[
 \sum_{|T|\le b}\prod_{p\in T}p d_p
 \le\sum_{r=0}^b (Cn)^r/r!
 \le(b+1)(e Cn_{\max}/b)^b,\qquad n_{\max}=2676000.
\]
The right bound uses increasing terms at \(n_{\max}\).
The replacement error for all three depths is at most
\[
 (2+U/K)\frac{2^{BH_0}}J e^{\mu/.92}
              (b+1)(e Cn_{\max}/b)^b<2^{-3000000}.
\]
The [directed replay](prime_norm_half_transcript.py)
includes the possible extra \(2^{3823180}\) from \(U/K\)
at TF36. Keeping the old orders there would fail the
ideal tail and rare-history tests as well.

### Conditional probabilities and exceptional draws

Write \(\eta=2^{-159999}\), absorbing both errors.
For any compatible complete history the denominator
is at least \(SF(1-\eta)\), and the prime intersection
is at most \(S^*F^*(\Pr(N_i\text{ prime})+\eta)\).
The [uniform single-slot bound](prime_norm_split.md)
under Dirichlet GRH gives \(\Pr(N_i\text{ prime})<
.2811039304/2^{21}\). Thus the conditional probability
is at most
\[
             R_B\cdot .2811039304/2^{21}+2^{-150}.
\]
Independence between the three draws makes conditioning
on the other two histories harmless, even if a whole
row has been struck there.

For a given row let \(Z\) count nonempty reports.
For any \(f\) specified primes, the relative CRT error
in their simultaneous nonempty events is below
\(3\cdot 2^{Bf}/J\). Consequently
\[
 \Pr(Z>H_0)\le\frac{\mathbb E\binom Zf}{\binom{H_0}f}
 \le (1+3\cdot2^{Bf}/J)
       \left(\frac{\mu}{H_0-f}\right)^f.
\]
The last power is below \(2^{-360}\) at each tested
depth. Charging the union of all three exceptional
rows as successes costs under \(2^{-350}\) per draw.
The table uses this debit once and multiplies the
single-slot ceiling by the number of proposed positions.
This proof extends the [sparse local query argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnarrow.md)
to the full public rows by treating slope and anchor
together. No training, candidate ranking heuristic or
independence between same-row prime flags enters it.

## Controls

On the small CRT product 385, all 148,225 pairs gave
the 216 predicted full histories. The four unit-target
checks covered 1,540 slope values. On finite rows the
two distinct widths gave 183 and 101 histories. Both
width-three rows have the same enumerated law. Direct
prime counts and the clipped construction matched on
403 prime intervals, with 267 errors from using the
full slope length instead. All 2,141 Bonferroni checks
and 2,570 projected CRT cells passed.

The 18,483 pairs of public records on two rows gave an
optimal two-guess probability .94887648 by both direct
enumeration and pair subtraction. Maximizing expected
prime count instead gave 1.548186 against .953435
at two fixed positions. This is an arithmetic control
on small numbers with high prime density. The physical
bounds use the explicit finite estimates entirely.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_half_transcript.py
~~~

Two low-priority M4 replays under Python 3.12 used
.75 CPU seconds, .80 summed wall seconds and 26,083,328
bytes peak RSS. The second included the full rectangle
term and all projected CRT cells. The prime-researcher
audit independently verified the first two depth cases
with looser wheel constants and the TF36 extension
including the quadratic rectangle error. No production search, GPU
or cloud time was used.
