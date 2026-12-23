# Certified wraps on a long affine parameter

## Protocol · 2026-12-18

On \(R=2^m\), use independent uniform starts \(a\)
and odd strides \(s\), \(0\le r<W=2^{26}\).
The aim is to list every requested raw congruence
class at a small odd modulus \(p\) with just one
short rotation per root. Sieve fields, root generation
and the [wide-scan moment law](quadratic_line_stride.md)
are separate inputs.

* Round both high prefixes down at \(b=96,128\)
  bits. Round the new stride further down to odd,
  including the possible value \(-1\). Test the
  sum of all wrap floors on the two scales. Require
  equality to certify every wrap. Bound the risk
  of rejecting one draw and up to four draws.
  Give no credit for retrying. Compare a negative
  control that checks only the final rank.
* Derive the rotation modulo \(p2^b\) and reuse
  the three-gap listing. On \(m=3,4,5\), all starts
  and odd strides, high widths two and three and
  lengths from one through \(2^b\), compare both
  floor sums, all certified wraps and every root
  at 3 and 5 with direct listing. Include discarded
  prefixes with incorrect strikes, a negative
  rounded stride, and noninvertible short steps.
  Test \(m=97,252,513\) with small lengths, including
  odd composite moduli and empty classes.
* Use seed 20261218, a single low-priority core
  and \(m=12{,}303{,}612\) only for parameters.
  Check four independent starts and strides at
  both high widths, using small exact samples
  of the full-length wrap sequence as a second
  control. Compare short rotations with direct
  residues on small prefixes. Test the cost of a
  short rotation on up to 4,096 synthetic 36-bit
  odd moduli with one or four supplied roots.
* Account separately for producing all long
  parameter residues. Compare individual modular
  reductions with a balanced product and remainder
  tree on a bounded chunk of 16,384 odd moduli.
  Verify sampled leaves independently. Project
  cost through \(2^{33}\) classes, up to four draws,
  and compare with a ten-day provisional allowance.
  The small arithmetic timings are extrapolations.
  Candidate construction, root generation and
  actual sieve throughput need their own pricing.

Reject the wrap certificate on any counterexample
to pointwise dominance or to recovery after the
check. No candidate-height powers, full sieve,
accelerator, cloud work or new primality labels.

## Certificate for the whole draw

Write \(B=2^b\), \(D=2^{m-b}\), \(1\le b\le m\)
and \(1\le L\le B\) for the requested length.
Let \(a'=\lfloor a/D\rfloor\) and let \(s'\)
be the largest odd integer at most \(s/D\).
This permits \(s'=-1\). For \(0\le r<L\),
\[
 0\le a+rs-D(a'+rs') < (1+2r)D.
\]
Thus
\[
 w_r=\left\lfloor\frac{a+rs}{R}\right\rfloor
 \ \ge\
 \widehat w_r=\left\lfloor\frac{a'+rs'}B\right\rfloor .
\]
Compute the sums of these two floor sequences by
the [Euclidean floor sum](pell.py). Equality is
equivalent to equality at every rank, because all
differences are nonnegative. Retain the draw only
on equality. A mismatch for rank \(r\) requires
\((a+rs)\bmod R<(1+2r)D\). Conditioned on the
stride the left side is uniform, so
\[
 \Pr(\text{discard})\le L^2/2^b.
\]
For four draws charge the sum of the four bounds.
The proof does not require independence between
draws. To preserve the original discovery bounds,
debit any discard as a failure of the whole attempt.

| Maximum ranks per draw | High bits | One draw | Four draws |
| ---: | ---: | ---: | ---: |
| \(2^{26}\) | 96 | \(2^{-44}\) | \(2^{-42}\) |
| \(2^{26}\) | 128 | \(2^{-76}\) | \(2^{-74}\) |
| \(2^{23}\) | 96 | \(2^{-50}\) | \(2^{-48}\) |
| \(2^{23}\) | 128 | \(2^{-82}\) | \(2^{-80}\) |

### One short rotation per root

Let \(p>1\) be odd. The input to this stage is a
root \(\ell\bmod p\) expressed in the raw index,
the two residues \(a,s\bmod p\), and \(R^{-1}\bmod p\).
Set \(u=(a-\ell)R^{-1}, v=sR^{-1}\bmod p\).
The actual raw index \(i_r=a+rs-Rw_r\) equals
\(\ell\bmod p\) if and only if \(w_r=u+rv\bmod p\).
For a certified draw, this is exactly
\[
 \big(a'-Bu+r(s'-Bv)\big)\bmod(pB) < B .
\]
Indeed \(a'+rs'=B w_r+z_r\) with \(0\le z_r<B\).
Subtract \(B(u+rv)\) and reduce. This works also for
negative coefficients, composite moduli, empty classes
and a rotation step with a common factor with \(p\).
The step is odd, so its additive period is divisible
by \(B\). The first \(L\) residues are distinct. The
[three-gap method](quadratic_line_stride.md) thus
uses two minima shared by the roots, one minimum per
root and a constant number of small operations per
strike. Through \(p<2^{36}\) the rotation modulus
fits \(b+36\) bits. Only the two initial parameter
reductions depend on the full start and stride.

## Controls

Run [the replay](quadratic_line_wrap.py) using the
[one-core environment](quadratic_line_supply.md).
The comparison computes the exact sampled indices
and class lists separately from the rotation.

* On 8,064 exhaustive short draws, 4,145 certified
  all wraps. Every one of their 33,160 requested
  classes matched, including 17,101 empty classes.
  There were 1,312 negative rounded strides and
  2,390 certified draw/modulus pairs with nonunit
  rotation step. Checking only the last wrap missed
  885 rejected draws. Ignoring the certificate gave
  21,293 wrong class lists.
* On 72 larger controls, 47 certified and all 2,397
  class lists matched. The deliberate low widths
  gave another 582 incorrect unchecked lists.
* At \(m=12{,}303{,}612\), the four full-length
  draws certified at both widths. Direct comparisons
  at seven sampled ranks and on every root of three
  small moduli over the first 13 ranks passed all
  520 checks per width. Generating eight parameters
  took 0.01533 CPU seconds. The two floor sums per
  draw, over all four draws, took 0.02545 seconds at
  96 bits and 0.02473 at 128 bits.

## Batch residues and timing

The residues of the full \(a,s\) remain a separate
input. To test the cost of obtaining them, build a
balanced product tree in blocks of 16,384 moduli.
For each long parameter reduce once by the root,
then reduce the parent residue modulo both child
products. Each child divides its parent, so this
computes the exact residues even with common factors.
Stream each chunk through all draws before discarding
the tree. The synthetic odd moduli were
\(2^{36}-1-2j,\ 0\le j<16{,}384\), with no primality
assumption. The product had 589,824 bits. Building
the tree took 0.003075 CPU seconds and all eight
descents 0.310051 seconds. All 128 sampled leaves
matched individual full-parameter reductions,
which took 0.007795 seconds on that sample.

At \(2^{33}\) distinct moduli this projects to
0.4890 days for a single draw and 1.9001 days
for four draws sharing the tree builds. Repeating
the scalar reductions at the sample rate projects
to 48.44 days for four. With four classes per
modulus divide the batch projections by four
at the same **class** cap. These are extrapolations
from one chunk, with no full-table measurement.

The next table uses the first 4,096 moduli and the
four independent draws, with the first one or four
raw residues as supplied roots. It includes
\(2^{-m}\bmod p\), rotation setup and enumeration.
Projected days charge \(2^{33}\) classes per draw,
plus the corresponding projected remainder trees.

| Bits | Roots per modulus | Class lists | Strikes | µs per class | Days, one | Days, four |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 96 | 1 | 16,384 | 17 | 18.396 | 2.318 | 9.216 |
| 96 | 4 | 65,536 | 62 | 8.759 | .993 | 3.958 |
| 128 | 1 | 16,384 | 17 | 18.396 | 2.318 | 9.216 |
| 128 | 4 | 65,536 | 62 | 8.721 | .989 | 3.943 |

The four-draw one-root scenario leaves about 0.78
of the provisional ten days for generating the
prime and root lists, marking actual strikes,
memory traffic and any throughput loss. The sparse
synthetic hits here cannot validate those costs.
The replay used 2.60 CPU seconds, 2.62 wall seconds
and 141,574,144 bytes peak RSS on one low-priority
M4 thread, including imports.

The certificate and short rotation apply at any
larger \(m\), with a fresh residue cost. On the
[pre-sieved quadratic design](quadratic_line_cubes.md)
the parameter has \(m=83{,}388{,}608\) bits,
10,423,576 bytes per start or step. Its built-in
wheel already removes the primes through \(2^{25}\).
Only new sieve layers require residue batches.
The measured 12,303,612-bit batch timing applies
to that width alone. Evaluation of the aggregate
prime indicator and proof remain separate costs.
