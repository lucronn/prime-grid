# Can one binary reply screen several generalized Fermat candidates?

## Protocol before the finite tests · December 21, 2026

The [one-sided tag](gfn_single_tag.md) used at most 6,563,316
separate replies. Allow a query to return the XOR of any finite
subset of bits on any rows for the cost of one bit. Reuse previous
bits, adapt the tests, and permit any subsequent computation.
Start from 3,271,642 measured 44-bit survivors. Assume independent
prime flags of common probability p from the upper-height
[calibration](gfn_size_conditioning.md), at nominal and .99
density. A prime's tape is zero. A composite has independent
fair bits, also independent across rows. These assumptions
describe hidden binary replies. A function of the labels other
than these replies, or correlations between tapes, can change
the result.

For t replies allow at most k exact verdicts, stopping on the
first success. Match the gross target .504091771761 from the
[short-list cost study](gfn_late_window.md#one-independently-verified-winner).
Independent decimal pilots suggest that even with arbitrary
pooling, a lower bound and a constructive row strategy differ
by just one query at k = 1 and 11. Check both adjacent integers
by directed arithmetic. Use the two earlier paired tariffs and
all proof, retry and replay charges of that study. Evaluate
the cost for a range of total budgets since there is no deadline.

* Prove a lower bound for any adaptive policy including repeated
  and dependent questions. Examine one and multiple positive
  labels. Test the residual linear system on small exact examples
  including repeated pivot rows and recommendations depending on
  past replies. Seek counterexamples to counting eliminated rows
  as independent tosses and to dropping the mixed equations.
* Use no fixed tag threshold. Advance only on a one, then pay
  for the current row and up to k−1 successors. Verify the
  hit event by exhaustive tiny tapes, including early list
  exhaustion, truncation and multiple primes. Compare directed
  binomial tails with an independent implementation. Charge
  the earlier finite mask's collision bound in a separate
  constructive sensitivity.
* Test the value of retaining a very long possible zero run
  versus capping it for robustness to a false rejection at a
  prime. Keep the same gross target under an explicit error
  model. Check tiny cases with exact transition probabilities.
  Treat a reduced call count solely as an oracle comparison.
  A physical saving requires a way to compute these replies.
  No new device run or physical labels.

### Choices for the error sensitivity

At 6,450,000 queries and one full test, compare an unlimited
run with stopping after L zeros, L from 20 to 64. For the
uncapped version use independent false rejections of a true
prime with probability a and fair composite bits. For the
capped version use only a conditional upper bound a and
the finite mask's composite pass bound. Maximize a sufficient
allowance using a union bound for a run on any composite.
Check both densities, compare on exact small paths, and quote
the physical crossover only under the respective error laws.
Also check L = 48 at the proposed minimal sequential budget.

## Adaptive XOR lower bound

Write \(q=1-p\), and let M denote the row count. A binary
linear measurement can use any finite XOR, mixing rows and
overlapping previous measurements. Condition on the policy's
private coins and simulate misses on all full tests. This
keeps every path up to its first actual success. Extend an
early end with ignored independent queries, using fresh
coordinates when needed. On a transcript let U be the span
of its query vectors over the binary field, of dimension at
most t. An adaptive leaf is exactly the affine system given
by its fixed equations. Any solution generates that path.

Use the all-composite law as the reference. For row i let
\(U_i\) be the part of U supported only there. Write
\(d=\sum_i\dim U_i,\ h=\dim U-d\). An excluded row has a
pure equation with right hand side one. If E is the number
of such rows, then
\[
                  \mathbb E_0 E\le \mathbb E_0 d/2 .
\]
Indeed one query adds at most one pure dimension per row.
Whether it does so is determined before seeing the new
response. If it increases rank, the response is a fresh
fair bit. Each new direction on a previously compatible
row thus excludes it with conditional probability one half.
Sum the expectations. The new directions can share the
same bit. After \(x\oplus y=1\), querying x reveals exactly
one excluded row, so treating them as independent at this
step would give the wrong conditional distribution.

For one uniformly planted prime, every compatible leaf
has likelihood ratio \(2^{\dim U_i}\) for placement i,
and every incompatible leaf has ratio zero. This follows
by setting the row to zero and counting the rank loss.
Summing the unselected compatible rows gives success
at most \((k+t/2)/M\).

### More than one positive row

For independent flags the following stronger form holds
at both physical rates:
\[
          \Pr(\text{any chosen prime})\le 1-q^{k+t/2}.
\]
To prove it, plant a random set S of zero rows with inclusion
probability p. At any fixed leaf, compatibility still implies
a likelihood ratio of at least one, since deleting columns
cannot increase rank. Require S to avoid the excluded and
the at most k chosen rows. This costs a factor at least
\(q^{E+k}\). Handle mixed equations as follows.

Split each coordinate space into its pure subspace and
a complement. Project the span onto the complements.
The residual has dimension h and contains no nonzero
pure vector. Indeed subtracting the discarded pure parts
would have put such a vector in the original pure subspace.
If the residual has no nonzero word supported entirely on S,
every original equation supported on S is a sum of pure
equations there, all with zero right sides. This suffices
for compatibility. The no-word event becomes more probable
when some rows are forced out of S. Bound it with the
unconditional iid S. Omitting this event would be invalid
even on the single equation \(x\oplus y=1\).

Take h pivot columns in reduced echelon form, grouped
into m distinct rows. At least \(u=\max(0,2m-h)\) of
those rows contain just one pivot. All pivot rows outside
S suffice. If exactly one pivot row is in S and contains
only one pivot, the only possible nonzero word uses its
one basis vector. Require one other row supporting that
vector to lie outside S. Such a row exists and may itself
be another pivot row. These disjoint alternatives give
probability at least \(q^m(1+up)\). This is at least
\(q^{h/2}\) for \(h\ge 2m\), and otherwise use
\[
 \log(1+up)\ge\frac{up}{1+Mp}\ge-\tfrac12 u\log q .
\]
The last inequality is checked at both physical marginals.
Averaging the resulting \(q^{k+E+h/2}\) over the reference
leaves and applying Jensen proves the bound. The proof
charges one binary output per XOR, even if it used data
from the whole list. A probe with richer output, shared
biases or direct knowledge of a label requires another
analysis.

## A strategy within one query

Start at row one. Ask its next fresh bit and advance on
one. After t calls, verify the current row and up to k−1
successors. End on exhaustion. Couple to a background
stream of fair bits and let B be its total ones in t draws.
Until reaching the first prime the coupled scans coincide.
At a prime the actual scan stays there. Thus exact success is
\[
  1-\mathbb E\,q^{\min(M,k+B)},\qquad B\sim\mathrm{Bin}(t,1/2).
\]
This accounts for multiple primes and a final incomplete
zero run. Extending the list to infinity gives
\(1-q^k(1-p/2)^t\). Subtract at most
\(\exp[-2(M-k+1-t/2)^2/t]\) by Hoeffding in the tested
range. At the four passing budgets this is below
\(\exp(-22000)\).

For a conditional pass probability on composites at most
\(r=(1+\epsilon)/2\), use advances at rate \(1-r\) in
the coupling and the same tail bound. Insert
\([ {s\choose2}\lfloor H/2\rfloor+2s-1]/2^{127}\)
for \(\epsilon\), with \(s=\lfloor H/44\rfloor\),
from the [finite mask](gfn_single_tag.md#a-finite-mask-for-each-trial).
Stopping early on 48 consecutive zeros costs at most
\(Mr^{48}\) by a union bound. Both changes fit the passing
budgets. This step needs the composite bound conditional on
the true labels and prior outcomes. The lower bound on
pooled queries uses the exact independent fair model.

| Density | Full verdicts k | Necessary pooled calls | Sufficient separate calls | Gross lower with 48-zero cap |
| --- | ---: | ---: | ---: | ---: |
| Nominal | 1 | 5,963,963 | 5,963,964 | .504091816713 |
| .99 | 1 | 6,024,205 | 6,024,206 | .504091811843 |
| Nominal | 11 | 5,963,943 | 5,963,944 | .504091816713 |
| .99 | 11 | 6,024,185 | 6,024,186 | .504091811843 |

The one-query gap remains open. For k = 1, updating the
zero-run limit and paying only for reaching the desired
inventory probability reduces the prior 6,563,316-call
cap by 9.132% or 8.214%. The earlier guarantee applied to
a fixed list in arbitrary order. This reduction uses the
iid placement law. It consumes most of the earlier
probability margin above the required gross target.

### Cost at the earlier paired prices

Use the [same short-list charges](gfn_late_window.md#one-independently-verified-winner)
with 10,800 s preparation, 318 intervals per verdict,
eight or 39 retries, terminal checks, one independent
windowed confirmation and .0040042001 loss allowance.
For budget Y in T4-years and quoted fixed charge F, the
available seconds per call, including everything needed
to obtain and use it, are \((31557600Y-F)/t\).

| k | Paired rates | F seconds | Nominal at Y = 1 | .99 at Y = 1 | .99 at Y = 10 |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | Earlier | 5,213,728.437 | 4.417175 | 4.373003 | 51.519200 |
| 1 | Slower | 5,491,039.394 | 4.370677 | 4.326970 | 51.473167 |
| 11 | Earlier | 27,546,571.595 | .672546 | .665821 | 47.812174 |
| 11 | Slower | 30,553,683.767 | .168331 | .166648 | 47.313001 |

The extra ten verdicts save twenty hypothetical calls.
At these verification prices, one verdict leaves much
more budget for computing each reply.

## False rejections and verification

With false prime rejection probability a, one full verdict
and no cap on a zero run, extend the iid list indefinitely.
If the current row is prime with probability x, the next
probability is
\(x[1-a(1-p)]+(1-x)p/2\).
With \(b=p/2+a(1-p)\), after t replies this gives
\[
   x_t=p/(2b)+(p-p/(2b))(1-b)^t.
\]
Finite-list error is at most the same truncation bound
since the conditional advance probability is at most
one half. For a cap L require that the first prime
passes its first L probes. With independent reference
uniforms per probe this costs at most the factor
\((1-a)^L\) applied to the conservative coupled success
probability after subtracting \(Mr^L\). Only conditional
error bounds given all labels and the complete history
are needed for this sufficient test.

| Density | Uncapped critical a at 6,450,000 calls | Best L in tested bound | Sufficient a, rounded down |
| --- | ---: | ---: | ---: |
| Nominal | 1.9078534–1.9078535 × 10⁻⁸ | 31 | .00162263 |
| .99 | 1.6617394–1.6617395 × 10⁻⁸ | 32 | .00140645 |

The uncapped rule can ask millions of questions of a
prime. One false rejection then loses that row. The
[noisy stopping experiment](gfn_noisy_stop.md) tests how
much more error can be absorbed by accumulating evidence.

The [offline replay](gfn_pooled_bits.py) optimized 51,612
binary splits over 16,488 leaf instances including 15,416
with mixed residuals. The unrestricted strategy tied
the optimum on the three panels with enough fresh bits.
With only one bit per row the restricted four-row panel
misses more often. There were 32,766 exact serial paths
and 72 finite noisy trees. Independent Decimal and matrix
replays confirmed the four call thresholds and the error
limits. Local M4 use .79 CPU / .91 wall seconds, peak
75,268,096 bytes. The independent threshold and noise
checks used under .5 CPU seconds. No GPU or cloud use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_pooled_bits.py
~~~
