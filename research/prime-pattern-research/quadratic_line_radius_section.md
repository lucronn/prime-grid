# Moving the twist after a shared section

## Protocol · 2026-12-18

Use [complete batches](quadratic_line_radius.md) of
\(n=8192\) odd slopes and the [32-bit decoder](quadratic_line_radius_code.md).
Test whether the known \(X=2K^2\) and wheel \(L\)
allow moving the twist to a single shared sequence
before any operation involving a giant odd multiplier.
For each exponent \(j>0\) take the ordinary odd bit
at \(A^2-XL^2j\), with the full positive range.
Project onto \(u^2\mid j\) and use the square
selector on the quotient. Verify the exact section
and its winding boundary, using all projected
addresses including nonsquares. Count overlapping
inputs between different admissible multipliers.

* At \(p=65537\mid L\) predict that moving the
  phase in the original index needs an extension
  of degree at least \(p^2\) over the decoder field.
  After dividing out the wheel in the common
  sequence, move it with a power of \(\alpha\)
  whenever \(p\nmid u\). For exceptional \(u\)
  test further shared sections and charge each one.
  Compare dropping the exceptional batch altogether
  against retaining the direct twist.
* Test a proposed shortcut using cyclic tables of
  the common section, replacing \(u^2t^2\) by
  its residue before retrieving coefficients.
  Include the phase, all aliases and every table.
  For decisions depending only on the resulting
  residue information aim to bound actual prime
  selection, even with adaptive choices of periods,
  free preprocessing and access to all batch answers.
  Try allowing a combined period of nine million bits
  **per batch** and one fixed output per transcript.
  Check the cost of a full extension and an explicit
  shared table. Require failures of a short cyclic
  fold on actual coefficients. Distinguish queries
  which also see high digits or a quotient from the
  pure residue model.
* Use every \(k=4,\ldots,9,\ L=1,7\) and odd
  multiplier through 11 for which a positive label
  exists. Reuse the dyadic histogram and compare with
  direct ideal counts on selected points. Try periods
  1, 3, 7, 17, 31, 127, 257 and 65,537. Include
  a toy phase of order seven on the 7-wheel to test
  singular and regular lifts. Exhaust distinct
  interval multipliers at small \(k=18,24,30\)
  and \(n=2,4,8,16\) when at most 32 are available,
  using the first and last 16 otherwise. Test the
  conditional residue classes on adaptive miniature
  transcripts including noncoprime periods, and
  require failures on hiding an extra input bit.
  One low-priority thread, no fresh predictive data,
  target powers or accelerators.

## Exact contraction before the twist

Set \(X=2^{166096417}, A=X-1\), with \(L\) the
[20-bit split wheel](quadratic_line_proth_density.md).
The shared binary coefficients are
\[
 b_j=[q^{A^2-XL^2j}]\Delta(q)^9,\qquad
       1\le j\le H_0=\left\lfloor\frac{X-2}{L^2}\right\rfloor .
\]
Indeed \(A^2=1+X(X-2)\), and for odd \(x,y\)
in the box a point at \(1+Xh\) contributes to
\(j=(X-2-h)/L^2\) exactly when the quotient is
an integer in range. This reverses and sections
the [dyadic high word](quadratic_line_proth_fold.md)
once, independently of the multiplier.

On each draw, write \(H_u=\lfloor H_0/u^2\rfloor\).
The [radius argument](quadratic_line_radius.md)
gives \((2n-1)^2\le H_u<4n^2\). The desired value is
\[
             \sum_{m=1}^{H_u} b_{u^2m}
                  [m\text{ an odd square}]\alpha^m .
\]
All \(n=8192\) required labels occur, with positive
slopes counted just once. Odd squares select the
triangular addresses of the earlier list after
the change \(m=1+8j\).

In fact **entire quotient lists are disjoint**
as subsets of the shared input for distinct
admissible \(u\). Suppose \(u^2m=v^2l\), \(v>u\),
and write \(v/u=a/b\) in lowest terms. Then
\(a^2\mid m\), so \(b<a<2n\). This forces
\(v/u-1\ge1/b>1/(2n)\), while the radius interval
gives \(v/u-1<2^{-r-8.5}\). This includes lists
before removal of nonsquares. It rules out caching
the same coefficient at multiple starts. Algebra
for different coefficients may still be shared.

## The 65,537 obstruction and its removal

Let \(p=65537\), and let \(\alpha\) be the
[order-\(p\) element](quadratic_line_radius_code.md)
of the 32-bit decoder field. The pre-wheel index
\(k'=X-2-h\) equals \((Lu)^2m\). A geometric
weight \(\gamma^{k'}=\alpha^m\) valid for all \(m\)
requires \(\gamma^{(Lu)^2}=\alpha\).
Since \(p\mid L\), \(\gamma\) must have order
divisible by \(p^3\). The order of two modulo \(p\)
is 32 since \(2^{16}=-1\bmod p\), and
\(2^{32}\ne1\bmod p^2\). By the binomial expansion
\(v_p(2^{32d}-1)=1+v_p(d)\).
Thus a field containing such a \(\gamma\) has
degree at least \(32p^2\) over the binary field.
One dense element takes at least **17,180,393,476
bytes**, before workspace.

After the shared section, if \(p\nmid u\) take
\(\gamma=\alpha^{(u^2)^{-1}\bmod p}\) in the
original 32-bit field. Weight the common \(b_j\)
by \(\gamma^j\) before extracting its multiples
of \(u^2\). This now gives exactly \(\alpha^m\).
For \(u=p^e v\) with \(p\nmid v\) use
\(b^{(e)}_j=b_{p^{2e}j}\) and \(v\) in place of
\(u\). This is an exact nested section, including
all exceptional multipliers. One may also keep
the original direct twist on these batches.

For comparison the probability of any \(p^2\mid u\)
in 1,024 draws is below \(2.385\cdot10^{-7}\) by
the step-two interval. Omitting even all batches
with \(p\mid u\) has probability cost at most
\[
 W(1/p+2^{-256})\cdot.00000124<.000158718 .
\]
For each fixed slope the [prime numerator](quadratic_line_triple_sum.md)
applies on that subprogression, since its length
exceeds \(2^{73000000}\) and \(p<2^{25}\).
Without true primes the omitted batch gives a zero
ideal answer, with all composite marks already
charged. This leaves a conditional floor above
.5052386 for that optional omission. The exact
twist keeps the [prior floor](quadratic_line_radius.md)
above .50539735.

## Testing a short cyclic table

For a period \(d\) fold \(b_j\) by XOR on \(j\bmod d\)
and read the result at \(u^2t^2\bmod d\) for all
the slopes, with their original weights. This treats
all representatives of the residue as contributions.
A phase added after reducing the index can also
depend on \(u\bmod p\). Such extra moduli must be
counted in the following calculation.

**Even adaptive tables with nine million bits of
combined period per batch give prime probability
below .000001267 for one selected slot.** Assume
that after any independent coins and common setup,
the selector sees the random multipliers only via
residues. At each step it may pick the next batch
and modulus from the current transcript, requesting
any function of the residue. Grant it the full
residue. Bound the lcm of all requested moduli in
each batch on every path by \(2^{9000000}\).
At each leaf allow any one output batch and slope
fixed by this information.

Conditional on a full transcript, the product of
seed intervals is restricted separately in each
batch to one congruence class. Indeed the next
query is fixed at the current node. Its answer
intersects exactly one coordinate with a class,
so induction and CRT prove the product assertion
including noncoprime moduli. The uniform seed in
the selected batch runs on a progression of step
\(d'\) dividing that lcm. Its length exceeds
\(2^{82292722-9000000-1}>2^{73000000}\).

The single-prime Selberg upper bound through level
\(2^{36000000}\) applies as in the [cofactor study](quadratic_line_square_tail.md).
The only additional omissions above \(B=2^{25}\)
are prime divisors of \(d'\). There are fewer
than \(9000000/25\) of them. Since the original
coefficient \(KLt\) has no such prime, the price
of removing both roots at every new exception
is at most
\[
 \exp\!\left(\frac{2\cdot9000000}{25(B-1)}\right).
\]
Multiplying the old \(1.239318653\cdot10^{-6}\)
ceiling including endpoints by this factor gives
less than \(1.266495\cdot10^{-6}\). For ten fixed
slots per transcript even a union bound stays below
.000012665. This estimate is independent of any
model for prime density. A true quotient operation
on \(j/u^2\) can use information outside these
residues. In particular the phase transfer above
does not replace the divisibility condition.

## Checks and price

Run [the replay](quadratic_line_radius_section.py)
in the [one-thread environment](quadratic_line_supply.md).
The 65 batches on 1,528 labels gave 40 nonzero
weighted answers. All exact transfers agreed.
A toy twist of order seven blocked the original
move on 35 batches and needed a further shared
section on ten of them. The exhaustive miniature
folds read 5,705,112 shared coefficients, used
12,224 requested addresses and checked 850,112
positive quotient slots.

| Period | 1 | 3 | 7 | 17 | 31 | 127 | 257 | 65,537 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Wrong words out of 65 | 46 | 55 | 53 | 54 | 55 | 51 | 49 | 11 |

The disjointness test checked 150,756 cells at
540 multipliers on 21 intervals. Adaptive residue
tests on 9,216 input pairs gave 824 transcript
rectangles. Revealing an extra uncharged high
bit split every one of them. The M4 pass used
.49 CPU seconds, .53 wall seconds and 79,216,640
bytes peak RSS. No target powers or new labels.

Even after the first shared section there are
more than \(2^{164585516}\) positions since
\(L<2^{755450}\). A one-bit scan takes over
\(2^{164585449}\) years at 320 GB/s. The remaining
per-batch allowance is 17,950–20,120 seconds
including setup and extraction after the
[proof and replay budget](quadratic_line_radius.md).
The short twist and disjointness identify which
operation still needs an implicit algorithm.
