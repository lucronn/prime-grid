# One binary coefficient per masked query

Use the [common-step walk](prime_norm_window_sampler_rotate.md)
and replace the prefix-count decoder by a randomized selector.
Each query returns a **single parity**. The required masks are
quadratic Boolean functions restricted to affine slices of the
binary slot index. This changes the acquisition problem because
the slices can be scattered throughout the row.

| Rows | Slots each | Binomial order | Parities at most | Extra tape bytes | Whole seconds per parity | Net floor |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 6,700,000 | 8,388,607 | 117 | 2,137 | 63,969 | .50033657 |
| 4 | 4,194,304 | 7,864,320 | 152 | 2,626 | 20,543 | .50944532 |

These conditional floors use the same Dirichlet GRH supply,
fixed-score energy, proof and replay timings and execution
allowances as the walk. The extra tape covers all selection
randomness even if the old rank words stay on the tape.

## A single order

Write \(R=2^{22}\) and let \(A\) be the integer
[fixed dyadic score](prime_norm_window_sampler_tol.md), including
its signs. Choose \(L=1\) in the first plan and \(L=R/8\) in the
second. For a binary mask \(M\) request
\[
  \sum_{i<N} M(i)
     \binom{A(n_i)+R-\lceil L/2\rceil}{2R-L}\pmod 2 .
\]
Over the binary field, \((1+z)^{2R}=1+z^{2R}\), so every integer
exponent, including a negative one, can be reduced modulo \(2R\)
when reading coefficients below that order. The binary digits of
\(2R-L\) consist of ones above the low \(\log_2 L\) bits. Lucas'
rule gives a one exactly when
\[
 A\bmod 2R\in[R-\lfloor L/2\rfloor,\ R+\lceil L/2\rceil).
\]
Every prime is marked. In the second plan each mark has
\(|A|\ge 15R/16\), so increase the conditional mark bound by
\((16/15)^2\). The first plan uses the original mark.

## Random selection without three-bit counts

Use \(d=\lceil\log_2 N\rceil\) index bits, with all unused slots
unmarked. Try up to 16 independent random masks, stopping at the
first odd response. Draw one fair coefficient for each constant,
linear and distinct quadratic monomial in the \(d\) bits. A row
without an odd response receives zero credit.

At any \(J\le7\) distinct marked indices these evaluations are
independent fair bits. Otherwise a nonempty subset of \(s\le7\)
rows of the evaluation matrix would sum to zero. The constant
coordinate forces \(s\) even. Form the matrix with just the
constant and linear columns on this subset. Its columns are
mutually orthogonal over the binary field, including self-pairings,
by the assumed dependence. Thus its rank is at most \(s/2\).
All its rows have first coordinate one, giving at most
\(2^{s/2-1}<s\) distinct rows for \(s=2,4,6\), a contradiction.

For \(1\le J\le7\), the failure probability is \(2^{-16}\).
On success the retained marked subset is uniform over the
\(2^{J-1}\) odd subsets. Keep the successful mask fixed.
Independently give each index \(x\) the key \(Ux\), where
\(U\) is a uniform invertible binary \(d\)-by-\(d\) matrix.
Generate \(d+32\) independent uniform rows and retain the first
\(d\) linearly independent ones. A union bound over nonzero
kernel vectors charges less than \(2^{-32}\) for insufficient
rank. Conditional on success, invariance under right multiplication
by any invertible matrix makes the result uniform.

Bisect by key bits in order. Query the retained mask restricted
to the current key prefix and next bit zero. Choose that child
on an odd reply and its sibling otherwise. Exactly one child is
odd at each step. After \(d\) queries invert the key to recover
a marked index. Only the first odd-mask search uses retries.

A singleton always wins. In any retained triple the three
possible nonzero differences are distinct. At the first differing
key bit the isolated index wins. Relative to any one index, the
other two differences form a linearly independent ordered pair.
Under \(U\) this pair is uniform over all such pairs. Changing
the reference index or swapping the others preserves that law,
and a common translation of keys preserves which index is isolated.
Thus each wins with probability \(1/3\).

For any given target mark give zero credit to every retained
subset of size at least five. The selection probability conditional
on passing both randomization steps is still at least
\[
       g(J)=\frac{1+\binom{J-1}{2}/3}{2^{J-1}}.
\]
For \(J=1,\ldots,7\) these bounds are
\(1,1/2,1/3,1/4,3/16,13/96,3/32\).
They dominate the walk's convex minorant \(I(J)\) for \(B=8\),
equal to \(1/J\) through four and \((8-J)/16\) through eight.
Give zero credit at \(J\ge8\). This proves the same conditional
selection bound with the adjusted energy, subtracting
\(D(2^{-16}+2^{-32})\) globally for the two failures on
eligible nonempty rows. No mark-count overflow estimate or
assumption of independent prime indicators is needed.

## Acquisition cost

Allow up to \(D(16+d)\) queries. For a nonempty eligible row
the mean number of mask attempts is below two. Empty rows can
use all 16. The screening allowances cover every operation
including acquisition, setup of each mask, and the final index
calculation. Computing a masked coefficient directly remains
open. A dense binary coefficient vector through the requested
order needs 1,048,576 or 983,041 bytes per included slot.
For all slots in one row the corresponding full-width passes
would move 7,025,459,200,000 or 4,123,172,798,464 bytes. Supplied
score words would permit a simple bit test, but their acquisition
would already supply all the marks. These reductions establish
the query interface and its probability budget only.

The [replay](prime_norm_window_sampler_loworder.py) checks
3,008 signed binomial cases, exhausts 128 quadratic masks and
168 invertible orders on the three-bit cube, and verifies 21,504
odd-subset descents and all 254 nonempty marked sets through size
seven. It evaluates both probability bounds with 192-bit Arb
intervals.
