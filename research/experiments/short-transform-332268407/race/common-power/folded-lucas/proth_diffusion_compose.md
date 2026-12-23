# Summing two unrestricted digits across every band

The shortest formula for the first candidate uses **30** formal
unknowns. In an exact two-digit evaluation at exponent 13 that
formula required scanning 7,019 tail inputs. The 33-term formula
scanned 2,502. The shorter list increases the maximum allowed digit
weight. For this particular evaluator the 33-term formula gives the
smaller table. Both tables still grow too quickly for the prize
exponent. [Replay](proth_diffusion_compose.py)

## Compose the digit operation

Use the [band formula](proth_diffusion_bands.md), the
[prefix classification](proth_diffusion_prefix.md), and the
[two-row masks](proth_diffusion_bandinverse.md). Remove known
terms from each mask and add their parities back at the end.
For controls, the [low-gap bit](proth_diffusion_lowgap.md) is
\(B_{2,1}=1+J_1+K_1\). The auxiliary raw bits in the masks
also need their actual values on controls.

Let \(H\) denote the largest remaining \(d\) and \(M=2^{m-4}\),
with \(m\) odd. Given \(x,A\), compute the function \(f_0(x,A)\)
which accepts when the low residues pass and \((d,e)\) remains in
the mask. A machine reads the \(m-4\) low bits of both words in
parallel, low first. It maintains signed carries for
\(x-4A-\sigma,\ 3x-4A-\sigma\), whether a one has appeared in
\(x\), and position parity. The first one sets \(\sigma\) and
must occur at an even position. Reject simultaneous low ones in
the two carried expressions. At the end require odd length and
at least one set bit in \(x\bmod M\). The two high words and
the carries give the negated indices for the mask test.

For \(j=0,1\), set
\[
 f_{j+1}(c,b)=\bigoplus_{r\subseteq 2(2c+r)+1}
                         f_j(2c+r,4b+r).
\]
For any valid path, \(A\ge x\) and \(4A-x+\sigma\le HM\)
force \(A\le HM/3\). The remaining weights after \(j\) digits
therefore satisfy
\[
              0\le x_j\le A_j\le HM/(3\cdot4^j).
\]
At each level restrict both high words to
\(0,\ldots,\lfloor H/(3\cdot4^j)\rfloor\). Return zero outside
this rectangle. This specifies the finite sum over \(r\) and
preserves all contributing paths. The final sum is
\[
 \bigoplus_{c,b} [z^b]D_c(z)\ f_j(c,b),\qquad
                    0\le c\le b\le HM/(3\cdot4^j).
\]

To implement one composition, maintain carries for \(2c+r\)
and \(4b+r\) and the preceding bit of \(2c+r\), initialized to
one. That bit allows the current digit bit to be one. Feed the
resulting pair of low bits into the preceding machine. Add the
two choices modulo two when both are allowed. At the high end
sum explicitly over the remaining high part of \(r\), using the
saved previous bit and the two resulting high words. This extends
the [large-gap calculation](proth_diffusion_far.md) to all bands
and composes it a second time.

## How much state does the calculation need?

The intermediate states are binary vectors. Generate a basis from
the start vector by closing under the four symbol matrices.
Generate a second basis from all final columns under the transposed
matrices. Keep independent reachable rows evaluated on this suffix
basis. Every omitted row is an exact linear combination on every
suffix, including after any next symbol, since the suffix space is
closed under precomposition.

For the actual input length \(n=332192803\), also compute the rank
of the response matrix whose rows are the first \(\lfloor n/2\rfloor\)
bit pairs and whose columns are the remaining bit pairs and both
high words. For exact length \(k+1\), the row space is the span
of the four images of the exact length \(k\) space. The dual rule
holds for columns. Test equality with the space two steps earlier by
checking dimension and mutual span. Once equal, the recurrence
forces repetition. The ranks are the ranks of the pairings of the
two resulting bases. The cycles were verified by steps 7 and 5
at depth zero, 8 and 7 at depth one, 10 and 9 at depth two.

| Unknowns after removing constants | \(H\) | All-length dimensions at depths 0, 1, 2 | Fixed middle ranks at depths 0, 1, 2 |
|---:|---:|---|---|
| 62, original with low-gap bit | 29 | 28, 114, 410 | 12, 49, 199 |
| 33 | 29 | 25, 108, 409 | 12, 49, 199 |
| 32 | 31 | 26, 110, 409 | 12, 49, 199 |
| 30 | 49 | 26, 112, 419 | 12, 49, 199 |

These ranks apply to the stated functions on unrestricted words,
including inputs absent from the actual tail. They give no lower
bound on solving the prime problem by another method. Two
compositions leave the growth rate at later depths open.

## Tail counts and independent checks

The replay expanded powers of the two square series using sets,
then constructed the four machines. At \(m=9\) it compared every
response on 16,190 tail inputs across all masks and depths against
literal enumeration of the removed digits. The 24 complete parity
checks at \(m=9,11,13\) agreed with direct positive square counts.
Each count below includes inputs with even response in the scan.

| Unknowns | At \(m=13\) after two digits | Odd responses |
|---:|---:|---:|
| 62 | 2,502 | 728 |
| 33 | 2,502 | 680 |
| 32 | 2,996 | 682 |
| 30 | 7,019 | 700 |

At the prize exponent the same explicit scan after two digits
requires at least \(2^{166096401}\) inputs for each mask. Take
\(0\le c<2^{166096401}\) and use the ordinary binary digits
of \(c\) in \(D_c\). These are allowed, and their radix-four
weight is at most \((4^{166096401}-1)/3<29M/48\). This is the
unique maximum weight for each \(c\). Carrying any two units
from position \(i\) to \(i+1\) preserves the binary sum and
strictly increases the radix-four weight, independent of subset
conditions on intermediate steps. Thus this term survives in
each tail polynomial. A method that evaluates only selected
responses or sums the entire tail could avoid this scan.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_compose.py
~~~

The low-priority M4 run used 2.1507 internal CPU seconds,
2.39 elapsed seconds and 47,153,152 bytes peak resident memory.
GPU and Colab use was zero. The first full-size raw bit and its
evaluation cost remain open.
