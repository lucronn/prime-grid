# Sampling four marks with binary measurements

Start with any fixed Boolean vector of length \(N=2^{26}\).
The [projected cubic screen](prime_norm_window_sampler_project.md)
gives a conditional floor of .50222376 with four uniform draws.
Two selectors can use fewer than four draws when their measurements
recover fewer marks. Their ideal outputs are uniform without
replacement conditional on the number returned. The bounds below
also charge the actual implementations' errors.

| Selector | Binary replies at most | Extra random bytes | Net floor |
| --- | ---: | ---: | ---: |
| Adaptive parity in a shuffled order | 100 | 536,870,904 | .50021612 |
| Fixed assignment to 23 measured buckets | 920 in 23 words | 1,600 | .50010754 |

Both use independent selection randomness after the mark vector
is fixed. Every reply is linear over the binary field in the mark
bits, so the projection's degree bound of 26 for parity still
applies with eligibility fixed. The [earlier binary
selector](prime_norm_window_sampler_loworder.md) uses up to 117
or 152 calls to find one mark per row across separate rows.
Here all four attempts share the same vector.

## The probability budget

Write \(a,f\) for the numbers of prime and composite marks,
\(j=a+f\). For a fixed output count \(r\le\min(j,4)\), a uniform
sample succeeds with probability
\[
                 w_r=1-\binom fr/\binom jr .
\]
For each scheme compute the ideal output-count probabilities
\(p_r(j)\). The [cubic certificate](prime_norm_window_sampler_cubicgate.md)
minorizes the four-draw success probability by \(C(a)+fD(a)\).
The new certificate subtracts a single worst-case deficit
\[
    \max_{a,f}\left\{C(a)+fD(a)-\sum_r p_r(j)w_r+e(j)\right\}
\]
over pairs with positive minorant. Here \(e\) bounds deviations
from the ideal law. A nonpositive minorant remains valid at every
other pair by nonnegativity of success. The established negative
tails and the finite check give exactly 3,387 positive pairs,
all with \(j\le199\). Thus the scheme can charge the entire loss
of a rare failed extraction, even for clustered composite marks.
No distribution on their locations is assumed.

## Adaptive prefixes after shuffling

Uniformly permute the addresses and split them into 32 consecutive
buckets of size \(2^{21}\). Among the first 16, take up to four
odd buckets in order. If fewer than three are odd, inspect the
remaining buckets until there are three or the list ends. Within
each taken bucket descend to one mark by 21 left-half parity
queries, retaining the unique odd child each time. All queries
can be cumulative prefixes in the **shuffled** order because
endpoint parities are known. In the original order these are
scattered masks. The two possible costs are bounded by
\(16+4\cdot21=100\) and \(32+3\cdot21=95\).

Given all occupied virtual ranks, their assignment to marked
addresses is a uniform bijection. The procedure consults only
the occupied ranks, proving uniformity of the recovered sample
given its size. For the count calculation replace the \(j\)
distinct ranks by independent ranks, paying at most
\(\binom j2/N\) for a collision. Track the numbers \(x,y\) of
odd buckets in the first and second halves. One independent
rank decrements \(x\), increments \(x\), decrements \(y\), or
increments \(y\) with respective weights \(x,16-x,y,16-y\)
out of 32. Output four if \(x\ge4\), otherwise
\(\min(x+y,3)\).

Use Fisher–Yates with a fresh 64-bit word reduced modulo each
range size \(k=N,\ldots,2\). Reducing a uniform word of range
\(M\) modulo \(k\) has total variation at most \(k/(4M)\):
the exact distance is \(r(k-r)/(kM)\), with \(r=M\bmod k\).
The complete debit is bounded by
\[
 e(j)=\binom j2/N+N(N+1)/(8\cdot2^{64}).
\]
The maximum deficit is below .002007631 at \(a=8,f=36\).

## A fixed collection of 23 words

Draw 200 independent coefficients modulo \(P=2^{31}-1\) from
64-bit words. Let \(h(i)\) be their degree-at-most-199 polynomial
evaluated modulo \(P\) at address \(i\). With ideal coefficients,
values at up to 200 distinct addresses are independent uniform
by polynomial interpolation. Put
\[
 b(i)=h(i)\bmod48,\qquad t(i)=\lfloor h(i)/48\rfloor\bmod8192 .
\]
Measure buckets \(0\) through 22. In each request the XOR of
the 40-bit words \((1,i,t(i))\) over marked members. Every bit
is a predetermined binary mask. Accept an odd bucket when its
decoded address has the right bucket and tag. Take the first four
accepted addresses in bucket order, or all if fewer. The masks
need just one assignment per address across the full collection.

In the ideal comparison count only buckets with exactly one
mark, with uniform independent assignments into 48 buckets.
Conditional on the number taken this is again uniform by
exchangeability. With \(x\) empty and \(y\) singleton buckets
among the 23 measured, one mark moves the state to
\((x-1,y+1),(x,y-1),(x,y)\) with respective weights
\(x,y,48-x-y\) out of 48. Start at \((23,0)\) and take
\(\min(y,4)\).

Condition on all marked bucket assignments. For an odd bucket
with at least three marks, its decoded address is determined
independently of the tags. If it coincides with a bucket member,
that member's tag cancels, leaving at least two independent tags
in the check. If it belongs to another marked bucket, the bucket
check fails. At an unmarked address, the 200th independent value
covers the extra evaluation even for \(j=199\). In every case,
conditioning on all but one remaining tag bounds acceptance by
\(q=1/8192+1/\lfloor P/48\rfloor\) since each conditional
quotient is uniform on a consecutive range of length at least
\(\lfloor P/48\rfloor\).

Couple the bucket draws to exact uniform draws, keeping the
original conditional tag laws. With \(p=1/48\) the mean number
of odd nonsingleton measured buckets is
\(23[(1-(1-2p)^j)/2-jp(1-p)^{j-1}]\).
The union bound and the two modulo reductions give
\[
 e(j)=23q\left(\frac{1-(1-2p)^j}{2}-jp(1-p)^{j-1}\right)
       +\frac{48j}{4P}+\frac{200P}{4\cdot2^{64}}.
\]
The maximum deficit is below .002116211 at \(a=14,f=46\).

An independent wildcard control includes each address with
probability \(1/48\) separately in each query and perfectly
recognizes singletons. With 13 prime marks and zero composite
marks, one query succeeds with probability
\(13(47/48)^{12}/48\). Even 25 independent queries miss the
pointwise certificate by .00272520, exceeding the available
.00222376. This comparison fixes the inclusion rate and the
singleton rule.

## Timing and limits

The [replay](prime_norm_window_sampler_pool.py) uses exact
rational arithmetic for both certificates. It checked all
128 odd subsets of eight positions, 6,656 tiny tag trials
and 132 synthetic sets with up to 199 marks in the full address
range. The fixed decoder returned 304 addresses with zero false
outputs in that run. The maximum adaptive count was 100.
The sparse-set checks took .182152 CPU seconds. The full replay
took .95 CPU seconds and .99 seconds elapsed with 96,108,544 bytes
peak RSS on one low-priority thread.

Shuffling \(2^{18}\) addresses took .033842 CPU seconds. Assigning
4,096 addresses by the polynomial took .051681 CPU seconds.
Linear scaling suggests 8.7 and 847 CPU seconds respectively
for the address operations alone. The full permutation requires
256 MiB for 32-bit indices, plus random input and any inverse
table. The larger shuffle tape also needs additional input time.
Reserving 2,000 seconds of a 3,070,000-second budget for setup and
selection leaves 30,680 seconds per adaptive parity or 133,391
whole seconds per fixed word, including the work of acquiring
its masked response. These are cost ceilings. The timings cover
only synthetic marks and address handling. Computing the projected
screen within the budget remains open.
