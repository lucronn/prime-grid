# Exact collision counts in the five-selected tree

## Protocol · 2026-12-19

The [sparse cyclic join](quadratic_line_radius_strip_singular_grid_cmgramsum.md)
separates two endpoints at twice the number of low
position bits. Seek a sharp cost on its survivors,
including memory, by going directly to the equivalent
[tree at five](quadratic_line_radius_strip_singular_grid_cmfivebranch.md).
Test the [earlier three-piece method](quadratic_line_radius_strip_singular_grid_middle.md)
for this different tree. Predict order \(3+b+t+u\)
for the determinant on two prefixes and two suffixes
around a common middle of length \(b\), with \(t,u\)
common boundary signs. The last sign is exceptional
in the singleton calculation. Predict, for either
end of length \(l\ge2\), a total collision mass
\(2^{l+b}+2^{2l-1}-2^l\) over the middles, with a
possible separate rule for \(l=1\).

Compare on all small four-end minors with positive
outer lengths and total length through seven, then
on selected splits of length nine. Check both ordered
collision sums for \(1\le l\le7,\ 0\le b\le6\)
and add unbalanced and longer examples. Test every
signed residue for the joined populations on balanced
lengths six, nine, twelve, then fifteen, at the low
cut and a higher precision. Compare directly to the
signed tree and, where small enough, cone traces.
Include a split with the real offset of the group
precision represented by a shorter toy lag. Check
failure from using one more bit, giving the last sign
the usual parity, or forgetting the ordered collisions.
Reject any proposed formula on the first disagreement.
Price each query, the sum of squared bucket sizes,
the storage needed while streaming and the number
of distinct records after coalescing. No production
powers, GPU, cloud, training or prime labels.

## A signed minor at five

Use the [signed tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md)
with seed \((-1,-1,1)\), output the last coordinate
\(x=1\bmod4\) and transition
\[
 (u',v',x')=(ev,\ 2e(v-u)-x,\ x+2e(v-3u)).
\]
For a prefix \(P\), middle \(M\) of length \(b\),
and suffix \(S\) let \(w(P,M,S)\) be this signed
output. Take two distinct prefixes of equal positive
length and two distinct suffixes of equal positive
length. If \(t\) counts matching final prefix signs
and \(a\) counts matching initial suffix signs, then
\[
 \boxed{\quad v_2\det(w(P_i,M,S_j))_{i,j=1,2}
                        =3+b+t+a .\quad}                     \tag{1}
\]

Move the \(t+a\) shared signs into the middle.
After the two different final signs of the remaining
prefixes the ratios \(r=u/x,\ s=v/x\) have
\(v_2(r_1-r_2)=1,\ v_2(s_1-s_2)\ge3\).
In fact \(r\bmod4\) determines the latest sign.
At positive height the [norm equation](quadratic_line_radius_strip_singular_grid_cmcycle.md)
modulo sixteen gives \(s=3\bmod8\), since \(r\)
is odd and \(s=-1\bmod4\). With a common next
letter and \(F_i=1+2e(s_i-3r_i)\),
\[
 r'_i=e s_i/F_i,\qquad
 s'_i=(2e(s_i-r_i)-1)/F_i .
\]
If \(v_2(r_1-r_2)=j,\ v_2(s_1-s_2)\ge j+2\),
then \(F_1-F_2\) has valuation \(j+1\) and
the new \(r\) difference has valuation \(j+1\).
Also
\[
 s'_1-s'_2=\frac{2e}{F_1}\big((1-s'_2)(s_1-s_2)
                       +(3s'_2-1)(r_1-r_2)\big)
\]
has valuation at least \(j+3\). Thus the gap at
the end of the enlarged middle has \(j=1+b+t+a\).

Work backwards from the terminal row \((0,0,1)\).
Normalize its pullback to \((c,d,1)\), discarding
only an odd scalar at each step. Prepending \(e\)
replaces it by
\[
       c'=-6e-8ed/(1-d),\qquad d'=e(c+2d+2)/(1-d).
\]
Both entries are even, \(c'=2\bmod4\), and \(d'\)
is two modulo four for a single sign and zero
modulo four at later steps. Two suffixes with
different first signs consequently satisfy
\(v_2(c_1-c_2)=2,\ v_2(d_1-d_2)\ge2\).
The normalized matrix entries are
\(1+c_jr_i+d_js_i\). Its determinant contains
the product of the two differences in \(c,r\)
at order \(j+2\) with \(j\) the input gap above.
The \(d,s\) product comes at least two digits
later. The mixed term
\((c_1d_2-c_2d_1)(r_1s_2-r_2s_1)\) has order at
least \(j+3\) because the first factor is divisible
by eight. This proves (1). One must first absorb
the matching initial suffix signs, since the two
row differences need not improve separately under
a common prepend.

## Cost at a prescribed address

Let \(L=2^{b+3}\). For each middle fix any two
reference ends \(P_0,S_0\). Abbreviate the outputs
to \(w_{ij}\) with reference denoted by zero.
Then (1) gives
\[
             w_{ij}=w_{i0}w_{0j}/w_{00}\pmod L .
\]
At signed target \(w\bmod 2^B,\ B\ge b+3\),
insert the prefixes keyed by \(w_{i0}\bmod L\)
and look up \(w w_{00}/w_{0j}\bmod L\) for each
suffix. Test the full \(B\) bits on the matching
pairs. Every value in this procedure is odd. The
tree already includes the selection at five.

At an end of length \(l\ge2\), summing squares of
bucket multiplicities over **all** middles and
keys gives
\[
            \boxed{S(l,b)=2^{l+b}+2^{2l-1}-2^l.}              \tag{2}
\]
This holds on either end. For \(l=1\) the
prefix still has this value and the suffix gives
\(2^{b+1}+2\). To prove it, remove \(t\) signs
shared next to the middle by distinct ordered
words on the chosen end, leaving heads of length
\(r=l-t\) with different signs at the boundary.
Vary the \(t+b\) intervening signs. The ratio of
the two outputs for fixed heads runs exactly
once over one coset modulo eight at precision
\(2^{3+t+b}\). Indeed if two fillings first differ
after \(j\) matching signs starting at the heads,
their ratios differ at valuation exactly \(3+j\)
by (1), after division by odd units. Read in
reverse for the suffix calculation. The opposite
reference is fixed and nonempty. Thus equality of
the two keys occurs for \(2^t\) fillings if the
heads agree modulo eight and for zero otherwise.

It remains to count ordered heads whose output
agrees modulo eight. By the [singleton rule](quadratic_line_radius_strip_singular_grid_cmfivebranch.md)
each sign except the very last toggles the signed
output by four modulo eight. Equivalently,
\(u'\bmod4\) records the current sign and the
increment in \(x\bmod8\) from the next transition
depends only on that previous sign. For the prefix,
\(r=1\) gives zero and \(r\ge2\) gives \(2^{2r-2}\)
ordered compatible pairs. For the suffix, \(r=1\)
gives two pairs, \(r=2\) gives zero and \(r\ge3\)
gives \(2^{2r-2}\). At \(l\ge2\) the final two
terms exactly compensate after multiplication by
\(2^t\). Adding the diagonal \(2^{l+b}\) and
\(\sum_{t=0}^{l-2}2^{2l-t-2}\) proves (2).
Inversion and multiplication by a fixed target
permute the suffix keys separately at each middle.

The number of joined pairs before final checks for
**any** target is bounded by
\(\sqrt{S(l_1,b)S(l_2,b)}\) by Cauchy–Schwarz.
For storage, generate and sort just the two end lists
for the current middle. At a balanced three-way
split \(l_1=l_2=b\), this uses \(2^{b+1}\) records
at once and \(2^{2b+1}\) generated records in total,
with fewer than \((3/2)2^{2b}\) full pair checks.
Each path, unit inversion and comparison sort costs
at most a polynomial factor in the height per record.

### How much of the low table survives parity?

For a bucket of size \(u\ge0\),
\[
       u\bmod2=2u-u^2+4\lfloor (u-1)^2/4\rfloor.
\]
Thus on either end for \(l\ge2\) the total number
of odd buckets is at least
\(2^{l+b}-2^{2l-1}+2^l\), with equality only when
every bucket has size at most two. In particular
more than half the records still contribute at the
balanced split even if each low key is replaced by
its parity. Keeping only the low parity is generally
insufficient to test a higher address. This bound
prices the separate lists and does not give a lower
bound for their scalar contraction.

## Relation to the cyclic method

At \(K=3b\) with even \(b\), split the two palindromes
in the [sparse convolution](quadratic_line_radius_strip_singular_grid_cmgramsum.md)
at lengths \(K,K+1\). Take \(m=b/2\) low position
bits. That algorithm keeps precisely the pairs
agreeing through \(2m+2\) group exponent bits.
After rotation and the last-letter flip, each pair
corresponds bijectively to a signed length-\(K\)
tree word. Since two normalized signed labels have
sum of valuation one, this same test is agreement
through \(b+3\) signed bits. Thus (2) also bounds
the number of surviving pairs there, regardless
of how the two implementations partition their
records. The signed tree can generate the middle
and both lists directly, avoiding the two complete
half-word tables.

At [lag 22](quadratic_line_radius_strip_singular_grid_cmlength.md),
\(K=166490646=3\cdot55496882\) and the signed
precision is \(K-23\). The low key needs 55,496,885
bits. Streaming takes **\(2^{110993765}\)** generated
records and \(2^{55496883}\) simultaneous records
for this two-list implementation. The full pair
checks are fewer than \(1.5\cdot2^{110993764}\).
Even the low parity count on each side exceeds
\(2^{110993763}\). These improvements to explicit
work and storage still far exceed the one-answer
allowance. At the shorter old three-selected tree
the determinant had a different valuation and
the off-diagonal collision count was half as large.

## Verification

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmfivecut.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmfivecut.py)
matched 32,199 initial and 53,248 further minors.
Using one more bit failed on 29,191. The two
directions matched all 104 collision masses and
the exact parity excess identity. Discarding
off-diagonal pairs failed 97 times. Treating
the final sign like a usual sign failed on all
seven one-sign suffix tests. The parity lower
bound was strict on 66 cases. A second researcher
checked the forward and backward gaps and the
ordered-head argument and supplied the parity
refinement.

| Height | Low slots | Higher slots | Maximum low hits | Bound | Wrong extra bit |
|---:|---:|---:|---:|---:|---:|
| 6 | 8 | 16 | 11 | 20 | 16 |
| 9 | 16 | 32 | 39 | 88 | 128 |
| 12 | 32 | 256 | 147 | 368 | 1024 |
| 15 | 64 | 2048 | 587 | 1504 | 8192 |

These controls visited all 37,440 paths, testing
all signed slots together against a direct tree,
plus an indexed lookup at low address one. The
first two heights matched all 48 independent cone
slots. Cost **.52 M4 CPU seconds**, .54 wall,
peak RSS 27,508,736 bytes. No new primality labels
or production powers. A cheaper route would have
to combine many different middles before generating
their keys.
