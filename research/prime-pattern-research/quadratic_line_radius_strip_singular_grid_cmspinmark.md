# An addressed pure coordinate of an even palindrome

## Protocol · 2026-12-19

The [odd-run projection](quadratic_line_radius_strip_singular_grid_cmspinruns.md)
and the [short direction selector](quadratic_line_radius_strip_singular_grid_cmspinselector.md)
lead to a second form \(N=2u^2+5v^2\). At \(N=2^{2K+3}-z^2\),
predict that the desired positions are exactly the signed \(a\)
coordinates of the **even** palindromes of length \(2K\) in the
[spin formula](quadratic_line_radius_strip_singular_grid_cmspinjoin.md).
Use the same normalization \(z=1\bmod4\). Compare the primitive
and ordinary integer histograms with minus-centered odd palindromes
at every raw signed label for \(K=1,\ldots,8\), then \(9,\ldots,12\).
Test the content and the choice of coefficient.

Seek a way to obtain a full-residue answer with fewer input records
than the [three-piece join](quadratic_line_radius_strip_singular_grid_cmfivecut.md).
The assigned coordinate is projected on the pure quaternion \(U\)
of norm two. Test whether conjugation by this element can change
the terminal boundary of the fold and make the output independent
of a sign, or force a permutation on suffixes at low precision.
Compare the two last-sign choices, the response to one input
sign at every position and cross-differences on disjoint ends.
Check the smallest examples against explicit integer triples,
then price any proposed simplification at the required precision.
Keep experiment sizes small and reject an exact claim at one error.

### After the small projection pilot

The projection had the same integer histogram as the odd trace,
and only the innermost sign failed to toggle the low bit at \(K\ge2\).
At \(K=1,\ldots,4\) the matching traces suggest reversing the
\(K\) signs and flipping the last sign of the reversed half.
Test this exact bijection, both integer contents, and the prediction
that the trailing run of minuses next to the new center has length
\(v_2((t+b)/4)\), capped at \(K\) for the all-minus word.
Price any three-piece lookup after this change of coordinates.
Use all pilot and reserved lengths above, checking a wrong flip
and dropping the reversal as controls.

## Exact reindexing

Take \(K\ge1,\ n=2K+1\) and the normalized even palindrome
\[
       P=(2t+aU+bV)/4,\quad t=a=1,\ b=-1\bmod4
\]
of length \(2K\) with outer-to-inner half \(g_1,\ldots,g_K\).
The [spin bijection](quadratic_line_radius_strip_singular_grid_cmspinjoin.md)
gives the exact equation
\[
             a^2+2t^2+5b^2=2^{2K+3}.
\]
Thus \(a=z\) addresses precisely the signed positions for the
[second form at five](quadratic_line_radius_strip_singular_grid_cmspinselector.md).
For positive \(u,v\) with \(2u^2+5v^2=2^{2K+3}-z^2\),
both coordinates are odd by reduction modulo eight. The unique
allowed signs give \(t=\pm u,\ b=\pm v\).

In fact the odd palindrome of length \(2K+1\) whose half is
\[
                       g_K,\ldots,g_2,-g_1
\]
and whose center is minus has signed trace \(a\) **and** pure
content \(\gcd(t,b)\). Here the negation exchanges the two letters.
To see this, \(-UP\) has trace \(a\) and pure part
\(-tU/2-bUV/4\). Rotate the left factor \(-Ug_1\)
to the right of the other factors, dividing by the same pair
normalization as in \(P\). The new center block is
\(-g_1 U g_1/d_{g_1}\), where \(d_e=1,\ d_f=5\).
For the two letters its triples are respectively
\((-3,1,3)\) and \((5,-3,-1)\), exactly the two length-three
odd palindromes with swapped outer letters. Here and in this
argument an overall sign is fixed by the final signed trace.

More explicitly if \(P=g_1 B B^*g_1\) up to its scalar
normalization, moving \(-Ug_1 B\) through the product gives
\(B^*g_1(-U)g_1 B\). This is conjugation by an element
of norm supported on two and five, so at each odd prime
other than five it preserves divisibility of the pure
coefficients in the basis \(U,V,UV\), in both directions.
The products and change of basis use only denominators
supported on two and five. The pure coordinates have odd
gcd on the normalized odd palindrome, and \(t,b\) are odd.
Five cannot divide either content since \(2^{2K+3}\) is
a nonsquare there. This proves the full integer content
claim without factoring any candidate.

### Center run and the exact power of two

Put
\[
             y=(t+b)/4,\qquad h=5b-2t .
\]
Then \(h=1\bmod4\) and \(h^2+160y^2=7N\) with \(N=2^{2K+3}-a^2\).
Let \(j\) be the number of consecutive minus signs next to
the center on one side of the odd palindrome. If \(y\ne0\),
then \(j=v_2(y)\) and the full central run has length
\(s=2j+1\). If \(y=0\) then \(j=K\).

Indeed for a wrapped even spin, before sign normalization,
\[
   t'+b'=\begin{cases}2(b-t)&e,\\-a+3b&f,\end{cases}
   \qquad a'-3b'=\begin{cases}2(a-3b)&e,\\4(t-b)&f.\end{cases}
\]
The empty inner state \((2,0,0)\) and every normalized
nonempty inner state both have \(v_2(t-b)=1\). Thus an
outer \(e\) gives \(j=0\), while outer \(f\) contributes
one plus the number of immediately following \(e\)'s, with
the all-minus exception when the rest is entirely \(e\).
This is exactly the count from the transformed half.
Across the full signed tree the number of nonexceptional
words at each \(j<K\) is \(2^{K-1-j}\).

## Consequences for address arithmetic

Reversal with a single flip is a bijection on the half words.
There is a second flip in passing from the odd palindrome to
the [signed tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md).
Write the integer spin output as \((x,2u+v,2u-v)\).
For the [wrap matrices](quadratic_line_radius_strip_singular_grid_cmspinmove.md)
one obtains by multiplication
\[
 J=W_e W_f^{-1}=W_f W_e^{-1}
    =\tfrac14\begin{pmatrix}-2&-1&5\\-2&-3&-5\\2&-1&1\end{pmatrix},
       \qquad J^2=1 .
\]
The tree step with sign \(d\) is \(W_{-d}J\) in spin
coordinates, since its rows in \((x,u,v)\) coordinates are
\((1,-6d,2d),(0,0,d),(-1,-2d,2d)\). The all-minus center
starts at \(x=1,u=v=-1\), negated by \(J\).
Using \(JW_{-d}=W_d\) between consecutive factors, the tree
path \(d_1,\ldots,d_K\) gives the normalized odd palindrome
with outer-to-inner half \((-d_K,d_{K-1},\ldots,d_1)\).
Hence from the **even** input flip the first and last signs
in place, twice on the same sign at \(K=1\).
Consequently the response in the even coordinate to changing
one sign toggles bit two except at the innermost position,
which maps to the exceptional final tree step. The
[four-output determinant](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
retains order \(3+b_0+t_0+u_0\) with shared middle length
\(b_0\) and adjacent common runs \(t_0,u_0\).
These fixed flips preserve agreement lengths and only relabel inputs.

Thus the [explicit lookup obstruction](quadratic_line_radius_strip_singular_grid_cmfivejoin.md)
passes through to this representation, over \(2^{110993762}\)
appearances or checks at lag 22 for the same separable tests
on the complete tree. This statement concerns the address
calculation before filtering for content or cutting the long
tail. It makes no lower-bound claim for arithmetic that uses
other invariants to avoid those comparisons.

## Verification

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinmark.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinmark.py)
compared 8,190 word pairs and 11,583 raw traces through
\(K=12\), including direct enumeration of positive \(u,v\).
All contents and projections agreed, as did the run orders
on 8,178 nonconstant words and all twelve exceptional axes.
Omitting the flip changed all 8,190 labels, dropping reversal
changed 7,938, and using \(\gcd(a,b)\) changed 2,743 contents.
There were 90,114 single-sign comparisons and 16,388 minors
with a gap of two signs. Within the separate heights, 2,285
low-address bins had collisions. A permutation of signed
residues fails already at one sign.

Two initial pilots used .03 M4 CPU seconds each. The full
replay took 1.02 CPU seconds. A .03-second orientation check
caught an initial assumption that the raw wrap was the tree
step. At the second minus wrap the odd trace is \(-11\)
while two positive tree steps give 9. The added two-flip
check passed all 8,190 states in .05 seconds. Total
**1.16 M4 CPU seconds**, 1.26 summed wall, peak RSS
23,101,440 bytes. No large powers,
GPU, cloud or training.
