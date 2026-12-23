# Paired columns for the twelve parity tables

The [replay](proth_eta_columns.py) evaluates the remaining
[histogram sums](proth_eta_histogram.md) exactly on small inputs.
One inverse on roughly half as many bits as the candidate covers
two columns of about 20,066 possible smaller divisors each.
The prize calculation would still require \(2^{166096401}\)
such inversions in the unbatched algorithm.

## The lifted inverse is affine

Write \(m=332192807,\ W=2^m=2Q^2,\ Q=2^{166096403}\) and
\(D=2Q,\ T=2^{26},\ L=3T\). The same formulas work for odd toy
exponents with \(L<Q\). The prefix has counted every pair with
smaller operand below \(L\). For the rest, orient by
\[
 L<a<b,\qquad ab=1+Wh,\qquad h<L,\qquad h=2\bmod3.
\]
Equality of the operands is impossible since \(ab=2\bmod3\).
Both are below \(W\), so each odd \(a\) has just one possible
\(b=a^{-1}\bmod W\).

For odd \(1\le x<Q\) set
\[
 z=x^{-1}\bmod Q,\quad k=(xz-1)/Q,\quad
 \beta=Q(k\bmod2)-kz\bmod D,\quad \alpha=Q-z^2\bmod D .
\]
Indeed \(z+Q(k\bmod2)\) inverts \(x\) modulo \(D\). Solving
\(k+x\beta=0\bmod D\) gives \(y=z+Q\beta=x^{-1}\bmod W\).
For \(a=x+Qi\),
\[
 a^{-1}=y-Qiy^2+Q^2 i^2y^3=y+Qi(Q-z^2)\pmod W .
\]
The second equality uses \(y^2=z^2\bmod D\) and
\(i^2 y^3=i\bmod2\). Thus \(b=z+Qj\) with
\(j=(\alpha i+\beta)\bmod D\).
Reflecting \(x\) to \(Q-x\) sends
\[
 (z,k,\alpha,\beta)\longmapsto
 (Q-z,Q-x-z+k,\alpha,\alpha-\beta-1\bmod D).
\]
For the last component use \(i=-1\) and negate the inverse.
Only the \(Q/4\) odd seeds below \(Q/2\) need inversions.

## Counting a column

For \(i\ge1\), smaller-operand orientation and the product bound give
\[
 1\le i\le U=\lfloor\sqrt{2L}\rfloor=20066,\qquad
 i\le j<C=2L .
\]
At \(i=0\) test the two sides of the reflected pair directly.
If the sum of the bit lengths of \(x,\beta\) is at least
\(\operatorname{bitlength}(LD)+2\), then \(x\beta>LD\) and this
case can be skipped. For a surviving index check the exact order
of the pair, then compute
\[
 h=(k+xj+zi+Qij)/D.
\]
This is an integer by construction. If the range and residue tests
pass, toggle label \(t=(h-2)/3\) in the twelve rows. This last
formula uses small multipliers at positive \(i\), even though
\(a,b\) are large.

Let \(s=\max(0,\log_2 D-64),\ Z=D/2^s\), and truncate
\(\alpha,\beta\) to \(u=\lfloor\alpha/2^s\rfloor\) and
\(v=\lfloor\beta/2^s\rfloor\).
The truncated residue \(ui+v\bmod Z\) must belong to
\[
 [-E,K)\bmod Z,\quad E=U\,[s>0],\quad K=\lceil C/2^s\rceil .
\]
The discarded part of \((\alpha i+\beta)/2^s\) is nonnegative
and less than \(i+1\). For an arc shorter than a period the exact
number of flagged indices is
\[
 \sum_{i=1}^U
 \left(\left\lfloor\frac{ui+v+E}{Z}\right\rfloor-
       \left\lfloor\frac{ui+v-K}{Z}\right\rfloor\right).
\]
Two Euclidean floor sums suffice. The modulus decreases by at least
a factor of two every two divisions. At prize size, 64-bit input
words and 128-bit intermediate arithmetic suffice once the leading
bits are available. If the count is positive, scan the \(U\)
word residues in this column and check each flagged index exactly.

## Bounding the extra scans without a randomness assumption

At prize size \(K=1,\ Z=2^{64}\). Every flagged index has
\(\|b/W\|<(U+2)/Z+1/D<1/(2R)\), where \(R=2^{48}\) and
\(\|\,\cdot\,\|\) denotes distance to the nearest integer.
Across all columns, the inputs with \(1\le i\le U\) form the odd
integers in \([Q,(U+1)Q)\). Its length \(X=UQ\) lies in the range of
[reciprocal estimate (1)](proth_eta_reciprocal.md). The argument
there applies to the third odd class \(3\bmod6\) as well, since the
geometric expansion and the leading denominator only use oddness.

The Fejér kernel \(F_R(v)=R^{-1}|\sum_{j=0}^{R-1}e^{2\pi ijv}|^2\)
is at least \(4R/\pi^2\) at each flagged index. Its constant
coefficient is 1, its coefficients are nonnegative and their sum
is \(R\). All nonzero frequencies satisfy the valuation condition
in (1). Applying the bound separately on the three classes gives
at most
\[
 \frac{3\pi^2}{4} X (R^{-1}+2^{-15000})< Q\,2^{-30}
\]
flagged indices. The number of full word scans is at most this
count. Even charging \(U\) positions per scan adds fewer than
\(Q\,2^{-16}\) positions. This estimate concerns the fallback
after the inverse and three half-size products for each seed.

## Comparison and replay

A direct implementation can use \(h=-W^{-1}\bmod a\) for each
\(a\) coprime to 6 with \(L<a\le\sqrt{1+W(L-1)}\). As \(h<L<a\),
that determines the only possible multiplier. It uses about
\(Q\sqrt{2(L-1)}/3\) inversions, generally at roughly the same bit
width as the column inversions. The inversion-count ratio is about
26,755. Batch inversion can also trade inversions for products
in the common-modulus algorithm. The column count alone rules out
this approach for an affordable prize search.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_columns.py
~~~

The complete graphs at \(m=13,17,21,25,27,29\) span 984 labels
and 1,783 large pairs. Both the exact screen and an 8-bit version
agreed pair by pair with direct inversion and FLINT factorization.
The twelve local weight sums matched the label rows, and XOR with
the small pairs matched the complete factorization parity tables.
The replay also checks 2,000 cyclic arcs. At \(m=259\) it plants
\(v=70\cdot2^{65}\) and
\((2v^2-2v+1)(2v^2+2v+1)=1+4v^4\), recovering the reflected
index \(i=19599\) at label \(64026666\) with the full 26 label bits.

Median CPU times from three low-priority Python 3.12 trials on one
run, including accumulation of the large-pair label rows, were

| Workload | Direct inversions | Seed inversions | Direct seconds | Grouped seconds | Ratio |
|---|---:|---:|---:|---:|---:|
| Complete tail, \(m=29,\ T=512\) | 302,087 | 4,096 | 0.08684 | 0.03889 | 2.23 |
| Two random seeds, \(m=259,\ T=2^{26}\) | 53,509 | 2 | 0.23745 | 0.00003211 | 7,395 |

The second sample had empty columns. Its grouped measurement averaged
500 repetitions per trial. These timings depend on Python arithmetic
and the cost of the fallback scans. They give no measured speedup
for end-to-end prime discovery.
