# Predicting a root bin with repeated scans

A **4,096-qubit** streaming processor needs at least the following
numbers of passes for 1% coverage at 95% precision on prime inputs to
the [root-bin screen](bin_signal.md). All computation between reads is free.

| Order chosen before seeing the square | Same direction every pass | Reverse on every pass |
|---|---:|---:|
| Any fixed permutation of bits | 2,535 | 5,069 |
| Any fixed permutation of aligned 64-bit words | 4,134 | 8,266 |
| Low to high or high to low | 5,070 | 10,138 |

Count all information retained between successive reads, including
classical records, in the 4,096-qubit memory. Allow public randomness,
advice independent of the input, free knowledge of the current step
and free access to the top 71 input bits. A pass visits the remaining
bits once in the chosen order. Skips can be padded with identity steps.
The bounds allow full scans beyond the [query bound](bin_queries.md)
and communication in both directions across the split in contrast to
the [one-message sign problem](hensel_phase.md). Random-access algorithms
or changing the ordering arbitrarily on each pass need separate analysis.

## The rank of a prediction

Use the [same experiment and centering](bin_queries.md#distribution-and-oracle).
Write \(m=332192808,\ p=k2^m-1>2^{332192838}\) prime, \(t\) uniform modulo
\(p\), \(x=At^2+D\bmod p\), \(A\ne0\), \(K=256\) or \(65536\).
Set \(f_j(t)={\bf1}_{B(t)=j}-1/K\) for the centered distance bin.
Select \(b\) of the low bits as a prefix of the chosen order, with
\(H=2^b\) assignments \(h\) at their original bit positions. Rows \(a\)
give the remaining bits, so \(a+h\) ranges exactly over \(0,\ldots,p\).
The signal and the probability of output \(j\) form matrices
\[
 M_j(a,h)=F_j(a+h),\qquad F_j(x)=\sum_{At^2+D=x} f_j(t),\quad F_j(p)=0,
 \qquad P_j(a,h)=\Pr[\text{output }j\mid a+h].
\]
With \(\sigma=\max_j\|M_j\|_{\rm op}/\sqrt{p+1}\) and every \(P_j\)
of rank at most \(R\), the advantage obeys
\[
 \Delta=|\Pr[\text{correct}]-\Pr[\text{answer}]/K|
 \le (1+1/p)\sigma\sqrt{KR}.
\]
Indeed, bound each matrix pairing by operator norm times nuclear norm,
use \(\|P_j\|_*\le\sqrt R\|P_j\|_F\) and
\(\sum_j\|P_j\|_F^2\le p+1\).

At a switch between the prefix and the rest of the stream the density
matrix has \(4^s\) entries for \(s\) qubits. All operations act linearly
on these entries, including measurements with stored outcomes. Expand
over a matrix-entry index at each of \(u\) switches. Each term factors
as one function of each side. Splitting also on the 71 free bits gives
\(R\le2^{71+2su}\) conditional on public coins. Average the resulting
advantage bound over coins. With \(P\) passes, \(u=2P-1\) in the same
direction and \(u=P\) if alternating. Any mix of the two directions
has at most \(2P-1\) switches.

| Order | \(b\) | \(g\) with \(\sigma\le 4\cdot2^{-g}\) |
|---|---:|---:|
| Arbitrary bits | 83,048,128 | 20,762,032 |
| Arbitrary words | 67,708,032 | 33,854,016 |
| Monotone | 83,048,128 | 41,524,064 |

Thus \(su\le g-64\) forces \(\Delta<2^{-18}\). The target requires
\(\Delta>0.0094\). A single clean product of arbitrary complex phases
per word has rank one across a word cut. More generally a chain of
matrix products with bond dimension \(R\) has rank at most \(R\)
at a cut. The same operator bounds apply to \(f(t)=\cos(2\pi t/p)\).
For its matrix \(M\), \(\|M\|_F^2=p-1\) by pairing opposite roots.
The absolute normalized Frobenius overlap of this signal with any
nonzero rank-\(R\) array is at most
\(\sqrt{(p+1)/(p-1)}\,\sigma\sqrt R\).
This concerns the array itself. Arbitrary nonlinear postprocessing
can increase its rank.

## Word cuts by translation

Drop the subscript \(j\). Each diagonal of \(M^*M\) is at most
\(4(p+1)/H\). Off diagonal, fix two distinct settings. Their difference
is a nonzero shift \(\delta\bmod p\). Apply the
[hyperbola expansion](bin_queries.md#estimating-the-effect-of-redrawing-words)
on the input pattern of the first setting.

Fixing a run of bits in positions \(i,\ldots,e-1\) costs one dilated
interval in additive Fourier absolute sum. For \(x=2^e q+r\), \(0\le r<2^e\),
the representative of \(2^{-e}x\bmod p\) is \(q+k2^{m-e}r\).
Dividing by \(k2^{m-e+i}\) and rounding down gives the run value exactly.
Thus \(l\) separate runs cost at most \(2^{29l}\). Take \(l=1\) for the
monotone cut and \(l=b/64\) for arbitrary words. Each bin costs at
most \(2^{31}\) with mean at most \(2/p\) in magnitude.

Use the classical Weil bound here. The nonconstant rational phases in
the expansion have poles only at zero and infinity, of order at most
two. On the twice-punctured projective line the additive character
sum is bounded by \(4\sqrt p\). The pole orders exclude Artin–Schreier
exceptions. Including a dummy correction and the constant term gives
each off diagonal divided by \(p+1\) absolute value at most
\[
 4/(p+1)+4/p^2+2^{29l+62}\,4/\sqrt p\le2^{29l+65}/\sqrt p.
\]
By maximum absolute row sum, \(\sigma^2\le4/H+H\,2^{29l+65}/\sqrt p
\le5/H\) at both word cuts.

## Arbitrary bit cuts by a fourth moment

For a unit vector \(c\) on the columns, first use the periodic extension
of \(F\), changing one entry of \(M\) by at most two. Complete the row
sum to the full field after applying Cauchy–Schwarz. For the periodic
matrix \(M'\),
\[
 \|M'c\|_2^4\le\frac{p+1}{H}\sum_{x\bmod p}
 \left|\sum_h c_h F(x+h)\right|^4.
\]
The row indices are distinct modulo \(p\), since each has the selected
bits cleared. In the expansion, shift tuples consisting of two equal
pairs have total absolute weight at most \(3(\sum|c_h|^2)^2=3\).
They cost at most \(48p\).

For any other tuple there is a singleton. Write \(h_i\) for its
\(d\) distinct shifts with multiplicities \(r_i\). The complete
correlation is, up to error at most 64,
\[
 2^{4-d}\sum_{x,t_1,\ldots,t_d:\ At_i^2+D=x+h_i}
 \prod_i f(t_i)^{r_i}.
\]
This uses evenness of \(f\), with exceptions at the at most four
values of \(x\) giving a zero root. Expand the factors on the roots
in additive characters. The zero frequency contributes at most 32
because one factor has mean at most \(2/p\) in magnitude.

For any other frequency use the
[multi-root curve argument](section_rank.md#every-small-row-set-realizes-both-parities).
The distinct linear radicands are independent modulo squares by their
distinct simple zeros. The curve has \(2g_C-2=(d-3)2^{d-1}\) and
\(2^{d-1}\) punctures at infinity. Any nonzero linear combination
of the roots is nonconstant by independent sign changes, with at
most simple poles at infinity. The Weil coefficient, including
\(2^{4-d}\), is at most \(8(d-1)\le24\).
The product of Fourier absolute sums costs at most \(2^{124}\).
Hence each such tuple costs at most \(2^{130}\sqrt p\), and the sum
of absolute weights is at most \(\|c\|_1^4\le H^2\).

Restoring the dummy gives
\[
 \sigma\le(48/H+2^{130}H/\sqrt p)^{1/4}+2/\sqrt{p+1}
 \le4H^{-1/4}.
\]

The [replay](bin_stream.py) checks all contiguous word extractions,
756 Gram entries against hyperbola enumeration, 3,150 fourth-moment
groupings including zero roots, and the integer inequalities for
the pass thresholds. The three control primes are 47, 127 and 191.

    rtk proxy nice -n 19 python3 -B bin_stream.py
