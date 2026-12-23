# Can the two halves of a candidate choose a prime together?

For the [6,815,744-position grid](grid_order_new_theta36_axisjump.md)
I let each half of a row start use arbitrary calculations and measured
the information needed between them. With 4,096 exchanged bits per row
even 731 proposals have less than a **4.977%** chance of including a
prime. A second test covers generating a number directly. To approximate
the [one-draw distribution](grid_rough_draw.md) within 0.02 in total
variation, a one-pass generator must carry **more than 47,700,000 bits**
between the halves under the independence condition below.

A single fitted bit raised the success count from 323 to 403 in
1,404 small held-out cases. The best possible one-bit message with
all correct answers available for fitting reached 559.
[Replay](grid_half_selection.py) · [Prior Fourier model](grid_order_new_theta36_axisjoint.md)

## Choosing among rows

Use the 65,536 rows per group with widths 64 and 40. Each row has a
raw start \(A=a+2Rz\), where a is its first possible start,
\(R=2^{22}\), and \(0\le z<M_0,\ M_0>2^{221243896}\).
Acceptance screens \(r+SA\) through 150 million and is common to
every position of the row. Given q and successful generation, all
accepted starts are independent. Split the index at \(h=110621800\),
so \(z=x+2^h y\) with \(0\le x<2^h\).

Fix all other starts, q and random coins. For each slot in this row
the indicator of nomination on the path where all proposals fail must
extend to a matrix on the raw rectangle with entries in \([0,1]\)
and real rank at most \(2^C\). Outside the accepted starts the extension
can be arbitrary subject to those constraints. Only binary success
feedback is assumed. Every first successful proposal lies on this path.

This covers arbitrary interactive protocols between x and y with at
most C communicated bits in the row, even when the schedule is
adaptive. With the other rows fixed, each possible transcript specifies
a rectangle and there are at most \(2^C\) leaves. A last decision by
one side restricts that rectangle on its own side. A fixed-order
stream passing a bounded state between the halves also qualifies,
charging the bits at each crossing. Apply the result before averaging
over coins. Joint operations with unrestricted access to both halves
can escape the limit. The bit counts quantify information flow in the
chosen model and give no general runtime lower bound.

| C | One proposal, below | 14 proposals, below | 731 proposals, below |
|---:|---:|---:|---:|
| 128 | 0.000419% | 0.005861% | 0.30603% |
| 256 | 0.000625% | 0.008747% | 0.45668% |
| 4,096 | 0.006808% | 0.095308% | 4.97641% |
| 32,768 | 0.052981% | 0.74173% | 38.72870% |
| 42,000 | 0.067850% | 0.94990% | 49.59834% |
| 2,190,000 | 3.56161% | 49.86250% | — |
| 27,000,000 | 49.51618% | — | — |

## A majorant with small correlations across the cut

Write \(n=c+mz\) for a fixed slot. In the row problem \(m=2RS\).
In the generator problem below \(m=2q\). Choose integers
\[
 t\ge64,\qquad s=\left\lfloor\frac{h-3584-t-8}{2+4/t}\right\rfloor,
 \qquad T=2^t,\quad Z=2^s .
\]
In each application \(s>t\). Take squarefree d through Z whose prime
divisors exceed T and avoid q, including d = 1. Put
\[
 G=\sum_d\frac1{\varphi(d)},\qquad
 F(n)=\frac1G\sum_d\prod_{p\mid d}\frac{1-p[\,p\mid n\,]}{p-1},
 \qquad W(n)=F(n)^2 .
\]
For prime labels \(W(n)=1\). Grouping the harmonic sum through Z by
the radical remaining after removing primes through T and primes of q
gives \(\log Z\le G(q/\varphi(q))\prod_{p\le T}p/(p-1)\).
The [explicit product bound](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
therefore gives
\[
 G^{-1}\le \frac{e^\gamma t}{s}
 \left(1+\frac{0.2}{(t\log 2)^2}\right)(1+2^{-492}).               \tag{1}
\]

Over a complete period, each local factor in F has mean zero and
second moment \(1/(p-1)\), so W has mean \(1/G\). At a reduced
frequency with denominator \(v>1\) its coefficient has magnitude
at most \(4^{\omega(v)}/(vG)\). Indeed in the expansion over d,e,
primes outside v must occur on both sides or neither. Their common
part contributes at most G. At each \(p\mid v\) the choices of left,
right and both have combined absolute weight at most
\(2/(p-1)+(p-2)/(p-1)^2\le4/p\). Each v is squarefree and at most
\(Z^2\). The affine step m is a unit at all these primes.

For the row problem let B be the even inclusion-exclusion truncation
through order 64 of the acceptance indicator I at primes from 23
through 150 million. For the generator take \(B=1\). In both cases B
is nonnegative, has complete-period mean at most one, and its Fourier
denominators are at most \(2^{1792}\). For the nontrivial case,
\(0\le B-I\le\binom{J}{64}\) where J counts excluded residues hit.
The [wheel products](grid_order_new_theta36_screenyield.py) give
\(\sum 1/p<1.747\) over these primes. The complete-period mean
excess is at most \(1.747^{64}/64!\), and the acceptance mean is below
0.175. Each Fourier coefficient of B is therefore at most one in
magnitude. On the rectangle of complete rows y the mean excess is
below \(2^{-240}\), by adding \(2^{1792+1-221243896}\) for the rounding
of the order-64 terms. The finite acceptance mean is above 0.174
by complete periods of the wheel of fewer than 216,442,000 bits.

Let D be the matrix \(B(W-1/G)\) at \((x,y)\) on a complete
rectangle of area A with both sides at least \(2^h\).
The two spectra have coprime denominators, giving a unique decomposition
of each frequency. Group terms by \(2^k<v\le2^{k+1}\).
The x frequencies have circular separation at least
\(\delta=2^{-2(k+1+1792)}\) by cross multiplication. Multiplying by
\(2^h\) permutes fractions of each odd denominator, so the y
frequencies have the same separation.

For L consecutive integers the matrix of exponentials at separated
frequencies has squared operator norm at most \(4\pi L+\delta^{-1}\).
Integrate the absolute derivative of the squared trigonometric sum
on disjoint arcs of length \(\delta\) and use Parseval as in the
[linear-sum estimate](grid_circle_vaughan.md#mean-square-for-linear-sums).
For each band write the matrix as the x exponentials times a diagonal
matrix of coefficients times the transposed y exponentials.
Using \(\omega(v)\le(k+1)/t\) gives
\[
 \frac{\|D\|_{\rm op}}{\sqrt A}
 \le\frac1G\sum_{k=t}^{2s-1}2^{-k+2(k+1)/t}
       (4\pi+2^{2k+2+3584-h}) < \frac{2^{7-t}}G .                  \tag{2}
\]
For \(a=2^{2/t}\) the two geometric sums after extracting \(2^{-t}\)
are bounded by \(16\pi a/(1-a/2)\) and \(1/(64(2a-1))\).
The second uses \(2s+4s/t+3584-h\le-t-8\).

## Turning the bound into a success ceiling

Dropping the final partial high row from each start costs at most
\(2^{17+h-221243896}/0.174<2^{-110622076}\) in probability across
the grid. Condition on full rectangles. Let f be a nomination
indicator with the stated extension on its own slice. In uniform
raw expectation,
\[
 E[f\,1_{\rm prime}]\le E[fBW]\le
 \frac{E[fI]+2^{-240}+2^{7-t+C/2}}G .
\]
For the last term apply (2) and bound the sum of singular values of
f by \(\sqrt{\operatorname{rank}(f)}\|f\|_F\le2^{C/2}\sqrt A\).
Divide by the row acceptance rate, average over the other rows,
then sum over slots. The leading terms sum to at most \(g/G\)
for g proposals. With \(t=C/2+64\) at the listed even C, all errors
inside the numerator sum to less than \(2^{-30}\). This gives
\((g+2^{-30})/G+2^{-110622076}\) before applying (1).

## Generating the two halves directly

Now use the [one-draw interval](grid_rough_draw.md) and any of the
listed cutoffs \(b\ge93159591\). Its index has \(l=\log_2 M\) bits
with \(l+1<2^{28}\). The target is uniform on the survivors. On a
good q its density relative to uniform indices is at most \(2^{27}\)
because all primes survive. Let a generator's density P be a sum of
at most \(2^C\) **nonnegative** products \(a(x)b(y)\). This covers
outputting one half, retaining C bits, and generating the other half
using just that state and independent fresh randomness. A shared
random tape or rereading the first half can supply extra dependence.

Let \(L=2^{64}\). The region \(P>L\) carries at most \(2^{-37}\)
of the target probability. To bound overlap elsewhere normalize
each nonzero product to \(\max b=1\), so \(a\le M\). Keep the
product intact at \(a\le L\). On each \(2^j<a\le2^{j+1}\) above L
retain just the columns where \(2^j b\le L\). Every point with
\(P\le L\) keeps every term. The resulting density is bounded by P
and is a sum of at most \(2^C(l+1)\) rank-one terms, each at most
\(2L\). The sum of their normalized Frobenius norms is at most
\(\sqrt{2L\,2^C(l+1)}\) by Cauchy–Schwarz since their total mean is
at most one.

Apply (2) with \(B=1,\ t=C/2+80\). Here \(s<b\), so W is one on
the entire target support. The overlap, one minus total variation,
is bounded by
\[
 2^{-37}+\frac{1+2^{7-t}\sqrt{2L\,2^C(l+1)}}G
 <2^{-37}+\frac{1+2^{-26}}G .
\]
This gives distances above 0.999931 at 4,096 bits, 0.504837 at
27 million bits and 0.020868 at 47.7 million bits. A generator
concentrating on a different set of primes needs its own analysis.

## Reduced checks

For the first test put \(q=1048573,\ S=24q,\ r=1+S/2\).
Use \(n_j=r+S(65536+16z+35j)\) at \(0\le j<8\), with
\(z=x+16y,\ 0\le x<16,\ 0\le y<256\). All 32,768 labels differ.
First require coprimality to 35, common to each row.
The sender sees x. The receiver sees y and the message.
For each y and message choose the column with the most surviving
suffixes in the message class, breaking ties by the smaller column.

I optimized the message bit using only screening through 719 at
\(y<128\). The 32,768 partitions exhaust all possibilities up to
swapping message names. The best partition was 0x51e2, using bit
x of the mask. On \(128\le y<256\), 1,404 starts were admissible.
FLINT agreed with order certificates at every label.

| Receiver's table | No message | Parity of x | Fitted bit | All four bits |
|---|---:|---:|---:|---:|
| Cleared through 719 | 323 | 385 | 403 | 588 |
| True prime locations | 436 | 546 | 534 | 1,027 |

Optimizing **both** the message and the receiver using true prime
locations on the evaluation set gives 559 successes at mask 0x34e5.
Always taking the first column gives 218. The true-location trials
measure what the protocol could extract with perfect prior data.
At \(T=7,\ Z=200\), direct squaring and a separate expansion of
45 terms into 982 nonconstant denominator groups agreed on all
4,096 first-column labels to within \(3\cdot10^{-15}\).

For the generator experiment take the 128 by 128 arrangement of
the 16,384 [reduced labels](grid_rough_draw.md), screening through
128. Draw x from its correct marginal, pass \(x\bmod d\), then draw
y from the correct distribution given the residue. This preserves
both marginals. The replay uses the entire exact survivor table
to evaluate the output law.

| d | Total variation | Prime fraction |
|---:|---:|---:|
| 1 | 0.753068 | 12.3045% |
| 3 | 0.624622 | 18.6898% |
| 15 | 0.495584 | 25.1428% |
| 32 | 0.611650 | 19.4224% |
| 64 | 0.424921 | 28.8879% |
| 105 | 0.089494 | 45.6989% |
| 128 | 0 | 49.8495% |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_half_selection.py
~~~
