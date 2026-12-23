# Predicting the bin of a centered modular square root

Draw \(t\) uniformly modulo \(n\). The predictor sees just \(n\) and
\(z=t^2\bmod n\), with the bin count \(K\) fixed in advance. Its
target is
\[
 B(t)=\left\lfloor 2K\,\|t/n\|\right\rfloor,\qquad
 \|u\|=\min_{j\in\mathbb Z}|u-j|.
\]
The \(K\) bins are numbered from 0. Score \(+1\) for a correct answer,
\(-1\) for an error and 0 for abstention. Write \(S\) for the mean
score, so \(S=2\Pr(\text{correct})-\Pr(\text{answered})\) with
both probabilities taken over all draws.

For every composite in the [extended sieve](paired_band.md), even an
unlimited answer table has **\(S<1/K+2^{-43}\)** at \(K=256\)
and \(65536\). A prime has a unique centered distance for each square
and a perfect table. The full modular-root calculation scored perfectly
on four new prime controls. Two inexpensive guesses produced negative
mean scores on each bin count.

| Upper bound on primes with fixed bits erased from the square | 256 bins | 65,536 bins |
|---|---:|---:|
| Accuracy, two erased, answer required | 47.1680% | 46.8762% |
| Mean score, one erased, abstention allowed | 0.501954 | 0.500008 |
| Two erased | 0.127934 | 0.125012 |
| Three erased | 0.008684 | 0.007816 |
| Four erased | 0.000046589 | 0.000030574 |
| Five erased | \(2.021\cdot10^{-9}\) | \(4.692\cdot10^{-10}\) |

The selective score falls below the general composite ceiling at four
erased bits for 256 bins and five erased bits for 65,536 bins. These
limits concern fixed missing positions below \(m=332192808\).
Methods that use the whole square need separate analysis.

## Composite ceiling

The [power exclusion](proof.md) and sieve give a coprime split
\(n=ab\) with \(2^{30}<a<b\). Choose \(h=1\bmod a,-1\bmod b\).
Multiplication by \(h\) preserves the input square. When \(B(t)\)
and \(B(ht)\) disagree, the average score over these two equally
likely roots is at most zero. When they agree it is at most one.
Consequently
\[
 S\le C=\Pr(B(t)=B(ht)).
\]
The argument also covers fresh independent predictor randomness.
For a product of two distinct primes this is attained. All the
roots of each square are \(t,-t,ht,-ht\), with repetitions when a
coordinate vanishes. When the two bins agree, answer that bin.
Otherwise abstain, or choose either bin to score zero in expectation.
If always answering, the composite accuracy bound is \((1+C)/2\).

Here is an explicit estimate for every power of two \(K\ge2\).
Set \(r=a\bmod 2K\). Then
\[
 \left| C-\frac1K-\frac{r(2K-r)-1}{2Ka^2}\right|
 \le \frac{4K}{b}.                                             \tag{1}
\]

Write \(t/n=U+V\bmod1\) and \(ht/n=U-V\bmod1\), with \(U=i/a\)
and \(V=j/b\) independent uniform grid coordinates. This follows
by writing \(t=ib+ja\bmod n\). Replace \(V\) by a continuous uniform
point and fix \(U\). A bin \(S_l\) on the circle consists of two
opposite-sign arcs, each of length \(\Delta=1/(2K)\). For the two
bins to agree at \(l\), the point \(U+V\) must lie in
\(S_l\cap(2U-S_l)\). This is a union of at most four intervals,
so the replacement costs at most \(4K/b\) in probability. Assign
endpoints according to the floor in \(B\). The odd grids avoid
the half-turn.

Let \(s=2U\bmod1\). The continuous probability of agreement is
\[
              (1-2K\|s\|)_+ + \frac{2}{K}\|Ks\|.
\]
Indeed two arcs in a bin whose signs differ give triangles of height
\(\Delta\) centered at zero. There are \(2K\) of these. The two
same-sign choices give two copies of a triangle at each odd multiple
of \(\Delta\), with slopes of magnitude one in each copy. Their sum
is the second term.

Both \(s\) and \(Ks\bmod1\) are uniform on the \(a\)-grid. On this
grid the mean distance to zero is \((a^2-1)/(4a^2)\). For the first
term put \(q=\lfloor a/(2K)\rfloor\) and sum directly to get
\[
 \frac{1+2q}{a}-\frac{2Kq(q+1)}{a^2}
      =\frac1{2K}+\frac{r(2K-r)}{2Ka^2}.
\]
Combining the two means proves (1). Since \(b>\sqrt n>2^{256}\),
the excess over \(1/K\) is bounded by \(K/(2a^2)+4K/b\), below
\(2^{-52}\) or \(2^{-44}\), respectively. A sampler within total
variation \(\delta\) of uniform can add at most \(2\delta\) to \(S\).

## Fixed missing bits on a prime

Let \(p=k2^m-1\) be a prime of the block. One may replace the
input by \(x=A t^2+D\bmod p\) for any fixed \(A\ne0\bmod p,D\)
before erasing \(s\) fixed positions below \(m\). For
\(1\le s\le5\) there are \(M=2^s\) slots per bucket of retained
bits. Begin with a uniform bucket. Up to total error below
\(2^{-1000}\) in the final score, the following experiment gives
the optimal average. Each slot is independently invalid with
probability \(1/2\), or valid with one of the \(K\) bins, each of
probability \(1/(2K)\).

Write \(V\) for the number of valid slots and \(L\) for the largest
number of votes for one bin. A valid nonzero label contributes two
roots with the same bin. Thus when converting a sum over uniform
buckets to a sum over uniform roots the vote counts take a factor
\(2/M\). The optimal accuracy if answering every time is
\((2/M)\mathbb E L\). The largest count is at most the indicator
of a nonempty bucket plus the number of unordered pairs in a common
valid bin. This gives
\[
 \Pr(\text{correct})\le
 \frac{2}{M}(1-2^{-M})+\frac{M-1}{4K}+2^{-1000}.
\]
Taking \(M=4\) gives the first row of the table.

With abstention the largest mean score is
\((2/M)\mathbb E(2L-V)_+\) up to the same error. At most one bin can
have a strict majority. Fix one bin and let each slot contribute
\(+1\) for that bin, \(-1\) for another valid bin and 0 otherwise.
With \(Y\) the sum of those contributions, the optimal mean is
\[
                \frac{2K}{M}\mathbb E(Y)_+.
\]
The [program](bin_signal.py) computes the distribution by multiplying
integer weights for the three steps by \(1,K-1,K\), respectively,
and dividing by \((2K)^M\). It adds \(2^{-1000}\) before rounding up.
The bounds also hold when more positions are missing by granting
the predictor all but the indicated erased bits.

### Accuracy of the independent-slot calculation

Use the [multiquadratic argument](erased_bits.md#why-the-bucket-bins-behave-independently)
with \(M\le32\). The interval \(0,\ldots,p\) has complete buckets.
Discard the at most two containing \(p\) or \(D\bmod p\).
For each pattern of slot validities, above the base label \(x_0\)
use the simultaneous equations
\[
         u_i^2=\eta_i(x_0+\delta_i-D)/A,\qquad \eta_i=\pm1,
\]
where \(\delta_i\) ranges over the erased-bit offsets. Since \(-1\)
is nonsquare, exactly one pattern works for a regular bucket and
there are \(2^M\) choices of roots. Track bins even for the roots
on the invalid slots, then sum them out.

Distinct branch points give a connected degree \(2^M\) cover, with
ramification index two there and at infinity. As in the linked
argument, \(2g-2=2^{M-1}(M-3)\). Nonconstant linear phases in
the coordinates have poles only over infinity, of order at most two.
The Weil and point-count errors on the affine curve are bounded by
\(M2^{M-1}\sqrt p\) per frequency. Independent sign flips exclude
constant nonzero frequency combinations.

Every erased-bit condition has normalized Fourier absolute sum below
\(2^{29}\) by the [dilated interval bound](power_readout.md).
A bin is two intervals and costs at most \(2^{30}\).
There are at most \(2^{17M}\) joint patterns of validities and bins.
After division by the bucket count \((p+1)/M\), even dropping the
further divisor \(2^M\) gives a total frequency error at most
\[
 2^{17M+29s+30M}M^2 2^{M-1}/\sqrt p < 2^{2040}/\sqrt p.
\]
The main term gives independent uniform-residue bins. Replacing them
by uniform labels costs at most \(2MK/p\) in total variation by
rounding the arcs. Each discarded base has at most \(2^M\) points
per pattern before normalization. Including both bases, root-count
weights bounded by two in the ideal experiment, and the factor
\((p+1)/p\) for the actual grid, the final error is below
\(2^{2048}/\sqrt p<2^{-1000}\).

## A local low-bit attempt

Put \(R=2K\), \(x=Rt\bmod n\), \(y=R^2z\bmod n\). Since
\(n\equiv-1\bmod R\),
\[
        r=x\bmod R=\lfloor Rt/n\rfloor,\qquad
        B(t)=\min(r,R-1-r).
\]
Here \(0\le t<n\), and the only exact grid boundary is zero.
On primes, \(y^{(n+1)/4}\bmod n\) is \(x\) or \(-x\), yielding the
same folded answer. The integer rule folds \(\lfloor\sqrt y\rfloor\)
instead. The binary rule abstains unless \(y=1\bmod8\). It uses a
[Newton lift](hensel_phase.md) to find the unique \(u=1\bmod4\)
in \([0,R)\) with \(u^2=y\bmod 2R\), then folds \(u\). The actual
root obeys \(x^2=y+qn\) with an unknown quotient \(q\).

In fact if only the low \(d\le166000000\) bits of \(y\) reach
the predictor on a prime, then
\[
 \left|\Pr(\text{correct})-\Pr(\text{answered})/K\right|
       <2^{-96000}.
\]
For each fixed low word, the admissible \(y\)'s form an arithmetic
progression and hence a dilated interval modulo \(p\), costing at
most \(2^{29}\) in Fourier absolute sum. The guessed bin costs
at most \(2^{30}\). Expand the two indicators at \(y=R^2t^2\)
and at \(t\), respectively. The zero frequencies give the product
of the two uniform-grid densities. All other complete sums normalized
by \(p\) have magnitude at most \(1/\sqrt p\) by the quadratic Gauss
sum or linear cancellation. The bin density differs from \(1/K\)
by at most \(2/p\). The true probability of each word under the
square map differs from its uniform-grid density by at most
\(2^{29}/\sqrt p\) by the same expansion without a bin condition.
Summing over \(2^d\) words, including only the
answered ones, bounds the displayed error by \(2^{d+60}/\sqrt p\).
Independent randomization follows by averaging.

## Exact and sampled checks

Four new prime inputs used \((k,m)=(107,24),(233,24),(143,26),(209,28)\).
Each supplied 4,096 pseudorandom roots, held by the scorer. The
predictor received one square, its modulus and the fixed bin count.
Both bin counts used the same roots. The table gives correct answers
divided by the number answered.

| Method | 256 bins | 65,536 bins |
|---|---:|---:|
| Full modular root | 16,384 / 16,384 | 16,384 / 16,384 |
| Integer root | 76 / 16,384 | 1 / 16,384 |
| Binary lift | 7 / 2,163 | 1 / 2,041 |

The replay enumerated 513,954 roots over 510 composite cases, checking
(1) and computing the best selective score directly from all square
preimages. All 264 semiprime cases attained the collision bound.
A separate exhaustive enumeration of 13,837 weighted patterns
checked the one-bin vote calculation. The initial run took 0.261
seconds on a low-priority CPU thread. [Recorded counts and bounds](bin_signal.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B bin_signal.py
