# Selecting six labels from anchor popcounts and cyclic correlations

## Population and bounds · 2026-12-19

Fix all shifts in the [dyadic cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
independently of its uniform anchor \(a\). Each of the \(2^{24}\)
labels is \(N_e=A_e+ma\), with the same step \(m\).
The prime divisors of \(m\) are exactly the primes through
1129, and \(m/\varphi(m)<12.59690\). The labels exceed
\(2^{332192807}\).
The anchor has \(n=166096853=2L+1\) independent fair bits
\(b_i\), written from the least significant end. Thus \(L=83048426\).

Give the selector **every** sum
\(W_i=b_{2i}+b_{2i+1}\), \(0\le i<L\), and the final bit.
This includes the whole Hamming weight and all aligned block
popcounts simultaneously. Allow arbitrary processing of the
transcript, fixed training data independent of the fresh anchor,
the full grid and independent random coins. The following are
unconditional upper bounds on the chance that **any of six**
selected labels is prime, with one uniform anchor draw.

| Information in addition to all pair counts | Sieve exponent \(z\) | Six-choice probability below |
| --- | ---: | ---: |
| None, or orientations of up to 80 fixed pairs | 6,900,000 | 0.00159% |
| One fixed cyclic Hamming distance | 138,000 | 0.080% |
| Eight fixed cyclic Hamming distances | 4,700 | 2.33% |
| Four cyclic Hamming distances chosen adaptively | 16,800 | 0.65% |

The first row covers any fixed set of overlapping interval
popcounts, including wrapped intervals, whose cuts separate
at most 80 of the original pairs. The last row permits each
lag to depend on the pair transcript and earlier distances.
Lags can overlap and need no minimum spacing. A rotated
Hamming distance means the distance from the anchor to its
own cyclic rotation, not the weight of a translated label.

Proof attempts returning only success or failure are covered
by taking the list on the all-failure path up to the first
prime. The proof charges no computation to the selector.
The result bounds actual primes, so requiring a successful
proof and eligibility can only decrease the probability.
It gives no estimate for a deliberately constructed rare
anchor or a selector given richer feedback about each label.

## A common prime majorant for every choice

Use the [Ramanujan square](selector_sieve.md) with
\(\mathcal D\) the squarefree \(d\le 2^z\) coprime to \(m\),
including 1. For the Ramanujan sum \(c_d\) over reduced
fractions modulo \(d\), put
\[
 G=\sum_{d\in\mathcal D}\frac1{\varphi(d)},\qquad
 U(N)=\left(\frac1G\sum_{d\in\mathcal D}
                 \frac{\mu(d)c_d(N)}{\varphi(d)}\right)^2 .
\]
Every prime label has \(U=1\). Group the harmonic sum through
\(2^z\) by its part supported on primes through 1129 and by
the radical of the remainder. Extending the geometric sums
gives \(G\ge z\log(2)\,\varphi(m)/m\).

In \(U=\sum_q\gamma_q c_q\) the constant is \(1/G\).
The other terms have squarefree \(q\le2^{2z}\) coprime to
\(m\). At each prime of \(q\) use the left, right or common
nonconstant term in \(c_p^2=(p-1)+(p-2)c_p\). The remaining
common constant product sums to at most \(G\). Hence
\[
 G|\gamma_q|\le\prod_{p\mid q}\frac3{p-1}
       \le\min(q^{-.84},\,2^{16384}q^{-.88}).               \tag{1}
\]
Indeed \(3p/(p-1)<3.003<2^{1.6}\) above the wheel, and
\(p^{.12}\ge2^{1.68}\) for \(p\ge2^{14}\).
Below that cutoff use the first bound and charge less than
one bit per prime for the change of exponent.

For a transcript \(F\) let \(\widehat\nu_F(\alpha)\) denote
the conditional mean of \(\exp(2\pi i\alpha a)\). Define
\[
 D_F=G\sum_{q>1}|\gamma_q|
                    \sum_{h\bmod q}^{*}|\widehat\nu_F(h/q)|.
\]
For **every** slot at the same transcript the conditional
prime probability is at most \((1+D_F)/G\). The shift adds
only a phase and multiplication by \(m\) permutes reduced
numerators. Therefore the six-choice bound is
\[
          \frac{6\cdot12.59690}{z\log2}(1+\mathbb E D_F).     \tag{2}
\]
There is no factor for the number of slots, models or possible
pair transcripts. A uniform conditional bound on every
transcript would fail, since some pair counts fix all bits.

## Pair orientations and frequency windows

Conditionally on all pair counts, the pairs of weight one
have independent uniform orientations. Put
\[
 w(x)=\frac{1+|\cos\pi x|}{2}.
\]
The two orientations differ by \(4^i\) in the anchor, and
the pair is mixed with probability \(1/2\). Consequently
\[
      \mathbb E|\widehat\nu_F(\alpha)|
                 =\prod_{i=0}^{L-1}w(4^i\alpha).            \tag{3}
\]
Revealing \(J\) fixed orientations deletes those factors
and costs at most \(2^J\) because \(w\ge1/2\).

Take the reduced fractions in one band
\(2^{b-1}<q\le 2^b\) of allowed odd denominators. They
are permuted by multiplication by four modulo one. The
first \(b\) base-four digits distinguish them by separation
at least \(4^{-b}\). Every \(b\) consecutive phases
\(4^i\alpha\) contain one with distance at least \(1/5\)
to the nearest integer. Otherwise consecutive distances
multiply by four, which is impossible starting at distance
at least \(2^{-b}\). At such a phase
\(w\le(1+\cos(\pi/5))/2<.905<2^{-1/7}\).

For a nonnegative periodic weight \(v\le1\) and \(T\)
windows of \(b\) pairs each, Hölder and the permutation
property give
\[
 \sum_\alpha \prod_{i<Tb}v(4^i\alpha)
       \le\sum_\alpha\prod_{i<b}v(4^i\alpha)^T .             \tag{4}
\]
Here and below \(\alpha\) ranges over the band. Extra
factors can be discarded. If \(\log v\) is \(\pi\)-Lipschitz,
moving a phase to the left endpoint of its base-four cylinder
costs a factor at most \(\exp(\pi T/3)\) since
\(\sum_{i<b}4^{i-b}<1/3\). Summing over all endpoints by
prepending digits bounds the right side of (4) by
\[
 e^{\pi T/3}\left(\sup_x
              \sum_{j=0}^3 v((x+j)/4)^T\right)^b .          \tag{5}
\]
The Lipschitz bound holds for \(w\) by differentiation on
each half period and also for \(w\) clipped from below.

For \(v=w\), use
\(w(y)=\max(\cos^2(\pi y/2),\sin^2(\pi y/2))\).
Bound the maximum after powering by the sum. For \(T=6,7\)
the eight equally spaced cosine powers give the exact upper
sum \(8\binom{2T}T/4^T\), since all nonconstant harmonics
cancel. This is below \(2^{.86}\) and \(2^{.75}\), respectively.

Take \(z=6900000\). Before exposing the optional orientations,
the following estimates give \(\mathbb E D_F<2^{-140}\).

* Through \(b=2048\) use at most \(2^{4096}\) fractions in
  all and the bound \(2^{-\lfloor L/2048\rfloor/7}\) per
  fraction.
* For \(2049\le b\le10^6\) use seven windows. By (1) and
  (5) the band contributes below \(2^{12-.09b}\).
* For \(10^6<b\le13800000\), six windows fit. The second
  bound of (1) gives less than \(2^{16395-.02b}\) per band.

Even with 80 fixed orientations the expectation is below
\(2^{-60}\). By Markov's inequality, outside mass \(2^{-30}\)
of transcripts the common conditional bound can use
\(D_F\le2^{-30}\). Equation (2) uses the expectation directly.

## Simultaneous overlapping cyclic correlations

Allow \(r\) fixed cyclic lags \(d_1,\ldots,d_r\) on the
length-\(n\) word. The extra statistics can equivalently be
taken as \(C_j=\sum_i b_i b_{i+d_j}\), since the total
weight is known. All bit indices in this section are cyclic.
Color the \(L\) pairs so that within each color their contexts
\[
             2i+\{0,1\}+\{0,\pm d_1,\ldots,\pm d_r\}
\]
are disjoint. The difference set of the second brace has
size at most \(1+2r+2r^2\), by listing zero, single lags,
doubled lags and sums and differences of two distinct lags.
Multiplying by the three differences of the first brace and
using injectivity of \(i\mapsto 2i\bmod n\) bounds the
closed neighborhood by \(Q=3(1+2r+2r^2)\). Greedy coloring
therefore needs at most \(Q\) colors.

For one color first fix **all** exterior bits. Recover the
indicators of the extra \(C_j\)'s by finite Fourier inversion
modulo \(n+1\), paying at most \((n+1)^r<2^{28r}\) in the
sum of absolute conditional coefficients over transcripts.
More explicitly this sum is
\(\sum_{W,C}|\mathbb E[1_{W,C}\exp(2\pi i\alpha a)]|\).
Triangle inequality permits the exterior refinement and
then summing over \(C\) cancels the inversion normalization,
leaving at most \((n+1)^r\) twists. The pair weights \(W\)
themselves are summed using their actual probabilities.

In a fixed twist, exchanging 10 and 01 changes its phase in
cycles by \(Y\), a real linear form in the exterior bits.
Reflection about the central pair exchanges its two positions
and preserves every \(C_j\). Thus the exterior coefficients
at reflected positions are opposite, including when several
lags share positions. Internal edges have unchanged product
and self-loops give the same total. Fixed points of the
reflection have zero coefficient. The exterior bits are fair
before conditioning, so \(\mathbb E\exp(2\pi iY)\) is real
and nonnegative by pairing conjugate factors. Disjoint
contexts give independent such averages. This is the
[local swap argument](digit_sieve.md) with the entire vector
of pair weights retained.

For \(\delta=4^i\alpha\) the orientation average has
modulus \(|\cos\pi(\delta+Y)|\) on a mixed pair. By
Cauchy–Schwarz and the double-angle identity its mean is
at most \(\max(|\cos\pi\delta|,1/\sqrt2)\). Averaging the
pair count gives the weight
\[
              v(\delta)=\max(w(\delta),w(1/4)).
\]
Use the best color for each frequency, bounded above by the
geometric mean over all \(Q\) colors, including empty ones.
For the augmented transcript this proves
\[
 \mathbb E|\widehat\nu_F(\alpha)|
       \le 2^{28r}\prod_{i<L}v(4^i\alpha)^{1/Q}.             \tag{6}
\]
If the lag choices are adaptive, split the transcripts by
their lag lists and majorize each part by the whole sum for
that fixed list. There are at most \(n^r\) lists, so \(2^{56r}\)
replaces \(2^{28r}\). The same analysis holds for decisions
on the all-failure path. In the three correlation rows of
the table the prefactor is at most \(2^{224}\).

## Bounding the correlation error

For \(b\le1700\) apply (4) with \(\lfloor L/b\rfloor\)
windows to \(v^{1/Q}\), giving effective power
\(K=\lfloor L/b\rfloor/Q\). Call a phase bad if its distance
is at least \(1/5\). Every word has at least one bad phase.
In a run of other phases the base-four digits are all zero
or all three since their signed distances multiply by four.
With \(j\) bad positions there are at most
\(2\binom bj8^j\) words by specifying their positions,
their digits and the signs of the intervening runs. Thus
the mass before the prefactor in (6) is bounded by
\[
             2\{(1+8\cdot 2^{-K/7})^b-1\}.
\]
For \(Q\le435,\ b\le1700\) we have
\(8b\,2^{-K/7}<1/2\). The last display is at most
\(32b\,2^{-K/7}\). Including (1) and the prefactor,
the contribution per band is less than
\[
 2^{241-.84 b-L/(7\cdot435 b)}<2^{-61}
\]
by \(2\sqrt{.84L/(7\cdot435)}>302\).

Above 1700 take \(20Q\) windows, giving effective power
20 on \(v\). Among four inverse branches at least two
distances are at least \(1/4\) and at least three are at
least \(1/8\). Hence their powered sum is at most
\[
           1+w(1/8)^{20}+2w(1/4)^{20}<2^{.65}.
\]
This also follows with the rational bounds \(w(1/8)<.962\),
\(w(1/4)<.854\). Equations (1) and (5) give less than
\(2^{256-.19b}\) per band. The respective \(Q=15,435,123\)
for one fixed, eight fixed and four adaptive lags satisfy
\(20Q(2z)\le L\) at the stated exponents. Summing both
ranges gives \(\mathbb E D_F<2^{-49}\). In particular the
exceptional probability for \(D_F>2^{-24}\) is below
\(2^{-25}\). Use (2) and \(\log2>.693\) for the table.

## Boundary and interpretation

Revealing every pair count after **all** rotations is a
different information set. For \(s_i=b_i+b_{i+1}\) on
this odd-length cycle,
\(2b_0=s_0-s_1+s_2-\cdots+s_{n-1}\). Successive subtraction
then recovers every bit. Thus the hidden-orientation argument
cannot extend to all shifted two-bit windows simultaneously.

The proof concerns the uniform anchor and any fixed grid.
It uses neither a prime-density conjecture nor independence
of discoveries. The sieve is a mathematical majorant and
requires no production enumeration. No sampling, training,
proof attempt or timing was performed. The six-choice budget
is an input to this calculation. The direct test price and
the cost of an actual independent prime proof remain separate.
