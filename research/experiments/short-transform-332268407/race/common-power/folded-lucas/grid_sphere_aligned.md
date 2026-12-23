# One 48-bit coefficient with 197 million common low bits

An arithmetic progression of **8,109,103** integers above the prize
threshold fits one geometric coefficient over a 48-bit field. Given
that coefficient, the chance of selecting a prime on a fresh draw
exceeds **50.00000115%** under Dirichlet GRH. The final proof is
unconditional. The [92-bit cube](grid_sphere_squarecube.md) uses fewer
positions and handles up to four marks. This progression handles two.

I built the full-size progression and ruled out one entire class of
square coordinates. Its address mask has rank one at a split after
197,000,000 bits. Multiplying by either input series restores at least
\(2^{135192835}\) independent rows. Even imposing the full wheel on both
actual square supports leaves more than \(2^{123095460}\) matched pairs
for every draw. Listing these matches cannot meet the one-year target.

The reduced computation agreed with an independent sieve on all
8,109,103 positions. The exact prize-size coefficient remains open.
The [direct reference](grid_inspector.md) is 165,480 T4 GPU-years for
50% before confirmation.

[Construction, bounds and reader](grid_sphere_aligned.py) ·
[Independent checks](grid_sphere_alignedcheck.py) ·
[Reduced native reader](grid_sphere_aligned.cpp)

## One progression

Set
\[
\begin{gathered}
 Y=2^{23},\quad W=\prod_{5\le p\le Y,\ p\ {\rm prime}}p,\quad
 s=110730970,\quad h=197000000,\quad P=2^h,\\
 F=2^s W,\quad A=2^{h+3-s},\quad S=3FA=24PW,\quad
 J=2^{123095448},\quad T=8109103,\quad X=2^{332192840}.
\end{gathered}
\]
Draw e, u and D independently and uniformly in the integer intervals
\([0,A),[J/2,J),[J,2J)\), respectively. Put
\[
 B=1+F(2+3e),\qquad N_i=B+S(u+iD),\quad 0\le i<T.
\]
Here \(0<B<S\), \(W=2\bmod3\), and s is even. Thus each label is
17 modulo 24, is one modulo F and avoids all primes through Y. The
leading 54 bits of the 12,097,363-bit W give 15619630081786591.
Direct integer comparisons give
\[
 10^{100000000}<2^{332192814}<SJ/2,\qquad
 SJ(2T+1)<X<2^{3s-1},\qquad SJ(T-1)>2^{332192838}.
\]
The first two bounds allow spare progression steps in the estimates.

Use the [base-three half-power and discriminant test](proth_diffusion_pascalwheel.md#certificate-for-this-family)
on the proposed number. A prime passes by quadratic reciprocity.
A passing composite requires \(N=(1+a2^s)(1+b2^s)\), since the
order of three at every prime divisor contains the full two-part of
\(N-1\). The size bound implies \(a+b\le ab+1<2^s\). Hence the low
and high parts of \((N-1)/2^s\) in radix \(2^s\) are \(a+b,ab\).
Reject a positive high part with nonnegative square discriminant.
These conditions also suffice to exhibit a composite. Independently
verify any successful proof.

## Reading the answer

Over the binary field use
\[
 U(z)=\sum_{r\ge0}z^{r(r+1)/2},\quad V(z)=\sum_{j>0}z^{2j^2},
 \qquad k_i=(N_i-1)/8,\quad d=SD/8,\quad K=k_{T-1}.
\]
The coefficient \(m_i=[z^{k_i}]UV\) counts positive representations
\(N_i=(2r+1)^2+(4j)^2\) modulo two. Since \(N_i=17\bmod24\), it is
nonsquare and the even coordinate is divisible by four. Every prime
has one representation. By the [two-square count](proth_eta.md) an
extra mark needs \(N_i=pw^2\) with p prime and \(w>1\).

Let \(\alpha\) be the field generator in the [48-bit row](proth_diffusion_pascalcubic.md#decoding-one-or-two-occupied-residues),
of order \(2^{24}+1\). The whole query is
\[
 \boxed{C=[z^K]\frac{U(z)V(z)}{1+\alpha z^d}
             =\sum_{i=0}^{T-1}m_i\alpha^{T-1-i}.}
\]
There is no boundary term since \(0<N_0<SD\), so \(0\le k_0<d\).
The powers are distinct and have norm one for conjugation
\(\bar x=x^{2^{24}}\). With at most two marks, C zero means empty,
norm one gives a singleton, and otherwise the two tags are the roots
of \(t^2+Ct+C/\bar C\). Two distinct tags cannot sum to a singleton
because the circle order is coprime to three. Require tags in the
specified interval and select the least returned index. Larger sets
can alias. Only genuine singletons and pairs receive probability credit.

## Finite probability calculation

The [directed wheel calculation](grid_sphere_plain.py) gives
\[
 28.3950646877<f=\prod_{p\le Y}\frac p{p-1}<28.3950646982.
\]
It uses direct ball products below 65,536 and rounds the first two
terms of the logarithm down at scale \(2^{52}\) above that cutoff.
The missing tail of all higher powers is bounded by \(1/(2\cdot65536^2)\)
by summing \(1/(3p^2(p-1))\) over integers beyond 65,536.
Two sieves give \(\pi(Y)=564163\).

Under Dirichlet GRH apply the [common-interval estimate](proth_diffusion_pascalsharedodds.md#a-common-interval-for-distinct-residue-classes)
with the A distinct reduced classes B. Use
\[
 p=\frac{28.3950646877}{332192840\log 2},\quad
 q=\frac{28.3950646982}{332192814\log 2},\quad
 \xi=2^{81}\sqrt{X/A}/J=2^{-133463.5}.
\]
Write \(I_i\) for the prime indicator and \(R_i=\mathbb E I_i\).
At fixed D the \(J/2\) choices of u form a progression of step S.
Its interval can start at \(S(J/2+iD)\) independently of B. The mean
absolute error over B is at most \(2^{81}\sqrt{X/A}\) by Cauchy.
Thus \(R_i\ge p-2\xi\).

For \(i<j\) fix \(v=u+iD\). The first label stays fixed, and D runs
over consecutive integers. The second label has step \(S(j-i)\).
All prime factors of the gap already divide S because \(T<Y\).
Consequently the density multiplier is still f. Choose the common
interval starting at the first term minus B, with length equal to the
number of terms times this step. There are at most \(J/2+iJ\) choices
of v. Multiplying by the first indicator and bounding the mean absolute
errors gives
\[
           \mathbb E[I_iI_j]\le q R_i+(1+2i)\xi.
\]
Keeping \(R_i\) here matters because the margin is small. With
\(Z=\sum I_i\), use \(\mathbf1_{1\le Z\le2}\ge Z-\binom Z2\).
All coefficients \(1-(T-1-i)q\) are positive since \(Tq<1\).
The lower bound is therefore
\[
 \sum_i R_i(1-(T-1-i)q)-T^3\xi
 \ \ge\ Tp(1-(T-1)q/2)-(T^3+2T)\xi.
\]
The main term is 0.50000002234030397.

For a fixed position and fixed D, the index \(e+A(u+iD)\) ranges
uniformly over \(L=AJ/2\) consecutive integers. For \(1<w\le2^{80}\)
in an extra mark, the prime \(N_i/w^2\) must lie in one reduced
class modulo \(3F\) on an interval of length \(3FL/w^2\). It has log
at least \((332192814-161)\log2\), including endpoint slack. Since w
is coprime to \(3F\), its prime divisors exceed Y. A composite w
requires \(w>Y^2\), so the [prime-count bound](grid_sphere_plainbound.md#shorter-multipliers-at-one-position)
gives
\[
 \sum_{\substack{w>1\\(w,3F)=1}}1/w^2
 \le \frac{2\cdot1.25506}{Y\log Y}-\frac{\pi(Y)-1}{Y^2}
 =\sigma<1.076\cdot10^{-8}.
\]
For larger w use \(L/w^2+1\) possible indices and \(w<\sqrt X\).
The charge for the entire line is at most
\[
 T\left(\frac{28.3950646982\,\sigma}{(332192814-161)\log2}
                         +2^{-80}\right)
 +T(1+2^{80+81})\sqrt X/L .
\]
The main charge is below \(1.075222\cdot10^{-8}\). All progression
errors and the last term together are below \(2^{-100}\).
Subtraction leaves **0.50000001158808**. This is a bound on a fresh
draw with an exact coefficient. The particular seed has no separate
prime guarantee.

## Which compression survives

Write each exponent as a low part modulo P and a high part. Use rows
for high parts, columns for low parts, and truncate at K. The geometric
series has just one occupied column since \(P\mid d\). The reversed
address mask likewise uses a single column.

After multiplying that series by **either** U or V the matrix has
rank at least \(\lfloor K/P\rfloor\ge2^{135192835}\). To see this,
choose one exponent of the multiplier in each complete block of
length P.

* Triangular numbers have gaps smaller than P over this range.
  If two are equal modulo P then their index difference times the
  sum of their indices plus one is divisible by \(2P\). Exactly one
  factor is even and both have magnitude below \(2P\), forcing equality.
* For V choose \(2j^2\) with j odd. Successive such exponents have
  gaps \(8j+8<P\). A collision with any other exponent requires the
  other index to be odd and congruent to \(\pm j\bmod P/4\).
  All positive indices through K are below \(P/8\), giving equality.

Each chosen column has its first one in its chosen block. Later copies
from the denominator occur only in higher rows. This gives a triangular
minor. The argument uses the actual support of the first multiplier
and bounds a separated representation of the intermediate array.

## Pairing both inputs without storing the gaps

Set \(M=2^{h+3},\ L_0=2^{98500002},\ D_0=M/(2L_0)=2^{98500000}\).
Use signed x congruent to 1 modulo four and positive y divisible by
four, choosing one sign of the odd coordinate. For \(0\le b<L_0\)
divisible by four let \(x_b=1\bmod4\) be the unique root of
\(x_b^2=B-b^2\bmod M\) modulo \(M/2\). Write
\[
 y=b+L_0t,\qquad x=x_b+L_0j,\qquad
             j=-b x_b^{-1} t\bmod D_0.
\]
This follows by expanding the squares, since \(M\mid L_0^2\).
The reduced Python reader uses Euclidean floor sums to skip intervals
with no admissible lift. The native benchmark advances the residue by
one addition per step. Both retain the actual integer norm only when
it equals a label. The array of mark bits needs T positions.
For a given draw the reader still needs \(L_0/4\) base roots. The true
number of low matches is much larger.

In particular, impose the **whole common modulus S**, including the
wheel. Use the matrix
\[
 [x^2+y^2=B\bmod S],\qquad
 2^{166096417}\le x,y<2^{166096418},\quad
 x=1\bmod4,\quad y=4\bmod8 .
\]
All its norms are between the endpoints of the search. The nonzero
entries form a partial permutation. Equal x squares force equality
modulo \(M/2\) on the chosen sign. For y divide the square congruence
by 16 to obtain equality up to sign modulo \(M/32\) on \(y/4\).
The intervals allow only equal coordinates in each case.

Its rank is **greater than \(2^{123095460}\)** for every B. Here are
the counts. The wheel gives \(4\prod_{5\le p\le Y}(p-(-1/p))>4W/10\)
coordinate pairs modulo \(3W\), using four choices at three and the
unit norm count at each prime. Put \(Z_0=2^{67596415}\), the side
length divided by \(L_0\). Fix one of the odd-modulus pairs. Restrict
j and t to their classes modulo \(3W\). After removing this common
step their interval lengths are within one of \(Z_0/(3W)\), with
unchanged slope and a translated offset.

The [mean Fourier error on the lifted lines](proth_diffusion_pascalsharedodds.md#omitted-points-on-every-fixed-progression)
applies with \(m_0=4\). Indeed the slopes over all b divisible by
four are uniform on multiples of four modulo \(D_0\). A slope a fixes
\(x^2=B/(1+a^2)\bmod 2D_0\) on the prescribed sign, then
\(b=-ax\bmod D_0\). Restricting b to 4 modulo 8 at most doubles the
mean absolute error. It stays below \(2^{60}\) since
\(6(1+\log_2 D_0)^2<2^{60}\) and \(4(Z_0+1)<D_0\).
The main term \((Z_0/(3W))^2/D_0\) exceeds \(2^{10000000}\).
Including rounding, at least half the main term remains on average.
The count, and hence rank, is greater than
\[
       \frac{L_0}8\frac{4W}{10}
       \frac{Z_0^2}{18W^2D_0}
       =\frac{Z_0^2}{90 W}>2^{123095460}.
\]
This excludes an explicit list or low-rank factorization of the
common congruence before applying the final stride D. Incorporating
D during the calculation is a different problem.

## Replays and scope of the timing

The full draw used GMP seed 20261224. The first and last labels have
332,192,816 and 332,192,840 bits. K has 332,192,837 bits, and d has
197,000,001 trailing zeros. The SHA-256 digests of the minimal unsigned
little-endian encodings were

~~~text
N_0   92341ff02982bc45f00c288a75e74ddf11414d765b1929ca1d05df2e7a6a1134
SD    cf87db3b770aefb342e89d66486c21762856e940452fde50c728dec74ff7ae86
K     2bbe221c7f2896eb634a231b6fa3607816276be9366cdd93dd65913f4f4db799
~~~

If \(L_0\mid y\), then the signed x residue is
\(1+((N_0-1)\bmod M)/2\bmod M/2\), since \(2s-2\ge h+3\).
For this draw the smallest absolute representative had 197,000,000
bits and its square exceeded the largest label. This excludes that
class across all 8,109,103 labels. Construction, checks and digests
used 6.576 CPU seconds, with a process peak of 801,193,984 bytes.

Across 100 small lines, positive-pair counts and a separate signed
quadratic expansion agreed at 700 positions. There were 198 primes,
27 extra marks and 753 representations among 5,847 low matches. The
counts of lines with zero, one, two and at least three marks were
1, 27, 29 and 43. All 57 with at most two decoded exactly. The 56
proposals produced 52 prime confirmations, including 925,697.
The replay checked 39 matrix ranks, including a tight example with
\(P=256\) and 17 blocks where V gave rank 16. The large-scale spacing
inequality fails on this control. Fifteen direct pair matrices agreed
with the lifted floor sums on 379 total entries.

At the full position count I used the smaller line
\(N_i=1+2^{26}(1+3i)\) with a 51-bit final label. The lifted reader
visited 24,336,005 low matches and 8,494,824 actual representations.
All mark bits agreed with the [independent segmented divisor sieve](grid_order_new_theta36_circle.cpp).
The latter detects a divisor count of two modulo four, equivalent here
to odd two-square parity. Both the Horner pass and an independent
packed polynomial reduction gave **0x39a62345453b**. The line has
715,630 primes and 796,072 marks. This overloaded answer decoded to
indices 4,570,730 and 7,441,174, both rejected by the proof and FLINT.
Five planted singletons and pairs at the same width decoded correctly.

Five-run median CPU times including weight evaluation were 79.608 ms
for the lifted reader and 370.085 ms for the independent sieve with its
own weight field. The separate packed reduction took 6.865 ms. Direct
testing found the prime 469,762,049 at index two in 11 microseconds.
The reduced replay took 4.604 process CPU seconds plus compilation,
with peak resident size 153,337,856 bytes. The runs used a single
low-priority Mac process and no GPU or Colab time.
