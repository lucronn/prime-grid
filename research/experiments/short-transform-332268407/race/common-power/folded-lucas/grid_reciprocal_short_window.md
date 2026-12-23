# A prime grid with 6,500,000 leading zero bits after the initial one

Every candidate can have **exactly 100,000,001 decimal digits** and lie
in the interval
\[
  2^{332192810}< n < 2^{332192810}+2^{325692810}.
\]
The same translated row of 5,000 positions works in this interval. The
new ingredient is a short-interval estimate for a fresh, randomly
generated product q of certified primes. The following probabilities
include the random q, a shared affine sieve with \(2^{28}\) offsets, a
cap of 50,000 proposals and the proof witnesses.

| Event | Accepted rows | Candidate positions | Lower bound |
|---|---:|---:|---:|
| At least one prime with passing witness | 960 | 4,800,000 | 50.01593838% |
| One or two prime positions with passing witnesses | 1,103 | 5,515,000 | 50.01524937% |

The zero run shortens a product in a reciprocal reduction. At 262,144
bits the shortened version took 605 µs per square, compared with 597 µs
for a dense modulus using the same reciprocal method. The zero run
occupies only 1.96% of the bits below the leading one. The experiment
gives no reason to favor this restriction on speed grounds.
Finding a prime position in the large grid still needs a fast test
or a fast aggregate calculation. [Executable replay](grid_reciprocal_short_window.py)

## Grid construction

Let \(N=332192810,\ X=2^N,\ g=6500000,\ L=N-g,\ \delta=2^{-g}\)
and \(T=5000\). Thus \(X\delta=2^L\). Use the
[573-pixel sampler](grid_radial_seed.md#distribution-of-the-product).
It supplies \(q\) as a product of 216,697 distinct certified 512-bit
primes with
\[
 2^{110732167}\le q<2^{110948864}<X^{0.334},
 \quad q^3>2X,\quad q/\varphi(q)<1+2^{-492}.
\]
Draw q afresh. The probability that \(d\mid q\) and generation succeeds
is at most \(d^{-0.85}\) for every \(d>1\). Abort probability from
duplicate factors is below \(2^{-419}\).

Use the largest primorial W satisfying \((T+1)qW\le 2^L\). Write
\(p_*\) for the first excluded prime, \(R=qW\) and
\(h_0=\lfloor(X-1)/q\rfloor\). The labels are
\[
 n_d=1+q(h_0+c+Wd),\qquad 0\le c<W,\quad 1\le d\le T .
\]
By the [primorial bounds](grid_reciprocal_flat.md#smallest-sufficient-primorial)
at the two new endpoints,
\[
 148820000<p_*\le149030000,\quad
 X\delta/2^{41}<R,\quad W>2^{214743905},\quad
 33.51396115<W/\varphi(W)<33.52189 .
\]
Indeed \(\theta(148820000)<214743905\log2\) and
\(\theta(149030000)>(L-110732167)\log2\). For the lower bound on R use
\((T+1)p_*<2^{41}\) and maximality of W. The product-ratio bounds use
the same partial summation as for the original grid.

For a fixed d the interval
\[
 (x,x+R],\qquad x=1+q(h_0+Wd-1)
\]
lies in \([X,X+X\delta]\). Its integers congruent to 1 modulo q are
exactly the W labels at this d. The only acceptance condition is
\(\gcd(1+q(h_0+c),W)=1\), with \(\varphi(W)\) solutions. All prime
labels satisfy it. Differences between columns are multiples of qW
times integers of magnitude below \(p_*\), ensuring pairwise
coprimality within each accepted row.

## Ordinary primes in the short interval

For any \((x,x+R]\) in this window with \(R>X\delta/2^{41}\),
write \(a=\log X,\ t=(g+161)\log2\) and take the truncation
parameter \(V=e^t/2\). Use the explicit formula with
\(\alpha=1/2,\ \omega=0,\ M=1.681,\ \log x_M=1000\). Here
\(51<\log^2 x<V<(x^{1/2}-2)/4\). The two remainder terms together
divided by R are bounded by
\(8(a+\log 2)2^{g+41}/V\). The actual truncation height is at most
\(2V\). [Cully-Hugill and Johnston, Theorem 1.3 and Table 1](https://arxiv.org/pdf/2402.04272v3#page=3)

For \(\rho=\beta+i\gamma\) each zero term has magnitude at most
\(R x^{\beta-1}\) by integration. Put
\[
 w=a-\tfrac83t-2\log t,\qquad
 \nu=(53.989\,t^{2/3}(\log t)^{1/3})^{-1}.
\]
The zero-density calculation with the split at \(3/5\), taking
\(C_1\le20,\ C_2\le6\), gives
\[
 \sum_{|\gamma|\le 2V}x^{\beta-1}
 \le t e^{t-2a/5}
   +40(a+\log 2)t^3 e^{-\nu w}/w
   +12t^2 e^{-\nu a}
 <0.000047318 .
\]
This uses the zero-free region of Lemma A.4 and equation (5.5)
with \(\mu=t/\log x\), dropping a negative term and using
\(a\le\log x\le a+\log2\). The constants 17.418 and 5.272 suffice
for the two density coefficients.
[Zero sum, equations (5.2)–(5.5)](https://arxiv.org/pdf/2402.04272v3#page=14) ·
[Zero-free region](https://arxiv.org/pdf/2402.04272v3#page=16) ·
[Density constants](https://arxiv.org/pdf/2107.14468v3#page=14)

Prime powers of exponent at least two up to \(2X\) contribute at most
\(4(a+\log 2)^2\sqrt X\). After division by R this and the explicit
formula remainder total less than \(2^{-88}\). Thus the same zero-sum
bound plus \(2^{-88}\) controls the relative error for
\(\theta(x+R)-\theta(x)\).

## Localizing the estimate over q

Write \(S(I,\chi)=\sum_{p\in I}\chi(p)\log p\) over primes.
For primitive characters of conductor \(D\le d<2D\) let
\(\sum^*\) sum over all such d and characters. Set
\(U=X^{0.124}\) and \(\ell=2+\log(4X)\). For \(D\ge2^{511}\) use
\[
 \sum\nolimits^* \sup_{I\subseteq[X,X+\delta X]} |S(I,\chi)|
 \le 2^{20}\ell^6
 \left(D^3U^2+\delta X+D X\sqrt{\delta/U}+D^2\sqrt X\right).
 \tag{1}
\]
The supremum ranges over intervals. In particular the endpoints can
depend on q. The factor \(\delta\) on the second term is important for
the smallest conductors. Simply subtracting two estimates of size X
loses that factor.

Use the [Vaughan identity and character large sieve](grid_circle_vaughan.md#a-maximal-estimate-on-one-scale).
The three short terms have the same bounds as there at each endpoint,
using \(U\) in place of \(X^{1/12}\). In particular the coefficient of
\(D^3U^2\) from two endpoints is at most \(2884\ell\). The correction
for prime powers is at most \(8\ell^2D^2\sqrt X\).
For the long term use \(A=\mu_{>U}*\mathbf 1,\ B=\Lambda_{>U}\).
In dyadic boxes \(J\le j<2J,\ K\le k<2K\) that matter,
\(J,K>U/2\) and \(X/4<JK\le2X\).
The coefficient energies are at most \(2J\ell^3,\ 2K\ell^2\).

Split the j interval into \(1/\delta\) consecutive slices of length
\(\delta J\). For a slice starting at b, restrict k to its dyadic
interval intersected with
\[
 \left[X/(b+\delta J),(1+\delta)X/b\right].
\]
This has length at most \(2\delta X/J\le8\delta K\). For a fixed k
the allowed real j have span \(\delta X/k\le4\delta J\), so the k
support intervals have multiplicity at most six. Both \(\delta J\)
and \(\delta K\) exceed one.

The same large sieve holds on translated intervals of length H with
factor \(32(H+D^2)\). In the additive sum for its proof, shift the
indices into \([0,H]\) before applying the derivative estimate.
Separate the cutoff \(jk\in I\) on each slice by subtracting two
[Fourier cutoffs](grid_circle_vaughan.md#the-long-bilinear-sum-with-movable-endpoints).
The frequency majorants have sum at most \(4\ell\), independently of
the endpoints. For each twist the large sieve factors after
Cauchy–Schwarz are bounded in product by
\(128\sqrt{(\delta J+D^2)(\delta K+D^2)}\). Another Cauchy–Schwarz
over the slices bounds the sum of products of coefficient norms by
\(\sqrt{2J\ell^3\cdot12K\ell^2}\), using the sixfold overlap.
In particular there is no extra \(1/\delta\) loss.

Finally,
\[
 \sqrt{JK(\delta J+D^2)(\delta K+D^2)}
 \le 2\delta X+6D X\sqrt{\delta/U}+2D^2\sqrt X .
\]
There are at most \(4\ell^2\) dyadic boxes. The resulting constants,
together with the short sums and prime powers, fit (1).

## From conductor bounds to the sampler

Use orthogonality of characters modulo q for the residue 1. Each
primitive conductor dividing the squarefree q has a unique lift per
primitive character. Replacing the lifts by their primitive versions
costs at most \(\varphi(q)\log q\) from primes dividing q. The
conductor-one contribution is the ordinary prime sum just estimated.

Let \(E(q)\) be the maximum absolute difference of
\(\varphi(q)\sum_{p\in I,\ p\equiv1\bmod q}\log p\) and
\(\sum_{p\in I}\log p\), over the same intervals I, divided by
\(2^{L-41}\). Give E value zero on abort. Multiply (1) by
\(D^{-0.85}\) using the divisor inclusion probability. Dividing first
by \(X\delta\), the four terms without the common constant become
\[
 D^{2.15}U^2/(X\delta),\quad D^{-0.85},\quad
 D^{0.15}/\sqrt{U\delta},\quad D^{1.15}/(\sqrt X\delta).
\]
Their base-two logarithms are below
\(-4768935,-434,-703624,-32005211\), respectively.
There are fewer than \(2^{27}\) dyadic scales, \(\ell<2^{28}\)
and the remaining normalization factor is \(2^{41}\).
Including the correction for the lifts gives
\(\mathbb E E<2^{-178}\). By Markov's inequality the probability of
abort or \(E>2^{-80}\) is below \(2^{-97}\). For every good q and
every column the prime logarithm sum differs from \(R/\varphi(q)\)
by a relative error below 0.00005.

## Prime events on one translated strip

Write \(C=W/\varphi(W)\), \(\epsilon=0.00005\). For a uniformly
admissible c and its prime count D, the preceding estimates give
\[
 0.00072770<
 \frac{TC(1-\epsilon)}{\log(2X)}
 \le\mathbb E D\le
 \frac{TC(1+\epsilon)(1+2^{-492})}{\log X}<0.00072797 .
\]
The [two-position sieve](grid_reciprocal_wide.md#sieve-the-random-shift)
is invariant under adding \(h_0\) to c. With
\(Z=2^{107350000}\) it gives
\[
 \mathbb E[D(D-1)]\le T(T-1)
 \left(\frac{2C^2(1+2^{-492})^2}{\log^2 Z}
       +C(1+\log Z)^2\,2^{214700000-214743905}\right)
 <0.000010146 .
\]

For independent uniform z modulo W and uniform unit u modulo W, set
\(c=(z+ut)\bmod W\) for proposed offsets \(0\le t<2^{28}\).
At each prime \(p\mid W\) exclude
\(t=-(1+q(h_0+z))(qu)^{-1}\bmod p\).
The [affine sampling proof](grid_reciprocal_strip_bounds.md#the-law-after-selecting-survivors)
uses just these three moment bounds and \(C<33.575\). Take
independent uniform proposals with replacement from the offset
interval and count any shortfall by 50,000 proposals as failure.
For the locator use period 5,525,003.
Its combined numerical and composite error is below
\(3.215567\cdot10^{-13}\), and half the separation exceeds
\(3.233215\cdot10^{-13}\).
[Complex locator](grid_reciprocal_template.md#decoding-the-angle-and-radius)

For each prime label a uniform base from 1 through \(n-1\) misses
some required order factor with probability at most
\(216697\cdot2^{-511}\). A composite passing a single-factor order
screen must have a prime divisor through \(\sqrt{2X}\) congruent to
1 modulo the chosen factor. Every raw c is uniform over z, so the
[single-factor bound](grid_reciprocal_star.md#three-powers-and-a-short-correction)
per label is at most
\((1+\tfrac12\log(2X))2^{-511}+2^{N/2+1-511}/W\).
Over all \(2^{28}T\) labels the losses are below \(2^{-450}\) and
\(2^{-440}\). These and the step loss fit the \(2^{-37}\) allowance in
the affine proof. Verify any proposed prime by the full
[order and discriminant certificate](grid_radial_order_tree.md#certificate).

## Reciprocal reduction and timing

For \(n=X+r,\ 0<r<2^L\) precompute \(B=\lfloor Xr/n\rfloor\).
Given \(0\le v<n\), write \(v^2=hX+l,\ 0\le l<X\) and calculate
\[
 m=\left\lfloor \frac{\lfloor h/2^g\rfloor B}{2^L}\right\rfloor,
 \qquad t=l+mX-(h-m)r .
\]
This gives \(t=v^2-(h-m)n\). The first product has operands of at
most \(L+1\) and L bits. The second uses at most \(N+1\) and L bits.
The error \(hr/n-m\) is nonnegative and less than
\(1+h/X+B/2^L<4\), by the rounding in m, B and the high part of h.
Thus \(-4n<t<X\). Add n while negative, at most four times. With
\(g=0\) the same formula works on arbitrary \(0<r<X\), using
\(h/X<4\) and at most five additions.

The replay ran six batches of twelve dependent squares on one
low-priority thread with FLINT integers. These are median CPU µs per
square, omitting reciprocal setup and checking the complete output of
each chain against modular exponentiation. The second column of timing
data uses the same n and skips the initial truncation of h. The dense
control shifts the tail up by g bits and sets the low bit.

| N | g | Short product | Same n, full product | Dense, full product | Same n, ordinary remainder |
|---:|---:|---:|---:|---:|---:|
| 16,384 | 320 | 21.375 | 21.500 | 22.125 | 23.958 |
| 65,536 | 1,282 | 153.792 | 145.750 | 148.250 | 189.250 |
| 262,144 | 5,129 | 605.375 | 623.708 | 596.708 | 989.417 |

The larger gain against an ordinary remainder was reproducible with
a dense reciprocal. The shortened computation still uses a full
square per step. The other checks covered 1,116 dyadic support slices
and 93,630 exhaustive reductions. On the toy grid with \(N=24,\ g=3\)
and \(q=29\cdot31\), the 48 accepted rows contained 62 primes in 192
positions. The order proof and FLINT agreed at every accepted position.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_short_window.py
~~~
