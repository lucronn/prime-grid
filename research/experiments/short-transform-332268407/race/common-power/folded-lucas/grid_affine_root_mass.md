# How much root multiplicity can a prime generator afford?

The [weighted cofactor calculation](grid_affine_root_windows.md)
strengthens the uniform 22-bit proposal minimum to **1,503,537**
and gives separate bounds after selecting by root position.

A free generator drawing a candidate together with one of its roots
\(x^{128}=-1\bmod n\) uniformly from the full progression needs at
least **726,813 proposals** for a 50% chance to encounter a prime
after trial division through \(2^{22}\). A free **uniform draw of
distinct marked integers** has at least **63.60%** success in one
proposal. The difference is that a composite with j distinct prime
divisors can appear \(128^{j-1}\) times as often as a prime.

There is room for imperfect correction. With residual weights
\(6^{j-1}\), **13 draws suffice** at that cutoff. The problem is to
generate a draw with that law cheaply. Filtering a stream of uniformly
sampled roots still incurs the bound on raw proposals.
[Interval replay and exact controls](grid_affine_root_mass.py)

## Which distribution is being sampled?

Take \(N=332192810,\ X=2^N,\ W=9699690,\ M=128W\), the
[certified random product q](grid_radial_seed.md#distribution-of-the-product)
and \(S=Mq,\ K=\lceil X/S\rceil\).
Use the [order-256 offset](grid_affine_support.md#what-a-mark-measures)
r, and consider **all K** values
\[
 n=r+S(A+h),\quad K\le A<2K,\quad h=iB
\]
for one fixed admissible position i and stride B, including \(h=0\).
They lie in \((X,3X)\) and are one modulo 256. Choose q once.
All bounds hold simultaneously for every such h outside a set of
draws of probability below \(2^{-74}\), including duplicate abort.
The good event concerns fresh q. The estimates do not determine the
status of a saved q. Fixing A first and then searching just 16 short
lines uses a [different measure](grid_affine_support.md).

Keep an integer if each prime dividing it exceeds \(2^b\) and is
\(1\bmod256\). These are exactly the screened
integers with at least one root. The local cyclic groups and CRT give
\(128^{\omega(n)}\) roots, where \(\omega(n)\) counts distinct primes.
Divide by 128 and generalize to proposal weights \(c^{\omega(n)-1}\)
with \(1\le c\le128\). A fresh proposal draws an eligible integer
with probability proportional to its weight. Uniform root pairs give
\(c=128\). Identifying only the 128 global odd-power rotations also
gives \(c=128\). Uniform distinct integers give \(c=1\).

The first table gives **necessary** counts, including free generation,
screening, and recognition of prime proposals. Each draw may change h
adaptively if it retains the conditional law above. The probability
of seeing a prime by draw k is at most
\(1-(1-1/F)^k+2^{-74}\), where F lower-bounds total proposal weight
divided by prime count. The replay uses unrounded F.

| Trial bits b | c | F above | Success in 14 draws below | Draws needed for 50%, at least |
|---:|---:|---:|---:|---:|
| 22 | 128 | 1,048,569 | 0.001336% | 726,813 |
| 46 | 128 | 772,965 | 0.001812% | 535,779 |
| 76 | 128 | 480,736 | 0.002913% | 333,221 |
| 256 | 128 | 146,847 | 0.009534% | 101,787 |
| 4,096 | 128 | 9,272 | 0.15088% | 6,428 |
| 1,000,000 | 128 | 38.4999 | 30.819% | 27 |
| 1,881,000 | 128 | 20.7020 | 49.99974% | 15 |
| 22 | 28 | 23.1239 | 46.148% | 16 |
| 76 | 64 | 800.612 | 1.735% | 555 |
| 76 | 32 | 29.614 | 38.178% | 21 |
| 76 | 29 | 21.647 | 48.425% | 15 |

The second table gives **sufficient** counts if the sampler is
available. It includes independent [order and discriminant
certificates](grid_radial_order_tree.md#certificate) and charges
\(14\cdot216697/2^{511}\) for possible missed prime certificates,
plus the bad-q risk. The two tables concern proposal counts. Runtime
depends on how one supplies a proposal and verifies it.

| Trial bits b | c | One-draw success above | Success in 14 draws above | Draws sufficient for 50% |
|---:|---:|---:|---:|---:|
| 22 | 1 | 63.60% | 99.9999% | 1 |
| 22 | 3 | 33.20% | 99.648% | 2 |
| 22 | 6 | 5.319% | 53.481% | 13 |
| 76 | 1 | 66.86% | 99.9999% | 1 |
| 76 | 3 | 36.92% | 99.842% | 2 |
| 76 | 6 | 6.849% | 62.967% | 10 |

## Controlling the main prime and its multiplicative shifts

Put \(J=76000000\). For \(1\le d\le2^J,\ (d,S)=1\), write \(P_d\)
for the number of labels \(n=dP\) with P prime. Each interval for P
has length \(SK/d\) and endpoints \(y_0,y_1\) between \(X/d\)
and \(3X/d\), taking \(y_0=(r+S(K+h)-1)/d\) and
\(y_1=y_0+SK/d\). Its class modulo S is \(r/d\).
Uniformly on the good event, the prime log sum in this interval is
\[
 (1+\delta_d)SK/(d\varphi(S)),\qquad |\delta_d|<2^{-115}.
\]
Thus \(P_d/P_1\ge(1-2^{-26})/d\), using \(\log X\) as lower
weight for the unshifted prime count and \(\log(4X)\) as upper
weight for the shifted ones.

To check this, extend the [primitive-conductor estimate](grid_radial_smooth.md#adding-q-without-paying-for-every-character-of-w-separately)
to \(H=2^v,\ N-J\le v\le N\). For \(y\ge2^{N-J}\) the
[fixed-wheel estimate](grid_radial_smooth_pnt.md) gives
\(|\varphi(M)\theta(y;M,a)/y-1|<2^{-128}\) for all reduced a.
Here the largest relevant quadratic conductor divides \(4W\).
The replay substitutes this bound and the smaller y into the BMOR
zero and prime-power errors.

For the q extension use the [maximal Vaughan proof](grid_circle_vaughan.md#a-maximal-estimate-on-one-scale)
at H with cutoff \(U=H^{0.132}\) and primitive characters only.
The proof of the scale inequality works beyond the old \(H^{0.35}\)
cut because the large sieve and the long-box bounds hold for every
scale. In the short sums improve the full-period estimate as follows.
For primitive characters of conductor \(f\in[R,2R)\), \(f>1\), finite
Fourier inversion has zero constant term and coefficients of magnitude
at most \(1/\sqrt f\) by the primitive Gauss sum. The geometric series
at frequency j has magnitude at most \(f/(2\min(j,f-j))\).
Thus the running sum costs at most
\(\sqrt f(1+\log f)\le2\sqrt R\,\ell,\ \ell=2+\log(4H)\).
The log weight costs at most another \(2\ell\) by partial summation.
The first three Vaughan terms per character are bounded by
\(U\ell,\ 4\sqrt R\,U\ell^2,\ 2\sqrt R\,U^2\ell^2\).
Across fewer than \(2R^2\) characters they fit
\(14R^{5/2}U^2\ell^2\). Together with the earlier long boxes and
prime-power correction this gives, divided by H,
\[
 4096\ell^6\left(R^{5/2}H^{-0.736}+1+
                   R H^{-0.066}+R^2 H^{-1/2}\right).
\]

For \(f=te,\ 1<t\mid q,\ e\mid M\), this splitting is unique.
On dyadic boxes starting at D for t and E for e, take \(R=DE,2DE\)
and apply the inclusion probability \(D^{-0.85}\) for t. The
bounds \(2^{511}\le D\le2^{110948864}, E\le2^{31}\) give base-two
logarithms at most \(-5492202.56,-434.35,-266363.86,-505147.40\)
for the four weighted terms. The factor \(4096\ell^6<2^{180}\)
and fewer than \(2^{27+5+1}\) boxes yield
\[
\mathbb E_q H^{-1}\max_{(a,S)=1,\ 0\le y\le3H}
 |\varphi(S)\theta(y;S,a)-\varphi(M)\theta(y;M,a)|<2^{-221},
\]
with all reduced classes a allowed and value zero on abort. This
includes the imprimitive correction \(\varphi(S)\log(S)/H\).
Markov at \(2^{-120}\), union over \(J+1\) scales and duplicate risk
give the asserted bad-q bound. For each d take \(v=N-\lfloor\log_2 d\rfloor\).
Then \(y_i\le3H\) and the interval length is at least \(H/2\),
so the two endpoint errors give the claimed relative error.

## A lower bound on the excess weight

Put \(L=\max(b,33)\log 2,\ T=J\log2\). Use squarefree d formed
from primes \(p>e^L,\ p=1\bmod256,\ p\nmid q\). For \(d\le e^T\)
the accompanying P exceeds \(2^{N-J}>d\) and is also 1 modulo 256.
These subfamilies are disjoint since P is the unique largest prime.
Their weight is \(c^{\omega(d)}\). Thus F may be taken as
\((1-2^{-26})V(T)\) where
\[
 V(t)=\sum_{d\le e^t} c^{\omega(d)}/d
\]
on the indicated squarefree products including one.

Use the [BMOR theta bound](https://arxiv.org/pdf/1802.00085#page=5)
\(|\theta(y;256,1)-y/128|\le y/(840\log y)\) above \(2^{33}\).
Partial summation against \(1/y\) gives, for all \(0\le t\le T\),
\[
 \sum_{e^L<p\le e^t}\frac{128\log p}{p}\ge
 t-L-\frac{128}{840}\left(\log(T/L)+2/L\right)-2^{-470},
\]
with the same split-prime restriction. The final term pays for
the 216,697 possible 512-bit primes in q. For \(t<L\) the right
side is negative. Let C be L plus both error terms plus
\(128^2(L+1)e^{-L}\), and write \(\alpha=c/128\).
Expanding \(\log d=\sum_{p\mid d}\log p\) in the weighted sum
first selects the other factors \(e=d/p\). Apply the last bound
at \(t-\log e\), excluding \(p\mid e\). The overcount from that
exclusion costs at most
\(c^2 V(t)\sum_{k>e^L}(\log k)/k^2
\le\alpha 128^2(L+1)e^{-L}V(t)\) by the integral bound.
Consequently, with \(U(t)=\int_0^t V(s)\,ds\),
\[
 tV(t)-U(t)=\sum_{d\le e^t}c^{\omega(d)}\log(d)/d
       \ge\alpha(U(t)-CV(t)).
\]
It follows that \(U(t)/(t+\alpha C)^{1+\alpha}\) is nondecreasing
by its derivative almost everywhere and absolute continuity.
Use \(U(C)\ge C\) and the inequality once more at \(T>C\) to get
\[
 V(T)\ge\left(\frac{T+\alpha C}{(1+\alpha)C}\right)^\alpha.
\]

## An upper bound when multiplicity is reduced

For a marked composite with j distinct prime divisors put
\(a=\max(c,c^2/3)\). Its weight satisfies
\[
 c^{j-1}\le\sum_{\substack{d\mid n,\ d\ {\rm squarefree}\\
                    1<d\le\sqrt n}} a^{\omega(d)} .
\]
For one prime divisor, take that prime. For \(j=2k\), each
complementary pair of k-subsets gives at least one product below
or equal to \(\sqrt n\). There are
\(\binom{2k}k/2\ge3^{k-1}\) such pairs. For \(j=2k+1,\ k\ge1\),
pair k-subsets with their complements, giving at least
\(\binom{2k+1}k\ge3^k\) contributions of weight at least \(a^k\).
Both binomial bounds follow by successive ratios.

Put \(H_0=166096406,\ B_0=221243915,\ D_0=B_0-2050\).
Then \(\sqrt n<2^{H_0},\ K>2^{B_0}\). Let A and B bound respectively
\(\sum 1/p,\ \sum(\log_2 p)/p\) over split primes between the screen
and \(2^{H_0}\). For \(v=\max(33,b),\ l=v\log2,\ \Delta=\log(H_0/v)\)
the same theta estimate by partial summation gives contributions
above \(2^v\) at most
\[
 \Delta/128+(1/l+2/l^2)/840,\qquad
 (H_0-v)/128+(\Delta+2/l)/(840\log2).
\]
For \(b=22\) add \(u=(4/256)[1/((b-8)\log2)+\log(25/(b-8))]\)
and \(33u\), respectively, from Brun–Titchmarsh as in the
[split-prime sieve](grid_affine_support.md#bounding-a-false-mark).
Here the replay increases the upper endpoint term from
\(1/(25\log2)\) to \(1/((b-8)\log2)\) for a conservative bound.

For fixed d coprime to S apply that Selberg upper sieve with the
additional condition \(d\mid n\) and level
\(z=2^{\lfloor(B_0-\log_2 d)/2\rfloor-1024}\).
Every forbidden prime is coprime to d. Hence the proportion of labels
counted for d is at most
\[
 \frac{(S/\varphi(S))\exp(A+1/(2^b-1))}{d\log z}
      +\frac{2^{-2048}}d .
\]
Indeed the squared-weight discrepancy is at most \(z^2/K\),
and the omitted Euler factors above the screen cost at most
\(\exp(A+1/(2^b-1))\). Divisors sharing primes with S contribute zero.

Set \(E=\exp(aA)\). The sum of \(a^{\omega(d)}/d\) is bounded
by E including one, and the log-base-two weighted sum by \(aBE\),
by expanding the squarefree product. For \(y=\log_2 d\le H_0\),
\(1/\log z\le2(1+y/(D_0-H_0))/(D_0\log2)\).
After removing d=1 and dividing by the prime lower bound for
\(P_1/K\), the composite-to-prime weight ratio is at most
\[
 \frac{N+2}{1-2^{-115}}\left[
 \frac{2e^{A+1/(2^b-1)}}{D_0}
 \left(E-1+\frac{aBE}{D_0-H_0}\right)
 +(\log2)E2^{-2048}\right].
\]
The inverse of one plus this expression gives the single-draw
success lower bound before the bad-step and certificate losses.

## Finite checks

The replay directly counted roots on 781 small integers. It then
checked two reduced progressions with \(S=3mq\), the same offset
condition modulo three, and \((m,q,\log_2 X)=(8,769,27)\) or
\((256,12289,39)\). A progression sieve counted all eligible labels
and their weights. An independent enumeration of squarefree d through
\(2^{\lfloor(\log_2 X-1)/2\rfloor}\) checked every dP contribution
by FLINT primality proofs, including every prime at d=1.

| m | Trial bits | Labels | Primes | Eligible | dP weight | Full normalized root weight |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0 | 7,273 | 1,121 | 1,644 | 3,117 | 3,885 |
| 8 | 5 | 7,273 | 1,121 | 1,533 | 2,533 | 3,069 |
| 8 | 9 | 7,273 | 1,121 | 1,315 | 1,757 | 1,897 |
| 256 | 0 | 58,250 | 6,330 | 6,404 | 15,674 | 15,802 |
| 256 | 10 | 58,250 | 6,330 | 6,370 | 11,322 | 11,450 |
| 256 | 16 | 58,250 | 6,330 | 6,351 | 8,890 | 9,018 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_root_mass.py
~~~
