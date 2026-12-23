# How far would a shared prime screen have to reach?

A single progression of 68,719,476,736 distinct integers gives a way
to put upper and lower bounds on the number of full prime tests.
For a screen through \(2^{46}\), **2,800,000 uniform choices fall
short of 50% and 2,820,000 suffice**. Reducing the sample to 14
requires screening past \(2^{9000000}\). Fourteen is a comparison
with the [Mersenne test budget](grid_census.md#one-year-of-direct-tests).
The new numbers require a different proof.

These are mathematical bounds for a fresh random line with the stated
screen and verification completed. The program tested segments of the
line. It did not evaluate the full screen or identify a prize prime.
[192-bit interval calculation](grid_affine_depth.py) ·
[Experiments](grid_affine_depth_check.py)

| Screen through | Maximum distinct tests | Success lower | Success upper |
|---|---:|---:|---:|
| \(2^{30}\) | 4,335,000 | 50.1402% | 50.2498% |
| \(2^{40}\) | 3,250,000 | 50.1279% | 50.2295% |
| \(2^{46}\) | 2,800,000 | 49.8072% | 49.9059% |
| \(2^{46}\) | 2,820,000 | 50.0535% | 50.1526% |
| \(2^{64}\) | 2,030,000 | 50.1073% | 50.2030% |
| \(2^{4096}\) | 31,720 | 50.1095% | 50.2016% |
| \(2^{1000000}\) | 130 | 50.2223% | 50.3146% |
| \(2^{9000000}\) | 14 | 49.8997% | 49.9920% |
| \(2^{9040000}\) | 14 | 50.0571% | 50.1497% |

The [earlier primorial construction](grid_reciprocal_flat.md) gave
a sufficient count of 4,785,000 at its smaller cutoff. Here the
count of full tests falls by 41.1% at \(2^{46}\), but the work moves
to a much deeper sieve. The estimates use the first two moments
of prime and survivor counts. Individual prime events can be dependent.

## Drawing the line

Put \(N=332192810,\ X=2^N,\ M=2^{36},\ W=9699690\), the product of
primes through 19. Draw the [certified product](grid_radial_seed.md#distribution-of-the-product)
q of 216,697 distinct 512-bit primes with the specified duplicate abort.
Set
\[
 K=\lceil X/(qW)\rceil,\qquad D=\lfloor K/(2^{18}M)\rfloor.
\]
Choose A uniformly from \([K,2K)\) and B independently from \([1,D]\).
Take
\[
 n_i=1+qW(A+iB),\qquad 0\le i<M .
\]
The labels increase strictly and \(X<n_i<3X<q^3\). Each has exactly
100,000,001 decimal digits. If a prime through 4,096 divides both
\(n_0\) and B, discard the entire line and redraw A and B. Try at
most ten times. Denote acceptance of one attempt by I and its
probability by J. For each prime above 19 through 4,096 the two
conditions remove one of \(p^2\) residue pairs. Their product modulus
has fewer than 6,000 bits and \(D>2^{221243867}\). Replacing the
joint law by complete periods costs at most the modulus times
\(1/K+1/D\), so
\[
 \left|J-\prod_{19<p\le4096}(1-1/p^2)\right|<2^{-100},
 \qquad J=0.98975876642\ldots .
\]

On the first accepted line, remove every label divisible by a prime
through \(Y=2^b\). For \(p\nmid qWB\) a single forbidden index
\(i=-n_0/(qWB)\bmod p\) handles the line. For the other primes the
line is constant modulo p. Sample r distinct survivors uniformly,
taking all when fewer survive. Test in sample order until the first
certificate succeeds, using one independent uniform base per label
with the [order proof and discriminant check](grid_radial_order_tree.md#certificate).
An accepted proof certifies primality deterministically. The chance
of missing any prime through base selection is at most
\(M\cdot216697/2^{511}\). All cutoffs in the table exceed 4,096 and
are below X. A deeper screen can only increase the probability of
including a prime, since it removes only composites.

## Prime count on one attempt

Write P for the number of primes and S for the number of survivors.
Both vanish outside I. All moments below are **before** conditioning
on I and with a fixed good q. Write \(C(v)=v/\varphi(v)\) and
\(C_*(d)=\prod_{p\mid d,\ p>19}p/(p-1)\).
The small-modulus [prime count](grid_radial_smooth_pnt.md) holds
simultaneously up to \(WM<2^{60}\) with relative error \(2^{-143}\),
except possibly at multiples of a single conductor \(f>25878772920\).

To adjoin q use the [primitive character estimate](grid_radial_smooth.md#adding-q-without-paying-for-every-character-of-w-separately)
with \(H=2^{N+44}\). Allow every small part \(e<2^{60}\) in its
positive sum. The splitting of the primitive conductor as \(he\),
\(1<h\mid q\), is unique even across all these moduli. All prime factors
of h have 512 bits and every prime factor of e is smaller. Each
primitive character occurs at most once for any chosen modulus.
The earlier dyadic bounds allow this larger collection because they
already sum over every conductor in the enclosing intervals. The
imprimitive correction is at most \(\varphi(qm)\log(qm)/H\) at
\(m\le WM\). Thus the mean of the common bound on
\[
 H^{-1}\left|\varphi(mq)\theta(y;mq,c)-\varphi(m)\theta(y;m,c)\right|
\]
is below \(2^{-214}\) for reduced classes c and \(y\le3H\).
Here \(\theta\) sums prime logarithms. Charge exceptional q by
Markov at \(2^{-160}\). Including duplicates, ten failed draws and
witness misses, the total loss is below \(2^{-53}\).

All intervals used below have endpoints between \(X/2\) and \(3X\)
and length at least \(X/2^{55}\). For allowed m, the relative error
after subtraction is at most
\(6\cdot2^{55-143}+2\cdot2^{44+55-160}<2^{-59}\).
Fix B and vary A for one position. Prime weights lie between
\(\log X\) and \(\log(4X)\), and \(C(q)<1+2^{-492}\). Thus for
\(a=C(W)/\log X\),
\[
 Ma(1-2^{-26})\le E P\le Ma(1+2^{-58}).
\]

For \(i<j\), write \(d=j-i,\ k=A+iB\). Enlarge the k interval to
\([K,2K+MD)\) at cost at most \(1+2^{-18}\). For each k with
\(n_i\) prime, the other value is \(n_i+qWdB\) in a reduced class.
The count over B divided by D is at most
\(a C_*(d)(1+2^{-58})\), except possibly when \(f\mid Wd\).
For an exceptional gap the [Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
gives \(2 C(qWd)/\log D<3.003a C_*(d)\).
Such gaps must be multiples of \(f/\gcd(f,W)\ge2669\).
At most seven primes above 19 divide d, so \(C_*(d)<1.234\).

For a positive integer t, at most \(M^2/t\) ordered distinct index
pairs have difference divisible by t. Expand \(C_*\) over squarefree
divisors to obtain
\[
 M^{-2}\sum_{i\ne j}C_*(|i-j|)
 \le G=\prod_{19<p\le100000}(1+1/(p(p-1)))\exp(1/100000)<1.01064 .
\]
The omitted logarithms are bounded by the telescoping sum over all
integers above 100,000. Consequently
\[
 E P^2\le Ma(1+2^{-58})+
 (Ma)^2(1+2^{-18})(1+2^{-58})^2(G+2.003\cdot1.234/2669).
\]
The replay uses the sharper seven-prime product, giving
\(E P^2<3082163.10\) and \(1745.04661<E P<1745.04664\).

## Survivor counts beyond the full period

For each eligible prime \(p\le Y,\ p\nmid qW\), let h(p) be the
proportion of residue pairs A,B that remove a specified position
or either of two specified positions. It is \(1/p\) for one position
and for pairs with \(p\mid d\), and \(2/p-1/p^2\) otherwise since the
two affine forms have independent residues. Write
\(V=\prod_{p\le Y,\ p\nmid qW}(1-1/p)\). The ideal single and pair
survival probabilities are V and \(V^2 C_*(d)\) for \(Y\ge M\).
For smaller Y the latter is an upper bound. The [primorial estimates](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
give
\[
 \frac{C(W)}{C_Y}\le V\le\frac{C(W)(1+2^{-492})}{C_Y},\quad
 C_Y=\prod_{p\le Y}(1-1/p)^{-1}.
\]
This accounts for the step primes even when \(Y>2^{512}\).

Use the [Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
on the eligible primes, at level \(Z=2^{110000000}\).
The denominator is the sum of \(\prod_{p\mid d}h(p)/(1-h(p))\)
over squarefree eligible d up to Z. Multiplying by \(\prod(1-h(p))\)
gives the probability that the product formed by including each
eligible p independently with probability h(p) is at most Z.
This auxiliary distribution measures the truncation of the sum.

For a cutoff L, level Z and dimension \(j=1,2\), put
\(u=\log Z/\log L,\ m=j(1+2/\log L)\). For \(u>m\) the upper
tail of that product is at most
\[
 T(L,Z,j)=\exp(u-m-u\log(u/m)).
\]
Indeed \(\sum_{p\le L}\log(p)/p\le\log L+2\) follows from
\(\log(L!)\) and \(\theta(L)<2L\) for integer L. The latter follows
by induction using primes in \((\lceil L/2\rceil,L]\) in the central
binomial coefficient. Apply Markov with power \(t/\log L\).
Convexity gives \(p^{t/\log L}-1\le(e^t-1)\log p/\log L\).
Use \(h(p)\le j/p\) and \(t=\log(u/m)\).

For squarefree \(l=[d,e]\le Z^2<D\) there are at most \(l\tau(l)\)
forbidden residue pairs simultaneously satisfying every local test
at primes of l. The error per pair in the box is at most \(3/(Dl)\).
The absolute sieve weights are at most one. Summing errors gives
\(3 Z^2(1+\log Z)^2/D<2^{-1000}\). Thus
\[
 E S^2\le M\left(\frac{V}{1-T(Y,Z,1)}+2^{-1000}\right)
 +M^2\left(\frac{GV^2}{1-T(Y,Z,2)}+2^{-1000}\right).
\]

To lower-bound \(E S\), subtract the probability of each possible
least excluded prime p. Fix B. The condition \(p\mid n_i\) selects
one class of A modulo p. On that progression use the single-variable
upper weights for smaller eligible primes, at \(Z'=2^{104000000}\).
For each pair of weights there is one class modulo \(p[d,e]\),
giving absolute error at most \(1/K\). The total is at most
\(Y(Z')^2/K<2^{-1000}\). The ideal removed masses
\(p^{-1}\prod_{\ell<p}(1-1/\ell)\) over eligible primes telescope
to \(1-V\). For \(p\le\sqrt Y\) the relative excess is at most
\(T_0/(1-T_0)\), \(T_0=T(\sqrt Y,Z',1)\). For larger p it is at
most \(T_1/(1-T_1)\), \(T_1=T(Y,Z',1)\), on total ideal mass at
most \(V_{\sqrt Y}\), the survival product through \(\sqrt Y\).
Use 1 for the latter bound if \(\sqrt Y<2^{28}\). This gives
\[
 E S/M\ge V-T_0/(1-T_0)-V_{\sqrt Y}T_1/(1-T_1)-2^{-1000}.
\]

## From two moments to a uniform sample

Let U and V now denote the upper bounds on \(E P^2,E S^2\)
respectively. Write \(c=\sqrt{U/V}\). With r draws a lower bound
on the probability of a hit is \(F=1-(1-P/S)^r\), taking zero for
an empty line. Drawing without replacement improves this bound.
Define \(h(s)=1/[1-(1-c/\sqrt{s})_+^r]\), with \(h(0)=1\).
For the tabulated cases \(0<c<1\) and
\(rc<2(1-c)(1-(1-c)^r)\). This is exactly \(h(1)-h'(1)>1\).

The tangent at 1 majorizes h everywhere. On \(s>c^2\) the derivative
is proportional to \((1-z)^3 z^{r-1}/(1-z^r)^2\) for
\(z=1-c/\sqrt{s}\). In \(w=-\log z\) this factor is
\[
 (1-e^{-w})/\left(\sum_{j=0}^{r-1}e^{w(j-(r-1)/2)}\right)^2 .
\]
Its log is strictly concave and the factor tends to zero at both
ends. Thus the derivative has one maximum, before 1 by the intercept
inequality. The tangent dominates on the concave part and then on
the convex part by its two endpoints. For \(P>0\) set
\(s=c^2 S^2/P^2\). The tangent gives \(E[P^2/F]\le U h(1)\),
using zero when \(P=0\). Cauchy–Schwarz gives the lower hit bound
\[
 (E P)^2(1-(1-c)^r)/(U J)
\]
on an accepted line, since hits vanish outside I.

For an upper bound put \(L=(S-r+1)_+\). On \(L>0\) the no-hit
probability is at least \(((L-P)_+/L)^r\), from the successive
draws. Use zero as this bound when \(L=0\), including outside I.
Hölder and interpolation between the first two moments give
\[
 J\Pr(\text{miss}\mid I)\ge
 \frac{(E L-E P)_+^r}{(E L)^{r-2} E L^2}.
\]
Indeed the denominator from Hölder is
\((E L^{r/(r-1)})^{r-1}\le(E L)^{r-2}E L^2\).
Use \(E L\ge E S-r+1>E P\) and
\(E L^2\le V-2(r-1)E S+(r-1)^2\).
The ratio increases with the first moment above \(E P\).
The replay rounds outwards and charges the global loss once.

## What one GPU could cover

The [adaptive check](grid_affine_sanity.md) tightens the one-year
upper bound to **0.03842%** and allows the cutoff to change after
each unsuccessful uniform draw. The original fixed-cutoff calculation
below uses the two unconditional moments directly.

Consider a fixed cutoff chosen before the draw. Charge one bit of
device traffic per screening prime above 19 and only the writes of a
single dense residue per squaring of the initial binary power to
\((n-1)/q\), skipping the first 64 squares. Each test then costs at
least \(\lfloor N/8\rfloor(N-512\cdot216697-64)=9186953301800082\)
bytes. Ignore reads, arithmetic, proof completion and replay.
At [320 GB/s](https://www.nvidia.com/en-us/data-center/tesla-t4/)
for 365 days, even free screening through \(2^{72}\) allows at most
1,098 tests with **less than 0.0756%** success. Beyond this cutoff
even the one-bit-per-prime charge exceeds the year's budget by
\(\pi(Y)\ge\theta(Y)/\log Y\) and the cited theta estimate.

With 1,500 such years, grant every cutoff up through \(2^{72}\)
for free, then group the higher cutoffs in two-bit intervals up to
\(2^{84}\). Price the screen at each lower endpoint and use the upper
endpoint for the success bound. The largest bound is **49.415%**,
in the group ending at \(2^{78}\). Even the screen alone at \(2^{84}\)
exceeds this budget. This limit covers one line, uniform selection,
an explicit prime sweep and one dense binary power per test. It
leaves open collective selection methods with different costs.

## Experimental checks

The [control program](grid_affine_depth_check.py) checked 65,536
small labels on 512 lines. Every screening decision agreed with a
direct gcd. FLINT found 3,234 and 726 primes in the two sets.
Testing up to 14 choices per line took 3,602 witness decisions and
certified 367 primes. The exact hypergeometric success probabilities
satisfied the two moment bounds in all 17 applicable comparisons.
In the larger control, 124 of 256 samples returned a prime, with
48.18% exact average probability given those lines.

The full-size control uses the [saved q](grid_radial_seed.md) and
a deterministic draw for timing. The first, middle and last segments
of \(2^{20}\) labels left 248,543, 248,047 and 248,510 survivors
through \(2^{20}\). Direct full-width gcds agreed at one survivor
and one rejection in each segment. The bit-packed digest is
5463dc1583fa6c4ab4aae596a9a23e787f96d9f2d28f5e8b15b0ade6fe26d2ac.
For 32,768 primes from 70,368,742,080,529 to 70,368,743,129,687,
there were 26 strikes across all \(2^{36}\) positions. Each was
checked with the full label. Computing the two arrays of remainders
and the strike indices took 1.94 and 2.06 CPU seconds in two runs,
excluding prime generation and direct checks. These partial sweeps
give no primality result on the saved line.

Run the following command here and substitute grid_affine_depth_check.py
for the experimental replay.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_depth.py
~~~
