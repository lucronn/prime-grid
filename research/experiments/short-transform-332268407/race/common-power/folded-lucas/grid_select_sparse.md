# Can arbitrary Fourier weights concentrate on prime labels?

A uniform random subset of the [Fourier grid](grid_select_fourier.md)
usually loses the concentration on primes, even if we know all the
prime positions when optimizing the remaining coefficients. At
\(b=110600000\), retain at most \(2^{-130}\) of any fixed catalog
of frequencies. The probability that **any** aligned block admits
4.8% ideal prime mass is below \(2^{-3330000}\). A 4.8% ceiling
gives less than **49.776%** success in 14 draws.

Two deterministic restrictions also apply to deliberately chosen
frequencies. Success at 50% in 14 fresh uniform draws requires at
least **268,638 nearly equal ordered differences** in some allowed
support. At the largest width, covering each support by at most
**57,018 translated periodic grids** of periods at most \(2^b\)
also rules out 50%, even with arbitrary block selection.
[Interval arithmetic and finite checks](grid_select_sparse.py)

## Which choices the bounds allow

Use \(N=332192810,\ X=2^N,\ m=2q\) and the same certified step
construction as in the [full interval](grid_select_fourier.md#full-interval).
Take one aligned block of \(T=2^w,\ w=2b+160\) labels
\(L+mk,\ 0\le k<T\). All labels lie in \((X,2X]\).
Let \(I\) be the set of prime positions and \(\delta=|I|/T\).
Write \(D=2^b-1,\ 1\le b\le110600000\).

A catalog contains distinct frequencies \(\theta_i=ma_i/d_i\bmod1\)
for reduced fractions with \(d_i\le D,\ (d_i,m)=1\). Their circular
spacing is at least \(D^{-2}>2^{160}/T\). In a chosen subset allow
**each numerator its own complex coefficient**, with
\(\sum_i|c_i|^2=1\), including any phases from L. The ideal prime
mass is
\[
 A=\frac1T\sum_{k\in I}|f(k)|^2,\qquad
 f(k)=\sum_i c_i\,e^{2\pi i k\theta_i}.
\]
Zero coefficients delete frequencies. The bounds are uniform over
all coefficients, including choices made after inspecting the block
and any previous results. They also apply to mixtures by averaging.

Grant successful preparation and condition on the specified frequency
erasure. The [spectral error and erasure loss](grid_select_fourier.md)
bound the success probability of each returned candidate by
\[
 U(A)=\frac{(\sqrt A+2^{-52})^2}{1-2^{-132}} .
\]
This function is concave, so an upper bound on the mean ideal mass
also works inside U. Each returned candidate counts as one draw.
If a conditional bound \(U(A)\le u\le1\) holds after every history,
14 draws have success probability at most \(1-(1-u)^{14}\).
Additional rejection based on measured position, extra projections
onto a rare event, and combining several blocks coherently require
separate estimates.

Two raw bounds will be used. Every block satisfies
\[
 \delta\le \delta_w=\frac{4(1+2^{-492})}{w\log2}
\]
by Brun–Titchmarsh on the interval of length \(mT\) starting one
below the first label, since \(q/\varphi(q)<1+2^{-492}\).
For a good q and a fresh uniformly chosen block, the sharper bound is
\[
 \mathbb E\delta\le p_*=
 \frac{2(1+2^{-492})(1+2^{-48})}{N\log 2}.
\]
The latter estimate averages over blocks. When using it, grant success
on the exceptional step with probability at most \(2^{-38}\).
[Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708)
· [Step discrepancy](grid_select_fourier.md#full-interval)

## A uniformly thinned catalog

Fix a catalog of F frequencies. Draw a uniform subset of exactly
s frequencies without replacement. We may choose the weights and
trim that subset after seeing which frequencies survived. For a fixed
block let \(x_i\) be the vector with entries
\(T^{-1/2}\exp(2\pi i k\theta_i)\) on the prime positions.
Each vector has squared norm \(\delta\). The largest possible ideal
prime mass on a subset J equals
\[
 \lambda_{\max}\left(\sum_{i\in J}x_i x_i^*\right).
\]
A block with no primes contributes zero. On the full catalog the
additive large sieve, including all T rows before restricting to
primes, gives an operator norm bound \(1+D^2/T<2\) for this sum.
Here we use the inequality for frequencies at spacing \(\sigma\)
with constant \(T+1/\sigma\).
[Large sieve](https://doi.org/10.1112/S0025579300004708)

Suppose \(1\le s\le F\,2^{-h}\) with \(h\ge130\). Independently include
each index with probability \(2s/F\). The expected positive matrix
has norm at most \(4s/F\le 2^{2-h}\). The scalar Chernoff bound gives
probability at least \(1-\exp(-s/4)>1/5\) of getting at least s indices.
Conditional on that event a uniform s-subset of the included indices
is uniform on the original catalog. Removing indices decreases the
matrix in positive semidefinite order. Applying matrix Chernoff to
the independent sum therefore gives, for \(t=0.048\),
\[
 \Pr\left(\max_c A\ge t\right)
 \le 5T\left(\frac{e\,2^{2-h}}{t}\right)^{t/\delta_w}.
\]
The factor T bounds the row dimension. The exponent uses the individual
matrix norm bound \(\delta_w\).
[Tropp, Corollary 5.2](https://arxiv.org/abs/1004.4389)

The full dyadic interval has width in bits at most
\(N-511\cdot216697-1=221460642\) because \(q\ge2^{511\cdot216697}\).
There are at most \(2^{221460642-w}\) aligned blocks. A union bound
gives these upper bounds on the base-two log of the exceptional
probability, with entries rounded upward.

| b | h | One fixed block | Any aligned block |
|---:|---:|---:|---:|
| 110,600,000 | 130 | −3,591,274 | −3,330,792 |
| 16,146,276 | 130 | −524,283 | 0 |
| 16,146,276 | 1,024 | −240,655,568 | −51,487,638 |

The last column allows selection of a block after seeing a single
random support. It also allows one uniform support per block on a
preassigned catalog for that block, regardless of dependence between
blocks. The zero entry uses the trivial probability bound one.
If a block and catalog are fixed before each fresh support draw,
the one-block probability applies conditionally. Trying K such
supports and retaining the best costs a union bound over K.
For a support outside the exceptional event the 14-draw upper bound at t is
\(1-(1-U(t))^{14}<0.497754\). The exceptional probability must be
added when averaging over sampled supports. Deliberately selecting
a structured set of frequencies from the full catalog follows a
different distribution.

## Repeated differences in deliberately chosen supports

Set \(B=2^{80}\). Let r be the largest count of ordered differences
\(\theta_i-\theta_j\bmod1,\ i\ne j\) in any half-open arc of
length \(B/T\), including multiplicities. Sort the differences on
\([0,1)\), and color their indices modulo r when \(r>0\).
Within one color successive points are at least \(B/T\) apart. The
gap across zero also suffices because of the original spacing.

The diagonal terms in \(|f|^2\) sum to one. Apply the large sieve
separately to each color of the remaining terms and use
Cauchy–Schwarz across colors. This gives
\[
 \frac1T\sum_k (|f(k)|^2-1)^2
 \le r(1+1/B)\sum_{i\ne j}|c_i c_j|^2
 \le r(1+1/B).
\]
It also holds for a single frequency with \(r=0\).
Cauchy–Schwarz on I now gives
\[
 A\le\delta+\sqrt{\delta(1+1/B)r}.
\]
If every chosen support meets the same cap on r, the right side
is concave in \(\delta\) and we may substitute \(p_*\) on a fresh
uniform block. Including step failure, the 14-draw bound is below
0.131% for \(r=1\), and below 49.999954% for \(r=268637\).
For \(b=110600000\), substituting \(\delta_w\) instead excludes
\(r\le89440\) even for a block selected after inspection.
These are necessary concentration conditions. Many repeated differences
alone give no guarantee of finding a prime.

## Translated periodic grids

Let a group of frequencies lie in
\(\alpha+\frac1P\mathbb Z\bmod1\) for one integer
\(1\le P\le2^b\). The phase from \(\alpha\) drops out of
\(|f(k)|^2\), which has period P. Each class of k modulo P has at
most \(J=\lceil T/P\rceil\) labels, in one progression modulo mP.
A nonreduced class contains no prime because all prime factors of
mP are below X. In a reduced class Brun–Titchmarsh on an interval of
length \(mPJ\) gives at most \(2mPJ/(\varphi(mP)\log J)\) primes.
Parseval over a full period gives
\[
 A\le C(P)\sum_{i\ \mathrm{in\ group}}|c_i|^2,\qquad
 C(P)=\frac{2mP}{\varphi(mP)}\frac{PJ}{T\log J}
\]
for a wave supported in the group.

Allow overlapping groups g with nonnegative fractional cover
weights \(\lambda_g\) and \(\rho_i=\sum_{g\ni i}\lambda_g\ge1\).
Form \(f_g\) using coefficients \(c_i/\rho_i\) restricted to g.
Then \(f=\sum_g\lambda_g f_g\). The triangle inequality for the
prime-row norm followed by Cauchy–Schwarz gives
\[
 A\le\left(\sum_g\lambda_g C(P_g)\right)
       \left(\sum_i |c_i|^2/\rho_i\right)
 \le\sum_g\lambda_g C(P_g).
\]

For the two widths below, put \(z=\log((b+1)\log2)\). The
Rosser–Schoenfeld bound gives
\(2P/\varphi(2P)\le e^\gamma z+2.51/z\).
Its right side increases from \(2P=64\) onward when evaluated at
\(\log\log(2P)\). Smaller integers have at most three distinct prime
divisors, giving ratio at most \(15/4\). With
\(mP/\varphi(mP)\le(1+2^{-492})\,2P/\varphi(2P)\), we obtain
\[
 C(P)\le \frac{2(1+2^{-492})(e^\gamma z+2.51/z)
                      (1+2^{b-w})}{(w-b)\log2}.
\]
[Rosser and Schoenfeld, Theorem 15](https://doi.org/10.1215/ijm/1255631807)

| b | Upper bound per group | Total cover weight ruled out for 50% in 14 draws |
|---:|---:|---:|
| 110,600,000 | \(8.47184\cdot10^{-7}\) | up to 57,018 |
| 16,146,276 | \(5.19354\cdot10^{-6}\) | up to 9,300 |

These estimates apply separately on every aligned block. Any single
denominator is one such group. Several denominators can share a group
when their least common multiple is small enough, and only frequency
differences have to lie on the periodic grid. To evade all three
tests with a sparse construction, one could seek structured frequencies
with many repeated differences across many different periods.

## Finite verification

On the [same 16,384 verified labels](grid_select_fourier.md#small-checks)
the replay split the interval into four blocks of 4,096. For each
of the 286 triples of reduced frequencies through denominator seven
it computed the optimal prime mass by the largest eigenvalue of
the prime-row Gram matrix. All 1,144 cases satisfied the difference
bound, using \(B=16\) on this scale. In each block the best triple
achieved 19.50% to 20.10% from raw fractions of 11.94% to 12.33%.

For frequencies \(0,1/3,1/5,1/7\), three overlapping groups of
periods 15, 21 and 35 with weights \(1/2\) covered the support.
The four optimal masses ranged from 20.04% to 20.93%.
The corresponding exact count bounds were between
36.40% and 40.02%. A common translation by \(1/13\) preserved each
Gram matrix to within \(10^{-11}\). The large-width calculations
use 192-bit interval arithmetic. The run took 1.18 CPU seconds
on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_select_sparse.py
~~~

