# How many boundary tests survive all small prime powers?

Each of the 191 [Pascal queries](proth_diffusion_pascal.md) has more than
\(2^{154494701}\) distinct square arguments on the [two boundaries](proth_diffusion_pascalpaths.md).
For the two opening queries the lower bound is **\(2^{154494706}\) each**.
The count includes only eligible labels, after these operations.

* Cancel the entire common interior of the two signed path sums.
* Divide each square argument by its largest power of four and
  discard all occurrences of duplicated arguments anywhere in the grid.
* Require a square modulo every power of every prime through
  210,000,000 and every [aligned prime](proth_diffusion_pascalaligned.md).

This counts locally admissible integers. Determining the parity of
the genuine squares is still open. Listing these survivors individually
is too costly. The result leaves open direct aggregate calculations
and sieves that use other information.

[Replay](proth_diffusion_pascalpaths.py) · [Earlier local test on a different grid](proth_diffusion_fareybudget.md)

## The interval

Use \(r=166096402,\ m=2r+3,\ h=2+3i,\ 0\le i<2^{26}\),
\(N=1+h2^m\). On **each sign** \(\epsilon=\pm1\), fix any
\(0\le\ell\le600000\). Starting with \(a=4^\ell b,\ u=2^\ell t\)
on the corresponding boundary, the square question becomes
\[
 t^2=F(b)=h2^{2r-1-2\ell}-b(4^{\ell+1}b+\epsilon),\qquad
 (8a+\epsilon)^2+16\cdot4^\ell F(b)=N .
\]
Restrict to
\[
 1\le b\le2^{r-2-2\ell},\qquad b=-\epsilon-4^{\ell+1}\bmod8 .
\]
Then \(4a^2+a<h2^{2r-1}\), so the residual is positive. Also
\(F(b)=1\bmod8\), which gives an odd square root to every dyadic
precision. This is an interval of \(L=2^{r-5-2\ell}\) consecutive
indices after taking the progression.

Put \(B=210000000\) and take all odd primes up to \(B\) together
with 232,534,961, 249,144,601 and 43,185,064,001. These three
are the only additional primes in the two aligned lists.
Their forbidden label residues are 204,073,650, 26,601,376 and
21,704,993,104 respectively. The middle label is excluded and
the other residues exceed the range. The [archive](proth_diffusion_cm.md)
has complete trial division through 17,183,108,573, so every prime in
the set is coprime to \(N\) for every eligible label. Denote the
product by \(Q\) and the number of primes by \(s=11601628\).

## A short interval relative to the full period

For an odd prime \(p\mid Q\), keep only **nonzero** square residues
of \(F\). Each lifts to every power of \(p\) by the simple root
criterion. The index on the progression maps bijectively to
\(x=8a+\epsilon\bmod p\). A square scaling reduces the test to
\(N-x^2\). With \(\chi\) the quadratic character modulo \(p\), the
number kept and the unnormalized nonconstant Fourier bound are
\[
 g_p=\frac{p-\chi(-1)-1-\chi(N)}2,\qquad
             |\widehat I_p(k)|\le\sqrt p+1\quad(k\ne0).
\]
Indeed the conic \(x^2+y^2=N\) has \(p-\chi(-1)\) points by the
quadratic character sum. Remove \(1+\chi(N)\) points with \(y=0\)
and divide by two. For a nonconstant frequency \(k\) in \(x\),
insert the additive character for the conic constraint and complete
both squares. The zero multiplier vanishes and the two Gauss sums
give
\[
 \chi(-1)\sum_{v\ne0}\exp\big(2\pi i(-Nv-k^2/(4v))/p\big).
\]
The fractions inside the exponential are taken in the finite field.
The classical Weil bound for a prime-modulus Kloosterman sum with
two nonzero parameters is \(2\sqrt p\). Removing the zero ordinates
and halving proves the bound. An affine unit change only permutes
the nonzero frequencies and multiplies by phases.

Let \(\rho=\prod_{p\mid Q}g_p/p\) and let \(A\) count the survivors
in the interval. Fourier inversion and the Chinese remainder theorem
give the following bound even when \(L<Q\).
\[
 |A-L\rho|\le(1+\log Q)
       \prod_{p\mid Q}\left(\sqrt p+1+\frac{g_p}{p}\right).           \tag{1}
\]
To prove this, group frequencies \(0<|k|\le Q/2\) by \(d=(k,Q)\).
At primes dividing \(d\) use the constant count. Use the nonconstant
bound elsewhere. A geometric sum over the interval, divided by \(Q\),
has magnitude at most \(1/(2|k|)\) by the sine bound. The sum over
nonzero multiples of \(d\) is at most \((1+\log Q)/d\).
Summing the resulting products over divisors proves (1).

## Certified numerical bounds

The count and sum of primes through each endpoint, including two,
were obtained by [floor-quotient sieving](sieve.py) and independently
by a segmented odd-only sieve.

| Endpoint | Count | Sum |
|---:|---:|---:|
| 105,000,000 | 6,032,696 | 307,011,790,722,811 |
| 210,000,000 | 11,601,626 | 1,182,357,709,860,117 |

In the first interval the mean prime is below \(2^{820/32}\).
In the second interval alone it is below \(2^{872/32}\).
The replay checks both by raising integers to the 32nd power.
AM-GM, including 36 bits for each extra prime, gives
\(Q<2^{306341286}\). The extra factor of two in the first
interval only enlarges this upper bound.

In (1) bound each factor by \(\sqrt p(1+2/\sqrt p)\).
The sum of \(2/\sqrt p\) is below \(4\sqrt B+6\) by including
all integers through \(B\). Using \(\log 2>0.693\) gives
\[
 |A-L\rho| < 2^{30} \sqrt Q\,\exp(4\sqrt B+6)
          < 2^{153254673}.
\]
At three, \(N=2\bmod3\) gives \(g_3=2\). At larger primes
\(g_p/p\ge(1-3/p)/2\). The product of \(1-3/p\) through \(B\)
is at least the product over all integers from 5 through \(B\),
namely \(24/(B(B-1)(B-2))>2^{-80}\). Each extra prime costs
less than one more bit beyond its factor \(1/2\). Thus
\[
 \rho>2^{-(s+83)},\qquad L\rho>2^{154494686-2\ell}.
\]
The exponent on the right is at least 153,294,686 on every one
of these 600,001 levels.

## Removing repeated arguments across the entire grid

For the unnormalized argument \(u^2\) use signed \(a'=\epsilon a\).
The map \(a'\mapsto4(a')^2+a'\) is injective modulo \(2^{2r-1}\)
since its difference quotient is odd. Every position giving a
positive residual has \(|a'|<2^{r+14}\). Thus equality between
two unnormalized arguments forces identical signed positions and
identical labels. This also handles equal normalized arguments at
the same level, including the empty position \(a'=0\).

For different levels \(\ell_2>\ell_1\), let \(k=\ell_2-\ell_1\)
and \(X_j=8a_j+\epsilon_j\), with \(X=1\) for the empty position.
Equal normalized arguments require
\[
 (X_2-2^kX_1)(X_2+2^kX_1)=N_2-4^kN_1 .
\]
The right side is odd, hence nonzero. For each ordered choice of
labels and levels, every positive divisor of its absolute value gives
at most one pair since the second factor is positive. Charge both
occurrences. All levels satisfy \(\ell<r+14\) since \(2^\ell\)
cannot exceed the square root of the unnormalized argument.
Thus the absolute value on the right is below \(2^{664385667}\).

For \(p\ge64\) use \(e+1\le p^{e/6}\). For smaller primes write
\(e=6j+i,\ 0\le i<6\), giving \(e+1\le6(j+1)\le8p^{e/6}\).
Overcounting with 63 small primes yields
\(\tau(n)\le2^{189}n^{1/6}\). There are at most \(2^{2(26+28)}\)
pairs of labels and levels. Thus fewer than \(2^{110731243}\)
occurrences need removal across the whole grid. This includes
collisions with levels outside the local count, with labels outside
the query and with excluded labels.

Subtracting the discrepancy and the full collision allowance leaves
more than \(2^{154494685-2\ell}\) distinct locally viable arguments
on **each** sign, level and eligible label. At \(\ell=0\) the
smallest query contains 37,155 eligible labels. The two openings
at 36,350,633 and 61,516,457 contain 1,399,564 and 1,198,658.
Using both signs on this level alone proves the query bounds above.

In particular, even a sampler allowed \(2^{100}\) draws on each
of the 4,798,585 eligible labels has probability below
\(2^{-154494562}\) of finding a prime's representation if every
draw is uniform among that label's full locally admissible positions
with replacement. A prime has exactly one positive pair. A union
bound suffices and draws on different labels can be correlated.
This calculation concerns sampling the surviving coordinates.
The direct Mersenne estimate stays at 165,480 T4 GPU-years before
confirmation.

## Reproduction

The replay checked all 6,282 nonzero conic parameters for odd primes
through 257 and 1,049,204 nonconstant frequencies using a numerical
Fourier transform and conjugate symmetry. Direct enumeration of
138 complete small periods covered 2,072,070 positions. It also
reloaded the archive and checked all 191 query masks. The proof
uses the exact Weil bound independently of the numerical controls.

The single-thread low-priority Apple M4 run including the separate
segmented prime-sum check took 6.45 seconds elapsed, 6.23 user
CPU seconds and 0.10 system seconds. Peak resident memory was
161,923,072 bytes. Pilot runs were additional. GPU and cloud use
was zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascalpaths.py
~~~
