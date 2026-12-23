# How much does faster screening save on one progression?

At a screen through \(2^{50}\), this sampler's budget for a 50% chance of
a certified prime lies between **2,585,535 and 2,585,690 long tests**,
under the prime-distribution estimates below. The sufficient cap fell
by **1,656 tests (0.0640%)** from the
[256-start calculation](grid_order_new_theta36_rowstripes.md). The two
caps refer to different sampling rules. Their difference measures the
change in the sufficient bound.

Adjusting the number of proposals to the slope now saves 42.60% of
raw proposals while retaining that cap. For this draw a predictor
using the full first-strike map has a 3.699% discovery ceiling in
731 choices under the stated information limits.
[Adaptive count and map analysis](grid_order_new_theta36_axisrank.md)

A separate [parity approach](grid_order_new_theta36_axisfive.md)
replaces the long tests by an exact weighted sum at a very large
index, with one final proof. Address selection takes about 0.1 CPU
seconds for the full sample. Efficient evaluation of the sum remains open.

Even granting free screening, a 365-day T4 allowance covers 731 tests
if each of \(N-1\) squares writes N bits at 320 GB/s. The discovery
probability for the stated draw then stays below **0.01960%**.
Exhausting the necessary cap costs 3,534.14 T4-years in that model.
These charges omit reads, arithmetic, setup and verification. Sharing
intermediate states or changing the selection rule needs a separate
calculation. The [direct Mersenne projection](grid_census.md) uses
different candidates, probabilities and timing assumptions.

## Two steps measured together

The earlier [single progression](grid_affine_depth.md) already used one
strike residue per prime. Here a fixed slope survives a redraw of the
start, and a sparse sample avoids a full line mask. The implementation
combines [paired coefficient reductions](grid_order_new_theta36_axisreduce.md)
and an [early stop in Euclid](grid_order_new_theta36_axispass.md).
[Checks and interval calculation](grid_order_new_theta36_axis.py)

For \(T=2^{44}\), I passed the paired residues for 131,072 consecutive
primes below \(2^{50}\) to all seven strike methods. The synthetic
coefficients measured 332,192,811 and 332,192,735 bits, using
\(q=2^{110948863}-1\) for inexpensive input generation. All methods
agreed with Python inverses on **2,113 hits and 128,959 misses**.
Direct remainder checks sampled every 8,191st prime. The synthetic
step supplies a size control. The probability calculation requires
the separate certified draw below.

| Operation | CPU nanoseconds per trial prime |
|---|---:|
| Reduce both coefficients in one batch | 19,338.455 |
| Find first strike by one-column row search | 285.416 |
| Find first strike by fastest full inverse | 43.106 |
| Find first strike by fastest partial inverse | 35.103 |

On one low-priority M4 thread the reduction was timed once. The
strike times are medians of five shuffled passes. The partial inverse
was 1.23 times as fast as the best full inverse on this block.
Including the common reduction, the ratio fell to **1.00041**.
This sums the two kernel timings and excludes generating trial primes,
buffer preparation, marking, long powers and proofs. The separate
[block-size experiment](grid_order_new_theta36_axisreduce.md#measured-cost)
found a large gain from batching compared with individual divisions.
A fixed rate of 21.188 microseconds per pair extrapolates to 22.5
CPU-years just for reductions through \(2^{50}\). Larger batches
and different hardware may change this estimate.

## Draw and cost

Use \(N=332192810,\ X=2^N,\ D=\lceil X/q\rceil,\ R=\lfloor D/2^{70}\rfloor\).
Generate q by either [capped certified chain](grid_order_new_theta36_screenyield.md#choosing-the-progression).
Then \(D>2^{221243946}\), \(q^3>2^{N+44}\), and every prime factor
of q exceeds \(2^{64}\). Choose \(V\) uniformly in \([1,R]\).
Keep V and draw \(Z\) uniformly in \([0,D)\) until \(\gcd(A,V)=1\),
aborting after 4,096 unsuccessful attempts. Set
\[
 A=1+q(D+Z),\qquad B=qV,\qquad n_i=A+iB,\quad 0\le i<T=2^t.
\]
Use \(36\le t\le44,\ 44\le y\le64,\ Y=2^y\).
All positions satisfy \(X<n_i<3X\) and have 100,000,001 digits.
A common divisor of A and V would make every position composite.

Draw 170,000,000 independent uniform addresses with replacement.
Keep each address only on its first occurrence, in proposal order.
Eliminate labels divisible by any prime through Y. Test up to r distinct
survivors in order, stopping at the first base-two Euler pass. At that
position use one independent uniform base in \([1,n_i-1]\) for the
[order and discriminant proof](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime).
A failed proof ends the attempt. Success means returning a prime with
a certificate. Award priority and publication are separate.

Each trial prime p dividing V strikes nothing. Otherwise its only
strike class is \(-A/B\bmod p\). The reduced replay checks primes
through 97 by one primorial gcd per sampled address, then looks up
the remaining strikes in the sampled set. An upper bound on enumerated
strike visits is \(\pi(Y)+T\log C_Y\), using
\(C_Y=\prod_{p\le Y}(1-1/p)^{-1}\). At \(T=2^{44}, Y=2^{50}\) this
is below \(1.061\cdot10^{14}\). A full mask would cost 2 TiB.
The raw addresses at eight bytes each take 1.36 decimal GB before
indexing and bookkeeping. The sparse approach still pays for visiting
the strike classes, including addresses absent from the sample.

| \(t\) | \(y\) | Necessary cap | Sufficient cap | Dense write years at sufficient cap |
|---:|---:|---:|---:|---:|
| 36 | 50 | 2,579,557 | 2,589,533 | 3,539.61 |
| 38 | 50 | 2,584,058 | 2,586,638 | 3,535.65 |
| 40 | 50 | 2,585,183 | 2,585,916 | 3,534.67 |
| 42 | 50 | 2,585,465 | 2,585,735 | 3,534.42 |
| 44 | 44 | 2,938,088 | 2,938,304 | 4,016.34 |
| 44 | 45 | 2,872,801 | 2,873,005 | 3,927.08 |
| 44 | 46 | 2,810,352 | 2,810,545 | 3,841.71 |
| 44 | 50 | 2,585,535 | 2,585,690 | 3,534.36 |
| 44 | 56 | 2,308,524 | 2,308,641 | 3,155.66 |
| 44 | 60 | 2,154,628 | 2,154,727 | 2,945.28 |
| 44 | 62 | 2,085,126 | 2,085,217 | 2,850.26 |
| 44 | 64 | 2,019,967 | 2,020,052 | 2,761.19 |

From \(y=50\) to 64, the sufficient count drops 21.88% while the
number of trial primes increases over 12,700 times. Processing all
trial primes in a year would require over 1.061 million per second
at 50 bits and 13.49 billion per second at 64 bits. These counts
use [partial summation above \(2^{28}\)](grid_order_new_theta36_rowjump.md#how-often-a-prime-requires-any-row-work).
The native strike timings cover primes below \(2^{62}\).
The last row is an arithmetic bound.

## Why a common slope can work

Condition on a good fresh q from the linked chain. Start with
independent V and Z, before rejecting any starts. Let P count prime
positions and S count positions passing the screen. Put
\[
 a=1/(N\log2),\quad v=1/C_Y,\quad
 C=\prod_{p\mid V,\ p\le Y}(1-1/p)^{-1},\quad
 H=[\text{no prime through }Y\text{ divides both }V,A],\quad F=CH .
\]
Use [bounds \(C_-\le C_Y\le C_+\)](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening).
At fixed V, \(\Pr(H)=1/C\) and \(E S=Tv\) up to absolute errors
\(2^{-820}\) per event or position. The [single-position prime estimate](grid_order_new_theta36_rowjump.md#correlations-between-rows)
gives \(1-2^{-26}\le E P/(Ta)\le1+2^{-52}\) at each V.
Whenever H fails, both P and S vanish. Thus \(PF=PC,\ SF=SC\) and
\(E F^2=E C\) up to rounding in the last identity.

For positions \(i<j\), write \(d=j-i,\ k=D+Z+iV\). Enlarge the k
interval to \([D,2D+iR)\), a factor at most \(1+T2^{-70}\).
For each prime \(1+qk\), the second label varies in a reduced class
of modulus qd as V varies. Here \(d<T<2^{60}\) and \(qR>X/2^{71}\).
The [simultaneous estimate](grid_order_new_theta36_reuse.md#simultaneous-prime-estimates)
and [small-modulus exception](grid_radial_smooth_pnt.md) give relative
endpoint error at most \(6\cdot2^{71-143}+2\cdot2^{44+71-160}\).
With \(q/\varphi(q)<1+2^{-492}\), the pair probability is at most
\[
 a^2(1+\epsilon)\frac d{\varphi(d)},\qquad
 1+\epsilon=(1+T2^{-70})(1+2^{-52})(1+2^{-43}).
\]
If the single possible exceptional conductor \(f>f_0=25878772920\)
divides d, use Brun–Titchmarsh for the second prime. Its multiplier
is at most \(2N(1+2^{-492})/(221243946-71)<3.003\).
The exceptional ordered pairs have weight at most \(1/f_0\).
Allow \(4C_+/f_0\) extra in the normalized second moment.

Averaging over distinct ordered pairs with denominator \(T^2\),
the frequency of \(e\mid d\) is at most \(1/e\). Hence
\[
 T^{-2}\sum_{i\ne j}\frac{|i-j|}{\varphi(|i-j|)}
 \le\sum_{e<T}\frac{\mu^2(e)}{e\varphi(e)} \le E C+T/R .
\]
Indeed \(E C\) includes the same squarefree divisors, using
\(\lfloor R/e\rfloor/R\) in place of \(1/e\), since \(T\le Y\).
The full Euler product \(\prod_p(1+1/(p(p-1)))<2\) bounds \(E C\).

In complete periods of V and Z at a trial prime p, the two labels
are independent modulo p unless \(p\mid d\), when they coincide.
The joint survivor probability is therefore \(v^2d/\varphi(d)\).
For S, H and the joint screen, inclusion and exclusion at orders
255 and 256 costs less than \(2^{-820}\) per event. The total exclusion
mass is below \(2\log C_Y<10\), each intersection has modulus at most
\(2^{64\cdot256}\), and rounding both coordinates costs at most
\[
 10^{256}/256!+3\cdot2^{64\cdot256+71+15-221243946}.
\]

The common \(E C\) terms cancel in the squares of \(P/(Ta)-F\)
and \(S/(Tv)-F\). Now condition Z on H separately for each V,
keeping V uniform. For \(U=P/(TaC), W=S/(TvC)\), the conditional
squared errors divide the unconditional ones at each V by
\(C^2\Pr(H\mid V)\ge1-2^{-800}\), because both errors vanish off H.
The resulting bounds are
\[
 \begin{aligned}
 E(U-1)^2 &\le D_P=\frac{1+2^{-52}}{Ta}
   +2(\epsilon+2\cdot2^{-26})+4C_+/f_0+2^{-600},\\
 E(W-1)^2 &\le D_S=C_+/T+2^{-600}.
 \end{aligned}
\]
Also \(1-2^{-26}\le EU\le1+2^{-52}\) up to \(2^{-600}\)
and \(|EW-1|<2^{-600}\).

Full gcd conditioning removes additional lines of zero prime yield,
so can only increase discovery probability for fixed V. For an upper
bound, removing those lines changes an event probability by at most
the probability of rejection under H. Averaging over V, this is below
\[
 \frac{C_+}{1-2^{-800}}
 \left(1/Y+(1+\log R)/D\right)<2^{-37}
\]
by summing \((1/p)(1/p+1/D)\) over \(Y<p\le R\).
For any fixed V, at most \(N/y\) divisors above Y can be distinct
primes. Acceptance per redraw is at least
\(1/C_+-2^{-820}-(N/y)(1/Y+1/D)>1/81\).
Failure on all 4,096 tries costs less than \(2^{-72}\).

## Sufficient test budget

Given the line, extend the proposal stream indefinitely for analysis.
Accepted occurrences are uniform on S with replacement when \(S>0\).
If at least r occurrences are available, the first r distinct picks
or all available picks cover every distinct address among those r
occurrences. Their hit probability in the infinite stream is at least
\(1-\exp(-cU/W)\) for \(c=raC_-\), using zero when \(W=0\).
At \(W\ge0.95\) the number of accepted occurrences in the actual stream
has binomial mean at least \(m=0.95\cdot170000000/C_+\).
Charge \(400D_S+\exp(-(m-r)^2/(2m))\) for a thin line or short stream
when \(r<m\).

Put \(h(u)=1-e^{-cu},\ d(u)=cu e^{-cu}\). For \(w\ge1/2\),
the second derivative in w of \(h(u/w)\) is
\(z(2-z)e^{-z}/w^2\ge-4\) with \(z=cu/w\).
For smaller w, monotonicity and \(d(u)\le1/e\) give the same bound
\[
 h(u/w)\ge h(u)-d(u)(w-1)-2(w-1)^2 .
\]
Use \(|d'|\le c\) and Cauchy–Schwarz for the mixed term.
For h itself the worst quadratic Taylor loss about 1 occurs at zero
because \(-h''\) decreases. A lower bound for success is
\[
 1-e^{-c}-ce^{-c}2^{-26}
 -[1-(1+c)e^{-c}]D_P-c\sqrt{D_PD_S}-2D_S
 -400D_S-e^{-(m-r)^2/(2m)}-2^{-39}.
\]
The last allowance includes setup, an exceptional q, rounding, redraw
failure, a missed witness and any earlier false Euler pass. The
[fixed-base error calculation](grid_sphere_liftorder.md#uniform-error-bound-for-a-fresh-draw)
applied with interval D, then multiplied by \(81T\), bounds the
last event by \(2^{-430}\). The updated seed bounds are checked for
both q schedules in the replay.

## Necessary test budget

Allow infinitely many proposals and ignore proof failure. The first r
distinct survivors are a uniform sample without replacement. Put
\(b=aC_+,\ \rho=(r-1)C_+/T,\ w=W-\rho\).
If \(w>0\), then \(S>r-1\) and the conditional chance of a hit at
each draw given all earlier misses is at most \(bU/w\).
The chance of missing is at least \((1-bU/w)_+^r\).
For \(r\ge2\), Young's inequality applied to
\(L=(1-bU/w)_+/(1-b)\) gives
\[
 L^r\ge rwL-(r-1)w^{r/(r-1)}
 \ge 1-(w-1)^2-\frac{rb(U-w)}{1-b},
\]
using \((r-1)w^{r/(r-1)}\le(r-2)w+w^2\).
For \(w\le0\) the final expression is nonpositive, so the same miss
lower bound after multiplication by \((1-b)^r\) holds directly.
Averaging gives the success ceiling
\[
 1-(1-b)^r
 \left[1-D_S-\rho^2-\frac{rb(\rho+2^{-51})}{1-b}\right]+2^{-36}.
\]
The slack includes full gcd conditioning and the small errors above.
At \(t=44,y=50\) this ceiling is 0.49999990374 for 2,585,534 tests.
The lower bound at 2,585,690 is 0.50000005149. Both calculations
use 192-bit Arb intervals.

## Independent controls

* All 900 lines at \(q=7,D=30,T=6,1\le V\le30\) and screen through
  five gave \(E F^2=E C=147/80\), \(E(SF)=147/50\), and
  \(E S^2=1088/225\). The exact hypergeometric miss bound passed
  3,456 comparisons. Conditioning on the full gcd weakly improved
  the three-pick success chance for each slope.
* On 128 reduced progressions, 112 starts required rejection. Of
  92,160 proposals, 14,528 repeated an address. All ordered pools
  matched direct primorial gcd screening. The 10,367 distinct
  survivors across the draws included 884 primes. With a cap of
  nine tests per line the replay ran 797 Euler tests and certified
  68 primes, all independently checked by FLINT. These counts check
  the implementation. The prize-size bounds use the estimates above.

The optional full block uses Apple Clang and Homebrew GMP.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axis.py --full
~~~
