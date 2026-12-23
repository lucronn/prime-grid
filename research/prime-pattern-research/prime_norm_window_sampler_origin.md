# One integer cubic across the entire sample

With four random coefficients and **7,500,000** positions, a
single unwrapped polynomial permits a conditional discovery floor
above .50270166 at the same final screening exponent 72,000,000
as the [300-line cubic design](prime_norm_window_sampler_cubic.md).
That schedule used 9,830,100 positions, 219,000,288 random bytes
and three proofs. This design uses 109,500,064 bytes and **four**
proofs. The extra proof leaves about 3.13 million seconds to
obtain the screen. Its production cost is still open.

## Construction

Use the [straight-line wheel](prime_norm_window_sampler_bulk.md)
with \(H=332192840,\ D=3^{69863450},\ Y=8\cdot3^{209590327}\),
\(W=2^{20},\ m=8D\prod_{5\le p\le W}p,\ K=2^{219000000}\).
Take the first \(o\ge Y\) that is five modulo eight, two modulo
seven and one modulo \(m/56\). Independently draw \(a,b,c,d\)
uniformly from the integers in \([0,K)\). For \(0\le i<N\le2^{24}\)
use
\[
 n_i=o+m\{a+(b+1)i+ci^2+di^3\}.
\]
The extra one makes the labels strictly increasing even for
all-zero words. There are zero prior exclusions. Since
\(\log_2 m<3+110730949+2^{21}\), even an index of \(2^{75}K\)
leaves \(10^{99999999}<Y\le n_i<2Y<2^H<D^3\).
The [seventh-root primary and independent replay](prime_norm_window_turns.py)
apply. For any prime beyond the wheel the whole draw has one
cubic congruence. There are at most three residue classes of
hits unless every coefficient vanishes modulo that prime, in
which case all positions are hit. These statements concern
the structure of the input and give no runtime guarantee.

Request the exact set of positions surviving through \(2^\ell\).
Select up to four of them in uniformly random order without
replacement, stopping upon a successful proof and replay. Each
rank uses a fresh 128-bit word reduced modulo the number left.
Charge at most \(4N/2^{128}\) for finite sampling.

## Joint rates without independent positions

Write \(V=\varphi(m)/m\), bounded by \(V_-=.04049846092781\)
and \(V_+=.04049846092782\) as in the
[wheel calculation](prime_norm_window_sampler_log.py).
Set \(C=(1+1/W)^3,\ \epsilon=2^{-120}\), and
\[
 l=\frac1{V_+H\log2},\qquad
 u=\frac{C}{V_-(H-34)\log2},\qquad
 g=\frac{C}{V_-S_*}-l .
\]
Here \(S_*\) is the [smooth harmonic lower bound](prime_norm_window_sampler_smooth.md)
through \(R=2^{109499900}\) with smoothness limit \(2^\ell\).

Fix events on \(t\le3\) previous distinct positions \(j\), each
requiring either a prime or a surviving composite. Let \(E\)
be their intersection. Split the integer coefficient box into
lines along the coefficient vector of
\(Q(X)=\prod_j(X-j)\), padded with zeros. The top coefficient
is one. On each line the box gives a consecutive integer interval,
the previous labels are fixed and the new label at \(i\)
advances by \(mQ(i)\). A line starts where the predecessor
leaves the box, giving at most
\(\|Q\|_1 K^3\le\prod_j(1+j)K^3\le 2^{24t}K^3\) lines.

On a line satisfying \(E\), every prime in \(Q(i)\) divides an
address difference. The current residue agrees there with the
corresponding earlier label, which survived beyond \(2^{24}\).
Thus the progression is a unit class. Each gap introduces at
most one prime above \(W\), so its new wheel density is at
least \(V/C\). Extend the endpoints to give total interval
length equal to the absolute step times the number of terms.
Both endpoints lie between \(2^{H-34}\) and \(2^H\).
Under Dirichlet GRH the [prime count error](quadratic_line_radius_strip_grh.md)
is below \(2^{H/2+30}\) per line. After averaging over all
draws it is below \(2^{H/2+102}/K<\epsilon\). Consequently
\[
 l\Pr(E)-\epsilon\le\Pr(E,\ i\text{ prime})
       \le u\Pr(E)+\epsilon .
\]
At fixed \(b,c,d\) the first inequality with an empty history
gives over \(2^{218999976}\) prime starts per address.

For the surviving composite recursion only \(t\le2\) is
needed. The smooth majorant has additive endpoint cost at
most \(R^2(1+2\log R)\) per line, even on very short lines.
After averaging, its contribution is below
\(2^{48+28}R^2/K<\epsilon\). Subtracting the lower prime
count gives
\(\Pr(E,\ i\text{ surviving composite})\le g\Pr(E)+2\epsilon\).
The estimates are additive, so no lower bound on the probability
of the conditioning event is needed.

## Selecting four survivors

Let \(A,F\) count primes and surviving composites. The first
four Bonferroni terms give a lower bound \(B\) on the probability
of at least one prime. For \(r=1,2,3,4\) put \(v_r=l\) for
odd \(r\) and \(v_r=u\) for even \(r\). Then
\[
 B=\sum_{r=1}^4\binom Nr\left((-1)^{r+1}v_r^r-2\epsilon\right).
\]
The error follows by iterating the joint bounds, since \(u<.001\).
If \(A\ge1\) the chance of missing all primes is largest
for \(A=1\) at fixed \(F\). It vanishes for \(F<4\).
Otherwise it is at most
\((F-3)/(F+1)\le F(F-1)/60\), by
\((F-4)(F-5)(F+9)\ge0\).
Charge this loss only on nonempty prime sets using
\[
 \frac{\mathbb E[A F(F-1)]}{60}
 \le\frac{N(N-1)(N-2)}{60}(u g^2+4\epsilon).
\]
The last step applies the prime bound once and the surviving
composite bound twice. This gives a delivery requirement for
one global set without assuming any order independence of the
arithmetic labels.

| Slots | Exponent | Presence floor | Miss debit upper | Net floor | Seconds left per slot |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8,388,608 | 57,000,000 | .58899539 | .08650760 | .50038580 | .37323 |
| 7,500,000 | 72,000,000 | .55011997 | .04531631 | .50270166 | .41757 |
| 7,200,000 | 109,499,900 | .53593816 | .03173027 | .50210589 | .43501 |

Include .002102 plus \(2^{-60}\) execution and arithmetic
debits and the finite-rank loss. The [calendar](prime_norm_window_sampler_stages.md)
reserves 75 days, 10,800 setup seconds, 120 input seconds,
.001 seconds per position, four primary proofs and one replay
at the projected .0066899224 T4 seconds per square equivalent.
The middle line leaves 3,131,815.86 seconds. Even assigning
all remaining time to one visit per prime between \(2^{32}\)
and \(2^{52}\) would allow less than 25.07 ns per prime in
every case by the [prime count bound](prime_norm_window_sampler_cubic.md).
An explicit loop to the final exponent exceeds the calendar
even granting one visit per nanosecond. The reduction in
random input and positions gives no demonstrated end-to-end gain.

## Replay

The [small replay](prime_norm_window_sampler_origin.py) checked
630 labels against FLINT and both proof paths, including 117
primes. For every history of at most three of six addresses,
the line partition covered all 625 coefficient vectors exactly
once. There were 22,930 lines, 20,960 singletons, 157,500
address checks and 900 count-pair checks. A synthetic sequence
of 65,536 forward differences at one 32-bit modulus took
.008945 CPU seconds. This measures only a miniature scalar
update. The complete offline low-priority run took .56 M4 CPU
seconds, .59 wall seconds and 77,185,024 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_origin.py
~~~
