# Site budgets on the widest odd step

## Protocol · 2026-12-20

Use the [single-correction draw](prime_norm_window_wheel_extension.md)
with \(s=221461820,\ M\ge2^s,\ Y=M\), the 6,046,252
wheel primes from 5 to 105,250,000 and no prior exclusions.
Count every signed representation, including even cancellations.
For each rank and each rank interval predict mean
\(\pi\Gamma_2/\sqrt{18}\) per position to within \(2^{-410}\).
Use Bonferroni orders 127 and 128 for the forbidden wheel
divisibilities. Check the CRT at zero conic targets, including
split and inert primes. Price rounding on the actual elliptical
annulus before normalizing by the passing count.

Extend the [first wheel mean](prime_norm_window_annuli.md)
using the signed reciprocal sum and second-order correction
for the extra primes in bounded segments. Check their count
and unsigned reciprocal sum against the earlier census. Test
the local counts, CRT, Bonferroni brackets, exact tiling
including a repeated wheel prime and ellipse rounding on
small starts. A wrong local sign or omitted gcd test must
change some result.

Compare generating the whole list with stopping at the
first successful start. Retain the original whole-start
parity rule, then allow a list to expose every individual
rank parity. Compare the 35-start order and short starts
first. As a sensitivity check use equal-length independent
starts of 32,768 through 262,144 ranks in increments of
8,192, up to 256 starts and \(2^{24}\) positions. Charge
all setup and position costs even when stopping. Use
Markov caps for .50 net after all debits, 4,700 seconds
per start as a sensitivity and the same proof and replay.
Compare total modeled elapsed times at one second per
site on matched draws. Check the stopped mean formula
on finite independent draws with within-start dependence.
Distinguish conditional budgets from measured search savings.

Use one low-priority offline M4 thread, small controls
and a segmented census. No target labels, model fitting,
predictive holdouts, GPU or cloud.

## Result

On the widest draw the mean number of true signed sites
per rank lies in
\[
      (0.9999920221175,\ 0.9999920221636).
\]
Thus the 35 starts with 8,650,752 positions have mean
between **8,650,682.98531 and 8,650,682.98572**. This
counts every site before parity cancellations, including
all composite labels. The mean bound is unconditional
for the uniform accepted law.

A complete list gives every rank parity in a start. Under
the same prime and proof assumptions it permits stopping
at the first start containing any odd rank. At 50% modeled
net odds the 35-start output cap falls from 71,055,608
to 45,865,100 sites with short starts first. At an assumed
one second per site including acquisition and 4,700 seconds
of setup per start, the matched charged calendar falls
from 2.62085 to 1.82261 years, **30.46% or 1.438×**.
No site locator has demonstrated the assumed cost.

## Counting the actual annulus

Use \(r=166096404,\ T=2^r,\ X=T^2,\ A=2^{110730963}\).
The odd step \(M\ge 2^{221461820}\) has radical \(W=W_2\),
the product of primes from 5 through 105,250,000. Put
\(B=M/\varphi(M)=W/\varphi(W)<12\).
For \(F=2x^2+x+9z^2-2z\) the levels are
\(t_i=b+A(u+iM)\) with \(0\le u<M\) uniform subject
to the label being a unit at \(W\). Any \(n\) consecutive
ranks starting at \(j\) tile the annulus
\[
       b+jAM\le F<b+(j+n)AM,\qquad F=b\bmod A .
\]
Every such point determines its unique pair \((u,i)\).
Keep the points with \(\gcd(72F+17,W)=1\) and divide by
\(\varphi(M)\). The [wide endpoints](prime_norm_window_wheel_extension.md)
make both energy clips automatic. The area of this
annulus is \(\pi nAM/\sqrt{18}\), by completing both
squares. The calculation includes single ranks at any
allowed position, and uses no independence between ranks.

For a wheel prime \(p\) let \(\chi_p=(-2/p)\).
The forbidden event \(72F+17=0\bmod p\) has
\[
  c_p=p+(p-1)\chi_p,\qquad
  \lambda_p=c_p/p^2,\qquad
  1-\lambda_p=(1-1/p)(1-\chi_p/p).
\]
Indeed the affine coordinates \(3(4x+1),9z-1\)
are invertible and their form is \(a^2+8b'^2\).
Its zero set is two lines meeting once in the split
case and one point in the inert case.

Take any squarefree divisor \(d\mid W\) containing at
most 128 primes. There are \(c_d=\prod_{p\mid d} c_p\)
pairs of forbidden residues by CRT. For each pair, the
vertical coordinate ranges over one class modulo \(d\).
At each actual vertical integer there is one horizontal
class modulo \(Ad\), by the odd difference quotient of
\(2x^2+x\) and the coprimality of \(A,d\). Each sublevel
contributes a horizontal count within one of its section
length divided by \(Ad\). There are at most \(T+1\)
vertical integers. The section length is unimodal of
height at most \(T\), so summing on the vertical
progression differs from its integral divided by \(d\)
by at most \(2T\) before dividing by \(Ad\).
Subtracting the two sublevels gives the count
\[
       \frac{\pi n M}{\sqrt{18}}\prod_{p\mid d}\lambda_p
                         \quad\text{within }10T c_d .
\]
This argument keeps the full wheel in the rank step
while completing only the selected divisibilities.

Use odd and even Bonferroni truncations through 127
and 128 factors. There are at most
\((6046252+1)^{128}<2^{2944}\) terms, each with
\(d^2<2^{6912}\). The combined absolute rounding
before normalization is below \(2^{9860}T\).
After division by \(\varphi(M)\) it is below
\(2^{-55355000}\). The bracket of the area factors
has width at most
\[
 \frac{(\sum_p\lambda_p)^{128}}{128!}
    \le\frac{(2\log B)^{128}}{128!}
    <\frac{5^{128}}{128!}<2^{-418}.
\]
Here \(\lambda_p\le2/p\) and
\(\sum_{p\mid W}1/p\le\log B\). The complete product
lies between the two area factors as well. Therefore,
with \(\Gamma_2=\prod_{p\mid W}(1-\chi_p/p)\), the
mean is within \(n\,2^{-410}\) of
\(\pi n\Gamma_2/\sqrt{18}\). The ranks, step repetitions
and selection of \(j\) do not change the error estimate
for any fixed interval.

## Extending the earlier mean

The [earlier wheel calculation](prime_norm_window_annuli.md)
bounds the coefficient through \(2^{25}\) by
.9999847023904 and .9999847024338. Expand these endpoints
by \(10^{-29}\) to cover the old annulus error. On the
3,982,565 additional primes use \(D=2^{62}\) and compute
\[
 \sum -\chi_p\lfloor D/p\rfloor=33759312306883,\qquad
 \sum \lfloor D/p^2\rfloor=5260382066 .
\]
The signed logarithmic correction is the first sum minus
half the second, divided by \(D\), with absolute error at
most \(3m/(2D)+m/2^{75}\) for \(m\) additional primes.
The last term bounds all powers from the third onward.
The unsigned numerator at \(2^{56}\) was
4,602,886,202,985,299, agreeing with the
[independent wheel census](prime_norm_window_free_period.md).
The replay uses 65-digit decimal arithmetic and an
additional \(10^{-45}\) margin. The quoted endpoints
are rounded outward.

## Output-sensitive calendars

Keep the one-proof model, no prior exclusions and the
[wide prime estimates](prime_norm_window_wheel_extension.md)
under Dirichlet GRH. Put
\[
 p_-=\frac{14288242377}{10^{17}},\quad
 p_+=\frac{14288242912}{10^{17}},\quad
 k_2=12.000099 .
\]
For a start of \(n\) positions a lower bound on the
probability of containing at least one prime is
\[
 q_n=n(1-10^{-6})p_--k_2 n(n-1)p_+^2/2 .
\]
This uses \(1_{j>0}\ge j-j(j-1)/2\) at every prime
count \(j\). For the whole-start parity rule remove
the division by two. This latter bound is slightly
weaker than the original due to using \(p_+\) in the
quadratic loss. A list of actual sites supplies every
rank parity by bit toggles. Even when the whole count
is even, a first odd rank gives a prime off the charged
false-mark event. Stop at the first successful start,
including all its sites in the cost. The 50-answer
tree is a comparison on the same population. A site
list supplies more information than its 50 binary replies.

For lengths \(n_j\) let \(D_j=\prod_{i<j}(1-q_{n_i})\),
\(N=\sum n_j\), and let \(m_+\) denote the mean upper
bound. For the accounting rule that stops on the prime
event, reaching a start is independent of that start's
entire cost. Therefore
\[
 E_{\rm all}\le m_+N,\qquad
 E_{\rm stop}\le m_+\sum_j n_j D_j .
\]
This allows arbitrary dependence between the number of
sites and the presence of primes in the same start.
The actual rule agrees with the ideal rule off the
debited exceptions. Ordering by decreasing \(q_n/n\)
minimizes the stopped upper bound by exchanging neighbors.
Here that means shortest first.

Let \(g\) be the number of starts. Before list overflow
use the lower bound
\[
 U=1-\prod_j(1-q_{n_j})-.002002-N2^{-23}p_+
                              -2^{-59}-2^{-259}.
\]
The fixed losses cover execution, false marks, seed,
proof guard and digit tails. The exact integer levels
have no cyclic aliases. At \(g\le256,\ N\le2^{24}\),
the seed loss is at most \(2^{-78}\), and the remaining
bounds follow from the wide schedule. For either work
bound \(E\) take \(C=\lceil E/(U-.50)\rceil\) with
the additional numerical cushion in the replay. Abort
if another site is needed after \(C\). Markov's inequality
leaves at least .50 net even if every overflow would
otherwise have succeeded.

| 35-start rule | Pre-cap net floor | Mean stopped upper | Full cap | Stopped cap |
| --- | ---: | ---: | ---: | ---: |
| Whole parity, long first | .50045359 | 6,319,676 | 19,071,480,777 | 13,932,492,150 |
| Whole parity, short first | .50045359 | 6,255,035 | 19,071,480,777 | 13,789,983,071 |
| Any odd rank, long first | .62174525 | 5,612,628 | 71,055,608 | 46,101,407 |
| Any odd rank, short first | .62174525 | 5,583,859 | 71,055,608 | 45,865,100 |

The fixed schedule has 32 starts of 262,144 ranks,
one of 131,072 and two of 65,536. At the assumed
4,700 seconds per start, the annual allowance per
returned site for the last row is .28013 seconds
for a full list and .43399 seconds when stopped.

For the equal-length grid, use 32,768 through 262,144
ranks by 8,192 and every start count up to 256 satisfying
the position cap. The best full-list allowance was
.48244 seconds per site at \(209\times57344\), a cap
of 39,557,504. The best stopped allowance was **1.11982
seconds per site** at \(256\times65536\), a cap of
16,840,657 and pre-cap floor .89494793. This latter
draw uses 16,777,216 positions and up to 7,086,781,184
input bytes. The estimate assumes the same .002002
execution debit at that total scale.

For a price \(\tau\) seconds per returned site the
charged time in seconds is
\[
  75\cdot86400+1+4999094.86+4700g+.0010003N+C\tau ,
\]
with unrounded power costs used in the replay. This
charges the deterministic base-3 primary, independent
base-6 replay, one CPU second and all preparation and
position charges even on early termination. The price
must cover finding, returning and decoding the sites,
certifying empty regions, metadata, transfers and all
unpriced work within the cap. For the stopped-grid
winner, at \(\tau=1\) the full and stopped calendars
at .50 are 1.74849 and .93606 years, a 46.46% reduction
or 1.868× on the same inputs. Using 138,222 years
from the [direct projection](prime_norm_window_reciprocal.md)
as an illustrative comparison, the stopped price breaks
even near 259,013 seconds per site. The underlying
hardware rates and site discovery method would both
need validation for a measured comparison.

## Replay and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_sitecost.py
~~~

The [replay](prime_norm_window_wheel_sitecost.py) checked
76 CRT bands, 37 inclusion-exclusion brackets, 9,655
passing sites and 62 exact stopped laws. Omitting the
gcd test added 2,681 sites. Reversing the character sign
failed at all six test primes. The second run added an
explicit cushion to the prior mean and printed the year
comparisons. Both offline M4 runs used .60 CPU and .81
summed wall seconds, with 41,025,536 bytes peak RSS.
These checks validate the small counting identities.
A physical output-sensitive search has yet to be timed.
The next test is an independent upper bound on the tail
of total site count, to reduce the Markov debit without
assuming independence of ranks or charging only odd sites.
