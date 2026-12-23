# Prime yield from pooled scores and whole-grid Boolean predictors

On a single [768 × 16,384 cubic draw](prime_norm_window_sampler_thin.md)
with one common starting intercept, the following ceilings are
unconditional. Each concerns a prime among two proposals. All
computation and the two proofs can be free for these comparisons.

* Both [tested 32-column overlap scores](prime_norm_window_sampler_poolsample.md)
  give probability below **.000024530**, including the variant that
  disperses the columns differently for each row.
* Even if each address has its own adaptive scoring algorithm
  reading up to **229,376** positions anywhere through \(2^{40}\),
  the top two have probability below **.487457**. There is no
  required gap between scores. For 24,576 positions the ceiling
  is **.006525**.
* Give the predictor three Boolean replies per position from the
  screen through \(2^{40}\). If each output inclusion probability
  has degree at most 347,000 in this whole bitmap and is bounded
  on the cube, the probability is below **.000004753**. This
  includes 173,500 coherent single-bit queries.

All three give away every initial intercept residue at the primes
above the wheel through \(2^{25}\), the three other starting
coefficients, all displacements and wraps, fixed leading and
trailing windows of the initial intercept totaling 100,000 bits,
independent training and coins. The remaining \(219000000\)-bit
intercept is hidden apart from these observations and the specified
replies. Each result uses its own limit on access to those replies.
A predictor reading the full candidate integers or producing
further arithmetic observations needs a separate analysis.
The general joint ranking problem with unrestricted access to
the entire bitmap remains open.

## A common upper square permits signed calculations

Use \(N=12582912,\ K=2^{219000000}\), the same \(m\) and labels
as in the [panel comparison](prime_norm_window_sampler_cutscan.md).
Fix all translations and nonconstant coefficients. There are
at most \(768\cdot2^{100000+47776108}\) cells \(C\) after the
remaining early disclosures. The last number in the exponent
is the [dyadic product bound](prime_norm_window_sampler_transcript.md).
In each cell the \(J_C\) possibilities are consecutive points on
a progression, and the label at address \(i\) has form \(A_i+mx\)
in the initial intercept \(x\). Above \(2^{25}\) each address
has one strike residue per prime.

Write \(P_i\) for the indicator of primality. For a cutoff
\(2^z\) and a log level \(R\), use the same
[Selberg upper sum](prime_norm_window_sampler.md) at \(i\)
throughout a calculation, supported on squarefree denominators
through \(2^R\) whose prime factors all exceed \(2^z\). If this
sum is \(f_i\), its squared coefficient norm \(G\) is also its
value on a prime. Put
\[
 U_i=|f_i/G|^2,\qquad P_i\le U_i,\qquad
 \frac1G\le c_z(R)=\frac{e^\gamma(z\ln2+1/(2z\ln2))}{R\ln2}.
\]
This uses the harmonic lower bound for \(G\) and the
[upper bound on the inverse Euler product](quadratic_line_radius_strip_square_budget.md).
In particular \(c_{40}(R)<71.29/R\). These are mathematical
weights for an upper bound. Evaluation on actual large inputs
is unnecessary.

Consider any event on the answers to a decision tree inspecting
at most \(n<2^{25}\) distinct positions. Each inspection can
read the full list of strikes through \(2^z\). Repeated requests
and all simultaneous hits are allowed. Extend the tree to all
possible answers with the same limit. Write
\[
 M=n(z-25+.132),\quad
 D_0=219000000-47776108-100000-3L-z-2R,\quad
 T_0=\frac{L\ln(L/M)-L+M}{z\ln 2}.
\]
For \(L>M\), choose \(B\ge0\) satisfying
\[
                 T_0>B+500,\qquad D_0>B+4000.                \tag{1}
\]
We will use the following signed comparison. For each cell there
is a uniform bound \(e_C\) independent of the particular tree,
event and target, with \(\sum_C e_C<2^{-B-450}\), such that
\[
 \left|E[1_C(U_i-G^{-1})1_F]\right|\le e_C .                   \tag{2}
\]
Here \(F\) is the event, and expectation is over the original
uniform intercept. This is an absolute cell mass statement.
Using a different prime upper square for each summand could
destroy the cancellations needed below.

### Adaptive observations

In the comparison law take independent uniform intercept residues
at the remaining primes. At each prime, assign distinct tested
roots an ordinal in order of first request. One can sample a
single independent rank \(J_p\) uniformly from \(1,\ldots,p\)
and give a hit at ordinal \(J_p\). After a hit the residue is
known. Before a hit, if \(j\) different roots have been ruled
out, the next fresh test hits with probability \(1/(p-j)\).
This exactly simulates the adaptive replies. Hence the log
product of all positive primes is bounded pathwise by
\(\sum t_p[J_p\le n]\) for \(t_p=\log_2 p\). There is no
inflation of this bound from choosing the next position
adaptively.

The sum has mean at most \(M\), by the partial summation for
the panel comparison. The error allowance is \(3.3/25=.132\).
Its tail above \(L\) is at most \(\delta=2^{-T_0}\) by
the exponential bound with parameter \(\ln(L/M)/z\).
Examine replies prime by prime inside a request and stop on
the first crossing, including at most \(z\) overshoot.

On any stopped or completed record write \(D\) for the product
of hit primes. At each remaining prime let \(d_p\le n\) count
distinct excluded residues. The record has comparison weight
\(D^{-1}\prod(1-d_p/p)\) by deterministic replay. Discard prior
exclusions at hit primes because they are implied by the known
residue. For this specific record, the
[centered square for the excluded residues](prime_norm_window_sampler_transcript.md)
at log level \(L\) has normalized squared cost at most
\(\prod(1-d_p/p)/(1-\delta)\). Indeed the discarded part of
its coefficient norm is the upper tail for weights \(t_p\)
chosen independently with probabilities \(d_p/p\), dominated
by the same independent rank sum.

### Both sides of the inequality

Apply that square on the forced progression, first under the
ordinary mass and then multiplying by \(G U_i\). The latter
factor has squared amplitude norm one on frequencies disjoint
from the excluded-prime support. In both cases the frequency
denominators are at most \(2^{L+R}\), coprime to the extra step
\(D\). The [two-sided spacing estimate](prime_norm_window_sampler.md)
has absolute length error at most
\(E_*=2^{2(L+R)}(1+2(L+R)\ln2)\).
The progression has at most \(J_C/D+1\) points before the
exclusions. Summing the stopped records for \(F\), giving
all crossing records to the event, bounds either mass above by
\[
 \frac{J_C(\nu_C(F)+\delta)+(1+E_*)2^{L+z}}{K(1-\delta)} ,
\]
where \(\nu_C\) is the complete comparison law in the cell.
This uses \(D\le2^{L+z}\) and total comparison weight one.
In particular the weighted calculation includes the stopped
prefixes, even where \(U_i\) might be large.

The ordinary total cell mass is \(J_C/K\). For the weighted
one the lower spacing estimate on \(G U_i\) alone gives at
least \((J_C-E_*)/K\). Apply each upper bound also to \(F^c\).
Subtract the two comparisons, using \(G\ge1\). One may take
\[
 e_C=16\{\delta J_C+(1+E_*)2^{L+z}\}/K .
\]
The sum over cells costs below \(16\delta+2^{45-D_0}\),
which gives (2). Bounded functions follow by integrating
level sets, with a factor two for signs. For the ideal
stationary walk, average only after this comparison. Any
finite-tape coupling is charged once to the final bounded
probability and costs less than \(768\cdot2^{-128}\).

## Rank without a score-gap assumption

Give each address a score and a fixed tie rule defining a
total order. Scores can examine completely different positions.
Each score must be reproducible on its own from the allowed
data. The entire observation set can be used across the
family of scores. Include ineligible addresses in a final
tier and take the first two eligible ones, if present.

Let \(S_i\) mean survival through \(2^{40}\) and put
\(x=\sum S_i/N\). Count higher-ranked surviving addresses
by \(r_i\), starting at zero. A prime among the first two has
\(S_i=1,\ r_i\le1\). Use
\[
 a=.5005,\qquad b(x)=(2a-x)/a^2 .
\]
We have \(0<b<4,\ xb\le1\). Also
\[
 E[1/b]=E[x+(x-a)^2/(2a-x)]<.5004.
\]
Indeed the [occupancy bounds](prime_norm_window_sampler_meter.md)
put the mean of \(x\) between .49970312473 and .50035358944,
with variance at most
\((1/4+16384\cdot2^{-351})(1+\lambda)/(N(1-\lambda))\)
and \(\lambda<3.014\cdot10^{-9}\). Replace the denominator
by \(2a-1\) and maximize the resulting convex function of the
mean at the two endpoints.

With \(L_j\) the Legendre polynomials, use the endpoint kernel
from the [earlier priority calculation](prime_norm_half_lottery_priority.md)
on the scaled rank intervals,
\[
 Q_k(t)=\left(\frac{\sum_{j=0}^k(2j+1)L_j(1-2t)}
                         {(k+1)^2}\right)^2,\qquad
 W_i=S_i\int_0^1 Q_k((r_i+u)b(x)/N)\,du .
\]
On \([0,1]\), \(0\le Q_k\le1\) and
\(\int Q_k=1/(k+1)^2\) by orthogonality. The derivative of
\(L_j\) is a positive sum of lower-order Legendre polynomials
with coefficients summing to \(j(j+1)/2\), by the standard
telescoping derivative recurrence. Hence
\(Q_k(t)\ge[1-k(k+1)t]_+^2\).
For survivors the intervals are disjoint and lie in \([0,1]\).
Consequently
\[
 \sum_iW_i\le \frac{N}{b(x)(k+1)^2},\qquad
 W_i\ge w_k=(1-8k(k+1)/N)^2
 \quad(S_i=1,\ r_i\le1)
\]
for the orders used here. The interval integration removes
any rounding cost for a discrete rank.

Suppose one score needs at most \(s\) positions and all
observations use the panel model of (2). Expand the polynomial
in \(W_i\). Each term uses at most
\(n=(2k+1)(s+1)+2k\) positions. There are at most \(2k\)
competitors, the address itself, their survival bits and up to
\(2k\) more sites from \(b\). Simulation of several decision
trees uses their combined budget even with overlapping queries.
The absolute coefficient sum of \((r_i+u)/N\) in bounded event
indicators is at most one. For \(b\) the bound is \(2/a+1/a^2<8\).
The shifted Legendre polynomial has alternating coefficients
with absolute sum \(L_j(3)\le6^j\), by the three-term recurrence.
Thus the expansion costs at most \(48^{2k}\) in absolute
weights. Use \(B=2k\log_2 48\) and
\(L=\lceil M\rceil+1800000\) in (1).
Applying \(P_i W_i\le U_i W_i\) before (2) gives
\[
 \Pr(\text{prime among top two})
 \le\frac{.5004\,N c_{40}(R)}{(k+1)^2w_k}+2^{-110}.            \tag{3}
\]
All signed errors fit the allowance after summing over targets.

| Positions per score | \(k\) | \(R\) | Ceiling |
|---:|---:|---:|---:|
| 4,096 | 160 | 53,000,000 | .000338 |
| 8,192 | 120 | 38,030,000 | .000822 |
| 16,384 | 71 | 29,670,000 | .002938 |
| 24,576 | 48 | 28,740,000 | .006525 |
| 32,768 | 35 | 30,040,000 | .011549 |
| 65,536 | 17 | 30,790,000 | .045013 |
| 131,072 | 8 | 32,280,000 | .171690 |
| 196,608 | 5 | 33,760,000 | .369347 |
| 229,376 | 5 | 25,580,000 | .487457 |

For both [32-column scores](prime_norm_window_sampler_poolsample.md),
group by blocks of 2,048 consecutive logical starting columns.
All scores in a block use at most \(2079\cdot768=1596672\)
positions, even with different public permutations in each row.
A global top-two address is among its block's first two. Use
(2) directly on each inclusion event with the preceding \(L\),
\(R=46500000,\ B=0\). The eight blocks give
\(16c_{40}(R)+2^{-110}<.000024530\).
This deduction uses the score definitions on the actual cubic
grid. Synthetic leader retention supplies no prime labels.

## Bounded-degree use of every position

In each early cell allow \(J=hN\) Boolean responses. Each
response uses the fixed early data and the complete strike list
of **one** position through \(2^z\). For example, three responses
can be the three band-occupancy flags through \(2^{40}\).
Let \(F_i\) be any polynomial of degree at most \(d\) in these
bits with \(0\le F_i\le1\) on the entire Boolean cube.
The coefficients may depend on the early cell. A Walsh character
of degree at most \(d\) uses at most \(d\) positions. In each
cell, Parseval on the **uniform Boolean cube** and Cauchy give
\[
 \sum_A|\widehat F_i(A)|
 \le \sqrt{\sum_{j\le d}\binom Jj}
 \le (eJ/d)^{d/2}=2^B.
\]
The actual distribution of the bits is unrestricted. Apply (2)
to each character with \(n=d\), using its two signs and the same
\(e_C\) for every character within the cell. Then
\[
 E[P_iF_i]\le E[U_iF_i]\le c_z(R)E[F_i]+2^{-440}.             \tag{4}
\]
All comparisons here are on the uniform box before the final
tape coupling. For selection take \(F_i\) to be the probability
of including \(i\) in the output list. With binary proof feedback
use the all-failure branch.

| \(z\) | \(h\) | \(d\) | \(L\) | \(R\) | Two choices below |
|---:|---:|---:|---:|---:|---:|
| 40 | 1 | 565,000 | 49,813,000 | 10,000,000 | .000014258 |
| 40 | 3 | 489,000 | 49,740,000 | 10,000,000 | .000014258 |
| 40 | 3 | 347,000 | 36,561,000 | 30,000,000 | .000004753 |
| 40 | 3 | 277,000 | 29,970,000 | 40,000,000 | .000003565 |
| 64 | 8 | 210,000 | 50,008,000 | 10,000,000 | .000022804 |
| 128 | 16 | 83,000 | 50,195,000 | 10,000,000 | .000045599 |
| 2,048 | 64 | 3,000 | 50,360,000 | 10,000,000 | .000729528 |

For example, a quantum algorithm making \(q\) worst-case
single-bit queries has degree at most \(2q\) in its output
probabilities. Each indexed bit query has entries affine in
the oracle bits. Induct on the queries for amplitudes, then
sum their squared moduli for any output event. Measurements
can keep their histories in orthogonal registers. This covers
ordinary unconditioned output including failure. A postselected
probability ratio or a query returning an aggregate over many
addresses has a different model. The table grants free
preparation of the bit oracle.

At \(d=347000\) on three bits per site, half odds require at
least 210,411 potential proposals. At \(d=277000\) the minimum
is 280,548. Even 17 additional binary replies followed by two
guesses still give less than .467202 for the latter degree
bound, by taking the union over the \(2^{17}\) possible
reply strings. For this consequence each forced string must
leave a selector obeying the given degree and list bounds.
This covers classical side replies, including adaptive ones
queried during a classical decision process.

### Integer scores and deterministic ties

Suppose the three-bit data include the survival flag and a
score at each address is a polynomial of degree \(r\) taking
integer values from zero through \(A\) on the cube. Every
pairwise comparison is a polynomial of degree at most \(2Ar\)
by interpolating on all possible differences from \(-A\) to
\(A\), fixing the value at zero by the tie rule. If a survival
flag is computed from several responses instead, count its
actual degree. With a single flag, \(W_i\) has degree at most
\(2k(2Ar+2)+1\) and is bounded by one everywhere. Applying (4)
to \(W_i\) proves (3) for **\(Ar\le17348\)** with \(k=5\) and
\(R=30000000\), giving a ceiling of **.415643** on two guesses.
It allows global scores with no gap in the integer ordering.

### Real-valued scores and a small margin

Let the scores have degree \(r\), taking values in \([0,1]\)
on the whole three-bit cube including a survival flag. For
\(r=1\) the chance of **any prime** beating the 1,001st
score by at least .0012 is below .469198. For \(r=2\) the
sufficient gap is .0024, for \(r=4\) it is .0048. This is a
joint event. To bound total success add the chance of failing
the chosen gap criterion. Scores may be normalized sums over
all positions. An arbitrary postprocessing threshold may
increase the degree.

For a score \(s\) put \(\theta=\arccos(2s-1)\). Draw a
symmetric angular perturbation \(v\) on the circle with
density relative to uniform proportional to
\[
 K(v)=\left|\sum_{j=0}^{m'-1}e^{ijv}\right|^{2q}.
\]
Use \((1+\cos(\theta+v))/2\) as the new score. Use one
independent perturbation per address, shared across all its
comparisons. Folding the angle gives densities proportional
to \(K(\phi-\theta)+K(\phi+\theta)\). Only cosines of
\(j\theta\) survive, so the law is polynomial of degree at
most \(q(m'-1)\) in \(s\). Expanding the rank weight as
before shows the averaged weight has Boolean degree at most
\((2k+1)(rq(m'-1)+1)+2k\). Each term involves at most
\(2k+1\) distinct score laws, irrespective of ties.

By Cauchy on the coefficients of the \(q\)-fold sum product,
the normalizer is at least \(m'^{2q}/(qm')\). On \(0<|v|\le\pi\)
the numerator is bounded by \((\pi/|v|)^{2q}\) by the sine chord.
A score change of at least \(\Delta/2\) needs \(|v|\ge\Delta\).
Integrating gives
\[
 \epsilon\le\frac q{2q-1}\left(\frac{\pi}{m'\Delta}\right)^{2q-1}.
\]
If a prime is at least \(\Delta\) above the 1,001st score,
its expected number of higher surviving rivals after perturbation
is at most \(1000+2N\epsilon\), since each lower rival needs
at least one large error in the pair to overtake it. Designate
one such prime on each qualifying grid. Convexity of
\([1-k(k+1)t]_+^2\) gives expected witness at least
\[
 [1-4k(k+1)(1001/N+2\epsilon)]_+^2.
\]
Take \(q=k=5,\ m'=\lfloor6300/r\rfloor,\ \Delta=7.56/m'\).
The witness exceeds .8858249 and the degree is below 347,000
for the stated rows. Use (4) on the averaged weight and sum
over addresses with the rank integral bound. The result also
covers \(r=10\) at .012 and \(r=32\) at .038572.

## Validation and cost

The [replay](prime_norm_window_sampler_rankproxy.py) uses 192-bit
intervals. Independent checks reviewed the signed comparison,
adaptive rank simulation, a more conservative rank cost,
the Walsh transfer and the angular perturbation. A separate
[conditional signed comparison](prime_norm_window_sampler_signedpanel.md)
uses actual prime density under Dirichlet GRH on smaller panels.

Two different adaptive residue generators gave identical
counts on 23 leaves. A disjoint later square preserved every
leaf mass after normalization. Reusing an observed coordinate
failed on all 23. Exact checks covered 546 integrated rank
weights, 768 tied and untied integer comparisons, all 256
inputs of a two-query eight-bit phase computation and 60
trigonometric kernels. The phase computation attained degree
four and satisfied Parseval exactly. Nine low-priority M4
probes and runs used 1.32 CPU seconds, 1.87 summed wall
seconds and 73,416,704 bytes peak RSS. The last run used
.47 CPU seconds and .58 elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rankproxy.py
~~~
