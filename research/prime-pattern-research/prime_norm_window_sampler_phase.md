# What a full-width linear score buys after the first screen

The [native pilot](prime_norm_window_sampler_phase.c) generated
9,830,100 64-bit phase words in **97.781 ms** on one M4 thread,
the median of five synthetic grids. It used nine wide products
for all 300 rows. The calculation includes the initial products
and the updates for every slot.

I tested whether those words could supply the
[fixed ranking stages](prime_norm_window_sampler_cascade.md).
Under the same prime supply assumption, even **1.5 million
independent uniform linear directions on a row** allow at most
**5.005%** of primes to remain among its top 1,024 slots on
average. The first equal-retention stage calls for 95%. The
claim includes the complete first-stage strike record and the
random coefficients themselves.

There is also an unconditional bound for deliberately chosen
directions. With as many as 223 adaptive directions per row,
even submitting one nominee from **every** row gives less
than .492 probability of reaching any prime. The two results
have different ranges of applicability.

The [whole-grid test](prime_norm_window_sampler_prefixbank.md)
allows selection across all 300 rows using first strikes and
up to 1,300,000 shared uniform linear directions. The upper
bound for three choices is .00002486. At the synthetic median
those passes would take 127,115.3 CPU seconds. Truly independent
uniform multipliers at that width require 53,981,345,600,000
random bytes. The probability bound grants them for free.

## Data and timing

Use the [cubic grid](prime_norm_window_sampler_cubic.md) with
eight shared inputs. In row \(j\) define
\[
 z_{ji}=x_j+i y_j,\quad n_{ji}=o+mz_{ji},\quad
 0\le i<w=32767,\quad K=2^{219000000},\quad U=K-3.
\]
For a multiplier \(C\) and offset \(b\) output the high 64
bits of \(Cz_{ji}+b\bmod 2^Z\), where
\(Z=64N=332192896,\ N=5190514\).
This is a function of the whole moving index of the candidate.
A direction on \(n_{ji}\) uses the effective multiplier \(Cm\)
and offset \(Co+b\). The shared timing starts with the
effective multiplier. The fixed modulus is a power of two.
The implementation streams one row of output at a time.

Put \(B=2^{64}\). To evaluate the leading three limbs of
a product modulo \(B^N\), keep diagonals with limb-index sum
\(N-4\) through \(N-1\). Express the error in units of
\(B^{N-3}\). Dropping all lower diagonals loses less than
\[
          N(B-1)^2\sum_{s=0}^{N-5}B^{s-(N-3)}<N .
\]
Dropping each low half on diagonal \(N-4\) costs less than
another \(N\). Thus each retained 192-bit word has a positive
or zero missing amount below \(2N\), with wrap understood.
The double-width accumulators have fewer than \(2N\) terms
of one limb each, plus a carry.

Project the eight input coefficients and \(U\) once. For
each row, evaluate both cubics in these projected words,
subtracting the corresponding wrap quotient times the
projection of \(U\). The original leading-word guard gives
the two exact quotients. Each is at most
\(s_j=1+j+j^2+j^3\), so either signed error has magnitude
below \(2Ns_j\). Add the projected slope across each row.
At position \(i\) the error radius is \(2Ns_j(1+i)<2^{64}\).
Test both ends of this interval against the 64-bit output
bin. A possible boundary crossing calls for exact resolution
or aborting. Ranking uses only the certified words.

The native offset is \(b=B^{N-3}b_0\) for a 192-bit word
\(b_0\). With a fresh uniform \(b_0\) the union bound
on all ambiguous words in one grid is
\[
       4N\left(\sum_j s_j\right)\binom{w+1}2/2^{128}
                  <6.619\cdot10^{-14}.
\]
The probability bound uses true uniform shifts. The timing
harness uses a deterministic stream to regenerate the same
eight synthetic inputs and vary the direction in each pass.
It checksums tentative words and counts ambiguous outputs.
All five timed passes had zero ambiguities. The build below
keeps assertions active for the wrap and arithmetic checks.
It constructs no physical targets.

| Native trial | Multiplier and shift, ms | Eight inputs, ms | Products and setup, ms | Rows and checksum, ms | Total, ms |
|---:|---:|---:|---:|---:|---:|
| 1 | 9.900 | 42.973 | 48.390 | 7.504 | 108.767 |
| 2 | 7.616 | 40.212 | 42.740 | 7.505 | 98.073 |
| 3 | 7.291 | 39.976 | 42.572 | 7.503 | 97.342 |
| 4 | 7.548 | 40.078 | 42.636 | 7.468 | 97.730 |
| 5 | 7.517 | 39.849 | 42.891 | 7.524 | 97.781 |

A separate pass reused two already generated padded-width
operands, generating only the multiplier and shift per row.
It took a median 17.104 ms per row, projecting
to 5.1312 seconds for 300 independently initialized directions.
These configurations permit different choices of direction.
The shared pass at its median rate gives about 100.5 million
words per CPU second. At 491,505 seconds for the first score,
5,026,590 such passes would consume nearly that entire budget.
This extrapolation excludes model training, ranking, sustained
input supply, saving intermediate results, and any conversion
from a specified multiplier on the labels. The measured
operations generate the phase words and consume a checksum.

## Deliberately chosen affine directions

For this bound take one ideal row with \(x,y\) uniform in
\([0,K)\). Freeze \(y\) and independent coins. Give the selector
all hits on all slots by primes \(2^{20}<p\le2^{32}\), even
repeated strikes at already retired positions. The known wheel
covers smaller primes. Allow \(f\) adaptive operations of the form
\[
 \left(\left\lfloor 2^{64}\{\alpha x+\beta_i\}\right\rfloor
                  \right)_{0\le i<w}
\]
with arbitrary real coefficients and a common slope for each
operation. Choices may depend on every previous reply, the
strike list, \(y\), and independent training. This covers
the exact words of the shared kernel when used row by row.
The model sees \(x\) through the specified observations.

The following ceilings count expected prime positions in a
list of the indicated size. If multiple slots coincide, each
selected position is still counted. Divide by \(w\rho\)
to bound the survival probability of a uniformly sampled prime
position, using the [Dirichlet GRH supply bound](prime_norm_window_sampler_bulk.md)
\(\rho>1.07237\cdot10^{-7}\). All probe counts are cumulative.

| List size | Probes | Expected primes upper | Cumulative retention upper | Target tested |
|---:|---:|---:|---:|---:|
| 1,024 | 5 | .003299608 | .939031 | .950000 |
| 32 | 105 | .003168389 | .901688 | .902500 |
| 1 | 230 | .002843367 | .809190 | .857375 |
| 1,024 | 4 | .002738036 | .779214 | .81450625 |
| 32 | 98 | .002813555 | .800706 | .81450625 |
| 1 | 230 | .002843367 | .809190 | .81450625 |

The last three rows test the weaker cumulative requirement
even with perfect retention on later cuts. Beyond each limit
the calculation leaves the corresponding target open.

### Path count and disjoint progressions

At any prime, a hit identifies one residue of \(x\) and hence
the entire list of simultaneous strikes. Write \(\nu_p\le w\)
for the number of possible striking residues. The
[product bound](quadratic_line_radius_strip_square_budget.md)
gives \(\lambda=\sum\nu_p/p<15520\). The number \(T\)
of striking primes exceeds \(h=18000\) with probability
below \(2^{-200}\). To see this use the
[truncated exponential](prime_norm_window_sampler_local.md)
at \(v=h/15520-1\). Any joint hit event through order \(h\)
has probability at most twice the independent residue estimate,
because its modulus is at most \(2^{32h}<K\). Thus the upper
tail is at most \(2\exp(h-15520-h\ln(h/15520))\).

The number of records through \(h\) is bounded by
\((e\pi(2^{32})w/h)^h<2^{550000}\). A record specifies
one progression modulo the product \(D\) of its striking
primes and a set of forbidden residues at the others. Before
enforcing those exclusions the total relative length is
controlled by
\[
           \sum_{\text{records}}1/D
             \le\prod_p(1+\nu_p/p)\le e^\lambda<2^{24000}.
\]
The \(+1\) in the integer count \(K/D+1\) is covered
separately by the record count.

On each equality progression, extend the adaptive decision
tree to inputs inconsistent with the missing strikes.
The fractional part of \(\alpha x\) lies in a unit interval
cut by at most \(w2^{64}\) boundaries. Each connected answer
interval uses one integer lift \(\lfloor\alpha x\rfloor\)
and linear inequalities. This gives at most \(2^{80f}\)
leaves per record, each a convex lattice cell with a unique
lift in at most \(d=f+1\) coordinates. Set
\[
 s=\left\lfloor\frac{219000000-550000-80f-256}{d}\right\rfloor
             -25004-4\lceil\log_2 d\rceil,\qquad
 R=\lfloor(s-320)/2\rfloor-L,\quad L=440000.
\]
Apply the [disjoint lattice decomposition](prime_norm_rank_lattice.md)
at length \(2^s\) and relative error \(2^{-25000}\).
The per-leaf absolute loss is at most
\((9\cdot2^s d^4 2^{25000})^d\), so the normalized sum of
these losses is at most \(2^{-256}\). The relative losses
sum against the raw equality progression lengths above.
Including atypical records, the discarded fraction is below
\(2^{-198}\). The true retained sets become disjoint across
records once the missing strikes are enforced.

### Counting surviving points on each progression

Let \(J\ge2^s\) count points on one such progression of step
\(u\) in \(x\), before enforcing the misses. A prime dividing
\(u\) either permits the entire progression or rules it out.
For the remaining missed primes define
\[
 g_p=\frac{\nu_p-p I_p}{p-\nu_p},\quad
 \Psi=\sum_{d'\le 2^L}\prod_{p\mid d'}g_p,\quad
 G=\sum_{d'\le 2^L}\prod_{p\mid d'}\frac{\nu_p}{p-\nu_p}.
\]
Here \(I_p\) indicates a forbidden residue. The sums are over
squarefree products of the remaining primes, including 1.
Put \(A=[\sum I_p=0]\), and \(G_\infty=\prod(1-\nu_p/p)^{-1}\).

As in the [full-grid upper square](prime_norm_window_sampler_transcript.md),
the separate Fourier denominators give squared norm \(G\),
and \(G/G_\infty\) is the mass up to \(L\) for independent
selections of weights \(\log_2p\) with probabilities \(\nu_p/p\).
The log-product integration on \([20,32]\) gives a mean below
\[
 w(12+64/(2(20\ln2)^2-1))<398675 .
\]
At \(t=.003\), the exponential upper bound
\(\exp(398675(e^{32t}-1)/32-t(L-32))\) is below
\(\delta=2^{-93}\). This bounds all mass above \(L-32\).

We need a **lower** bound for the number left on this particular
progression. Pointwise,
\[
                   A G^2\ \ge\ (1-\sum I_p)\Psi^2 .
\]
On a forbidden residue at \(p\) the factor \(g_p=-1\).
Every product omitting \(p\) cancels with its extension by
\(p\) if that extension still fits. The remaining products
omit \(p\) and have \(2^L/p<d'\le2^L\). Their squared norm
is at most \(\delta G_\infty\), by the preceding tail bound.
On each of the \(\nu_p\) residue progressions the steps are
still units at all the other primes.

The [separated-frequency estimate](prime_norm_window_sampler.md)
on the original progression and on each such subprogression
gives, with \(\xi=2^{-280}\),
\[
 \frac1J\sum\Psi^2\ge(1-\xi)G,\qquad
 \frac1J\sum I_p\Psi^2\le
     \frac{\nu_p}p(1+\xi)\delta G_\infty.
\]
Indeed the relative error against \(J/p\) is bounded by
\(p[1+2^{2L}(1+2L\ln2)]/J\). The smallest \(R\) used in
the table exceeds 20,000, so this is below \(\xi\).
Use \(G\ge(1-\delta)G_\infty\) and sum to obtain
\[
                \frac1J\sum A\ge \frac{1-2^{-77}}G .
\]

Multiply the upper square by the ordinary prime Selberg
square at level \(2^R\) for the fixed selected position.
Use only primes above \(2^{32}\) coprime to \(u\).
Its unsquared sum has squared norm at least \(V_*R\ln2\),
where
\[
 V_*=\frac{1-219000000/(32(2^{32}-1))}
             {e^\gamma(32\ln2+1/(64\ln2))}.
\]
This charges every extra prime of the step, since \(u<K\).
The frequency supports are disjoint and
\(2(L+R)\le s-320\), so the relative endpoint cost is
below \(\xi\). Each prime label exceeds the level. The
fraction simultaneously admitted and prime is at most
\((1+\xi)/(G V_*R\ln2)\). Dividing by the lower bound
above gives a conditional prime fraction below \(57.2/R\).
A list of size \(k\) therefore has expected prime count at
most \(k(57.2/R+2^{-198})\). At \(f=223\), summing one
nomination per row gives .491790 as an upper bound on any
success, by the union bound alone. The cubic tape allowance
also fits the rounding.

### A fresh vote with the entire row history

Suppose a first-call classifier can use this row's complete
strike record, slope and \(a\) additional directions per
invocation. Require at least .60 correctness on each named
TF32 survivor for every ideal input row, as a standalone
version of the [sequential voter](prime_norm_window_sampler_votes.md).
Simulate \(t\) fresh copies on one slot and let \(F\) mean
they all voted prime. Count only survivors when defining
\(F\). At \(at=216\) the upper proof gives
\(P(F\cap E)\le cP(F)+2^{-198}\) where \(E\) denotes
primality and \(c=57.2/50622\). Indeed the outputs and
survival flag are fixed on each admitted leaf. Thus
\[
 P(E)\le
 \frac{c(2/3)^t+2^{-198}(5/3)^t}{1-c}.
\]
Eight directions and 27 copies give \(P(E)<1.992\cdot10^{-8}\),
so the entire grid would have probability below .196 of
containing a prime if this worked at all positions. Nine
directions and 24 copies give \(P(E)<6.720\cdot10^{-8}\).
Both contradict the supply lower bound under Dirichlet GRH.
This test imposes a per-input guarantee. The fixed ranking
calculation above allows concentrated errors on difficult rows.

## Independent uniform directions, including random polynomials

Here the selector gets a prespecified bank of random polynomials
of degrees \(1\le r\le64\). Every nonconstant coefficient is
uniform modulo \(2^Z\) and independent. Disclose the bank.
An operation may pick any unused entry and receive the high
64 bits of \(P(n_i)+b_i\bmod2^Z\) simultaneously for the row,
with arbitrary offsets decided before seeing this reply.
Charge every entry, including discarded ones. The selector
may use the slope, full TF32 strike report, earlier replies,
independent randomness and training. The bounds average over
the sampled bank. Deliberately optimizing its coefficients
for the population is a different distribution.

For analysis retain the entire vector of true prime indicators
with the strike report, without revealing it to the selector.
Map atypical reports to a single dummy symbol and debit that
event. The side record now has at most \(2^{550000+w}\)
possibilities, with ample rounding room. Exclude slopes
divisible by \(2^{64}\), at cost \(2^{-64}\).

For fixed remaining slope put \(n=o+mx,\ D=my\).
Write \(P(n+Di)=\sum_{j=0}^r A_j i^j\). Its leading
coefficient is public. Add an independent uniform shift to
each \(A_j,\ j<r\), and take the leading \(h_j=144+15j\)
bits. These extra shifts are independent proof variables
which can be subtracted in the simulation below.

For distinct \(x,x'\), the differences of the \(A_j\) are
triangular in the random coefficients of \(P\), in decreasing
order of \(j\). The diagonal multiplier of the coefficient
of degree \(j+1\) is
\[
                 (j+1)D^j m(x-x').
\]
Its 2-adic valuation is at most
\(6+66\cdot63+219000002< Z-h_j\).
Conditional on all higher coefficients and their shifts, the
difference is uniform on a translate of a dyadic subgroup
meeting every leading-word bin in equally many elements.
The new independent shift makes the first full word uniform
independently of this difference. The two leading words are
therefore independent and uniform. Iterate downwards through
the coefficients and over the independent bank. For linear
directions on \(x+iy\) directly, the same argument uses
diagonal \(x-x'\).

Let \(b=\sum_P(144r+15\binom r2)\le216000000\).
For every side class of \(l\) intercepts, the expected
squared discrepancy of its prefix histogram from uniform
is at most \(l\) in count units, by the pair calculation.
Cauchy–Schwarz over bins and classes gives total variation
at most
\[
          \tfrac12\sqrt{2^{b+550000+w}/K}
\]
between the joint distribution of bank, shifts, side data
and coefficient prefixes, and the one replacing the prefixes
by independent uniform words. This includes the bank itself
in the comparison. Independence of the **slot** replies
within a row would be an incorrect substitution.

Subtract the shifts from the truncated words, then evaluate
the resulting polynomial in \(i\). In turns on the circle,
the missing amount is in \([0,r2^{-144})\) because \(i<2^{15}\).
Under the independent-prefix law, conditional on the bank,
prior replies and other terms, the current constant prefix is
fresh and uniform. The probability of lying within that
one-sided distance of a bin boundary is at most
\(r2^{64-144}\) per slot. Thus the entire transcript and prime
flags can be coupled to a simulation using just the report,
slope and public randomness with error below
\[
 2^{-200}+2^{-64}+\tfrac12\sqrt{2^{b+550000+w}/K}
             +1500000\,w\,2^{-80}<4.1\cdot10^{-14}.
\]
This includes all adaptations made before a fresh entry.
The result does not grant a second adaptive reading of one
multiplier at a newly chosen offset.

| Degree | Independent directions covered per row |
|---:|---:|
| 1 | 1,500,000 |
| 2 | 712,871 |
| 4 | 324,324 |
| 8 | 137,404 |
| 16 | 52,631 |
| 32 | 17,928 |
| 64 | 5,474 |

Under Dirichlet GRH apply the [local comparison](prime_norm_window_sampler_local.md)
to the simulated selector. The minor change from \(U\) to
\(K\) costs at most \(6/K\) on the start pair. A list of
\(k\) positions has expected prime count below
\(k(1.71744984\cdot10^{-7}+4.1\cdot10^{-14})\), using the
rounding room in the local constant. For \(k=1024,32,1\)
the resulting retention ceilings are .050050, .001565 and
.00004888. The exclusions concern algorithms using these
inputs alone.

## Controls and reproduction

The native tests compared 18,288 small products to GMP,
catching all 2,921 differences before accepting the high
word. They also checked 10,200 cubic-grid comparisons against
direct GMP products across all 300 rows. Five full-width
synthetic passes had no guard events. The [Python replay](prime_norm_window_sampler_phase.py)
checks the constants with 180-bit intervals, 4,235 pointwise
minorants, 4,279 cancellations, 33 restricted norms and 12,078
adaptive lifted answers. All six quadratic input pairs gave
uniform prefixes in the small test. Increasing the valuation
of the slope left only four uniform pairs. Independent checks
reproduced the retention bounds and 1,098 boundary cancellations.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 -I/opt/homebrew/opt/gmp/include prime_norm_window_sampler_phase.c -L/opt/homebrew/opt/gmp/lib -lgmp -o /tmp/prime_norm_window_sampler_phase
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_sampler_phase
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_sampler_phase --shared
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_phase.py
~~~
