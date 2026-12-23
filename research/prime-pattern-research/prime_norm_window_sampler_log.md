# A fifth-degree Boolean test for the unwrapped line

## Objective and outcome · 2026-12-20

The [full-record bound](prime_norm_window_sampler_records.md) makes
the stream of all contributing indices too large for the folded
selection scheme. Test whether a different observable can cancel
most contributions before emission. Use the same line, no previous
exclusions, wheel through \(w=2^{20}\), \(H=332192840\),
\(K=2^{219000000}\), and at most \(2^{26}\) slots in each of up
to four fresh draws. Keep the arithmetic cutoff \(z=2^\ell\)
at most \(2^{109499900}\). Keep the [proof and supply assumptions](prime_norm_window_sampler_bulk.md).

The selection rule needs a bit identifying positions with no prime
divisor through \(z\). A true prime always qualifies. A composite can
also qualify. At each draw choose uniformly among qualifying slots.
Lose the draw if there is no such slot. At the long cutoff three
draws of 4,718,592 slots would clear .50 after all stated debits with
about .529 seconds available per slot on average. The
[smooth denominator calculation](prime_norm_window_sampler_smooth.md)
lowers the arithmetic cutoff by using more positions. All these
probabilities require timely evaluation. The following reduction
removes the explicit staircase from the specification of the bit.

## Cancellation in three series multiplications

Use Dirichlet convolution restricted to indices \(d\le z\)
coprime to the line modulus. Denote the identity by \(\delta\),
the series of ones by \(B\) and \(A=B-\delta\). Powers in this
section denote convolution. Form
\[
 P=60A-30A^2+A^3(20\delta-15A+12A^2).
\]
Compute \(A^2,A^3\) and the last product. Return one if
\[
                  \sum_{d\mid n,\ d\le z}P(d)=0\pmod{3600}.
\]
One can also use modulus 7200 with a different tail below.
At the level of integer sums put \(T_j(n)\) equal to the count of
ordered \(j\)-tuples of integers greater than one whose product is
at most \(z\) and divides \(n\). The same output is the zero test on
\(60T_1-30T_2+20T_3-15T_4+12T_5\). All entries can equivalently
be required to exceed \(w\) because of the fixed line residues.

The complete formal logarithm
\[
 60\log B=60\sum_{j\ge1}(-1)^{j-1}A^j/j
\]
is coefficientwise finite. The Euler product gives coefficient
\(60/e\) at a prime power \(p^e\), zero elsewhere. For a good
label assume at most one repeated prime occurrence in total.
Every contributing \(d\) is then squarefree or has one doubled
prime. In the ordered tuples of product \(d\), permuting the \(j\)
entries gives orbits of size \(j!\) or \(j!/2\). The second
possibility needs one doubled prime. For every \(j\ge6\),
\((j-1)!/2\) is divisible by 60. Therefore all omitted logarithm
terms vanish modulo 3600 on such \(d\). On squarefree indices
they vanish even modulo 7200. The reasoning divides integer orbit
counts before modular reduction. No modular division is required.

For \(C\) distinct prime divisors through \(z\) and \(S\) square
hits through \(z\), the modular sum equals \(60C+30S\bmod3600\),
with \(S=0\) or 1. It detects absence exactly for \(C<60\).
Modulo 7200, a square hit still gives 30 modulo 60. When there
is no square hit all contributing indices are squarefree and
the sum is \(60C\bmod7200\), detecting absence for \(C<120\).
Reducing the polynomial through degree four already fails on five
distinct primes because the fifth term is \(12\cdot5!=1440\).

An independent unsigned check uses \(B^{64}-\delta\) modulo 4096,
obtained by six squarings. At squarefree \(d>1\) the coefficient is
\(64^{\omega(d)}\). At a doubled prime its local coefficient is
\(\binom{65}2=2080\), which remains 32 modulo 64. Products with
another prime contribute multiples of 64. Thus a square hit is
always detectable, and without one the test is exact for \(C<64\).

## Exceptional labels

The following debits are for **all** \(2^{28}\) possible sites
combined. A failed good-label condition implies \(p^3\mid n\)
or \(p^2q^2\mid n\) for distinct primes above \(w\). Put
\(c=48/210\). Summing over units modulo 210 gives
\(\sum_{p>w}p^{-h}\le c/((h-1)(w-210)^{h-1})\)
by integrating over preceding intervals of length 210. At a fixed
slope the event of divisibility by a coprime index \(d\) has
probability at most \(1/d+1/K\). The witnesses are indexed by
\(p\) or \(pq\), each below \(2^{H/2}\). Thus the total debit is
at most
\[
 2^{28}\left(\frac{c+c^2}{2(w-210)^2}+2^{1+H/2}/K\right)
 <.000034294 .
\]

If \(C\ge t\), take any \(t\) of these primes and choose 34
uniformly without replacement. The expected binary logarithm of
the product is below \(34H/t\). At least a fraction
\(f=1-34H/(200000000t)\) of the subsets have product at most
\(2^{200000000}\). Count these small products by their incidence
over starts. The [Euler product bound](quadratic_line_radius_strip_square_budget.md)
gives \(M=\sum_{w<p\le z}1/p<15.519\). The total debit is at most
\[
 \frac{2^{28}}{f}
 \left(\frac{M^{34}}{t(t-1)\cdots(t-33)}+
                  \frac{2^{200000000}}K\right).
\]
The first term comes from the ordered expansion, divided by
\(34!\binom{t}{34}\). Each distinct product gives just one endpoint
error. The total is below \(6.83\cdot10^{-6}\) at \(t=60\),
\(1.48\cdot10^{-7}\) at 64 and \(5.67\cdot10^{-20}\) at 120.
Reserve .0001 for both exceptions together for every schedule.

## Selection probability

For the analysis use the unrounded [harmonic Möbius score](prime_norm_window_sampler_implicit.md).
It is exactly one whenever \(C=0\). Its square majorizes the
desired mark, so at a different slot conditional on the prime
at \(i\) the probability of a mark is at most
\[
       c_0=\frac{(1+2^{-20})(1+2^{-122})}{V\ell\ln 2}.
\]
This uses only the analytical score. The polynomial computes
the marks outside the charged exceptions. If the mark count is
\(J\), conditional on the target prime its mean is at most
\(1+(N-1)c_0\). With \(k=1+\lfloor(N-1)c_0\rfloor\),
\[
 \frac1J\ \ge\ \frac{2k+1-J}{k(k+1)},\qquad
 p_* = N\left(\frac1{VH\ln 2}-2^{-180}\right)
               \frac{2k-(N-1)c_0}{k(k+1)} .
\]
The inequality follows from \((J-k)(J-k-1)\ge0\).
Sum the disjoint selection probabilities by position. The
[common-density argument](prime_norm_window_sampler.md) permits
the upper endpoint \(V=.04049846092782\). An independent
150-bit wheel calculation and the 180-bit replay obtained
\(V=.0404984609278193059\ldots\) on 82,025 primes.

At fixed \(N\), increasing the analytical level can only improve
the bound. At fixed level the width search is monotone on integer
\(N\). On a common \(k\) the forward difference divided by the
prime density is \(2(k-c_0N)/(k(k+1))\). When the step moves to
\(k+1\), it is \(2(c_0N-k)(N-k-1)/(k(k+1)(k+2))\).
These are nonnegative here. The replay checks both sides of
every reported crossing.

## Calendar and remaining work

Subtract \(.002002+2^{-60}\), .0001 and \(d2^{-102}\)
from \(1-(1-p_*)^d\) for \(d\) fresh draws. The last term
covers one 128-bit rank reduced modulo \(J\) per draw.
Use the [existing proof and replay](prime_norm_window_turns.md)
at .0066899224 projected T4 seconds per square, 652,514,127
squares per primary and 664,385,680 for one replay. Charge
three setup hours, 120 input seconds, .001 second per slot,
75 reserved days and a 365-day year. No competition or
publication time is modeled. Prime supply uses Dirichlet GRH.
The selected-label proof is deterministic.

| Draws | Minimum equal width at long level | Chosen width | Net floor | Input bytes | Seconds left | Seconds per slot |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2,547,887 | 2,621,440 | .502969 | 219,000,064 | 3,128,830 | .29838 |
| 3 | 4,690,933 | 4,718,592 | .500874 | 164,250,048 | 7,490,428 | .52914 |
| 2 | 25,237,279 | 26,214,400 | .502070 | 109,500,032 | 11,817,424 | .22539 |

At \(N=2^{26}\), the first cutoffs certified by this direct
harmonic bound are 54,355,071, 70,933,196 and 101,918,292
bits respectively. The [smooth version](prime_norm_window_sampler_smooth.md)
improves all three.

For modulus 3600 on good labels with \(C<60\), at most 60
indices per slot have nonzero final contributions. Their total
binary length is below \(2H+60\), since the product of the
distinct primes divides the label and the one possible square
is at most the label. Even allowing 64 header bits per record,
one pass of these already canceled outputs at 320 decimal GB/s
costs at most 2,722, 3,674 or 13,607 seconds respectively.
Only the bit is required by the selector.

This calculation prices output volume. Explicit processing of
all coefficient indices before cancellation still costs at
least a pass through \(z\) for a full table. Even an explicit
list of the prime indices at the cutoff contains at least
\(.69 z/\ln z-\pi(w)\) entries by the binomial estimate.
A three-product description alone gives no calendar gain.
The open task is to evaluate the clipped polynomial without
expanding its inputs or enumerating intermediate terms.

## Replay

The [control](prime_norm_window_sampler_log.py) matched ordered
tuples with the three-product formula and tested 241 admissible
exponent profiles. Removing the fifth term failed 89 profiles.
Allowing two doubled primes broke the formula on 119 controls.
A separate finite-difference calculation checked 576 identities
for 192 profiles including the sixth-degree and eighth-degree
variants. On 1,299 miniature labels, 1,286 met the comparison
conditions. The coefficient test on those labels canceled 165
terms and retained 1,316. There were 13 exceptions and 250
composite marks across the miniature populations. Both proof
ladders agreed with trial primality. The 464 panels returned 422
positions and 42 empty outcomes. The sample sizes and rates test
arithmetic only.

| Cutoff | Tuple visits | Active coefficients | Selections | Prime selections | Setup ms | Replay with checks ms |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 10 | 9 | 59 | 28 | .015 | 2.697 |
| 128 | 51 | 31 | 232 | 103 | .039 | 35.740 |
| 512 | 263 | 100 | 131 | 64 | .152 | 204.675 |

The three low-priority timed parent runs used 2.18 CPU seconds,
2.32 summed wall seconds and peak RSS 73,662,464 bytes. The
separate density check used .14 CPU and .24 wall seconds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_log.py
~~~
