# Deep sieve selection with a bounded information budget

## Protocol · December 20, 2026

The [quarter-density calculation](prime_norm_window_wheel_quarticcondition.md)
charges the full inverse retention to every large-index
loss. It does not exclude one in five. Can an arbitrary
common selection on the entire TF61 lift space concentrate
on the small exceptional index set that often?

Work under exactly the field GRH of that calculation.
Reuse the good-prime proxy with \(K=3000\) at uniform
retention. For \(n=\gcd(M,p-1), d=\gcd(W,p-1)\)
let \(r=n/d\). The proxy on a lift \(a=b+Wj\)
is a function of \(j\bmod r\). Dominate its positive
loss under selection by the **unrestricted** prime
count at fixed \(n\), where GRH recovers uniform
mass separately for every lift. Check both brackets
and charge their errors.

Two competing estimates use the variance and
relative entropy of the selection distribution
against uniform. For a uniform unit \(u\bmod M\),
the projection reveals any one prime-power coordinate
only if \(\ell^{1+\nu_\ell(W)}\mid u-1\). Compute
the largest such probability exactly. Test contraction
of relative entropy using the chain rule on independent
coordinates and total variation by Pinsker. Check
whether the cutoff in \(D=\gcd(W,u-1)\) can improve
the result using opposite monotonicity.

Before numerical evaluation set the first gate at
64 bits of information and the second at 256 bits.
Require the three-proposal union ceiling below .50
with the same TF17 rate and hardware model. Report
sensitivity at 8, 32, 64, 128, 256, 384 and 512 bits.
Where possible turn the bound for a product of
averages into a bound on a selection of individual
products, even allowing an arbitrary ranking among
all 9,306,635 TF17 anchors. Identify explicitly
which randomization this requires.

Use exhaustive small CRT spaces, selected subsets,
nonuniform weights, prime-power inputs, more than
one coordinate, saturated wheel valuations, and
direct conditional histograms. Test a wrong entropy
rule with dependent coordinates, and an example
where a mean-product assertion alone fails to
control an average of products. Recheck physical
constants with integer inequalities and independent
arithmetic. Target two CPU seconds on one M4 thread,
no test powers, GPU, cloud or new labels.

### Tightening suggested during review

The prime-researcher agent observed that telescoping
total variation over the independent digits before
Cauchy–Schwarz uses a sum of squared exposure
probabilities, far smaller than their maximum.
Independently derive the same result by changing
one digit of the high-prime sum at a time. Check
the explicit upper mass 2.512 and a square sum
below \(8.60\cdot10^{-6}\) using the primes below
\(2^{20}\) plus an arithmetic tail. Test the
additional gates 4,096, 8,192, 12,288 and 14,336
bits. Then test 16,384, 24,576 and 32,768 bits
with the large-exposure coordinates priced separately.
Use the agent's split at denominator 20,000 as
a control and report where each bound fails. Retain
the original gates and grid.

For ranking, distinguish a single partition fixed
before sampling from an arbitrary event chosen
after seeing the realized lift. Evaluate 128 bits
with a union bound over all 9,306,635 labels and
all \(U\le2^{64}\). Recheck a small complete
ranking distribution including an adaptive choice
of the best conditional bin.

## Result

Under the field GRH in the [lift calculation](prime_norm_window_wheel_quarticcondition.md),
the three-attempt ceiling in the conditional prime-rate
model is **.4823658** for a common selection event of
probability at least \(2^{-16384}\). This is more
than 16,000 bits past the earlier two-bit gate. The
variance estimate using the largest exposure alone
misses the three-slot gate at ten bits. The improvement comes from
charging each independently chosen digit in proportion
to how often the higher-prime periods actually use it.

There is a separate random-shift statement. On the
same assumptions, one may rank all 9,306,635 labels,
try all 64-bit auxiliary wheels, and select three
individual conditional products. The resulting
union ceiling is below **.311459551** over a uniform
common translation. This holds even with arbitrary
dependence among the label shifts. The real strip has
a particular known origin. A theorem about the
translated ensemble cannot certify that origin.

### A uniform lower count and upper control of changes

Keep \(W=\operatorname{lcm}(W_0,U)\) and
\(M=\operatorname{lcm}(W,1,\ldots,2^{61})\) as before.
Work on the finite space of lifts \(a=b+Wj\),
\(j\bmod M/W\), with uniform reference law \(P\).
Write \(d_p=\gcd(W,p-1), n_p=\gcd(M,p-1)\),
\(r_p=n_p/d_p\). Let \(S_{n,p}(a)\) count the roots
of \(f((-2)^a Z^n)\) modulo \(p\). In each old
log block starting at \(L\), keep \(d_p\le L/3000\),
\(\log n_p\le3000\), and discard the small and large
index exceptions in the lift calculation. The
resulting good set is independent of \(j\). Put
\[
 H(j)=\sum_{p\ {\rm good}} S_{n_p,p}(b+Wj)/p.
\]
On the good set the actual marginal strike
probability is \(S_{n_p,p}/(p-1)\), so \(H\)
is a lower bound on the sum of marginal strikes.
At uniform retention the earlier proof applies with
\(K=3000\). By the [directed wheel calculation](prime_norm_window_wheel_quarticwheelcap.md),
\[
 \mathbb E_P H>2.24-.0026.
\]
The exact numerator at scale \(10^{48}\) in that
calculation exceeds 2.2407 after rescaling. More
than .0001 of slack is available for the additional
upper counts below.

Let \(Q\) be any distribution on lifts. Write
\(t(r)=\operatorname{TV}(Q\bmod r,P\bmod r)\).
The projection at \(p\) is determined by \(j\bmod r_p\)
since \(S_{n_p,p}\) depends only on \(a\bmod n_p\).
At each fixed \(n\) sum the positive deficits
\(P(j\bmod r)-Q(j\bmod r)\) times the good
contributions. Discarding negative deficits and
then restoring all index exceptions increases this
upper bound by nonnegativity. For each residue
separately the unrestricted reciprocal root count
at that \(n\) has the same main term. The upper
Bonferroni bracket of order 300, with \(m=1\)
in the degree-one formula, therefore gives
\[
 \mathbb E_P H-\mathbb E_Q H
 \le\sum_L\Delta\,\mathbb E_u
 \big[\mathbf1_{D\le L/3000}\,t(R)\big]+10^{-55},       \tag{1}
\]
where \(u\) is a uniform unit modulo \(M\),
\(D=\gcd(W,u-1)\), \(R=\gcd(M,u-1)/D\).
We have extended the **main term** to all \(n\)
by positivity. The accumulated bracket width before
the log integration was below \(10^{-60}\) even
including the old small-index losses, and the total
analytic error below \(e^{-70000}\). The sum of
positive deficits is at most one for each \(n\),
so neither bound acquires the number of lift residues.

As a function of the independent prime valuations of
\(u-1\), \(t(R)\) is increasing by data processing.
The indicator in (1) is decreasing. For one coordinate
the covariance is nonpositive by taking two independent
copies and averaging the product of differences.
Conditioning on all but one coordinate and inducting
proves the same result in the product space. Thus
(1) is at most \(A\,\mathbb E t(R)+10^{-55}\) with
\[
 A=\mathbb E\left[\log\frac{115000000}
 {\max(180000,3000D_0)}\right]_+ < 2.512,\qquad
 D_0=\gcd(W_0,u-1).
\]
Here the positive part is taken inside the expectation.
Indeed \(D_0\le D\), and every lower integration
boundary is exactly on the .1 grid.

The [replay](prime_norm_window_wheel_quarticentropy.py)
keeps the capped valuations for this upper bound.
For each even \(d\mid W_0\) use the old uncapped
probability, multiplying by \(q/(q-1)\) whenever
\(d\) contains the full \(q\)-power of \(W_0\).
Drop all nondivisors. Round up at scale \(10^{24}\)
and add \(10^{-14}\) to every downward log ratio.
The first omitted atanh term and a geometric series
bound the error by
\(12(18/(8\cdot33\cdot3^{33})+16\cdot10^{-24})\).
The result is
\(2511298753779501560490052127546173037935939968573\)
at scale \(10^{48}\), independently reproduced as
2.51129875377951.

### One information charge across the projections

Represent \(j\) by the independent base-\(q\)
digits in its CRT coordinates. Order them in any
fixed order with lower digits first within a base.
Let \(D_i\) be the expected conditional relative
entropy in nats of digit \(i\) given all previous
digits under \(Q\) against its uniform reference law.
The chain rule gives
\(\sum_iD_i=\operatorname{KL}(Q\Vert P)\le k\log2\)
for conditioning on any event of probability at
least \(2^{-k}\). The same calculation applies
directly to any law with this relative entropy bound.

Digit \(i=(q,j')\), counting from one, appears in
\(R\) with probability
\[
 w_i(W)=1/\varphi(q^{\nu_q(W)+j'})
       \le w_i(W_0).
\]
Projection onto the digits visible in \(R\)
can only decrease each retained conditional
divergence, by convexity when omitting part of
the preceding history. The largest exposure is
\(1/3660\), from the next power of 61. Hence the
mean projected divergence is at most \(k\log2/3660\).
Pinsker and Jensen yield \(\mathbb E t(R)\le
\sqrt{k\log2/(2\cdot3660)}\). The parallel
variance argument replaces \(k\log2\) by \(2^k-1\)
and the factor 2 in the denominator by 4.
Indeed the squared Fourier coefficients of the
centered density sum to at most \(2^k-1\), and
a nonconstant character survives projection only
if its order divides \(R\), with probability at
most \(1/3660\). Cauchy–Schwarz converts the
projected variance to total variation.

The sharper digit bound suggested by the
prime-researcher agent uses a second inequality.
For any projection \(S\) onto digits,
\[
 t(S)\le\sum_{i\in S}\sqrt{D_i/2}.
\]
To see this, successively replace the uniform prefix
by the selected prefix, leaving the later digits
independent and uniform. The distance between two
successive laws is the selected-prefix average of
the conditional digit distance. Apply Pinsker,
Jensen and the preceding convexity argument.
Averaging over \(R\) now gives
\[
 \mathbb E t(R)\le
 \sum_i w_i(W_0)\sqrt{D_i/2}
 \le\sqrt{\frac{k\log2}{2}\sum_iw_i(W_0)^2}.
\]
Equivalently, changing just digit \(i\) of \(H\)
affects only the terms that use that digit. Each
of the two affected nonnegative sums is at most
\(Aw_i(W_0)+10^{-55}\) by the same unrestricted
root count and covariance argument. The difference
is bounded by the larger of the two sums. Applying
the bounded differences inequality gives the same
unsplit exponential lower tail, with negligible
rounding even after summing over at most \(2^{64}\)
possible prime powers.

### Exposure certificate and larger selections

For \(e_q=\nu_q(W_0)\) extend every digit sequence
to infinity, costing
\[
 \sum_{j'\ge1}w_{q,j'}^2
 =\frac{q^2}{(q-1)^2q^{2e_q}(q^2-1)}.
\]
Through \(B=2^{20}\) the rounded-up sum is
\(8.298105\cdot10^{-6}\) or less. For the rest
take all eight reduced progressions modulo 30,
bounding each by its first term plus an integral.
The added charge is at most
\[
 \frac{8B^2}{B^2-1}
 \left(\frac1{(B-1)^2}+\frac1{30(B-1)}\right).
\]
This puts the total below \(8.552425\cdot10^{-6}\).
The agent obtained the same finite sum to 18
decimal places with a separate integer scaling,
and a weaker bound using only odd integers beyond
the cutoff.

For a threshold \(C\), set aside all bases with
\((q-1)q^{e_q}<C\). If any is visible, pay one
for the projected total variation. Otherwise the
remaining visibility probabilities are unchanged,
by independence. The probability of paying one is
bounded by
\(\delta=1-\prod_{q\ {\rm set\ aside}}(1-w_{q,1}(W_0))\).
Writing \(V\) for the remaining sum of squares, use
\[
 \mathbb E t(R)\le
 \delta+(1-\delta)\min(1,\sqrt{k(\log2)V/2}).
\]
Apply the covariance inequality to the **whole**
projection before splitting. The event of avoiding
the set-aside bases need not be independent of \(D\).
At \(C=20000\) there are 616 such bases,
\(\delta<.047452542\) and \(V<4.130488\cdot10^{-6}\).

The ordinary and split columns below give floating
three-attempt ceilings using \(2.24-.0026\) and
the earlier .023 denominator debit. The best split
uses thresholds 0, 20000, 32768, 50000, 65536,
100000, 131072 and 200000. Threshold zero keeps
every digit.

| Bits \(k\) | Ordinary | Best split | Threshold |
|---:|---:|---:|---:|
| 8 | .300193 | .300193 | 0 |
| 32 | .303887 | .303887 | 0 |
| 64 | .306982 | .306982 | 0 |
| 128 | .311413 | .311413 | 0 |
| 256 | .317789 | .317789 | 0 |
| 384 | .322770 | .322770 | 0 |
| 512 | .327030 | .327030 | 0 |
| 4096 | .391105 | .391105 | 0 |
| 8192 | .438616 | .432902 | 20000 |
| 12288 | .478951 | .458861 | 20000 |
| 14336 | .497706 | .470679 | 20000 |
| 16384 | .515822 | .481951 | 20000 |
| 24576 | .584159 | .516762 | 32768 |
| 32768 | .648757 | .543768 | 50000 |

For certification take \(\log2<.693148\), round
the square root up to a millionth and then round
the entire loss in (1) up again. The denominator
estimate uses a lower logarithm and 65 nonnegative
exponential terms. For a log loss \(z\) the
multiplier is below
\[
 \frac{117000000}{17\log2}\exp(-2.2144+z).
\]
The resulting directed ceilings at the nominal
\(9.115\cdot10^{-8}\) rate are as follows. The
128-bit certificate also covers the 64-bit gate.

| Bits | Threshold | Log loss charged | Multiplier cap | Three-slot bound |
|---:|---:|---:|---:|---:|
| 128 | 0 | .049 | 1,139,000 | .31145955 |
| 256 | 0 | .070 | 1,164,000 | .3182958 |
| 14336 | 0 | .519 | 1,823,000 | .49849935 |
| 16384 | 20000 | .486 | 1,764,000 | .4823658 |

### What an individual ranking can exploit

A product of mean survivals alone would not justify
a bound on individual products. Two equally weighted
survival vectors \((0,0),(1,1)\) have product of
means \(1/4\) and mean product \(1/2\). Here the
result holds for **every** selected subset of
probability at least \(2^{-k}\). If \(H\) were
below its stated mean floor on a set of at least
that size, conditioning on that set would contradict
the floor. The same holds for the conditional mean
of \(H\) on any fixed partition, by taking the union
of all cells with means below the floor. Singleton
cells are permitted. The upper product bound on
the complement follows from \(1-q\le e^{-q}\)
separately at each selected label or cell.

For a simultaneous comparison draw one uniform
common translation by a multiple of \(W_0\) modulo
\(\operatorname{lcm}(1,\ldots,2^{64})\).
For each fixed \(U\), conditional on the resulting
class modulo \(W\), the lift to \(M\) is uniform.
The bound is uniform in that class, so averaging
over it adds no cost. The failure probability for
any of 9,306,635 TF17 labels and any \(U\le2^{64}\)
at \(k=128\) is at most
\[
 9306635\,2^{64}2^{-128}<5.1\cdot10^{-13}.
\]
The model may use the individual lift or one
predetermined partition for each label and wheel.
A separate family of alternative partitions chosen
after seeing the lift would need its own control.
On the simultaneous complement it may rank the
entire list and take three. Under the additional
assumption that the individual conditional product
bounds the prime probability at the information
level used to rank, a union bound gives .31145955
plus that single exceptional probability. This
allows a binary stop on success by listing the
three proposals along the all-failure path. It
does not give conditional bounds after inspecting
other power traces. Arbitrary common dependence
between candidate outcomes is allowed.

### Checks, resources and implications

Four small capped gcd laws agreed with exact unit
enumeration. For \((W,M)=(2,24),(6,60),(12,72),(6,54)\)
the 5,712 selected laws included all nonempty subsets
and 20 nonuniform distributions. Every projected
divergence, digit-distance, exposure and monotonicity
test passed. Two identical fair bits fail the
independent-digit contraction since either bit reveals
the whole joint state. On 2,310 common lifts the toy
ranker chose the better of two different conditional
forecasts. The observed lower-tail fraction was
.0649351 against an upper bound .813140. These are
finite arithmetic controls without primality labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarticentropy.py
~~~

Two local runs used .64 M4 CPU and .69 wall seconds,
peak RSS 32,980,992 bytes. Independent digit checks
used .43 CPU seconds. No GPU, cloud or target powers.
The [shared screening schedule](prime_norm_window_wheel_quarticcoalesce.md)
now projects .500083251 in 294,395.16 years on one T4
and one concurrent M4 thread. This includes 2,181,282
slots, 725,134,745,200,166 primary squares, full
builds and corrections, reserve and independent proof.
The delivery change accounts for the entire .793%
decrease from 296,748.23 years. The bounds grant no
further savings. Sustained prices and the prime-rate
model remain unverified. Next check which portions
of a **fixed** deep history can be controlled by the
same argument without a random translation.
