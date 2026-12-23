# What can a whole grid of third-band hits predict?

On the [original cubic draw](prime_norm_window_sampler_meter.md),
score each address by its best match between two horizontal,
vertical or diagonal strips. Allow widths 1 to 32, arbitrary
processing inside each comparison and all strikes through
\(2^{40}\) on both strips. Give the entire grid's strikes
through \(2^{25}\) for free. Under the observation rules below,
the probability that **either of the two top addresses is prime
is below .006246**. This bound is unconditional.

A second bound covers a one-pass selector that reads every hit
through \(2^{40}\), including repeats, with arbitrary processing
on each quarter of the original draw. If the selector passes
at most 50 bits at each of the three cuts and the crossing
translations are hidden, its two proposals have probability
below .435289.

With [24 independent starting intercepts](prime_norm_window_sampler_multistart.md)
the selector may jointly process all the hits without a memory
limit. Assuming Dirichlet GRH, two proposals then have probability
below \(4.29204\cdot10^{-7}\) at the same cutoff. This design
would need information from much deeper screens to reach the
one-year floor in the linked schedule.

All three comparisons allow free inference and perfect choices
of proof procedure. They concern one fresh draw, with independent
training and coins. With binary feedback follow the all-failure
list. Its first success coincides with that of the adaptive list.
The bounds cover the presence or absence of strikes since they
grant every identity as well. The original unrestricted joint
bitmap question remains open.

## One observation panel

Write \(K=2^{219000000}\), \(W=2^{20}\) and
\(t_p=\log_2 p\). Use the [short cubics](prime_norm_window_sampler_thin.md)
with 768 rows, width 16,384. Condition on the nonconstant
coefficients and translations within the portion being examined.
One hidden uniform intercept generates its rows, with at most
768 wrap intervals. Give the wraps, up to 100,000 fixed leading
and trailing bits in total, and every intercept residue for
\(W<p\le 2^a\). Inside a cell each label has the form \(A_i+mx\)
in the intercept \(x\). Each strike above \(W\) specifies a unique
residue of \(x\). The selector may use every hit, including
simultaneous and repeated hits, at every prime up to \(2^z\) on
a specified panel of at most \(n\) positions. Panel membership
can depend on the earlier cell information. Guesses can be
anywhere controlled by this same intercept.

For a particular address \(i\) let \(E_i\) denote primality and
\(F_i\) denote inclusion on the list. The uniform box obeys
\[
 \Pr(F_i\cap E_i)\le c\,\Pr(F_i)+2^{-350},\qquad
 c=\frac{e^\gamma(z\ln 2+1/(2z\ln 2))}{R\ln 2}.                 \tag{1}
\]
The table gives the panel sizes and parameters. The \(2^{-350}\)
term absorbs rounding and the transfer losses. The final two
columns use the sum over distinct choices, before any union
over different panels.

| \(a\) | \(z\) | \(n\) | \(e\) | \(R\) | Two choices below | Choices necessary for .50 |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | 40 | 2,686,976 | 1,300,000 | 22,600,000 | .000006309 | |
| 22 | 40 | 3,145,728 | 2,000,000 | 18,400,000 | .000007749 | 129,052 |
| 22 | 56 | 1,572,864 | 2,000,000 | 23,500,000 | .000008492 | 117,768 |
| 22 | 128 | 524,288 | 4,000,000 | 17,600,000 | .000025909 | 38,598 |
| 22 | 2,048 | 16,384 | 8,000,000 | 45,300,000 | .000161044 | 6,210 |

Here is the transfer argument. In the reference law keep the
actual early cells, then sample independent uniform residues at
each later prime. Write \(r_p=\nu_p/p\), where \(\nu_p\le n\)
is the number of distinct roots represented at that prime.
Since the whole panel is fixed, the indicators \(Y_p\) of
nonempty reports are independent in this law. The
[product estimates](quadratic_line_radius_strip_square_budget.md)
give
\[
 \sum_{2^a<p\le2^z}r_pt_p\le M=n(z-a+3.3/a).
\]
Indeed the log Euler product through \(2^t\) differs from
\(\gamma+\ln(t\ln 2)\) by at most \(1.1/t^2\) in absolute
value. Partial summation with weight \(t\) gives total error
at most \(1.1(1/z+1/a+1/a-1/z)\), below the allowance.
Use \(1/p\le-\ln(1-1/p)\).

Stop when the hit weight \(\sum Y_pt_p\) first exceeds \(M+e\).
Its reference probability is at most
\[
 \delta=\exp\{-e^2/[2z(M+e/3)]\}<2^{-620}
\]
by Bernstein with variance at most \(zM\). For any stopped or
completed record, the same bound covers the discarded part of
the [missed-residue square](prime_norm_window_sampler_transcript.md)
at log level \(L=\lceil M+e\rceil\). Its discarded mass is
the upper tail of an independent weighted Bernoulli sum on the
missed primes only, with parameters \(r_p\). This estimate holds
for every subset of misses.

The log product of forced primes is at most \(B_0+M+e+z\)
including overshoot. Use \(B_0=4706284\) for \(a=22\) and
\(47776108\) for \(a=25\), from the
[early counts](prime_norm_window_sampler_local.md) and
[dyadic counts](prime_norm_window_sampler_transcript.py).
The replay checks
\[
 100000+B_0+3(M+e)+2(R+1)<219000000-1900 .
\]
The largest \(z\) is 2,048. Its replay slack exceeds 4,389
bits before overshoot. All other rows have slack over 34,000.
The hit product therefore leaves a margin over 1,000 bits even
including the largest overshoot.

Apply the [separated-frequency bound](prime_norm_window_sampler.md)
to the square, with the prime upper sum at log level \(R\)
supported on primes above \(2^z\) for a chosen address. Its
normalized squared cost is at most \(c\) by the harmonic bound
and the product estimate. With no prime test use cost one.
The composite square has frequency denominators at most
\(2^{L+R}\), coprime to the forced progression step. As in
the [stopped-record argument](prime_norm_window_sampler_forecast.md),
the margin pays for both the endpoint term and the wrap cells.
Explicitly, in a window cell of length \(J\), with early product
\(Q\) and subsequent hit product \(D\), the progression length
is at most \(J/(QD)+1\) before misses. Here the window cell is
taken before fixing the early residues. Summing the endpoint
errors uses at most \(768\cdot2^{100000}\) such cells, \(Q\)
early assignments and the maximum \(D\) times the sum of the
later record probabilities. The relative endpoint charge is
below \(2^{-450}\). Weighting early residues uniformly in this
argument costs at most \(768\cdot2^{100000}Q/K\) in total
variation compared with their actual probabilities.

Thus stopping costs below \(2^{-440}\) in the actual law. On
retained records the reference probability of an event bounds
its actual probability from above up to \(2^{-430}\), and
including a prime test multiplies the reference term by \(c\).
Applying the former comparison to the complement controls the
reference probability by the actual one plus \(2^{-420}\).
This proves (1). A finite movement coupling adds less than
\(768\cdot2^{-128}\) once per draw.

## The paired-strip selector

Use the first table row on the original grid. A strip consists
of up to 32 consecutive lines of constant row, column, row plus
column or row minus column, clipped at the grid boundary. Include
scores for every desired displacement and overlap within the
two strips. A score, its address and its eligibility must be
computable from those two strips and the shared early information.
For each address keep its highest score and break ties by a
fixed ordering. The strips may have different orientations.
Any allowed independent training is fixed throughout.

Cover the ordered lines in each orientation by windows. Move
each window by its width minus 31, moving the last one only
as far as needed to flush its end to the boundary.

| Direction | Lines | Window width | Windows |
|---|---:|---:|---:|
| Row | 768 | 82 | 15 |
| Column | 16,384 | 1,749 | 10 |
| Rising diagonal | 17,151 | 1,749 | 10 |
| Falling diagonal | 17,151 | 1,749 | 10 |

Every strip lies in some window. A window has at most
\(82\cdot16384=1343488\) sites since every column or diagonal
has length at most 768. For each distinct pair of windows
rerun the ranking using only comparisons fully covered by their
union. This includes two strips in the same window. Each global
winner retains a witnessing score in at least one such reranking.
Competitors there can only lose score, so each winner is among
the first two distinct addresses in that reranking. With 990
panels, a union bound gives
\[
 \Pr(\text{prime in top two})<
 990(6.308782\cdot10^{-6})+768\cdot2^{-128}<.006246 .
\]
This proof needs the best individual comparison as a witness.
Summing scores across windows failed the witness property on
172 of 6,561 tiny panels. In particular this result concerns a
candidate screen built from the cubic grid. An ordinary map of
already known primes has a different input law.

## Streaming on the original grid

For the last four rows of (1), use \(G=4,8,24,768\) equal
consecutive blocks respectively. Each receives the observation
panel for all its positions with its own local starting intercept,
internal translations and local side information as above. The
initial vector of each block is stationary. Hide every translation
crossing a boundary. The selector may send one state from a set of
size \(D=2^b\) across each cut. This includes all storage that
can affect the result later. It returns at most two distinct
addresses after the final block. Fix independent coins and extend
the selector to every possible state and suffix with this cap.

Let \(X\) count primes in a particular block, and \(Y\) count
selected primes there. Use \(k=2c+2^{-300}\) and the ordinary
prime upper sum for a single hidden coefficient with no extra
windows at log level 109,499,000. The same endpoint margin gives
\[
 \mathbb EX\le u=\frac{n}{V_-\cdot109499000\ln2}+2^{-300},
 \qquad V_-=.04049846092781.
\]
The [movement norm](prime_norm_window_sampler_thin.md) implies
the covariance between functions on either side of a cut is
bounded by \(\lambda<3.014\cdot10^{-9}\) times their standard
deviations. Condition on the adjacent coefficient vectors and
use contraction of conditional expectation. This step requires
the crossing translation to be hidden.

First replace the subsequent blocks by an independent suffix.
For each outgoing state and address in this block take the
covariance of two indicators. On the left require that state
and a prime at that address. On the right require the suffix
from that state to select that address. The first probabilities
sum to \(\mathbb EX\) and the second to at most \(2D\).
By Cauchy this replacement costs at most \(\lambda\sqrt{2Du}\).

Now replace the prefix with an independent copy. For each
incoming state the expected number of selected primes as a
function of this block, averaging the independent suffix, is
between zero and two with mean at most \(k\) by (1).
Its second moment is at most \(2k\). Sum the covariances with
the incoming-state indicators by Cauchy to get cost at most
\(\lambda\sqrt{2Dk}\). The now independent inputs give mean
at most \(k\). Omit each absent cut at the two ends. Summing
the bounds for \(Y\) gives the ceiling
\[
 Gk+(G-1)\lambda\sqrt{2D}(\sqrt k+\sqrt u)+768\cdot2^{-128}.
\]

| Blocks | Exponent | Bits per cut | Two choices below |
|---:|---:|---:|---:|
| 4 | 40 | 50 | .435289 |
| 8 | 56 | 40 | .022540 |
| 24 | 128 | 40 | .043601 |
| 768 | 2,048 | 40 | .417466 |

## Arbitrary joint use with independent intercepts

For [separate starts](prime_norm_window_sampler_multistart.md)
freeze all translations, the shared nonconstant coefficients
and the other starting intercepts. Apply (1) to each target
using its own intercept. Every external observation is fixed.
Sum over targets after averaging the frozen data. The
probabilities of selection sum to at most the list length,
so the corresponding two-choice and necessary-choice columns
of (1) apply to the whole draw. This works at 4, 8 and 24
starts, and mathematically at 768 uniform independent starts.
The latter design has no calendar claim here.

For 24 starts there is also a sharper Dirichlet GRH bound
via the [local progression argument](prime_norm_window_sampler_local.md).
Use \(a=22,\ n=524288,\ P=2^{22}\) and a single fixed panel
per cell. The leading and trailing windows add only powers
of two to the progression step. Consequently no extra prime
divides that step above \(2^z\). The density cap is
\[
 c_{\rm GRH}=
 \frac{e^\gamma(z\ln2+1/(2z\ln2))}
 {(H-34)\ln2(1-2^{-560})},\qquad H=332192840 .
\]
Here \(H\) bounds the label bit length. The maximum expected
number of positive prime reports under either reference law is
\[
 M'=n(1+1/P)\ln\frac{z\ln2+1/(2z\ln2)}
                           {22\ln2-1/(44\ln2)} .
\]
Choose \(h\) as below. The positive tail exponent
\((h\ln(h/M')+M'-h)/\ln2\) exceeds 700. With
\(J=1.25506\cdot2^z/(z\ln 2)\), \(b_*=(P+1)/(P-n)\),
the signed endpoint charge in bits is at most
\[
 4706284+100000+40+
 h[3(1+\ln(Jn/h))+2\ln b_*]/\ln 2 .
\]
This pays for every window cell, every positive assignment,
two copies of the blank kernel and every target. It is below
the 52,903,549-bit allowance by over 380,000 bits in each row.
Also \(113000000+4706284+100000+3zh<H\).
The integral comparison then gives (1) with \(c_{\rm GRH}\).

| Exponent | \(h\) | Endpoint charge below | Two choices below | Choices necessary for .50 |
|---:|---:|---:|---:|---:|
| 40 | 334,000 | 42,638,068 | .000000429204 | 2,329,895 |
| 44 | 384,000 | 52,519,250 | .000000472072 | 2,118,325 |

## How often the reference bitmap obstruction applies

On the original draw, the hypotheses of the
[anonymous bitmap noise bound](prime_norm_window_sampler_anonenergy.md)
hold outside an event of probability below .00003042.
This checks which grids enter the reference experiment. The
later independent symbols are still a reference distribution.

Write \(Z=2^{32}\), \(N=12582912\), \(S=768\),
\(w=16384\), \(T=\sum_{Z<p\le2^{40}}t_p/p\in(7.91,8.09)\).
The [occupancy moments](prime_norm_window_sampler_meter.md)
give at least \(.624N\) expected live sites at \(Z\) and
variance at most \(N(.25+w2^{-351})(1+\lambda)/(1-\lambda)\).
Cantelli charges .000004337 for fewer than seven million.
A constant cubic at any later prime costs less than
\(4S/Z^2\) by summing \(S(1/p+1/K)^3\). Otherwise every
residue strikes at most \(3S=2304\) sites.

Count the weighted lost roots among the live sites by all
unordered pairs of equal roots on the *entire* grid, giving
each agreement at \(p\) weight \(t_p/p\). For the same index
in rows separated by \(j\), agreement has probability at most
\(1/p+1/K+\lambda^j\) by the walk covariance comparison on
residue indicators. The mean total for repeated indices is below
\[
 TN((S-1)/(2Z)+S/K+\lambda/(1-\lambda))<9.397.
\]
Use Markov at 380,000.

For different indices freeze the translations, cut all four
starting coefficients at their wraps and temporarily use complete
residues on each box. A pair agreement has probability \(1/p\).
Agreements at different primes are independent in the complete
law. At one prime two different unordered index pairs have
independent equations. After normalizing, the nonconstant
coefficient vector is \((1,i+j,i^2+ij+j^2)\), which determines
both sum and product and hence the unordered pair. Distinct
vectors with first component one are linearly independent.
For each pair at most \(S^2\) pairs have the same two indices.
Thus the mean and variance are bounded, up to \(2^{-450}\), by
\[
 \binom N2 T/Z,\qquad \binom N2 S^2\,40T/Z^2 .
\]
Indeed the complete-law means are constant across boxes.
Averaging over boxes costs at most \(4S2^{80}/K\) per
first or second moment term. The sum of absolute weights in
the squared count is below \((\binom N2 T)^2\), leaving ample
margin. Charge the squared deviation at threshold 173,700.
Together the two thresholds are \(553700=.01\cdot7000000\cdot7.91\).
Adding the small-live-set, constant-cubic and finite movement
errors gives the stated exception.

Consequently on these grids a separate low-frequency square
for each possible third bitmap requires reference norm cost
above \(e^{771}\) for full coverage at the old 2.54-million-bit
budget. This bounds one way of proving a prediction ceiling.
Merging bitmaps into output decisions changes the noise
agreement probability and needs another estimate.

## Checks

The [replay](prime_norm_window_sampler_cutscan.py) checks the
bounds with 192-bit intervals, all 51,454 strip starts, the
6,561 rank controls, 154 normalized index pairs and 44 selectors
on three successive states of an eleven-symbol noisy-copy walk.
Removing the left dependence affected nine selectors and
removing the right affected 32. Disclosing a crossing movement
allowed exact recovery in all 121 independent two-state pairs.
The first toy used a uniformly translated output and could
only detect the right cut. A clipped output exercised both.
Eleven low-priority M4 runs including probes and the first
toy control used 2.76 CPU seconds, 3.40 summed wall seconds
and at most 73,482,240 bytes peak RSS. The final replay used
.54 CPU seconds and .69 elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_cutscan.py
~~~
