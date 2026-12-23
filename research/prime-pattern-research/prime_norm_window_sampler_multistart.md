# Independent starting intercepts on the 768-segment cubic grid

With **24 independent intercepts**, the original 48 binary
selection replies suffice for a conditional one-year probability
above **.50062469**. Restricting each reply to one intercept
group uses at most 63 replies and gives .50094224. Both schedules
use 12,582,912 positions, two proof attempts and one independent
replay. The cost model assumes Dirichlet GRH for supply and
10 ms per visited band plus 675 µs per added bit of cutoff
exponent for all later screening. Producing those replies at
that price remains open.

## Resetting the intercept

Use the [original short cubics](prime_norm_window_sampler_thin.md),
with \(K=2^{219000000}\), the same wheel \(m\) and offset \(o\).
For \(0\le s<768,\ 0\le i<16384\), take
\[
 n_{si}=o+m\{s2^{50}K+a_s+(1+b_s)i+c_si^2+d_si^3\}.
\]
Keep the global segment number \(s\) across resets. The labels
increase strictly within segments and lie in disjoint successive
ranges. All satisfy the same digit bounds and proof hypotheses.
For each fixed address and fixed \(b_s,c_s,d_s\), the
[GRH progression count](prime_norm_window_sampler_origin.md)
gives prime probability at least
\(1/(V_+H\ln 2)-2^{-180}>2^{-24}\) for uniform \(a_s\).
Thus every address admits over \(2^{218999976}\) prime intercepts.
Use zero prior exclusions.

Partition into \(g=2,4,8,24\) consecutive groups of \(768/g\)
segments. Draw four independent uniform coefficients initially.
Within a group use the existing full four-coordinate transition.
On crossing to a new group draw a fresh uniform \(a_s\), and
keep moving \(b,c,d\) by the three-coordinate version of the
transition. The three nonconstant coefficients continue on one
walk through all 768 segments. Conditional on those coefficients
and all translations, the \(g\) starting intercepts are independent
uniform words. A comparison variant restarts all four coefficients
independently at every boundary.

For a transition choose one uniform prime \(q\in[2^{56},2^{57})\).
Each moving coordinate independently adds
\(\lfloor Ku/q\rfloor+v\bmod K\) with \(u\) uniform below \(q\)
and \(v\) uniform below \(2^{36}\). Every segment retains the
uniform four-dimensional marginal law. The centered norm at an
ordinary transition is \(\lambda<3.014\cdot10^{-9}\). At a
boundary the fresh intercept kills every Fourier character with
a nonzero intercept frequency. For a remaining nonconstant
character choose a nonzero frequency among the three moving
coordinates and use the same bound as for four. A full reset has
centered norm zero. Products over consecutive cuts therefore have
norm at most \(\lambda^{\text{number of cuts}}\), and the same
holds in reverse time. The probability calculations average
over the moving coefficients.

## Time and tape

A wide word uses 27,375,000 bytes. Each ordinary transition uses
4,096 denominator trials of 56 bits and four pairs of 192
numerator bits and 36 jitter bits, totaling 28,786 bytes. Round
each three-coordinate boundary separately to 28,758 bytes.
The finite transition error stays below \(2^{-128}\) per cut.
Compared with the 131,578,862-byte one-start schedule, each
additional intercept costs 27,374,972 bytes. The precise tapes are
\[
\begin{aligned}
 B_{\rm intercept}&=(g+3)27375000+(768-g)28786+(g-1)28758,\\
 B_{\rm full}&=4g\cdot27375000+(768-g)28786 .
\end{aligned}
\]
Price input at one decimal MB per second, rounded up. A local
timing for sixteen discarded 256 KiB buffers from the system
random byte interface took .01184 seconds for 4 MiB. The tape
budget is a sensitivity assumption for a full run with independent
uniform words.

Keep the [slower calendar](prime_norm_window_sampler_laddercost.md)
with 75 days reserved, 10,800 setup seconds, 18,029,522.75
projected T4 seconds for two primaries and independent replay,
3,240,193.372 seconds for unfused linear operations, .031 seconds
per position for handling and the exact initial screen through
exponent 32, and .25 seconds on all 767 cuts. Substitute the tape
charge above for the original 120 seconds. Setup and acquisition
must cover any reductions of the additional wide inputs and group
bookkeeping. The bounds below allow the full draw to run even
when proofs could stop earlier.

Use 313 bands through exponent 70,000,000, stopping an address
at the first nonzero count modulo 16. The existing fourth-moment
calculation applies to the nonidentical kernels above. At 675 µs
the mean for later screening is below 2,892,778 seconds and the
fourth root of the centered fourth moment below 172,550 seconds.
Divide that root by the time left above the mean and raise the
ratio to the fourth power for the overload debit. The first occupied band wrap debit
is below \(1.793\cdot10^{-9}\). These charges precede the
selection and execution losses.

## Ordered marks and modular counts

On independent uniform segments, use the
[ordered pair transfer](prime_norm_window_sampler_laddercost.md#ordered-outcomes-in-a-segment)
through all 768 segments, with no extension. The chance of a
prime among the first two marks, using every available mark
if fewer exist, is at least .51822582718. Cached marks can be
used directly. For binary replies, split into \(G\) equal
selection groups, each a whole number of segments. Ask for
nonzero mark count modulo \(B\) on the current suffix, bisect
positive suffixes and continue just after each selected mark.
The [selection argument](prime_norm_window_sampler_thin.md#queries-and-success-criterion)
gives at most \(G-1+2(1+\lceil\log_2(N/G)\rceil)\) replies,
where \(N=12582912\). Correct selection is guaranteed if each
group has fewer than \(B\) marks.

To charge overflow directly, let \(q\) be the upper mark rate
from the four-site estimate, \(w=16384\), and \(C\) the mark
count of one segment. For \(1\le j\le4\),
\[
 \Pr(C\ge j)\le \mathbb E\binom Cj
 \le t_j=\binom wj(q^j+2^{-176}).
\]
Charge \(768t_4\) for any segment with four or more marks.
The clipped count \(\min(C,3)\) is stochastically dominated
by the distribution with probability generating polynomial
\[
 P(z)=1-t_1+(t_1-t_2)z+(t_2-t_3)z^2+t_3z^3 .
\]
Since segments here are independent, the complete overflow
debit is at most
\[
 768t_4+G\left(1-\sum_{k=0}^{B-1}[z^k]P(z)^{768/G}\right).
\]
This subtraction costs .00031758 or less for \(G=3,B=8\).
It needs no independent-site model within a segment.

Restore movement by comparing the joint event of success and
no overflow at each cut. There are at most \(3B\) live states
for the current count and zero failures, one failure or success.
A future and a past event conditional on the adjacent coefficient
vectors each have centered norm at most \(1/2\), giving a
\(3B\lambda/4\) debit per moving cut. Cached selection needs
only two live states. Charge the finite tape once on all moving
cuts and the usual \(.002102+2^{-60}\) execution allowance.

## Results

The fixed selector uses \(G=3,B=8\) and allows replies spanning
intercept groups. The local selector uses \(G=g\) with modulus
16 for two groups and eight otherwise. The local reply limits
are 49, 49, 51 and 63 for 2, 4, 8 and 24 groups. Seconds available
for later screening and probability floors round down.

| Reset | Groups × segments | Tape bytes | Input s | Seconds left | Cached | Fixed 48 | Local |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Intercept | 2 × 384 | 158,953,834 | 159 | 3,385,062 | .50102916 | .50069887 | .50100255 |
| Intercept | 4 × 192 | 213,703,778 | 214 | 3,385,007 | .50102241 | .50069213 | .50095210 |
| Intercept | 8 × 96 | 323,203,666 | 324 | 3,384,897 | .50100891 | .50067862 | .50099545 |
| Intercept | 24 × 32 | 761,203,218 | 762 | 3,384,459 | .50095498 | .50062469 | .50094224 |
| All four | 4 × 192 | 459,992,504 | 460 | 3,384,761 | .50099219 | .50066196 | .50092193 |
| All four | 8 × 96 | 897,877,360 | 898 | 3,384,323 | .50093820 | .50060803 | .50092486 |

At the earlier 250 µs charge every fixed-selector floor exceeds
.51579163. The nominal 48 replies describe the selection stage.
Each one still requires an arithmetic producer, with the price
covering every earlier positive and negative screen response.

The [192-bit interval replay](prime_norm_window_sampler_multistart.py)
also checked 618 small selection paths and 128 boundary Fourier
multipliers. Two probes and the final replay on a low-priority
M4 thread used 2.42 CPU seconds, 2.80 summed wall seconds and
89,047,040 bytes peak RSS. Inputs were analytic probabilities,
synthetic controls and small disposable timing buffers.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_multistart.py
~~~
