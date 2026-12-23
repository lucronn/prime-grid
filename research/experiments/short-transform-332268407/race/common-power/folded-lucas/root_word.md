# Decoding a root distance from 60% accurate signs

With **640 distinct probes at 60% independent sign accuracy**, the
nearest-template decoder passes at least **85.7909782%** of prime
draws. Its composite pass rate is at most **50.3120128%**. At 65%
accuracy, 320 probes suffice for a **93.7916305%** prime pass rate.
These are finite probability bounds conditional on the stated noise
model. The cost and availability of the sign predictor remain open.
[Integer calculation](root_word.cpp) · [Independent checks](root_word.py)
· [All bounds and parameters](root_word.json)

## Decoder

Use a [sieved Riesel candidate](paired_band.md). Draw \(t\) uniformly
modulo \(n\), set \(z=t^2\bmod n\), \(x=2\|t/n\|\). The predictor
receives \(n,j^2z\bmod n\) at probes \(j=1,\ldots,J\). Its target is
the sign of \(\cos(\pi jx)\), encoded as zero for positive, one for
negative. For nonzero \(t\) on a prime the queried squares are all
distinct since \(2J<n\).

Take \(L\) centers \(x_i=(2i+1)/(2L)\), \(0\le i<L\). Precompute
the binary word \(c(x_i)_j=\lfloor jx_i+1/2\rfloor\bmod2\),
using the right-hand limit at a zero of the cosine. Select a center
with minimum Hamming distance to the observed word. Break ties
uniformly across minimizing centers. Report \(x_i/2\). The scorer
accepts when its absolute error from \(\|t/n\|\) is at most
\(\epsilon=1/(2J)\). This requires one XOR and population count
per 64-bit block of each template. At \(J=640\), the 4,480 packed
templates occupy 358,400 bytes.

The first table assumes independent sign flips of probability \(1-p\)
conditional on each nonzero prime root. This requires a conditional
error model beyond a single marginal accuracy measurement. \(T\) is an
analysis cutoff. The decoder only uses \(J,L\).

| \(p\) | \(J\) | \(L\) | \(T\) | Prime pass at least | Composite pass at most |
|---:|---:|---:|---:|---:|---:|
| 65% | 120 | 360 | 45 | 53.0372393% | 51.6527788% |
| 65% | 128 | 384 | 48 | 56.0832588% | 51.5502940% |
| 65% | 192 | 768 | 75 | 76.1844301% | 51.0362424% |
| 65% | 256 | 1,024 | 101 | 86.8779290% | 50.7781993% |
| 65% | 320 | 1,600 | 128 | 93.7916305% | 50.6230479% |
| 60% | 336 | 1,344 | 139 | 52.2565146% | 50.5934676% |
| 60% | 384 | 1,536 | 160 | 59.2751473% | 50.5194780% |
| 60% | 448 | 2,240 | 188 | 68.1497674% | 50.4454331% |
| 60% | 512 | 3,072 | 216 | 75.4845225% | 50.3898631% |
| 60% | 640 | 4,480 | 273 | 85.7909782% | 50.3120128% |

For composites, arbitrary predictions are permitted. Two roots related
by a nontrivial CRT sign flip give identical inputs and can share all
predictor and decoder coins. One answer hits both only if their
distances differ by at most \(2\epsilon\). The [paired-root
bound](bin_tolerance.md#exact-composite-bound) gives the ceiling
\(1/2+4\epsilon-8\epsilon^2+10^{-8}\) used here.

## Counting the errors on a prime

Cut \([0,1]\) at the distinct \((2i+1)/(2j)\) for
\(0\le i<j\le J\). On each cell the true word \(c\) is constant.
A center is safe if it lies within \(1/J\) of every point in the cell.
Among safe templates choose a reference \(g\) minimizing
\(e=d_H(c,g)\), breaking ties by index. Charge the entire cell as
possible failures if there is no reference or \(e>\min(24,\lfloor J/8\rfloor)\).
The scorer and decoder never need the reference.

For an unsafe competitor \(v\), put
\[
 d=d_H(g,v),\qquad b=(d+e-d_H(c,v))/2.
\]
Of the \(d\) coordinates where the two differ, \(b\) favor \(v\)
before the noise. Define \(M(s,h)\) as the law of a sum of independent
variables \(\mathrm{Bin}(s-h,1-p)+\mathrm{Bin}(h,p)\).
The number \(A\) of observed disagreements with \(g\) on the differing
coordinates has law \(M(d,b)\). The number \(B\) on the remaining
coordinates has law \(M(J-d,e-b)\), independently.

Charge the event \(d_H(\mathrm{observed},g)>T\) once for the whole
codebook. This has probability \(\Pr[M(J,e)>T]\). On the remaining
outcomes the competitor wins against \(g\) if \(2A>d\), with half
weight for \(2A=d\). Indeed a uniform random priority permutation
implements all ties, and a selected competitor must outrank \(g\).
The additional charge for this competitor is therefore
\[
 \sum_{k=\lceil d/2\rceil}^{\min(d,T)}
 (1-\tfrac12{\bf1}_{2k=d})\,\Pr[A=k]\Pr[B\le T-k].
\]
Add the competitor charges by a union bound and cap the cell error
at one. The shared cutoff avoids charging each rare observation with
many sign errors separately for every competitor.

Weight the resulting bounds by cell length. With \(C\) cells the
folded prime grid changes the result by at most \(4C/n\), by counting
the two arcs for every cell. Allow \(1/n\) more for the zero root,
using \(n>2^{300}\) in the replay.

## Conditional accuracy lower bounds

The following variant allows the noise on each probe to depend on
earlier responses. Require correctness probability at least \(p\)
conditional on the true root and the entire preceding transcript.

| Minimum \(p\) | \(J\) | \(L\) | \(T\) | Prime pass at least | Composite pass at most |
|---:|---:|---:|---:|---:|---:|
| 65% | 144 | 1,152 | 54 | 53.4924641% | 51.3792449% |
| 65% | 256 | 1,536 | 101 | 82.6498678% | 50.7781993% |
| 65% | 320 | 1,920 | 128 | 90.2669869% | 50.6230479% |
| 60% | 416 | 2,912 | 174 | 51.9356977% | 50.4796146% |
| 60% | 512 | 3,584 | 216 | 64.3091910% | 50.3898631% |

For a fixed priority order, the event that **some unsafe template
outranks the reference** is increasing in each observed disagreement
with \(g\). On coordinates where \(c=g\), couple those disagreements
to independent Bernoulli variables of parameter \(1-p\) using one
fresh uniform variate per step. On every other coordinate force a
disagreement. This dominates the event coordinatewise. Apply the
cutoff and union bound after the coupling, using
\(M(s,h)=\mathrm{Bin}(s-h,1-p)+h\). The replay records this variant
in the separate array named robust_bounds.

## Numerical controls

All production probabilities round upwards in units of \(2^{-50}\).
The recurrence for each point mass takes a convex combination of
two earlier masses rounded up to the next unit. Its accumulated
pointwise rounding error is at most \(J\) units. Cumulative masses
are capped at one when used as probabilities. Products use unsigned
128-bit intermediates. The integer scale and \(J\le768\) keep the
probability sums inside 64 bits. The production rows have at most
166,206 cells. The final prime bounds round down to parts per billion,
and the composite bounds round up.

The independent replay enumerates every noisy word on every interval
for 8, 9 and 10 calls, totaling 74,752 cases per model. It computes
the true probability of selecting an unsafe center, including all ties,
and the exact rational union bound. For both models the C++ bound was
at least the rational result and within \(10^{-10}\) of it.

    rtk proxy nice -n 19 python3 -B root_word.py
