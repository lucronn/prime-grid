# A sample of strips can bound the success of a pooled score

On one original grid, let each address score be a weighted average of
local comparisons taking values in \([0,1]\). A single sampled comparison
must provide its contribution at **every address** using only the
observations on its own sites and the shared early data. Arbitrary
overlap, repeated sites, zeros for missing contributions and dependence
across addresses are allowed. The sampling distribution over comparisons
is common to all addresses and known from the early data. The result
covers sums after division by the common total weight.

Use the [one-intercept panel bound](prime_norm_window_sampler_cutscan.md)
with the full early grid through \(2^{25}\), one panel of 2,686,976
sites through \(2^{40}\), and the same free coordinates and intercept
bits. Write \(S_{(j)}\) for the jth largest score. In each row below,
the probability of **any prime address with score at least
\(S_{(1001)}+\Delta\)** is below **.341016**. This includes success
among the top two whenever \(S_{(2)}-S_{(1001)}\ge\Delta\).

| Direction | Total lines per comparison at most | Draws | Sufficient gap \(\Delta\) |
|---|---:|---:|---:|
| Row | 64 | 2 | .981 |
| Row | 32 | 5 | .790 |
| Row | 16 | 10 | .540 |
| Row | 8 | 20 | .336 |
| Row | 4 | 41 | .230 |
| Row | 2 | 82 | .162 |
| Row | 1 | 164 | .114 |
| Column or diagonal | 64 | 54 | .200 |
| Column or diagonal | 32 | 109 | .140 |
| Column or diagonal | 2 | 1,749 | .036 |
| Column or diagonal | 1 | 3,498 | .026 |

A comparison of two width-32 strips uses at most 64 lines. Charge
16,384 sites per row and 768 per column or clipped diagonal.
The same argument takes any maximum site cost \(b\) with
\(m=\lfloor2686976/b\rfloor\) draws. For the total top-two probability,
add the probability that the gap falls short. A failure rate at most
.158 suffices to stay below .50. That rate has yet to be established
for a particular scoring rule. Small gaps can evade this test.

## Capture with one panel

Fix the complete data and choose a prime meeting the score condition
if one exists. Use this designation only in the proof. Draw \(m\)
comparisons independently with replacement using the early distribution.
Their union is a legal panel even when all comparisons are disjoint.
For each draw use a fresh independent uniform threshold in \([0,1]\)
shared across addresses. Count one point at address \(i\) when its local
contribution exceeds the threshold. The count at \(i\) has distribution
\({\rm Bin}(m,S_i)\) over the sampling coins, including when a comparison
is drawn repeatedly. Keep the \(L=8000\) highest counts, breaking ties
by fixed address order. This uses the sample alone.

Let \(p\) be the designated score, \(r=1000\), \(N=768\cdot16384\)
and \(T(q,k)=\Pr({\rm Bin}(m,q)\ge k)\). At most \(r-1\) other
addresses are in the full top \(r\). If the designated count reaches
\(k\) and the list misses it, at least \(L-r+1\) of the remaining
\(N-r\) addresses must also reach \(k\). Each has score at most
\(p-\Delta\). Markov's inequality gives a capture probability at least
\[
 \max_{1\le k\le m}\left[T(p,k)-
  \frac{N-r}{L-r+1} T(p-\Delta,k)\right].
\]
The list is identical for every choice of the proof threshold \(k\).
This allows a separate bound for every \(p\) without knowing any
population score in the sampled selection procedure.

For the displayed gaps the [replay](prime_norm_window_sampler_poolgap.py)
certifies capture above .074 for every \(p\in[\Delta,1]\).
On each interval \([j/1000,(j+1)/1000]\) evaluate the first tail at the
left endpoint and the second at the right endpoint less the gap.
Monotonicity gives a lower bound throughout. Floating point proposes an
integer threshold from the likelihood ratio. Arb checks the resulting
bound directly. Successive binomial mass ratios decrease, so once
the ratio is below one, a geometric sum bounds the uncomputed tail.

The expected number of primes on the sampled list is at most
\(cL+N2^{-350}\) by equation (1) of the panel bound, averaging over
independent coins. Each grid with a qualifying prime contributes at
least .074 to this expectation over those coins. Thus the probability
of the stated event on the physical draw is at most
\[
 \frac{cL+N2^{-350}}{.074}+768\,2^{-128}<.341016.
\]
The argument charges the entire shortlist and applies the movement
coupling once. It needs neither independence across addresses nor a
model for the distribution of the full scores.

## Check and cost

The replay also exhausts binary tables of four addresses by three
comparisons, two draws with replacement and a three-address shortlist.
Both leading addresses were checked for every table with a strict
second-to-third gap, giving 7,728 inequalities including sample ties.

One low-priority single-threaded replay took 1.11 user and .04 system
seconds, 1.17 wall seconds and 72,810,496 bytes peak RSS. Including
exploration and earlier checks, the six timed runs took 21.40 user
and .24 system seconds, 21.86 summed wall seconds and the same peak
RSS. All computations used generated tables or numerical bounds.
