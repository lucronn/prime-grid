# Graph diffusion on the prize-size candidate list

The highest-risk tenth selected by graph diffusion contained
**46,411 subsequently factored candidates**. A random tenth has an
expected **46,383.75**, with a central 95% range of 46,002 to 46,766.
The ranking had AUC **0.500028**, where 0.5 is random ordering.
This experiment found no predictive advantage for prioritizing
the next factor search. [Replay](proth_diffusion_graph.py)

## Fixed evaluation

The inputs are the actual \(n_t=1+2^{332192807}(2+3t)\) with
\(0\le t<2^{26}\). The protocol fixed the partitions, four steps,
chronological split, metrics and random control before scoring.
It uses every available label in the evaluation population.

* The graph contains all 5,438,811 [trial survivors through 30 bits](proth_eta_band31.md).
  Its only initial heat sources are the 175,810 distinct labels in
  the archived 30–31-bit factor records. Each receives one unit,
  irrespective of how many factors appeared. All others start at zero.
* The [31-bit eligible mask](proth_eta_band31.md) contains 5,262,516
  evaluation labels, disjoint from the initial heat sources. The graph
  also contains 495 unscored nodes. Keeping them until scoring prevents
  the earlier special-case and smooth-order exclusions above the
  cutoff from supplying information to the graph.
* Only after freezing the scores and the random permutation does
  the evaluator read that mask and the [31–34-bit archive](proth_eta_band34.md).
  The 485,599 witness rows cover 463,879 distinct labels, including
  463,838 in the evaluation population. Each of these counts once.
  A positive outcome means a factor in this later interval. The
  other 4,798,678 labels survived that interval and have unknown
  primality for purposes of the experiment.

The first run used the scores-only entry point. The evaluator
requires the same SHA-256 values over the full graph on replay.
The score vector uses little-endian binary64 values in ascending
label order. The control uses a little-endian 32-bit permutation
of the full graph, shuffled by NumPy PCG64 with seed 20261217.

| Frozen input | SHA-256 |
|---|---|
| Scores | 9b74a09304944603a25c82266fd6f0d93c5128e29f1bb0f37b744388a23793b1 |
| Control | 070071e24b183c71eee391336eddb5fed3a752b40d318bdcae6713b55f5c95cf |

## The graph

At each step half the heat stays in place. The remaining half
chooses uniformly among four partitions and moves to a uniform
member of the same group, allowing a return to the source.

| Group code | Shared information |
|---|---|
| \(\lfloor t/2048\rfloor\) | Nearby positions |
| \(t\bmod32768\) | Low 15 bits |
| \(t\bmod5005\) | Residues modulo 5, 7, 11 and 13 |
| \(t\bmod7429\) | Residues modulo 17, 19 and 23 |

For a partition \(g\), let \(M_g\) replace each score by the group
mean. Four updates apply \(x\gets x/2+\sum_gM_g x/8\). The code
sums by group without building a dense adjacency matrix. A separate
60-node calculation with the full transition matrix matched to
\(10^{-14}\). The four steps took 0.942 CPU seconds on a single
low-priority thread in the first evaluation. The initial evaluation
used 5.944 CPU seconds. The full replay with the additional checks
below used 7.945 CPU seconds.

## Results

The primary endpoint is the lift in the highest-risk 10%, defined
as that subset's factor rate divided by the overall rate of
8.813997%. The low-risk tenth, AUC and decile counts are secondary.
Each outer tenth contains 526,251 labels. Scores sort in ascending
order with ascending index breaking ties. There were zero equal
adjacent scores on the evaluated population.

| Ranking | Risk tenth | Factor hits | Rate | Lift | Block sensitivity range | Directional random-order tail |
|---|---|---:|---:|---:|---:|---:|
| Diffusion | High | 46,411 | 8.81918% | 1.00059 | 0.99250–1.00867 | 0.44525 |
| Diffusion | Low | 46,446 | 8.82583% | 1.00134 | 0.99307–1.00961 | 0.62633 |
| Fixed random control | High | 46,821 | 8.89709% | 1.00943 | 1.00106–1.01779 | 0.01267 |
| Fixed random control | Low | 46,088 | 8.75780% | 0.99362 | 0.98568–1.00157 | 0.06501 |

Under a uniformly random ranking, the number in a prespecified
outer tenth has a hypergeometric distribution. The replay uses
probability ratios outward from its mode, stopping at relative
mass below \(10^{-30}\). This gives a central 95% lift range of
0.99177–1.00824. The table uses the upper tail for high-risk and
the lower tail for low-risk. For a separate sensitivity check,
delete each contiguous block of 65,536 original indices in turn,
keeping the fitted ranking and cutoff fixed. The reported ranges
are the observed lift plus or minus 1.96 delete-block jackknife
standard errors. They describe sensitivity to deleting blocks
from this finite list.

AUC is the fraction of factor-hit and interval-survivor pairs
ranked with the hit higher. With \(N\) labels and \(H\) hits, its
random-ranking standard deviation is
\(\sqrt{(N+1)/(12H(N-H))}=0.000444\). The two-sided normal
reference tails were 0.9502 for diffusion and 0.00478 for the
fixed random control, whose AUC was 0.501252. That unusual random
draw is retained in full. The control uses only the predetermined
permutation. An independent decoder and direct count of outranked
survivors by binary search reproduced its AUC and outer counts.

| Ranking | Hits by tenth, from lowest to highest risk |
|---|---|
| Diffusion | 46,446 · 46,550 · 46,318 · 46,345 · 46,094 · 46,252 · 46,432 · 46,470 · 46,520 · 46,411 |
| Fixed random control | 46,088 · 46,163 · 46,207 · 46,525 · 46,072 · 46,334 · 46,728 · 46,557 · 46,343 · 46,821 |

A post-evaluation diagnostic planted an artificial outcome at
\((t\bmod5005)\bmod17=5\). After seeding the first ten periods of
5,005 consecutive indices, the same four-step walk ranked all
2,950 positives ahead of the other nodes in the next 50,050
indices. The experiment on actual labels used the original frozen
scores throughout.

The later-factor endpoint leaves the true prime rate in each score
band unknown. The search still requires independent primality tests.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_diffusion_graph.py
~~~

Append --scores-only to reproduce the graph and digests before
reading the evaluation mask or later archive.
