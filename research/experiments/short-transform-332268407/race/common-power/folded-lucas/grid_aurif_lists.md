# How far can two lists compress the quartic grid?

For the 6,902,298 [surviving signed inputs](grid_aurif_pixels.md), two lists representing every target as an absolute difference require **at least 2,763,600 total entries**. This limits the reduction in entries to 2.498×. The same bound holds for absolute sums. If each target can choose between sum and difference, at least **1,842,400 entries** are required, a reduction of at most 3.747×.

These bounds concern exact integer targets. The [Proth calculation](grid_proth_chirp.md) uses a much shorter two-list representation in a different family. Bounds on list lengths alone give no running time for modular identities or other methods.

[Integer and interval checks](grid_aurif_lists.py) · [Three-moment proof](grid_aurif_moments.md) · [Four-power calculation](grid_aurif_aggregate.md)

## Targets and the short relation claim

The input strip is
\[
  T=\pm2^{625a}5^{625b+312},\qquad
  5\le b\le16299,\qquad 132876\le a+b\log_2 5<133388 .
\]
Write \(R(T)=1+3T+5T^2+5T^3\) and \(N=1+5TR(T)\). Choose any one of the four families
\[
 (N-1)/10,\qquad (N-1)/6250,\qquad R(T),\qquad (N-1)/(5|T|).
\]
For each family, a signed sum of between 1 and 20 targets at distinct signed inputs cannot vanish. This also holds before any exclusions on the strip. The first two targets differ by a common multiplier. For the last, the sign of \(T\) can be absorbed into the coefficient of \(R(T)\).

Suppose there is such a relation, with coefficients \(\epsilon_i=\pm1\). Write \(d_j=\sum_i\epsilon_iT_i^j\), including \(d_0=\sum_i\epsilon_i\). Put \(L=83{,}048{,}224,\ U=83{,}368{,}225\). The [size bounds](grid_aurif_tower.md) give \(L\le\log_2|T_i|<U\) and \(a_i\ge95031\).

For a quartic, the relation reads \(d_1+3d_2+5d_3+5d_4=0\). The higher powers force \(2^{2\cdot625\cdot95031}\mid d_1\), exceeding its absolute bound \(20\cdot2^U\). With \(d_1=0\) the same argument gives \(2^{3\cdot625\cdot95031}\mid d_2\), exceeding \(20\cdot2^{2U}\). For the cubic first reduce \(d_0+3d_1+5d_2+5d_3=0\) modulo \(2^{625\cdot95031}\) to get \(d_0=0\). The odd coefficients allow the same two steps and then \(d_3=0\).

## Two vanishing moments require more than ten inputs

For any nonempty collection satisfying \(d_1=d_2=0\), consider the layer of points with the smallest \(a\) and the layer with the smallest \(b\). Each contains at least six terms. To see this, divide each moment by the corresponding power of the common factors, retaining just the minimum layer modulo \(2^{625}\) or \(5^{625}\) respectively. Factors from the other prime are units. Suppose a layer has at most five terms.

* **Minimum \(a\).** Normalized inputs are \(x_i=\pm5^{625t_i}\), \(0\le t_i\le220\), since a fixed column spans less than \(512/\log_2 5\) rows. All squares are 1 modulo 8. Thus the two coefficient signs occur equally often, with at most two terms on each side. Matching first and second moments gives matching monic polynomials modulo \(2^{624}\) by the identities for the sum and product of two roots. Evaluate at a root on one side. The product of at most two differences on the other side must vanish modulo \(2^{624}\). Distinct normalized inputs differ with valuation at most 9, since \(v_2(5^{625d}-1)=2+v_2(d)\) for \(1\le d\le220\), and a sum has valuation 1. This is impossible.
* **Minimum \(b\).** Normalized inputs are \(x_i=\pm2^{625t_i}\), \(0\le t_i<512\). Each square is \(1\) or \(-1\) modulo 3125. The second moment forces an even count, so there are two or four terms. The [enumeration](grid_aurif_lists.py) checks all unordered pairs with repetition from 1,024 signed inputs modulo \(5^{25}\). The 512 zero sums are opposite pairs and all 524,288 nonzero sums are distinct. Thus the first moment forces the terms \(\epsilon_i x_i\) to pair into opposites. For four terms, compare the first two with the negatives of the last two. Either both pair sums vanish or uniqueness gives a cross-pairing. Since the signed inputs are distinct, each pair uses both signs of the same magnitude with equal coefficients. The second moment would now require a single unit to vanish, or two distinct squared magnitudes to be equal up to sign modulo \(5^{625}\). Their sum or difference divides their fourth-power difference, whose 5-adic valuation is \(5+v_5(|t_i-t_j|)\le8\).

With at most ten inputs, the two minimum layers therefore meet. From a point attaining both minima, the strip forces the full \(b\)-span to be at most 220.

For any span at most 441, distinct magnitudes differ by a factor greater than 1.9. For span at most 220 the only displacement within a factor 5 is \((\Delta a,\Delta b)=\pm(-339,146)\). The script checks these strict inequalities with 128-bit Arb intervals for \(625|d\log 5-v\log 2|\), using the two neighboring integers \(v\) for each positive row distance \(d\). Other integers and horizontal steps have log ratio at least \(625\log 2\).

Collect the second moment by magnitude. A largest nonzero coefficient has magnitude at least one and its smaller terms contribute at most \(2/(1.9^2-1)<1\) times its squared base. Thus every coordinate must have both signs with opposite coefficients. The first moment, divided by 2, has one signed term per magnitude. At most one smaller magnitude is within a factor 5 of the largest. The entire smaller tail is at most
\[
 \frac1{1.9}+\frac1{5(1-1/1.9)}<1
\]
times the largest, a contradiction.

## From ten inputs to twenty

If sorted columns have a gap of at least 513, split at that gap. Let \(a_R\) be the first column on the right and \(b_L\) the minimum row on the left. For each \(j=1,2\) the left partial moment is divisible by
\[
 \left(2^{625a_R}5^{625b_L+312}\right)^j.
\]
The 5-part comes from the left and the 2-part from equality to the negative right moment. Use a left point at \(b_L\) to bound the log of the base below by \(L+625\cdot513>U+6\). Both partial moments must vanish on both sides. One side contains at most ten terms, already excluded.

Thus the \(a\)-span is at most \(19\cdot512\). The gcd \(G\) of all magnitudes has \(\log_2 G\ge L-625\cdot19\cdot512\), using the point at minimum \(b\). For the quartic \(d_3=-d_4\), so \(G^4\mid d_3\). Since \(4(L-625\cdot19\cdot512)>3U+12\), this forces \(d_3=d_4=0\).

Both target types now have three vanishing moments. The [three-moment argument](grid_aurif_moments.md) proves that each minimum layer has at least ten terms. For the quartic there is also a shorter check. A normalized fourth power equals 1 modulo 16 on the minimum-\(a\) layer and modulo 3125 on the minimum-\(b\) layer. With at most nine terms the coefficient counts would balance, at most four per side. Newton's identities give identical monic polynomials modulo \(p^{625-v_p(4!)}\) for the layer prime \(p\). Evaluating at a root gives a product of at most four differences, with valuation at most \(4\cdot9\), a contradiction.

If the layers intersect, the narrow-span argument applies at any count. If disjoint, all 20 terms are on their union. The leftmost point on the minimum-\(b\) layer has \(a\le a_{\min}+512\) by the gap bound. Compare it with a point of greatest \(b\) on the minimum-\(a\) layer. The strip gives \(\Delta b\log_2 5<1024\), hence \(\Delta b\le441\). The factor 1.9 separation still forces opposite coefficients at every coordinate by \(d_2=0\). In the third moment divided by 2, the smaller tail is at most \(1/(1.9^3-1)<1\) times the largest term. This contradicts \(d_3=0\) and proves the claim.

## Counting list entries

For each of the \(m=6{,}902{,}298\) targets, draw one edge between its two list entries. For a uniform choice of sums or differences, negate the second list if needed to obtain differences. Each edge may have either orientation. Parallel edges would repeat an absolute target. A simple cycle of length at most 20 would telescope to a forbidden signed sum of distinct targets. The bipartite graph therefore has girth at least 22.

For \(n\) vertices and average degree \(d=2m/n\), the required lower bound is immediate when \(n\ge m\). Otherwise repeatedly remove vertices of degree at most one. The average degree can only increase and the remaining graph is nonempty. In this graph of minimum degree two, from either end of an edge grow a tree of depth ten avoiding the central edge and immediate reversals. All vertices in the two trees are distinct since any collision creates a cycle of length at most 21.

For completeness, choose a uniform directed edge and extend by choosing uniformly at each step among neighbors other than the previous vertex. The directed edge stays uniform, since each incoming edge has exactly one fewer available continuation than the degree of its endpoint. For a fixed starting edge, the expected reciprocal of the conditional probability of the chosen length-\(j\) continuation equals the number of such continuations. Averaging over starting edges and applying Jensen's inequality to the exponential gives a lower bound
\[
 \exp\left(j\frac{\sum_v d_v\log(d_v-1)}{\sum_v d_v}\right)\ \ge\ (d-1)^j.
\]
Here \(d_v\) are the remaining degrees, and \(x\log(x-1)\) is convex for \(x\ge2\). Sum over both directions and depths to obtain
\[
 n\ge 2\sum_{j=0}^{10}(2m/n-1)^j.
\]
Integer comparison after clearing denominators gives \(n\ge2{,}763{,}600\). If each edge chooses sum or difference independently, duplicating the smaller list with negated entries converts the system to absolute differences using at most \(3n/2\) entries. Hence \(n\ge1{,}842{,}400\) in this case.

### Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_aurif_moments.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_aurif_lists.py
~~~
