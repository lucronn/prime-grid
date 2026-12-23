# Smallest multiplier for the sparse grid

The smallest positive multiplier covering **4,972,308** screened indices by divisibility has **7,780,926 bits**. It reduces the number of separate queries to one. The shared exponent still has 339,973,735 bits and the product modulus needs about 206.47 TB for one dense residue. The [denominator grid](grid_parallel_pellfirst.md) makes the multiplier one by changing the candidates. [Reproduction script](grid_parallel_pellperiod.py) · [Sparse grid and order proof](grid_parallel_pellbinary.md)

## Coverage and cost

The earlier sparse grid uses \(N_h=1+hA,\ A=2^{332192810}+2^{110730958},\ h=6i+5,\ 0\le i<2^{26}\). There are 6,661,680 survivors of screening through \(2^{26}\). For the product Q of any subset, and odd positive v, the earlier order proof gives
\[
 \gcd(Q,3^{vA/2}+1)=
 \prod_{\substack{N_h\mid Q,\ N_h\text{ prime}\\ \delta_h\mid v}}N_h,\qquad
 \delta_h=\operatorname{ord}_{N_h}(-3^{A/2})\mid h.
\]
If \(h\mid v\), a prime at h will always be detected. Actual orders could be smaller. We optimize this unconditional divisibility coverage.

For comparability take the earlier rough density \(\rho=1.3940150224269674\cdot10^{-7}\) as a fixed input. Under independent outcomes the halfway point is \(K_*=-\log 2/\log(1-\rho)=4972307.47944\ldots\). Set \(K=\lceil K_*\rceil\). The number K depends on the model. The following minimum for this fixed K is exact.

Write \(H=402653183,\ T=\lfloor\sqrt H\rfloor=20066\). Raising the available power of p from \(p^{e-1}\) to \(q=p^e\) costs \(\log_2 p\) bits. Call the increment small for \(q\le T\). Each h has at most one distinct prime whose **highest required power** exceeds T, since two such powers would have product greater than H. Group those indices by this highest power q and call their count \(c_q\). The core contains the other indices.

| Census | Count |
|---|---:|
| Core indices | 1,846,171 |
| Small increments for primes at least five | 2,312 |
| Minimum number of core indices using any small increment | 290 at 19,759 |
| Nonempty large groups | 2,023,694 |
| Selected large groups of sizes one, two and at least three | 125, 143,791 and 223,236 |
| Selected large groups with exponent above one | 478 |
| Indices in selected large groups | 3,126,137 |

For \(B=15007823\), include every small increment and every nonempty large increment with \(p^2\le B^{c_q}\). This includes every group of size at least three. For sizes two and one the prime cutoffs are B and 3,873 respectively. The census verifies that every selected higher power includes all its predecessors. Multiplying one p per selected increment gives V. The Python and independent C++ counts agree. The balanced product gives \(\log_2 V=7780925.1029431468565\ldots\), with little-endian SHA-256 cbb20f9ae267987f97dae747443314d4b99405803843f9061f7a2cdf88ad661b.

## Why no smaller v covers K indices

Let \(\lambda=2/\log_2 B\). Every selected large increment has surplus \(c_q-\lambda\log_2 p\ge0\). Each unselected one has negative surplus. For \(v<V\), write s for uncovered core indices, t for indices with their large power present but a small requirement missing, and R for selected large increments absent from v.

Each missing small increment uncovers at least 290 core indices. No index can use more than 12 increments because \(5^{13}>H\). The sum of the missing small costs times \(\lambda\) is therefore at most \(\lambda(\log_2 T)12s/290\le0.06s\). The cost of the newly included large increments is strictly less than the combined cost of the missing increments. Each new group can add at most its size. Thus the loss L satisfies
\[
 L=K-\#\{h:h\mid v\}>
 0.94s+t+\sum_{q\in R}(c_q-\lambda\log_2 p)\ge0.
\]
Since L is integral, every smaller multiplier loses at least one index. For a list of queries along a path that has returned no prime, taking the least common multiple of the multipliers covers their union and costs at most the sum of their logarithms. This comparison concerns coverage and multiplier length only.

## Sensitivity to shorter orders

As a separate model, suppose that conditional on primality, the order comes from a uniform element of the cyclic group of size h. Then a prime at h is detected with probability \(g_h=\gcd(v,h)/h\). This law holds with uniformly randomized nonresidues at the prime coordinates. Applying it to base three on this finite grid is an assumption.

For \(v<V\), the s and t misses contribute at most \((s+t)/5\) extra weight. A missing large increment allows at most \(c_q/p\) from its group. For groups unselected by V the sum of these bounds, rounded upward per term to units of \(2^{-40}\), is at most \(100003448517/2^{40}<0.091\).

For selected groups, \(c_q/p\le(c_q-\lambda\log_2 p)/4\) except for a total possible excess below 0.021. To check this, the function \(1-4/p-2\log p/(c\log B)\) is concave in \(\log p\). Interval arithmetic gives positive endpoint values on \([5,H]\) for \(c=3\), \([5,B-1000]\) for \(c=2\) and \([5,3800]\) for \(c=1\). Larger c only helps. The last two tails contribute at most \(2000/(B-1000)+74/3800<0.021\), since only the square can be a large proper power in the latter interval.

The loss inequality gives \(\sum g_h<K-L+L/4+0.112\le K-0.638<K_*\). By convexity, \(-\log(1-\rho x)\le-x\log(1-\rho)\) on \([0,1]\). With independent hits, even the short-order model falls below 50% for every smaller multiplier. V reaches a modeled 50.0000036% from its guaranteed indices alone. The precision expresses the chosen model's rounding threshold. The actual prime yield remains unknown.
