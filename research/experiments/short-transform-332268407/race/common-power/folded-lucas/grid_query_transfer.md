# How many one-bit queries would detect a Mersenne prime?

On the [December census](grid_census.md) through exponent 449,999,999, **three overlapping parity queries** reach a modeled 50.0103% chance of detecting a prime. Four disjoint queries give 50.5607% and a smaller peak state. These are probabilities for exact parity answers under the census independence assumptions. Evaluating even one answer cheaply remains open.

[Replay](grid_query_transfer.py) · [Shared Lucas identity](principal_mersenne.md) · [Other binary readout](principal_mersenne_binary.md) · [One residue modulo 20](grid_census_detect.md)

## Binary check

For a set of exponents with endpoints \(a,t\) satisfying \(t\le 2a-2\), put \(C=\prod_{j=a-2}^{t-2} L_j\), with \(L_0=4,\ L_{j+1}=L_j^2-2\). The shared Lucas identity gives \(\gcd(C,M_p)\) equal to \(M_p\) at a prime hit and 1 otherwise, where \(M_p=2^p-1\). For \(x\ne0,1\) in \(\mathbf F_{2^p}\), put \(y=x^C\). The hit bit is
\[
 1+(1+y)^{2^p-2}+(1+y^{-1})^{2^p-2}.
\]
At a prime both powers have zero base. At a composite the two powers are inverses of their respective bases and sum to 1. Thus one inverse pair suffices in place of the full power sum \(\sum_{x\in \mathbf F_{2^p}^*} x^C\), which gives the same bit by geometric summation.

The replay computes C separately modulo each \(M_p\) and checks this formula. All 1,067 combinations of a window and an exponent from 5 through 127 agreed with FLINT primality tests of the Mersenne numbers. In 1,067 overlapping mask trials, the decoder located a prime in 819, all parity bits canceled in 138 nonempty cases, and 110 were empty. The trials reuse windows and some masks. Their frequencies do not estimate the large-prime odds.

## Overlap design

Give each exponent a bit mask \(m_p\) specifying which queries include it. XOR the masks of all prime hits. Any nonzero bit identifies a group with an odd number of hits. Bisect that group, keeping the odd half each time, then prove primality independently. For independent hit probabilities \(u_p\), write \(w_p=-\tfrac12\log(1-2u_p)\). With k queries, the probability all bits vanish is
\[
 2^{-k}\sum_{b\in\mathbf F_2^k}
 \exp\left(-2\sum_{p:b\cdot m_p=1}w_p\right).
\]
This follows by averaging the signs of all binary characters of the XOR. The replay checks it separately by enumerating even and odd counts for each mask class.

For two queries each nonzero mask contributes to two of the three nontrivial character weights. By convexity, detection is bounded above by \(\frac34(1-e^{-4\sum w_p/3})=48.4908\%\). The same bound applies when choosing the second pool adaptively since the all-zero branch fixes both queries. The bound concerns detection by a nonzero parity answer.

On sorted exponents, cycle through masks 1, 2, 4 for three disjoint queries or 1, 2, 4, 8 for four. For three overlapping queries repeat 1, 2, 4 nine times and append 3, 5, 6, then repeat the 30-entry cycle.

| Queries | Modeled detection | Input appearances before bisection | Largest pool | Largest dense state |
|---|---:|---:|---:|---:|
| Three disjoint | 49.3241% | 2,328,349 | 776,117 | 37.95 TB |
| Three overlapping | 50.0103% | 2,561,182 | 853,728 | 41.75 TB |
| Four disjoint | 50.5607% | 2,328,349 | 582,088 | 28.47 TB |

Each design takes at most 20 further parity queries once a bit is set. The largest dense state counts a single field element per exponent in one pool, at p bits each. The four disjoint pools together require 113.86 TB if retained simultaneously. The small output still requires arithmetic on the full inputs. The small margin over 50% is sensitive to the assumed hit rates.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_query_transfer.py
~~~
