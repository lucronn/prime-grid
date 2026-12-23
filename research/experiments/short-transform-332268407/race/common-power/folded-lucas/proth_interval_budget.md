# Trial division after the grid and archive

The checksum-verified [combined mask](proth_interval_archive.bits) excludes
990,179 of the [8,388,608 labels](proth_binary_interval.md). Under the
shared-residue model and GRH, the chance of at least one prime among the
**7,398,429 remaining labels** lies between **63.34% and 63.79%**.
The chance of finding one with 13 ordinary tests is below **0.00017846%**.
The actual primality of those labels remains open.
[Sieve](proth_interval_archive.py) · [Replay](proth_interval_budget.py)

| Free prime queries before or between tests | Success in 13 tests below | Tests needed for 50%, at least | T4-years above |
|---|---:|---:|---:|
| Grid through 536,838,145 and the historical archive | 0.00017846% | 5,049,322 | 361,214 |
| Through \(2^{85}\) plus \(2^{78}\) arbitrary larger primes | 0.0005265% | 1,711,475 | 122,434 |

The projection extrapolates a Mersenne benchmark to Proth arithmetic.
It uses 365 days, 1,000 seconds for setup, 2,256,001 per full test
and 564,000 for a check. The second row would require under 18.097
seconds per attempt to fit. Spending the full extra allowance at one
operation per prime costs over 36.86 T4-years at the advertised
260 INT4 TOPS. A calculation revealing
many prime outcomes together needs its own cost model.
[Timing assumptions](proth_eta_gates.md) · [NVIDIA T4](https://www.nvidia.com/en-us/data-center/tesla-t4/)

## What a query reveals

Set \(N=50331647,\ K=2^{23},\ A_j=6j+5\). In the [varying-rate
model](proth_interval_density.md), draw one uniform nonzero residue
\(V_q\) independently for each prime \(N<q\le T\), shared across all
labels. Use a finite \(T\ge2^{85}\) with
\(\rho(T)=\prod_{N<q\le T}(1-1/(q-1))\ge\lambda=1.20\cdot10^{-7}\).
Reject \(j\) if \(2V_q^2=-A_j\bmod q\) anywhere. Independently keep
each survivor with probability \(\lambda/\rho(T)\) as a modeled prime.

A query reveals the whole residue at one prime. A full test returns one
binary outcome. For an adaptive strategy fix its random seed and simulate
all full tests returning failure, answering residue queries truthfully.
Up to the first real success the two paths agree. Conditional on this
simulated transcript the unqueried draws and final thinning are still
independent across primes and thinning coins. Success is the union of
the modeled prime events for the distinct tested labels on that path.
Bounds uniform over these transcripts also hold given just the mask.

## Conditional rates

For the squarefree kernel \(a\) of \(A_j\), set \(\chi=(-8a/\cdot)\).
The forbidden fraction is \(f_q=(1+\chi(q))/(q-1)\). After revealing
all primes through \(x\) and a set \(B\) of at most \(b\) larger primes
through \(T\), a surviving label has rate
\[
 p_j=\frac{\lambda}{\rho(x)}
 \prod_{x<q\le T}\left(1-\frac{\chi(q)}{q-2}\right)
 \prod_{q\in B}(1-f_q)^{-1}.
\]
Take \((x,b)=(Z,1790584)\) for the archive, \(Z=536838145\), counting
even the archive entries inside the grid toward the allowance. For the
second row use \((X,2^{78})\), \(X=2^{85}\). The archive lies below \(X\).
The last product is between 1 and \(\exp(2b/(x-3))\).

Write \(M(x)=\prod_{q\le x}q/(q-1)\). The ratio
\(\rho(x)^{-1}M(N)/M(x)\) is a product of \(1+1/(q(q-2))\) over
\(N<q\le x\), hence between 1 and \(\exp(1/(N-2))\).
For \(M(N)\), multiply through 10,033 and bound the remaining log
terms between \(1/q\) and \(1/(q-1)\) with directed rounding, giving
\(31.5859<M(N)<31.5863\). Use
\(M(x)=e^\gamma\log x(1+\delta)\), \(|\delta|<0.2/\log^2 x\).
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

Under GRH for the rational and relevant quadratic fields, apply the
[prime-ideal estimate](proth_interval_density.md#conditional-bound-for-each-cutoff)
starting at \(x\), retaining \(|D|\le8N\). The absolute log of the
middle product is bounded by
\[
 \eta(x)=\frac{2}{\sqrt x}\left[
 (1/6+5.8/\log x)\log(8N)+10.6+26.6/\log x+
 (\log x+2)/8\right]+\frac4{x-2}.
\]
The first row gives \(1.35669\cdot10^{-7}<p_j<1.37276\cdot10^{-7}\).
The second gives \(p_j<4.05\cdot10^{-7}\). The replay retains the
unrounded first-row bounds. The union bound alone at the second cap
requires 1,234,568 tests, over 88,317 T4-years.

## Dependence among tested labels

For any \(r\le K\) surviving labels the forbidden sets are disjoint
at each remaining \(q>Z\). Joint survival \(1-\sum f_q\) is at least
\(1-2K/Z>1/2\). The product of
the marginal survivals exceeds joint survival by at most
\(4\binom r2/(q-1)^2\) by the two-term union bound. Multiply the ratios
over primes and use \(\sum_{q>Z}(q-1)^{-2}<1/(Z-1)\). The joint
probability divided by the product of the rates lies in
\([1-8\binom r2/(Z-1),1]\), including thinning.

For \(\mu=\sum p_j\), the degree-\(r\) elementary symmetric sum is at
most \(\mu^r/r!\). Summing absolute errors in inclusion-exclusion gives
\[
 \left|\Pr(\text{success})-\left(1-\prod_j(1-p_j)\right)\right|
 \le\frac{8}{Z-1}\sum_{r\ge2}\binom r2\frac{\mu^r}{r!}
 =\frac{4\mu^2 e^\mu}{Z-1}.
\]
At 1,711,474 trials the second-row upper probability including this
error is below 0.499999973. Both table thresholds are necessary counts.

## A bound without GRH

In the same model the second-row 13-test probability is below **0.20528%**
using the [class number and partial summation argument](proth_interval_density.md).
Put \(H(t)=\prod_{q\le t}(1-\chi(q)/q)^{-1}\) and \(d=8a\).
For the interval character-sum bound use
\(\sqrt{d/2}(2+\log(d/4))<300000\). Indeed pair Fourier frequencies
\(\pm k\) and majorize the geometric sum by \(1/\sin(\pi k/d)\),
at most \(d/(2\sqrt2 k)\) through \(d/4\) and \(\sqrt2\) thereafter.

With \(L=L(1,\chi)\ge5\pi/101\), the earlier bound gives
\(R(t)=\sum_{n\le t}\sum_{m\mid n}\chi(m)\ge tL-2\sqrt{600000t}\)
above \(N/25\). In \(R(T)/T+\int_1^T R(t)t^{-2}dt\) the error from
that range is at most \(20\sqrt{600000/N}\). The 256 initial terms
\(2^j k^2\), \(0\le j\le7\), odd \(1\le k\le63\), contribute over
\(2.44-256\cdot25/N\) to the earlier integral, covering the error.
Thus \(M(T)H(T)>(1+\log(25T/N))L\). The resulting lower bound on
\(H(T)\) from Dusart increases with \(T\ge X\). Since \(H(X)\le M(X)/4\)
from 2 and 3, bound the middle product by
\(H(X)\exp(4/(X-2))/H(T)\) and use the union bound.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_interval_budget.py
~~~
