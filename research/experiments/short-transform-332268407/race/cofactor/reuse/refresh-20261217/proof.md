# Reusing PrimeNet residues after removing several factors

The December 17, 2026 snapshot contains **2,092 unfactored parents with complete, verified base-3 words**. In the planning model, recovering every factor up to about **91,800 bits apiece** gives this group a 50% chance of containing a prime cofactor with at least 100 million digits. Factoring at this scale remains the obstacle. The revised calculation changes which products count as successes. It supplies no measured improvement in factoring time or discovery rate. [EFF prize rules](https://www.eff.org/awards/coop/rules)

## Evidence and replay

From this directory run the two offline commands below. The first reconstructs the reports and the second also reruns the controls and estimates.

~~~sh
rtk proxy nice -n 19 python3 -B catalogue.py
rtk proxy nice -n 19 python3 -B model.py
~~~

[Catalogue replay](catalogue.py) checks the [December 16 baseline](../refresh-20261216b/delta.json) and the uncompressed bytes of its six reports against SHA-256 digests. It inserts one PRP record and one effort record, then increments the verified PRP count. All six resulting digests agree with the December 17 downloads recorded in [sparse.json](sparse.json). That file also holds the two single-exponent CSVs, query URLs, timestamps, and the extracted certification fields. The replay uses the [75-bit local trial result](../../wide/b75/audit.json) for \(M_{1000000007}\).

The one new parent \(M_{404001473}\) has a verified type-1 base-3 word `99601C777B6CDE97`, shift zero, and power-11 proof metadata. The proof's type-3 word `6461003356D3D353` equals nine times the type-1 word plus four modulo \(2^{64}\), consistent with four reductions modulo \(2^p-1\). The certificate and proof SHA3 fields match. This checks agreement between public records. PrimeNet reports trial factoring through 81 bits, P−1 bounds 4,950,000 and 58,200,000, and zero known factors. The cofactor screen requires a divisor before it can use this entry. [Exponent](https://www.mersenne.org/M404001473) · [Proof report](https://www.mersenne.org/report_proof/?exp_lo=404001473&exp_hi=404001473&f=j)

The union has 3,533 distinct parents, of which 51 have a known divisor and a whole-parent test. Five appear only in the cofactor report. The remaining 3,477 have trial-depth data and include 2,626 probable-prime (PRP) test records. The narrowest group requires a verified type-1 or type-4 base-3 result with all 16 hexadecimal digits and a blank or zero error code. All 346 distinct records from the [December 16–17 factor report](recent.csv) passed \(q>1\), \(2p\mid q-1\), and \(2^p\bmod q=1\). Zero overlapped the archive. These checks establish divisibility.

## Which products count

For \(M=2^p-1\), set \(L=99{,}999{,}999\log_2 10\). A prize-sized prime complement exceeds \(2^B\) across the entire modeled range. Once every prime divisor through \(2^B\) is recovered with multiplicity, any such prime complement obtainable by dividing out these factors must equal the remainder after removing all of them. Leaving even one such factor makes that complement composite.

The [previous model](../capacity.py) also required the **whole removed product** to be at most \(2^B\). For example, with limit 4, removing both factors of 3 from 63 leaves 7, and the product 9 exceeds 4. [Model replay](model.py) enumerates eligible complements independently and compares them with maximal removal on 3,145 odd composite and cutoff pairs below 2,048. The individual limit gives 1,384 prime complements, of which 970 also meet the product limit. The old model's saved crossings replay at 85,359–85,698 bits across the earlier archive and 115,236 bits for the optimistic PRP estimate.

| December 17 subset | Parents | Individual bit limit for 50% | Product cap at same upper endpoint | Individual cap at 4,096 bits |
|---|---:|---:|---:|---:|
| All unfactored | 3,477 | 48,980–49,006 | 35.15–35.24% | 6.785–6.793% |
| PRP | 2,626 | 66,085–66,122 | 35.06–35.14% | 5.127–5.132% |
| Verified complete PRP | 2,092 | 91,790–91,858 | 35.51–35.60% | 4.042–4.047% |

These are numerical envelopes under the assumptions below. Model uncertainty dominates the displayed precision. The broad groups grant usable information from records with masked words, unverified results or missing Lucas–Lehmer roots. Even the narrow group assumes reliable public residues, successful factor recovery and correct arithmetic. A matching predicted word would still require a rigorous primality proof for the cofactor and independent confirmation.

At the three upper endpoints the expected total removed widths are 170,111,099, 173,422,660 and 191,996,623 bits. Charging two full-width updates per removed bit at 6.690 ms per update yields **26.34, 26.86 and 29.73 T4-days** for the short powers alone. This illustration uses one measured rate across every parent size. Factoring, size-dependent arithmetic costs, missing roots, proof generation and confirmation fall outside it. [Benchmark](../../../broad-screen/cuda/summary.json)

## Planning model

Write \(S=\log_2 M\in(p-1,p)\), \(c=e^\gamma\), \(b\) for the trial depth and \(\delta=b/B\). As in the earlier planning calculation, model factor widths \(x=\log_2 q\) between \(b\) and \(B\) as a Poisson process of intensity \(dx/x\). Ignore additional P−1 and ECM information. Assume independent parents and approximate residual prime density \(cB/(S-BU)\), where \(U=\sum x/B\). The atom at zero is \(\delta\), and \(E[BU]=B-b\).

Write \(A(y)=\Pr(0<U\le y)\). The parent's composite status excludes the empty case and gives the earlier approximate conditioning divisor \(1-cb/p\). Put \(K=cB/(1-cb/p)\) and \(A_+=A((p-L)/B)\). A per-parent estimate lies between

\[
\frac{K}{p}A((p-1-L)/B)
\quad\text{and}\quad
\frac{K}{p-1}\left[A_++\frac{\min(B-b,(p-L)A_+)}{L}\right].
\]

For the upper expression split \(1/(S-BU)=1/S+BU/[S(S-BU)]\). On eligible outcomes, \(S-BU\ge L\) and \(BU\le p-L\). Aggregate the scores \(P_i\) as \(1-\prod_i(1-P_i)\). The underlying estimate is nondecreasing in \(B\). When raising \(B_1\) to \(B_2\), the probability of zero extra jumps is \(B_1/B_2\), exactly canceling the density increase on the original outcomes. Additional successes have nonnegative weight. The code checks the adjacent integer cutoffs at each reported crossing.

### Computing the distribution

For \(y\le1\), use \(A(y)=\delta[H(y/\delta)-1]\), with \(H(s)=1\) on \([0,1]\) and \(sH'(s)=H(s-1)\) above one. The previous implementation integrates upper and lower delayed endpoints at mesh \(1/128\).

For larger \(y\), add independent jumps on \((0,\delta)\) totaling \(Y\), so \(Z=U+Y\) has the Dickman distribution. Scaling gives \(Y\overset d=\delta Z'\) for a copy \(Z'\), \(E[Y]=\delta\), and \(E[Y^2]=3\delta^2/2\). Its Laplace transform is

\[
\mathcal L_Z(s)=\exp\left(\int_0^1(e^{-sx}-1)\frac{dx}{x}\right).
\]

Differentiating the transform gives \(xf(x)=F(x)-F(x-1)\) for the density and CDF of \(Z\). The limit \(s\mathcal L_Z(s)\to e^{-\gamma}\) fixes \(f=\rho/c\), where \(\rho=1\) up to one and \(x\rho'(x)=-\rho(x-1)\) thereafter. In particular \(f\) is 1-Lipschitz on the nonnegative half-line.

For the CDF \(G\) of \(U\), its continuous part has density \(g\) satisfying \(xg(x)=G(x-\delta)-G(x-1)\) almost everywhere. Induction in steps of \(\delta\) gives \(g\le1\) up to one since \(G(x-\delta)\le\delta+x-\delta\) for \(x\ge\delta\). Above one use \(g\le1/x\). Conditioning on \(Y\) now gives \(0\le G-F\le\delta+E[Y]=2\delta\), including the possible atom. The two density identities then imply \(|g-f|\le6\delta\) for \(x\ge1/2\).

When \(y\ge1\), compare \(G(y)-G(y-Y)\) with \(Yf(y)\). For \(Y\le1/2\), the error is at most \(6\delta Y+Y^2/2\). For \(Y>1/2\), use \(\max(1,Y)\le4Y^2\). Taking expectations yields

\[
|A(y)-(F(y)+\delta f(y)-\delta)| \le 13\delta^2.
\]

The code adds a numerical margin of \(5\times10^{-6}\) for integration and interpolation. At \(y\ge10\) it uses \(F(10)-\delta\) with the same margin below and \(1-\delta\) above. Trapezoidal integration at mesh \(1/8192\) checks \(\rho(2)=1-\ln 2\) and \(F(2)=(3-2\ln 2)/c\). Doubling the mesh resolution changed sampled values by at most \(2.59\times10^{-9}\).

An independent check rounds jump sizes on a grid of 16,384 subdivisions. For the interval from \(j\) to \(j+1\) in grid units, the intensity \(\ln(1+1/j)\) is between \(1/(j+1)\) and \(1/j\). Rounding sizes up and weights down bounds the positive unnormalized cumulative weights below. Reversing both bounds them above. For integer jump sizes \(a,\ldots,d\) weighted by \(1/j\), differentiating the generating function \(\exp(\sum_{j=a}^d z^j/j)\) gives cumulative weights

\[
T_n=T_{n-1}+(T_{n-a}-T_{n-d-1})/n
\]

with \(T_n=0\) below zero and 1 from zero to \(a-1\). Subtract the empty product and multiply by the true empty probability \(\delta\) on both sides. All 512 interval comparisons overlapped across eight values of \(\delta\) and 64 values of \(y\). The checks test the numerical distribution calculation. Actual prime frequencies and the cost of recovering the factors remain open.
