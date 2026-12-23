# One prime-location calculation across 332,192,807 exponents

Two independent small-factor sieves agreed on the entire interval. Out of **332,192,807 numbers with 100,000,000 to 299,999,998 digits**, trial division through \(2^{18}\) ruled out **301,856,999** and left **30,335,808** at that cutoff.

A single quotient of two greatest common divisors gives exactly the product of the primes in any part of this interval. Its low 124,572,303 bytes recover the entire prime bitmap. For a subset with exactly one prime, 31 bits suffice to find it. Direct computation of the quotient still needs a prohibitive amount of work. The two sieves determine only the small-factor exclusions.

[Batch formula and sieve](principal_window.py) · [Short readout and counterexamples](principal_window_projection.py) · [Binary projections of the earlier determinant](principal_window_bits.md)

## Telescoping over exponents

Let \(A\ge3\) be odd. Choose any nonempty set I of odd exponents in \([A,3A-2]\), let \(T=\max I\), and define
\[
 N_m=1+5\cdot 2^m,\quad P=\prod_{m\in I}N_m,\quad
 X=3^{5\cdot2^{A-1}},\quad Y=3^{5\cdot2^T}.
\]
The exponent window replaces the [previous common odd multiple](proth_cm58wraplcm.md) with just 5. The two powers lie on one squaring chain. The exact formula is
\[
 G=\frac{\gcd(P,Y-1)}{\gcd(P,X-1)}
   =\prod_{\substack{m\in I\\N_m\ {\rm prime}}} N_m .
\]
It extends the scalar \(1+z^{2^t}\) factor of the [signed Wendt product](principal_wendt.md) by combining a whole interval of such factors.
\[
 \frac{Y-1}{X-1}=\prod_{j=A}^{T}(1+3^{5\cdot2^{j-1}}).
\]
Every odd q dividing \(X-1\) has the same valuation in \(Y-1\), since the quotient is a product of factors congruent to 2 modulo q. Hence the quotient of gcds is the gcd of P with this telescoping product. This requires no coprimality between the labels. Any prime q dividing a factor at index j has \(2^j\mid q-1\) by multiplicative order.

### Why this works through three times the first exponent

Set \(B=2^A\). A composite label with a prime divisor \(1\bmod B\) would factor as \((1+uB)(1+vB)\) with \(u,v>0\), so
\[
 u+v+Buv=5\cdot2^{m-A}.
\]
At \(m=A\) the left side exceeds 5. For \(A<m<2A\), let \(r=2^{m-A}\ge4\). Then \(r\mid u+v\), so \(uv\ge u+v-1\ge r-1\). This gives \(5r\ge r+B(r-1)>5r\).

For \(m\ge2A\), write \(u+v=kB\) with \(k\ge1\). Then \(uv+k=5\cdot2^{m-2A}\ge B\). This rules out \(m\le3A-3\). In the remaining case \(m=3A-2\), \(uv+k=5B/4\), forcing \(k=1\). For positive integers summing to B, \(5B/4-1\) lies strictly between the smallest possible product \(B-1\) and the next \(2B-4\). Thus no composite label supplies such a factor.

At a prime label \(p=N_m\), one has \(p\equiv5\bmod12\), so 3 is a quadratic nonresidue. Euler's criterion places p in the factor at index m. The same p cannot divide a different label by the composite exclusion. This proves the formula including multiplicities. A recovered index can be checked independently by the usual Proth congruence with base 3.

## Reading out prime positions

Put \(S=\{m-A:N_m\text{ is prime in the selected set}\}\), \(V=\sum_{j\in S}2^j\). The exponents are distinct. With \(B=2^A\) and \(Z=((G-1)/B)5^{-1}\bmod 2^{2A-1}\), expansion gives
\[
 Z= V +5B\sum_{i<j\ \in S}2^{i+j}\pmod{2^{2A-1}} .
\]
Higher terms vanish at this precision. Read \(V_0=Z\bmod B\) and form \(W_0\) by moving each set bit of \(V_0\) from index i to \(2i\). Then
\[
 V=Z-5B(V_0^2-W_0)/2\bmod 2^{2A-1}.
\]
Thus \(G\bmod 2^{3A-1}\) suffices, followed by one square at A bits and a bit shuffle. Packing just the allowed positions takes 41,524,101 bytes for the target A. If \(G>1\), the smallest prime exponent is also \(v_2(G-1)\).

### A 31-bit answer for a singleton

For \(A=332192807\) the possible indices \(j=(m-A)/2\) satisfy \(0\le j<A<3^{18}\). If there is exactly one prime, then
\[
 x=(G-1)(5\cdot 2^A)^{-1}=4^j\bmod 3^{19}.
\]
Since \(4^{3^d}\equiv1+3^{d+1}\bmod3^{d+2}\), digit d follows by dividing \(x4^{-j_{\rm known}}-1\) by \(3^{d+1}\) and reducing modulo 3. This takes 18 steps. The decoder recovered seven inserted positions including both endpoints, and the actual small prime at \(m=85\) in the example below. The parity of the prime count follows from \(G\bmod 3\). Odd parity alone permits multiple primes.

### Locating one prime with a one-bit query

For any selected subset I, the bit \([G_I\equiv2\bmod3]\) is exactly the parity of the number of prime labels. If the original set contains at least one prime, retaining each label independently with probability one half gives odd parity with probability exactly one half. Four independent attempts therefore yield an odd subset with probability \(15/16\) conditional on a prime existing. Bisect an odd subset, query the first half, and keep whichever half has odd parity. At the single remaining label a separate Proth proof confirms the answer.

There are 15,167,584 survivors in the shorter interval ending at \(2A-1\). Thus four attempts and at most 24 bisections use at most **28 parity queries**. In 240 scaled trials with a prime present, computing each query via the exact gcd quotient found a verified prime 226 times and returned no index 14 times. The cost of an individual query is still the main problem.

Combining \(15/16\) with the shorter interval's modeled mean below under a Poisson assumption gives \((15/16)(1-\exp(-1.01475))\approx0.598\) for locating a prime **if all needed exact queries can be evaluated**. The conditional isolation guarantee is rigorous. The population estimate and the feasibility of the queries are separate uncertainties. For a serial one-year budget with two proof runs costing C seconds each, a sufficient worst-case allowance per query, including overhead, would be \((31{,}536{,}000-2C)/28\) seconds. No prize-size implementation has met this budget.

### Why reducing the inputs first fails

Two sets with \(A=77,T=149\) both have \(P\bmod3^{19}=823907384\). Their unreduced X and Y are identical. Their answers differ.

| Exponents | \(G\bmod3^{19}\) | Prime exponents |
|---|---:|---|
| 77, 85, 93, 111, 131, 145, 149 | 1,059,911,732 | 85 |
| 77, 79, 97, 101, 137, 139, 149 | 1 | None |

There is also a constructive obstruction on the actual 100-million-digit window. Among the survivors of the \(2^{18}\) screen, 72 labels were independently verified composite with factors between 267,317 and 1,011,889. At each \(0\le d<18\) they give two disjoint pairs of indices \((j,j+3^d)\), with all 36 pairs disjoint across levels. Write \(n_j=N_{A+2j}\). Then
\[
 \frac{n_{j+3^d}}{n_j}=1+2\cdot 3^{d+1}\pmod{3^{d+2}},
\]
since \(5\cdot2^A4^j\equiv1\bmod3\). Select one label per pair. Starting with all left endpoints, flipping zero, one or two pairs at level d sets the next ternary digit without changing previous ones. These all-composite products of 36 labels therefore realize **every residue congruent to 1 modulo 3** at precision \(3^{19}\). The script verified 1,027 target residues. Any 36-label product containing one prime and 35 composites would have an all-composite mimic at this precision. This applies to extracting G from the reduced input product alone.

## Numerical checks

For odd A from 3 through 79, the two windows ending at \(2A-1\) and \(3A-2\) covered 2,418 label occurrences with 213 prime occurrences across 78 batches. The decoded indices and exact product always agreed with direct Proth tests and FLINT primality. The lower gcd was nontrivial in 75 batches. The full decoder also recovered all 10,920 subsets for \(A=3,5,7,9,11,13\), including artificially dense selections. A separate implementation checked 68 windows through \(A=69\).

| A | Shared calculation and decoding, ms | Direct Proth, ms |
|---:|---:|---:|
| 31 | 0.103 | 0.039 |
| 63 | 1.355 | 0.184 |
| 127 | 20.786 | 1.124 |
| 191 | 96.058 | 3.439 |

These small CPU timings include forming the shared product. At \(A=191\) the batch calculation took roughly 28 times as long.

## Full-size small-factor sieve

For each trial prime \(q>5\) solve \(4^j=-(5\cdot2^A)^{-1}\bmod q\) and find the order of 4. The solutions form one arithmetic progression or the empty set. The sieve uses a baby-step giant-step search for both the first hit and the period. An independent calculation factored \((q-1)/2\) to obtain the order, reversed the discrete-log search, changed the segment size and matched both SHA-256 hashes of the packed survival bits. There were 7,854 active progressions among 23,000 trial primes.

| Exponent range, odd only | Candidates | Through \(2^{16}\) | Through \(2^{18}\) |
|---|---:|---:|---:|
| 332,192,807–664,385,613 | 166,096,404 | 17,046,501 | 15,167,584 |
| 664,385,615–996,578,419 | 166,096,403 | 17,046,371 | 15,168,224 |

The main run took 1.335 CPU seconds for the sieve and summary. The counts are specific to the cutoffs. A rough-number heuristic summing \(1/(\log N_m\prod_{q\le2^{18}}(1-1/q))\) over the survivors gives means of 1.015 and 0.594 primes in the two ranges. The model assumes ordinary prime density conditional on trial survival in this thin family. It cannot establish that a prime exists or predict a time to discovery.

The log base two of the product of the 30,335,808 survivors lies between 20,154,653,658,379,414 and 20,154,653,688,715,222. One ordinary full-width residue would require **2.52 decimal petabytes**. At 320 GB/s even a single write of that size for each of about 997 million steps costs roughly 249,000 years, before arithmetic. This rules out the full-width implementation under that bandwidth model. The missing operation is a cheap projection of the gcd quotient itself.
