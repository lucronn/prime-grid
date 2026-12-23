# Using Prime Grid to choose a seven-step extension

**3,308 visible primes produced 1,654 large numbers with no prime divisor through 65,535**, up from 433 for the previous extension. Each large number has more than 100 million decimal digits. The gain of **3.82×** measures survivors per starting pixel. The expensive step is proving a survivor prime. On 26,046 smaller numbers the share of survivors that were prime was 27.92% for multiples of seven and 27.78% for nearby lengths.

[Seven-step chart](<../../../../../figures/Seven steps in Prime Grid.png>) · [Prime Grid](<../../../../../../Explore Prime Grid.html>) · [Screening and exact tests](grid_record_ternary_alignment.py) · [Chart source](grid_record_ternary_alignment_view.py)

The [subsequent pair comparison](grid_record_ternary_sharing.md) proved CSV lines **454 and 1187** composite, leaving **1,303** unresolved. The [power-substitution check](grid_record_ternary_quartic.md) found a special source on line 567. Its two square coordinates led to a [new family with a deterministic test](grid_octic.md).

The [1,305 surviving candidates](<../../../../../figures/Seven-step candidates.csv>) have 102,057,208 to 102,057,212 digits. Each CSV row includes the source prime, zero-based upper-half pixel, signed starting point, extension length and target exponent. The first row starts from **4,519,519** at column 18,711 and row 16,245. Reconstruct any candidate exactly by applying \(G^k\) to the three starting coordinates and subtracting the square of the final coordinate from \(2^{E}\), with \(k\) and \(E\) from that row.

A separate readback checked the grid coordinates, source primes and norms, distinctness, exponent arithmetic and length bounds. It used powers of \(G/2\) directly and checked all 82,024 odd primes through 1,048,575 against every exported row. The CSV has SHA-256

~~~text
85525ae2f91df262dde6be9c860a7f3266d87a08302fde65d7365f078e2273cb
~~~

## What repeats

Take a visible prime \(N_0=2^e-t^2\) with odd \(e\) and \(t\) prime to six. Its unique [sphere representation](grid_sphere_tree.md) gives \((x,y,z)=(2u,y,z)\), with \(x^2+3y^2=N_0,\ |z|=t\), choosing \(u,y,z=1\bmod4\). An extension step sends the point to
\[
               G(x,y,z)=(2z,x-y,x+3y).
\]
At step \(j\) the candidate is \(N_j=2^{e+2j}-z_j^2\). One step refers to this calculation on a grid value. For movement between neighboring pixels see the [diagonal pattern](grid_record_ternary_diagonal.md).

For the 803 visible primes at \(e=27\), let \(S=x+y+z,\ a=(3x+5y)/2\), working modulo seven. The exact rule is
\[
 T_j=2^{-j}z_j=z+aj-Sj^2,\qquad
 7\mid N_j\quad\Longleftrightarrow\quad T_j=1\ \text{or}\ -1\bmod7 .
\]
Indeed the characteristic polynomial of \(G/2\) reduces to \((X-1)^3\). The first three values yield this quadratic. The source norm is one modulo seven. Hence \(a^2+4Sz=2(S^2+1)\), giving discriminants \(2(S\mp1)^2\) for the two targets. Since two is a square modulo seven, every seven consecutive lengths include exactly two blocked choices if \(S=0\), three if \(S=\pm1\), and four otherwise. For general odd \(e\) first rescale the source by \(2^{-(e-3)/2}\) modulo seven.

There are 30 possible signed source states modulo seven after excluding \(z=\pm1\). Pairing opposite signs yields 15 distinct blocked patterns. The script checks all 30 states and finds **all 15 patterns** in the 803 pixels.

| Length modulo seven | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Starting primes whose extension is divisible by seven | 0 | 481 | 503 | 265 | 272 | 482 | 492 |

For example, **129,042,103** at \((10727,12445)\) has blocked lengths 2, 3 and 6 modulo seven. The previous extension used 172,186,884 steps, residue 2. The new one uses 169,513,344 steps, residue 0. A multiple of seven preserves every source's status modulo seven.

## Preserving more small-divisor checks

For each odd prime \(p=1,7\bmod8\), compute the order \(r_p\) of \(A=G/2\bmod p\). The remaining odd primes cannot divide \(2^{e+2k}-z_k^2\), by the quadratic character of two. For \(p=7\) the order is seven. Otherwise \(r_p\mid p-({-7}/p)\), using the Legendre symbol. The two nontrivial eigenvalues have discriminant \(-7/4\) and product one, so they lie in the prime field or are conjugate inverses over its quadratic extension. Reduce the order by trial division and matrix powering.

Whenever \(r_p\mid k\),
\[
                  N_k=4^k N_0\bmod p .
\]
Thus a prime source different from \(p\) passes this divisor check automatically. For example \(r_{31}=16\), so a multiple of 112 preserves both 7 and 31. This is the same idea as [translating a band](grid_record_ternary_diagonal.md) through a distance preserving many remainders.

To rank lengths, restrict to multiples of 112 between 166,096,460 and 172,187,000 with \(25+2k\) prime, keeping the degree condition used in the [order argument](grid_sphere_order.md) for the central sample. Of these 6,515 choices, maximize
\[
 \sum_{\substack{p\le8191,\ p=1,7\bmod8\\r_p\mid k}}
        -\log(1-\rho_p),
 \qquad \rho_p={2(p+\chi(p-1))\over p(p+\chi)},\qquad \chi=\left({-3\over p}\right).
\]
Here \(\rho_p\) is the exact fraction of states with \(N=0\bmod p\) on the finite sphere. There are two roots for \(z\) with zero planar norm. Each gives \(p+\chi(p-1)\) pairs \((x,y)\) and each other \(z\) gives \(p-\chi\), for \(p(p+\chi)\) total. The score uses independent uniform local states as a ranking model. The selection uses only matrix orders and these state counts.

The highest score picked \(k=169513344=2^7 3^3 7^3\cdot11\cdot13\). Among the 3,263 eligible primes through 65,535, the number of preserved checks rose from 11 to **139**. None of the sources equaled a preserved prime. The central exponent is \(339026715\). Changing the length trades away the old [height-17 period](grid_record_ternary_period.md). These experiments use a different family from the [186,293,400 candidates with a known factor of N−1](grid_record_ternary_center.md). That family's certificate and survivor count apply to its own progression.

## Direct results

The script called the visualizer's coordinate mapping and small-factor routine on both halves and checked the flags with FLINT. Each number is counted once. The last sample includes only numbers within the viewer's range. The [three-term starting data](grid_record_ternary_insertion.md) give the final residue at each prime by modular powering. Ball arithmetic proves the minimum size separately in each row.

| Source exponent | Visible prime sources | Old through 65,535 | Aligned through 65,535 | Old through 1,048,575 | Aligned through 1,048,575 |
|---:|---:|---:|---:|---:|---:|
| 23 | 232 | 29 | 118 | 23 | 93 |
| 25 | 425 | 61 | 207 | 48 | 157 |
| 27 | 803 | 97 | 394 | 71 | 316 |
| 29 | 1,447 | 198 | 727 | 156 | 576 |
| 31 | 401 | 48 | 208 | 39 | 163 |
| **Total** | **3,308** | **433** | **1,654** | **337** | **1,305** |

The first cutoff was independently reproduced using all 6,541 odd primes through 65,535 and the original \(3\times3\) matrices. Distinctness within each row was checked by disjoint intervals for \(|z_k|/2^k\). Across distinct full exponents an equality would require \(z_1^2-z_2^2=2^{E_1}-2^{E_2}\). For odd coordinates one factor \(z_1\pm z_2\) has 2-adic valuation one. The other would need magnitude at least \(2^{\min(E_1,E_2)-1}\), larger than \(2^{1+\max(E_1,E_2)/2}\) here.

Two controls delimit the practical gain.

* For all 4,096 original leaves at exponent 27, including composite sources, the two lengths left **727 and 728** survivors. The gain depends on starting at known prime pixels. Among all five samples that passed the first screen, **77.83% and 78.90%** passed the next one. The residual difference is small.
* Even preserving every local check through 65,535 in the independent uniform sphere model would multiply survival relative to an unconditioned draw by \(\prod_p(1-\rho_p)^{-1}\simeq5.67\). Extending the cutoff to 1,048,575 gives 7.08. These are model comparisons for candidate preparation. They give no bound on unrelated methods or on actual prime density after screening.

## Smaller numbers tested to completion

Take all 1,447 visible prime sources at exponent 29. Compare lengths \(21,28,35,42,49,56\) with the lengths two steps before and after each. All 26,046 integers were distinct. Direct iteration provided the full numbers for FLINT primality decisions, and each reported divisor was checked on the corresponding integer.

| Step choice | Numbers | Survived through 65,535 | Primes | Prime share among survivors |
|---|---:|---:|---:|---:|
| Multiple of seven | 8,682 | 2,876 | 803 | 27.92% |
| Two steps either side | 17,364 | 2,408 | 669 | 27.78% |

This is a descriptive comparison on a finite grid. It supports using the rule to skip predictable small divisors. The measured improvement supplies no demonstrated reduction in full tests per prime or revised prize ETA.

## Replay

Use Python 3.12 with python-flint 0.9.0, NumPy 2.5.5 and Node. The chart also uses Matplotlib 3.11.2 and the visualizer's embedded fonts.

~~~sh
python -B grid_record_ternary_alignment.py --export
python -B grid_record_ternary_alignment_view.py
~~~
