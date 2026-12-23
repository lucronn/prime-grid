# How much more can the short periods remove?

For the [period screen](grid_aurif_period.md) with \(h\le8267\), the random-residue model below gives **fewer than 93 further potential grid matches in expectation** over all primes above one trillion. This is about 0.0014% of the remaining list. The estimate depends on an assumption about the joint distribution of two specific residues. Actual future divisors are unknown. Longer periods can still strike individual candidates.

[Replay](grid_aurif_period_model.py) · [Exact results through one trillion](grid_aurif_period.md)

## The necessary condition

Take the occupied sites of the [viewer mask](grid_aurif_pixels.md), counting a site with both signs once. For \(y=2b+1\), let \(g=\gcd(a,y)\). The algebraic screen ensures \(g\) is a power of 5.

| \(g\) | 1 | 5 | 25 | 125 | 625 |
|---|---:|---:|---:|---:|---:|
| Sites \(n_g\) | 5,031,905 | 190,314 | 9,530 | 404 | 20 |

For a prime divisor \(q=6250k+1\), the element \(4^a5^y\) has order 3125. Its specified \(g\)-th root \(4^{a/g}5^{y/g}\) must have order \(3125g\). Consequently for \(U=2^{6250}\) and \(V=5^{3125}\) the combination
\[
 U^{a/g}V^{y/g}
\]
has order exactly \(g\). Each site passing this test can contribute at most one actual hit for this prime. The sign, an extra order requirement at \(g=1\), and previous eliminations can lower the count.

## Sampling law

Both residues belong to the group of \(k\)-th roots of unity. Model them as independent uniform elements in this group subject to the following restriction on \(U\). For even \(k\), quadratic reciprocity gives
\[
 U^{k/2}=(2/q)=(-1)^{k/2}
\]
since \(q\equiv1+2k\bmod8\). No other restrictions are imposed. This law is a heuristic for the fixed bases 2 and 5. Linearity of expectation permits arbitrary dependencies between different primes.

First ignore the restriction. Within the subgroup of order \(r\mid k\), the map \((U,V)\mapsto U^{a/g}V^{y/g}\) is onto since the two exponents are coprime. Each value occurs \(r\) times. Thus \(r\varphi(g)\) ordered pairs give order \(g\) when \(g\mid r\), and zero otherwise. Möbius inversion to require joint period exactly \(h\) gives \(g\varphi(g)\varphi(h/g)\) when \(g\mid h\). Sum over sites to obtain
\[
 W_h=\sum_{g\mid h}n_g\,g\varphi(g)\varphi(h/g).
\]

The order condition forces the 2-part of the order of \(U\) to equal the 2-part of \(h\). Otherwise the 2-part of the order of \(V\) would be larger, and its odd exponent \(y/g\) would give an even order for the combination. Therefore for even \(k\) either all counted pairs pass the restriction on \(U\), doubling their probability, or none do. For \(d=k/h\), the multiplier \(c_h(d)\) is

| \(h\) | \(d=0\bmod4\) | \(d=1\bmod4\) | \(d=2\bmod4\) | \(d=3\bmod4\) |
|---|---:|---:|---:|---:|
| Odd | 2 | 1 | 0 | 1 |
| \(2\bmod4\) | 2 | 2 | 2 | 2 |
| \(0\bmod4\) | 2 | 0 | 2 | 0 |

For a prime \(6250k+1\), the expected number of candidate sites passing the necessary condition at short period is \(\sum_{h\mid k,\ h\le8267} c_h(k/h)W_h/k^2\).

## Checks against measured periods

Enumeration of the two cyclic coordinates for every \(k\le50\) verified 2,484 exact comparisons across three values of \(g\), four primitive exponent pairs and all possible joint periods. Comparing the formula with actual residues on the viewer survivors gave the following counts. The observed count includes repeated sites at different primes.

| Divisor interval | Progression primes | Model mean | Observed |
|---|---:|---:|---:|
| 536,838,145 to \(10^9\) | 9,049 | 23,487.73 | 21,349 |
| \(10^9\) to \(10^{10}\) | 161,819 | 23,537.23 | 20,637 |

These are retrospective checks. A few exceptionally short periods can contribute thousands of sites. The model overpredicted both counts, and these comparisons provide limited evidence about its accuracy farther out.

## Bounding the infinite sum within the model

For each \(h\) let \(L=\lfloor159999999/h\rfloor\). A prime above \(10^{12}\) requires \(d>L\). Among these \(d\), omit any for which \(6250hd+1\) is divisible by a member of \(S_h\), the primes \(3,7,11,13,17,19,23\) that do not divide \(h\). Counting every remaining term, including composites, gives an upper bound.

Each prime in \(S_h\) excludes one residue. The average weight per integer after filtering is
\[
 \delta_h=\left(\frac14\sum_{j=0}^3 c_h(j)\right)\prod_{p\in S_h}(1-1/p).
\]
For any real \(D>L\), the total retained weight on \((L,D]\) is at most
\(\delta_h(D-L)+4\cdot2^{|S_h|}\).
For each inclusion-exclusion subset and class modulo four, the Chinese remainder theorem gives a single progression with count error below one. The direct triangle bound is \(\sum_j c_h(j)\cdot2^{|S_h|}\). For the sole row with sum eight, \(c_h\) is constant two, and one can omit the split modulo four altogether to obtain \(2\cdot2^{|S_h|}\). The other two rows have sum four. This proves the stated uniform bound using the direct count.

Partial summation with \(1/d^2\) then bounds the total expectation by
\[
 \sum_{h=1}^{8267}\frac{W_h}{h^2}
 \left(\frac{\delta_h}{L}+\frac{4\cdot2^{|S_h|}}{L^2}\right)
 \le 92.917820 .
\]
The program rounds every summand upward in millionths of a site with integer arithmetic. The result concerns this fixed period cap and the specified sampling law.
