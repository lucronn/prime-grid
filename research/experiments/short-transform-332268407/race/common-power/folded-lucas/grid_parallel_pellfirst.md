# One shared exponent for 67,108,864 candidates

Every prime in the new grid contributes to the **first** shared test. Two independent screens agreed on the 20,657,534 positions that passed trial division through 4,096. On 339 smaller inputs the shared test recovered exactly the eight primes identified by FLINT. The cost of carrying the combined residue rules out this implementation for a one-year search. Primality of the prize-size survivors remains open.

[Screen, controls and interval checks](grid_parallel_pellfirst.py) · [Previous grid optimum](grid_parallel_pellperiod.md) · [Viewer spacing check](grid_parallel_sqeven.md#third-spacing-check-near-275-billion)

## Computational cost

For a numerical comparison use the same ordinary-integer heuristic as before, with the current cutoff. Take
\[
 \rho=\frac{\prod_{p\le4096}(1-1/p)^{-1}}{332192844\log 2}
      =6.4476770\cdot10^{-8}.
\]
Independent outcomes would give a 50% chance at 10,750,340 survivors. The fixed grid can have different odds. In particular, many primes divide the shared numerator. The local checks below measure part of this effect.

| Positions | Dense residue, decimal TB | Years at 320 GB/s for writes alone |
|---|---:|---:|
| 10,750,340 | 446.40 | 14,695 |
| 20,657,534 | 857.79 | 28,237 |

The estimate charges one full-width write of 332,192,812 bits per position for each of 332,192,875 binary squarings. It omits reads, arithmetic, building the product and extracting the answer. Splitting the same work into smaller products reduces peak storage but leaves this write volume essentially equal. The estimate describes this dense implementation. A way to extract the answer without updating a full residue each time could change the cost.

## Construction

Set
\[
 s=125436326,\quad b=206756550,\quad E=s+b=332192876,\quad
 D=2^b+1,\quad A=2^sD,\quad N_a=1+A/a .
\]
List the 219 primes \(p\le2^{21}\) with \(p=1\bmod4\) and \(2^b=-1\bmod p\) in increasing order. Use even zero-based indices for rows, odd ones for columns. Form all squarefree subset products below \(2^{33}\) for rows and \(2^{31}\) for columns, including one. This gives 19,645 row values and 8,795 column values. From each nonzero class modulo three take the smallest 8,192 row values and the smallest 4,096 column values.

The first board pairs rows congruent to one with columns congruent to two. Reverse the classes for the second board. The denominator \(a=rc\) identifies a unique cell since the two axes have disjoint prime sets. It is odd, greater than one, below \(2^{64}\), divides D and is two modulo three. Thus \(N_a=5\bmod12\). The extremal denominators give **100,000,002 to 100,000,020 decimal digits** using interval arithmetic.

## Why one test gives every prime

For any subset of the board let \(Q=\prod_a N_a\). For every odd positive v,
\[
 \gcd(Q,3^{vA/2}+1)=\prod_{a:\ N_a\ {\rm prime}}N_a .
\]
For a prime member Euler's criterion gives minus one at exponent \((N_a-1)/2\), because three is a quadratic nonresidue. Multiplying that exponent by the odd integer \(av\) preserves minus one.

Conversely, any contributing prime divisor must be one modulo \(P=2^s\) by the order of three. If its label were composite, the complementary divisor would also be one modulo P. A split \(N_a=(1+Pu)(1+Pv')\) with \(1\le u\le v'\) would give
\[
 a(u+v')=1+jP,\qquad auv'=2^{b-s}-j .
\]
Here \(j\ge1\) since \(a>1\). Hence \(v'>P/(2a)\) and \(u<2\cdot2^{b-2s}<1\), a contradiction. This argument also covers shared divisors of composite labels. Distinct prime labels each occur once. In fact a prime label dividing another would divide the difference of their denominators, which has smaller absolute value than either label.

At \(v=1\) the exponent \(A/2=2^{E-1}+2^{s-1}\) costs \(E-1\) squarings and one multiplication by the saved intermediate power. The multiplier on the [earlier sparse grid](grid_parallel_pellperiod.md) took 7,780,926 bits just to cover 4,972,308 indices by divisibility. Removing it saves 2.29% of the binary squaring depth for these two constructions. They use different cutoffs, candidate sets and product widths.

## Screen and independent checks

For \(p\ge5\) with \(p\nmid A\), strike a position when \(rc=-A\bmod p\). For \(p\mid A\) the only possible hits have \(p\mid rc\). As the denominators are squarefree, use \(rc/p=-A/p\bmod p\), evaluating A modulo \(p^2\) before division. If \(p^2\mid A\), no position is removed at p.

| Board | All strike incidences | With p dividing a | Surviving positions |
|---|---:|---:|---:|
| First | 38,551,445 | 1,063,029 | 10,338,246 |
| Second | 38,606,966 | 1,106,288 | 10,319,288 |

The NumPy program uses packed column residue tables. A separate C++ count used numerator residues modulo \(p^2\) at every trial prime. The concatenated row-major bitmaps, first column in the low bit, agreed on SHA-256 9ee924d3997b40e72a2dae672dbd197da9cbd97e787c1048316581c59e2ead12.

Both implementations checked the 174 additional numerator primes through \(2^{21}\). They removed 2,303 positions, leaving 20,655,231. The observed survival divided by ordinary survival for these primes was 1.005055. This local effect is far smaller than the reduction in work required.

For larger primes dividing D, write the order of two as \(4d\) with \(d\mid b/2\) since \(b=2\bmod4\). A prime of that order divides \(\Phi_{4d}(2)\) and equals \(1+4dk\). There are 288 possible d. By the cyclotomic product formula,
\(\log_2\Phi_{4d}(2)\le2\varphi(d)+3\), since the sum of \(-\log_2(1-2^{-i})\) over positive i is at most \(2/\log 2<3\). The number of primes in this class above \(2^{21}\) is at most \(n_d=\lfloor(2\varphi(d)+3)/21\rfloor\). With \(K_d=\lceil2^{21}/(4d)\rceil\), summing \(1/(4dk)\) at the smallest possible distinct k and bounding each reciprocal by its centered unit integral gives
\[
 \sum_{\substack{p\mid D\\p>2^{21}}}\log\frac p{p-1}
 \le\sum_d\frac{\log(1+n_d/(K_d-1/2))}{4d}.
\]
The resulting additional local product is below 1.007145. This bounds only the advantage from automatic exclusions at these primes.

## Smaller experiments

Use all products below \(2^{40}\) of the eligible primes through 4,096 with \(a=2\bmod3\). FLINT independently classified every member. The pooled results matched the expected prime product at \(v=1,3,5,7,15,2311\). Each timing is the median CPU time for three runs at v equal to one. The pooled timing includes the final gcd and starts with the product already built.

| b, s | Positions | Primes | Individual Euler powers | Shared power | Time ratio |
|---|---:|---:|---:|---:|---:|
| 90, 50 | 125 | 7 | 0.291 ms | 2.499 ms | 8.59 |
| 210, 110 | 214 | 1 | 2.433 ms | 43.660 ms | 17.94 |

A second set of medians gave ratios 8.93 and 18.89. These small CPU measurements establish the cost direction for the controls. They do not measure full-scale GPU throughput.

## Checking an already supplied witness

Let \(f=88835278,\ F=2^f\). A supplied integer x with \(x^{F/2}=-1\bmod N_a\) certifies primality in **88,835,277** squarings. At a prime divisor its order must equal F. The proof below excludes a split with both divisors one modulo F. Generating \(x=3^{A/F}\bmod N_a\) by the shared binary chain costs another 243,357,598 squarings plus one multiplication, restoring the original total.

Set
\[
 w=E-3f,\quad r=s-f,\quad c=2w-f,\quad d=w+r-f,\quad g=3w-2f,
 \qquad W=2^w,\quad R=2^r .
\]
The five exponents are 65,687,042, 36,601,048, 42,538,806, 13,452,812 and 19,390,570. Suppose \(N_a=(1+Fu)(1+Fv)\), \(1\le u\le v\). Then
\[
 a(u+v)=R+jF,\qquad auv=FW-j .
\]
Since \(a>1\) is odd, \(a\nmid R\). Also \(R<F,\ a<F\) and \(u+v\le uv+1\), so \(1\le j\le W\). Thus \(u<2W/j\). For \(k=ju-W\) we have
\[
 Fk=au^2-Ru-j\ge-R^2/4-W>-F.
\]
Therefore \(k\ge0\). At zero, \(ju=W\) gives \(u=2^t\) and \(a=2^{r-t}+2^{w-3t}\). To be an odd integer greater than one, the smaller exponent must be zero. Since \(w<3r\) this forces \(w=3t\), impossible modulo three.

For positive k, \(u>\sqrt{F/a}\), so \(j<2W\sqrt{a/F}\) and \(k<4C/j^2\) with \(C=a2^c\). Write \(J=2^d,\ G=2a^2 2^g,\ \ell=j^2k-C+Jj\). Direct substitution gives
\[
 F\ell=k(2aW+ak-Rj)-j^3,\qquad
 F(j^2\ell-G)=2aW(\ell-Jj)+aj^2k^2-Rj^3k-j^5 .
\]
The replay verifies both polynomial identities and the inequalities \(j^3<W,\ Rj<W,\ k<W\) using \(a\le2^{64}\). The first identity gives \(0<j^2\ell<12a^2 2^g\). Since \(\ell\) is integral, \(j<4a2^{g/2}\). Bounding the absolute value in the second identity yields
\[
 |j^2\ell-G|<
 40a^3 2^{4w-3f}+24a^2 2^{r+c+g/2-f}+1024a^5 2^{5g/2-f}<0.012 .
\]
Hence \(j^2\ell=G\). For \(y=v_2(j)\), initially \(2y\le g+1\). Then \(c\ge2y,\ d\ge y\) imply \(v_2(\ell)\ge2y\), so \(4y\le g+1\). Now \(5y<r,w\). In the vanishing right side of the second identity, the two terms \(aj^2k^2\) and \(j^5\) must have equal valuation since the others are divisible by \(2^{5y+1}\). Thus \(2v_2(k)=3y\). We have \(7y/2<c,d+y\), so \(v_2(\ell)=7y/2\). This forces \(g+1=11y/2\), contradicting \(g+1=2\bmod11\).

For \(a=5,\ s=438,\ f=308\), the same bounds with an error below one apply at \(b=706,710\). The witness check, individual Euler test and FLINT agree on one 1,142-bit prime and one 1,146-bit composite respectively.
