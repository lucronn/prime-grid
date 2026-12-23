# Sanity check on Prime Grid spacing and an exact symmetry rule

The visual pattern at 2,310 reproduced. Across five disjoint samples, requiring prime neighbors on both sides gave **139,360 hits against 139,359.67 expected** after matching for the small-prime screen and location. Extending the small-prime screen from 2,657 through 6,553 eliminated 676,557 more composites and retained every prime. On a separate family the symmetry rule selected 344 of 1,946 verified primes. The certificate calculation below can save work for a second verifier once a candidate has been found.

[Installed viewer](<../../../../../../Explore Prime Grid.html>) · [Replay](grid_parallel_sqeven.py) · [Direct Mersenne cost model](grid_census.md)

## New spacing check

The viewer worker ranked 9,818,625 placements. Displayed falling diagonals 31,881 and 34,191 at width 150 gave 30,702 matches above center, six on the fold and 29,471 below. An independent progression sieve agreed. The shift preserves divisibility by 2, 3, 5, 7 and 11. Visible length and small divisors predicted the winning shift. [Geometry](grid_census_diagonal.md)

On the next 65,536 rows after the [previous sample](grid_heritage_omission_theta.md), keep \(589825\le i\le655360\), signs \(\sigma=\pm1\) and \(-886\le j\le-737\). The destination is \(d=1+32768i+\sigma(j+2310)\), the original neighbor \(d-\sigma2310\) and the other neighbor \(d+\sigma2310\). This gives 19,660,800 positions. All 900 progressions across the three roles have distinct residues modulo 32,768. Even positions fail immediately.

| Rule for choosing destinations | Chosen | Prime | Yield | Matched mean | Reference SD |
|---|---:|---:|---:|---:|---:|
| Screen through 2,657 | 1,405,244 | 828,325 | 58.945% | | |
| Same screen and original neighbor prime | 277,367 | 163,406 | 58.913% | 163,460.62 | 229.08 |
| Same screen and both neighbors prime | 53,597 | 31,625 | 59.005% | 31,617.81 | 110.15 |
| Screen through 6,553 | 1,266,115 | 828,325 | 65.423% | | |

The reference draws the same number of screened destinations within each sign, offset and block of 256 rows, without replacement. Deviations were −0.24 and +0.07 reference standard deviations. FLINT primality tests on the eligible triples independently matched both signs. The deeper screen removed 139,129 further composites. These yields apply to ordinary integers around 20 billion. Applying the spacing to Mersenne **exponents** would have retained only one of 14 historical discoveries with exponents above ten million. [Historical comparison](grid_census_diagonal.md#does-this-spacing-help-select-exponents)

## Independent spacing check near 69 billion

A second set used \(2{,}097{,}153\le i\le2{,}162{,}688\), retaining the same signs, offsets, screens and 256-row blocks. These 19,660,800 positions extend the viewer's address formula beyond its displayed range. A progression sieve and FLINT primality checks on every screened destination and both of its neighbors gave the same counts.

| Rule | Chosen | Prime | Yield | Matched mean | Difference in reference SDs |
|---|---:|---:|---:|---:|---:|
| Screen through 2,657 | 1,399,579 | 787,811 | 56.29% | | |
| Screen and source prime | 262,833 | 148,008 | 56.31% | 147,883.03 | +0.55 |
| Screen and both neighbors prime | 48,123 | 27,258 | 56.64% | 27,108.28 | +1.42 |
| Screen through 6,553 | 1,266,589 | 787,811 | 62.20% | | |

Both neighbors gave 0.55% more hits than the matched mean here, compared with 0.023% on the earlier sample. Across the two disjoint ranges the combined deviation is 1.03 standard deviations under independent block resampling. The deeper screen eliminated 132,990 more composites here, preserving all 787,811 primes. Requiring both neighbors discarded 760,553 primes. These are counts for ordinary integers. The 2,310 shift preserves divisibility by the primes through eleven, so adjacent strips already share a substantial part of the screen.

## Third spacing check near 275 billion

The installed viewer again selected a shift of 2,310 among 9,818,625 placements. I kept the same spacing, directions, offsets and 256-row blocks for rows \(8{,}388{,}609\) through \(8{,}454{,}144\). A second implementation using 64-bit arithmetic agreed on all counts, matched means and variances. [Replay](grid_parallel_sqeven.py)

| Choice on 19,660,800 new positions | Chosen | Prime | Yield | Matched mean | Difference in reference SDs |
|---|---:|---:|---:|---:|---:|
| Screen through 2,657 | 1,398,200 | 747,738 | 53.48% | | |
| Screen and original neighbor prime | 249,011 | 133,007 | 53.41% | 133,131.57 | −0.56 |
| Screen and both neighbors prime | 43,068 | 22,848 | 53.05% | 23,021.35 | −1.72 |
| Screen through 6,553 | 1,262,114 | 747,738 | 59.24% | | |

Across 58,982,400 positions the one-neighbor rule gave 444,421 hits against 444,475.21 expected. The two-neighbor rule fell short by 16.44 hits, or 0.09 standard deviations under the matched reference. On the newest sample, deeper trial division removed 136,086 composites while preserving every prime. The neighbor rule missed 724,890 primes. These tests evaluate spacing on ordinary integers. They supply no measured improvement in selecting prize candidates.

## Fourth spacing check near 34 billion

The installed viewer again found 60,179 matches. I fixed the two diagonals and width before checking rows 1,048,577 through 1,114,112. These 19,660,800 positions lie outside the other three samples. The same progression sieve classified the destinations and both neighbors through the square root of the largest value. [Replay](grid_parallel_sqeven.py)

| Choice | Chosen | Prime | Yield | Matched mean | Difference in reference SDs |
|---|---:|---:|---:|---:|---:|
| Screen through 2,657 | 1,402,281 | 809,949 | 57.76% | | |
| Screen and source prime | 271,212 | 156,935 | 57.86% | 156,732.80 | +0.89 |
| Screen and both neighbors prime | 51,101 | 29,480 | 57.69% | 29,516.62 | −0.34 |
| Screen through 6,553 | 1,267,343 | 809,949 | 63.91% | | |

Across 78,643,200 positions, the one-neighbor rule gave 601,356 hits against 601,208.00 expected (+0.33 reference SDs). With both neighbors, 111,211 of 195,889 selected positions were prime. The shortfall of 53.06 was 0.25 reference SDs, combining the independent block variances. This comparison tests how much the visible overlap adds once small divisors and location are accounted for.

The deeper screen reduced the remaining workload by 9.69% from 5,605,304 to 5,062,161 positions while preserving all 3,173,823 primes. Those percentages apply to these ordinary integer grids. For the [prize-size family](grid_parallel_pellternary.md), a separate sieve exploits periodic divisibility in the exponent.

## Fifth spacing check near 52 billion

The [installed viewer](<../../../../../../Explore Prime Grid.html>) again chose displayed diagonals 31,881 and 34,191 at width 150. Recounting independently gave 30,702 overlaps above center, six on the central row and 29,471 below. The six central pairs straddle the fold and have different gaps. The other 60,173 pairs are 2,310 apart. The shift preserves the residues modulo 2, 3, 5, 7 and 11 because their product is 2,310.

Keeping the same rule on rows 1,572,865 through 1,638,400 gave 795,610 primes among 1,399,742 screened positions. Of the 49,450 with both neighbors prime, 28,149 were prime against 28,095.62 expected. The difference is 0.50 reference standard deviations. The screen through 6,553 left 1,266,328 positions.

The [replay](grid_parallel_sqeven.py) pools the block means and variances before rounding. Across 98,304,000 positions, the two-neighbor rule picked 245,339 screened positions. The excess of 0.33 primes is 0.0014 reference standard deviations. Requiring just the original neighbor gave 752,491 against 752,324.05 expected, a difference of 0.33 standard deviations. Neither comparison shows a measurable improvement. The matched means use the observed prime counts within each block. They measure the extra association with neighbors after screening and local matching.

## Spacing on the prize candidates

On the actual 100-million-digit candidates, **82.366%** of positions
picked by the numeric spacing rule survived deeper trial division.
The matched mean was **82.358%**. The difference amounts to 53 extra
survivors against a reference standard deviation of 286. The experiment
measures survival of further screens. The surviving numbers still need
primality tests. [Replay](grid_parallel_sqspacing.py)

Use \(N_t=1+(2+3t)2^{332192807}\) for \(0\le t<2^{26}\).
Starting from the [trial survivors through \(2^{28}\)](proth_eta.md),
apply two fixed rules before using the trial results through
[\(2^{31}\)](proth_eta_band31.md) and [\(2^{34}\)](proth_eta_band34.md).

* **Numeric spacing** requires both \(N_t-2310\) and \(N_t+2310\)
  to avoid every prime through 2,657. A progression sieve and direct
  modular evaluation agreed on every one of the 5,827,164 starting
  positions. Both neighbors share the center's residues through 11.
* **Index spacing** requires both \(t-2310\) and \(t+2310\) to be
  in range and on the starting list. The corresponding numerical
  gap is \(6930\cdot2^{332192807}\). The comparison excludes the
  408 starting positions with an out-of-range neighbor.

In each of 64 blocks of \(2^{20}\) indices, compare with a uniform
sample of the same size among the starting positions. If a block
has s such positions, a picks and b later exclusions, its expected
exclusions are \(ab/s\), with variance
\(ab(s-a)(s-b)/(s^2(s-1))\). Sum the block means and variances.
The first two rows use the trial masks alone. The last two start
from the 4,798,678 eligible positions at \(2^{34}\), after accounting
for four further known composites and 440 positions set aside at
that stage. They measure the subsequent 10,347 exclusions through the
[latest screen](grid_parallel_pellpositivesquare.md#full-size-band).

| Starting screen | Spacing | Picks | Later exclusions | Matched mean | Reference SD |
|---|---|---:|---:|---:|---:|
| \(2^{28}\) | Numeric | 632,123 | 111,468 | 111,520.74 | 286.15 |
| \(2^{28}\) | Index | 104,534 | 18,532 | 18,441.54 | 122.13 |
| \(2^{34}\) | Numeric | 520,606 | 1,121 | 1,122.57 | 31.60 |
| \(2^{34}\) | Index | 58,348 | 124 | 125.84 | 11.14 |

Applying the rules again to the current 4,788,331 eligible positions
selects 519,485 and 57,967 respectively. If the full list contains
any primes, the density in a subset of size s divided by the full
density is at most \(4788331/s\), even if every prime is in the
subset. This caps the two individual rules at 9.22× and 82.61× for
uniform selection. Neither rule has shown a measurable advantage.

## What the symmetry actually selects

Use \(n_z=2\cdot9^e-z^2\), \(0<z<\sqrt{2\cdot9^e}\), \(\gcd(z,6)=1\). Mark a position if its number of positive solutions \(x^2+y^2=n_z\) with x odd is odd. This equals \(\tau(n_z)/2\bmod2\). Indeed \(n_z=17\bmod24\) is nonsquare. If any prime 3 modulo 4 occurs to odd exponent, at least two do and both parities are zero. Otherwise twice the representation count is the product of one plus each split-prime exponent. A mark detects primes and also \(p h^2\) with p prime and \(v_p(h)\) even. For example \(2\cdot9^3-25^2=833=17\cdot7^2\) is marked.

Group positions by \(C=(\pm z3^{-e}-1)/4\bmod W\), taking the sign giving a numerator divisible by four. The calculation below transfers the parity of the **whole group** from exponent f to exponent e. For odd prime e above 17, remove the explicit mark at
\[
 z+h\sqrt{-17}=(1+\sqrt{-17})(-8+\sqrt{-17})^{(e-1)/2}
\]
using absolute values. The norm is \(2\cdot9^e\), both coordinates are units modulo three, and \(h=e/2^{(e-1)/2}\bmod17\) is nonzero. This flips one group.

To test individual positions, put \(a=e-b,\ q=3^a,\ T=2\cdot9^b\) and \(z=|1+cq|\) for even \(|c|<\sqrt T\). Every corrected odd group g selects
\[
 c\equiv\pm(1+4g)3^b-3^{b-e}\pmod{4W}.
\]
On 26 strips with b = 7 and prime e from 29 through 149, use f = 1 for \(e=\pm1\bmod8\) and f = 3 otherwise. Of 3,093 positions per strip, 21,130 total passed through 2,657. FLINT rejected composites and the [two checkpoints](grid_parallel_sqchain.md) proved all 1,946 primes. The 4,039 picks contained **344 primes**. Sampling that many survivors with the same counts by exponent gives a mean of 363.66 and standard deviation 15.14. The rule missed **1,602 primes**.

| e | f | W | Odd groups after correction | Picks at b = 14 | Picks at b = 20 | Passed 65,536 at b = 20 | Passed 1,048,576 at b = 20 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 104,857,601 | 1 | 8,388,608 | 2 | 2 | 1,175 | 212 | 167 |
| 117,440,509 | 3 | 33,554,432 | 10 | 1 | 1,470 | 301 | 225 |

For b = 14 each strip contains 6,764,139 positions. At the first exponent the two picks \(c=-3188646,0\) have divisors 17 and 7 respectively. At the second, \(c=648890\) has divisor 23. The entire strips still have 1,265,300 and 1,265,530 survivors through 65,536. At b = 20 the 392 surviving picks have unknown primality. Independent progression and direct remainder calculations agreed on the counts. For each exponent even the narrowest selected label exceeds \(3^{2(e-20)}/2>10^{100000000}\), since \(T-c^2\ge1\) and \(q>4T\).

Taking just one sign and \(z<3^e\) gives over \(3^e/(8W)\) positions in each whole group after removing multiples of three. This exceeds \(2^{166195339}\) and \(2^{186138774}\) respectively. An odd count gives no guarantee about the few positions in a strip. Even counts can hide pairs of primes. The observed parity fails as a basis for pruning the search.

## Why the aggregate parity transfers

The earlier [odd-power sphere](grid_parallel_sqfold.md) used \(2\cdot3^{2m+1}\). Here use \(2\cdot3^{2e}\). Count triples \((z,x,y)\) up to independent signs, with z and x odd, y divisible by four and all three units modulo three. These conditions follow from the norm and the conditions on z and x. The sole point at e = 1 is \((1,1,4)\). With coordinates signed to be 1 modulo three, flip one coordinate then apply
\[
 A w=3w-2\big(\textstyle\sum w_i\big)(1,1,1).
\]
All three children have the desired signs modulo three. Conversely \(A^2=9I\) and \(w_i=1+3r_i\) implies \(\sum r_i=1\bmod3\) by the norm modulo nine. Thus \(Aw/9\) is integral. At e above one it is a unit triple since the norm vanishes modulo three and applying A returns w. Its signs cannot all agree modulo three. The minority sign identifies the unique branch up to simultaneous negation. At e = 1 the parent is the root \((1,1,0)\) up to signs.

Divide by \(3^e\) and sign the first two normalized coordinates \(t,x=1\bmod4\). Write \(C=(t-1)/4,\ D=(t+x-2)/8,\ B=y/4\), reusing y for its normalized value. D is integral in the 2-adics by the norm modulo 16. Let S sum the four relative signs of \(A/3\), renormalizing signs, over the binary field. At level zero the four outputs cancel in pairs. At other levels three branches go forward and one goes back, with each parent counted three times except the root counted once. The distribution \(F_e\) therefore obeys \(S F_0=0,\ F_{e+1}=S F_e+F_{e-1}\). In particular for odd e,
\(F_e=U_{e-1}(S)F_1\) where \(U_0=1,\ U_1=X,\ U_{i+1}=XU_i+U_{i-1}\).

For the degree bound, the four substitutions split into two pairs indexed by \(i=\pm1\).
\[
\begin{array}{lll}
 D'=(-1-D-2iB)/3, & C'=C+D'-D, & B'=(B-i-4iD)/3,\\
 D'=D, & C'=(-C+4D-2iB)/3, & B'=(B-4i(C-D))/3 .
\end{array}
\]
Replacing B by its negative just exchanges i and negates the output B. Work with either signed lift and project away B at the end.

Encode a point by \(L^C M^D N^B\) where \(L=1+Z,M=1+U,N=1+V\). With \(R=V^2\), give \(Z^j U^d R^h V^r\), \(r=0,1\), weight \(j+3d+4h+r\). Multiplication never decreases combined weight. For a linear column \((u,v,w)\) of the maps substitute \(L^uM^vN^w-1\) for the corresponding variable. The lowest weight terms of the substitutions for \(Z,U,V,R\) are respectively \(Z,U,V,R+Z^4\) for all four maps. This uses \((1+Z)^{2^k}=1+Z^{2^k}\) and odd denominators.

Within each pair the Z and U substitutions differ only from weight 16 upward, or agree exactly. V differs first at \(Z^4\), R at \(Z^8\). Thus for a monomial of weight m the pair difference starts at weight at least \(m+3\). Its degree \(m+3\) part is zero for \(r=0\), and \(Z^{j+4}U^d(R+Z^4)^h\) for \(r=1\) in **both** pairs. The affine multipliers are \(L^{-1/3}M^{-1/3}N^{-i/3}\) in the first pair and 1 in the second. Their pair sums start at weight four or vanish, so the identical \(m+3\) terms cancel across pairs. Each S gains at least four in weight. After projecting \(U=V=0\), \(S^k F_1\) vanishes modulo \(Z^{4k}\).

For odd \(e>f>0\),
\[
 U_{e-1}+U_{f-1}=XU_{(e+f)/2-1}U_{(e-f)/2-1}.
\]
Substitute \(X=w+w^{-1}\) and \(XU_{j-1}=w^j+w^{-j}\) to verify it. The least power of X in \(U_{j-1}\) is \(2^{v_2(j)}-1\) by repeated squaring and the odd-index constant term. The difference thus begins at \(k=\max(2^{v_2(e+f)},2^{v_2(e-f)})/2\). Taking \(W=4k\) gives identical group parities because \(L^W-1=Z^W\). This proves a sufficient width. The integer walk matched direct enumeration through e = 7 and divisor counts at all six odd levels through 11. All 15 exponent pairs agreed at their predicted widths.

## Cost of checking a supplied proof

For \(n=Kq^2-2cq-1,\ K=T-c^2\), take the [cubic trace seed](grid_parallel_sqfold.md#individual-proof-and-prediction-control) t. For a prime n the trace \(D_{(n+1)/3}(t)=-1\bmod n\), with \(D_j(u+u^{-1})=u^j+u^{-j}\). Auxiliary norms 7, 13, 19, 31 and 37 covered all 167 survivors at the first exponent. At the second, 7 covers every survivor since \(2\cdot9^e=4\bmod7\), so a nonzero label is 2, 3 or 4 modulo seven.

Use the [divisor exclusion](grid_parallel_sqseed.md#excluding-an-earlier-split) with \(f=2b\). The argument still applies since T is nonsquare with 2-adic valuation one. For \(d=2s-a>0\), the replay checks \(d\ge1+(2b+3)(k+1)\) and \((d-2b-3)(k+1)>a-s\), using \(8T<3^{2b+3}\). Accordingly no proper divisor greater than one is \(\pm1\bmod3^s\).

* **Two traces.** Save \(t_0=D_{3^{a-s}}(t)\) and \(t_a=D_{3^a}(t_0)\) along the ordinary chain. Supply \(X=D_K(t_a),Y=D_{2c}(t_0)\). Apply \(s-1\) triplings \(v\mapsto v(v^2-3)\) to each, obtaining x,y. Check \(x^2+xy+y^2=3\bmod n\). The [trace identity](grid_parallel_sqchain.md#replace-the-long-binary-trace-with-two-checkpoints) factors this check into the two signs of the exponent, one giving the required prime condition. Even for arbitrary supplied X and Y, at any prime divisor p take roots u and v of the respective reciprocal quadratics. The check forces \(uv\) or \(u/v\) to have order \(3^s\) in the field of \(p^2\) elements. Hence \(p=\pm1\bmod3^s\) and the exclusion forces \(p=n\).
* **One trace.** During the a triplings between checkpoints accumulate \(P=\prod_{j=0}^{a-1}(t_j^2-1)\) using the existing squares. Define the polynomial \(E_k(u+u^{-1})=(u^k-u^{-k})/(u-u^{-1})\) by recurrence with \(E_0=0,E_1=1\). Since \(u^3-u^{-3}=(u-u^{-1})((u+u^{-1})^2-1)\), the supplied value
\[
 W_*=\big(XY-(t_0^2-4)P E_K(t_a)E_{2c}(t_0)\big)/2
     =D_{(n+1)/3^s}(t)\pmod n .
\]
  Division by two is valid because n is odd. Tripling \(W_*\) exactly \(s-1\) times must give \(-1\). The same order argument applies to the single trace. Generating P uses \(a-1\) additional products over the prefix.

| e at b = 20 | k | s | Direct chain | Pair prefix | Verify pair | Single generation | Verify single |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 104,857,601 | 1,103 | 52,452,547 | 419,430,322 | 314,525,230 | 209,810,186 | 419,382,810 | 104,905,092 |
| 117,440,509 | 1,168 | 58,745,379 | 469,761,954 | 352,271,198 | 234,981,514 | 469,711,686 | 117,490,756 |

Counts are modular products, including squares, omitting short terminal ladders and setup. Pair verification uses \((x+y)^2-xy\). Both generation-plus-verification paths cost about 1.25 times one direct chain. Only the pair can be collected while running an ordinary direct test with just short ladders added. The verifier savings apply once the corresponding certificate is supplied. They give no speedup for discovering the first prime.

Both checks agreed with FLINT and an independent full-index trace on all 1,014 reduced cases, including 25 primes, at \(b=3,\ a=45,47,\ldots,95,\ 2s-a=39,\ k=3\). The single trace itself also agreed at the shorter index on every input.

## Replay

Run from the research directory with the saved environment.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqeven.py
~~~
