# Locating a Prime Grid mark from parity queries

A seven-query run returned **128,022,607** at pixel **(14,446, 12,476)**. The full decoder recovered eight marked pixels on the same strip. The [viewer](<../../../../../../Explore Prime Grid.html>) and FLINT agreed on seven primes and one composite.

For the [100-million-digit progression](grid_record_ternary_center.md), let \(L=186293400,\ i=j+93146700\) so \(0\le i<L\). A mark has an odd number of representations in the [binary sphere count](grid_record_ternary.md). A query returns the parity of marks whose positions pass a specified mask. It can also be evaluated by XOR over the corresponding sphere leaves, without deciding individual marks first.

| Requested result | Assumption on the fixed set of marks | Parity bits required at full width |
|---|---|---:|
| One mark, success probability above 99.9022% | Nonempty | At most 38 adaptive |
| Every mark, deterministic | At most eight | 224 nonadaptive |
| Every mark using only short periods in position \(i\) | At most eight | 42,463 nonadaptive |

**The missing computation is the parity query itself.** These are query counts. Ordinary counts at low precision merge the desired strip with other traces. The cheapest proven period transfer computes [counts modulo three](grid_record_ternary_period.md). The decoders below need parity. The method currently gives no full-size mark or reduction in measured search time. [Replay](grid_record_ternary_sparse.py)

## One mark with arbitrary support

Work in \(K=\mathbf F_2[z]/(z^{28}+z+1)\). Write \(i=2^{14}a_i+b_i\) by quotient and remainder. Pick independent uniform \(A,B\in K\) and a uniform 28-bit linear functional \(\lambda\) on \(K\). The mask is the one bit \(\lambda(A^{a_i}B^{b_i})\). Its description takes 84 random bits.

For any nonempty fixed support \(S\), the polynomial
\[
 P(A,B)=\sum_{i\in S} A^{a_i} B^{b_i}
\]
is nonzero because its monomials are distinct. Its degree is at most 32,766. At a uniform point it vanishes with probability at most \(32766/2^{28}\) by the polynomial root bound. Given a nonzero value, exactly half the projections give one. Ten independent choices therefore miss with probability at most
\[
 \left((1+32766/2^{28})/2\right)^{10}<0.000978 .
\]
This applies to every fixed support, independent of any correlations among primes or composites.

On receiving a one, retain that mask and bisect the interval. Query its restriction to the left half and choose the odd half. At most 28 additional queries leave one marked position. The expected number of initial trials given nonempty support is at most \(2/(1-32766/2^{28})<2.001\). A returned label is always marked with exact answers. Ten zero answers are inconclusive. Primality still needs a separate test.

## Deterministic recovery of up to eight marks

Map the 28 binary digits of \(i+1\) to a nonzero field element \(a\) in the polynomial basis. Request the 28 coordinates of each of eight sums
\[
 S_j=\sum_{\rm marked} a^j,\qquad j=1,3,5,\ldots,15.
\]
Each coordinate is a binary mask. Repeated squaring gives all even sums through 16. Each odd exponent has at most four nonzero bits, so the masks have Boolean degree at most four in the digits of \(i+1\).

For \(s\) distinct marks the Hankel matrix \(H_{ij}=S_{1+i+j},\ 0\le i,j<s\) equals \(V\operatorname{diag}(a)V^\top\), with \(V_{ij}=a_j^i\). It is invertible by the Vandermonde determinant. Every larger such matrix is singular. Start at size eight and take the largest nonsingular size. Then solve
\[
 Hc=(S_{s+1},\ldots,S_{2s})^\top.
\]
The monic polynomial \(X^s+\sum_{j<s} c_jX^j\) has exactly the marked elements as roots. With zero marks all sums vanish. The replay splits the polynomial using the 28 binary traces \(\operatorname{Tr}_{K/\mathbf F_2}(z^k X)\). These separate any two elements by the nondegenerate trace pairing. It verifies all returned positions against the supplied bits. The sparsity assumption is essential for completeness. More than eight marks could mimic a smaller support.

The information lower bound for recovering every subset of size at most eight is
\(\lceil\log_2\sum_{s=0}^8\binom Ls\rceil=205\) bits. If only one mark is needed and the eight-mark promise holds, a uniform linear combination of the 224 masks has odd parity with probability exactly one half on nonempty support.

## Recovery with short periodic masks

An alternative uses directed **position** tables \(i\bmod p\) for the 127 primes \(5\le p\le727\). Their product exceeds \(L^{36}\). A table presents the set of bins with odd parity. Any prime causing a collision divides
\(\prod_{i<j,\ i,j\in S}(j-i)\), a positive integer below \(L^{28}\) when \(2\le|S|\le8\). Thus the product of the collision-free primes exceeds \(L^8\).

The largest observed odd-bin count equals the support size, since every collision reduces this count by at least two. For each table attaining the maximum, form the coefficients of \(\prod_{i\in S}(X+i)\bmod p\) from its odd bins. Combine corresponding coefficients by CRT. Their ordinary nonnegative values are at most \(L^{|S|}\), by evaluating at \(X=1\). Hence they are recovered exactly and the integer roots give every position. No cross-table pairing search is needed.

This requires access to the signed trace after restricting it to the strip. On the strip \(t=x+2Qj,\ Q=3^{104795162}\), every such \(p\) makes \(2Q\) invertible, so directed \(t\bmod p\) suffices. Measuring \(N=2^E-t^2\bmod p\) loses the sign. For arbitrary position masks the known cell-based address takes precision \(3^{104795162+18}\), since \(3^{17}<L<3^{18}\). Even the short-period variant requires isolating the original strip, whose modulus \(Q\) is already enormous. The [existing ternary locator](grid_record_ternary.md) takes at most 35 simpler cell queries when one initial group is odd.

## Two CRT obstructions

Two actual surviving labels are \(j=-4082986\) and \(j'=5917033\). Both pass every trial prime through 4,194,303. Nevertheless
\[
 N_j=N_{j'}\pmod{Q\cdot10000019\cdot65521}.
\]
Indeed \(j'-j=10000019\) and \(x+Q(j+j')=0\bmod65521\), giving equal traces at one prime and opposite traces at the other. Both values are 29,599 modulo 65,521. The product of the two extra primes is 655,211,244,899, over 3,500 times the interval length. The two labels are 2 and 1 modulo three, so even a single unknown mark in this joint cell could occupy either initial child. A second surviving pair is \((-17383749,-7383730)\). These are eligibility checks using the [packed sieve](grid_record_ternary_diagonal.md). Their actual prime status is unknown.

Separately, for unrestricted weights \(w_i\) over a field, directed residue tables modulo \(m_j\) are reductions of \(F(X)=\sum_{i<L}w_iX^i\) modulo \(X^{m_j}-1\). The joint linear map has rank
\[
 \min\!\left(L,\deg\operatorname{lcm}_{j}(X^{m_j}-1)\right)\le\sum_jm_j
\]
because its kernel consists of polynomial multiples of that lcm. If \(L\ge2\sum_jm_j+1\), a translate of the lcm can alter any chosen coefficient invisibly, using its leading or constant term. For two distinct moduli the four coefficients of \((X^{m_1}-1)(X^{m_2}-1)\) even give a two-mark versus two-mark ambiguity when the four positions fit. The sparse decoder overcomes this limitation by using enough small tables under the support promise.

## How sparse masks interact with the period theorem

For a nonzero **modulo-three** normalized mask \(f\) indexed by \(Z\bmod b\), \(b=3^r\), let \(v\) be the multiplicity of the root one in \(G(X)=\sum_{i<b} f_i X^i\). Its exact two-step depth recurrence order is \(b-v\). Cyclic forward difference multiplies by \(X^{-1}-1\) modulo \(X^b-1=(X-1)^b\). Thus the highest Mahler index is \(b-v-1\). The [leading matrix](grid_record_ternary_period.md) has nonzero top-left entry at every power, so evaluation in depth preserves that index.

If \(v=\sum v_i3^i\), the mask support is at least \(\prod_i(v_i+1)\), attained by \(G=(X-1)^v\) via Lucas's formula. To prove it write \(v=aB+w,\ B=b/3\) and expand \(G\) in powers of \(X^B-1\) with coefficients of degree below \(B\). The first \(a\) blocks vanish and the next has multiplicity \(w\) at one. At each nonzero position in that block at least \(a+1\) original coefficients are required. This follows directly from the three-column binomial transform of \(1,X^B,X^{2B}\). Induct on the block length, starting at one.

In particular support times recurrence order is at least \(b\), also seen by covering every position with the supports of a basis of cyclic translates. A uniform identity expressing a specific iterate \(T^{2k}f\) as a linear combination of shallower iterates of the same mask at every sphere state would imply an annihilator of degree at most \(k\). Thus \(k\) must be at least \(b/|\operatorname{supp} f|\). Even with different depths and masks, all strictly coarser masks are annihilated by \((T^2-I)^{b-1}\), whereas the singleton gives a nonzero constant. This rules out a uniform reduction using only those coarser masks. A special identity at one seed or a different kind of query would require separate analysis.

## Conditional search model

To compare with the [earlier rough-cofactor model](grid_record_ternary.md), limit the masks to the \(n=34869742\) positions surviving trial primes through 65,535. That model replaces the cofactors independently, with prime probabilities between \(l=85\cdot10^{-9}\) and \(u=86\cdot10^{-9}\). Its residual probability bound for a composite mark on these positions is \(d=3nu/65535+2^{-100}\). In that model the chance of a nonempty set of at most eight marks, all prime, is bounded below by
\[
 1-(1-l)^n-\Pr(\operatorname{Binomial}(n,u)>8)-d>0.94445.
\]
For the single-mark method, allowing arbitrary support size, the corresponding lower bound is
\((1-(1-l)^n-d)(1-0.000978)>0.94731\).
Both numbers assume the model and exact query access. Neither is a measured probability for the actual fixed strip. The earlier conditional-on-support guarantee for finding a mark uses only fresh randomness in the masks.

## Independent checks

The visible case uses \(E=27,\ t=427+486j,\ -19\le j\le19\). The replay feeds the 4,096 sphere leaves to the masks, independently checks their output by divisor counts and calls the viewer's coordinate and trial-prime functions on both halves. These are upper-half coordinates.

| \(j\) | \(N\) | Pixel | Prime |
|---:|---:|---:|:---|
| −8 | 122,239,207 | (30,854, 12,652) | Yes |
| −6 | 128,022,607 | (14,446, 12,476) | Yes |
| 3 | 130,664,503 | (26,677, 12,395) | Yes |
| 4 | 128,596,087 | (30,772, 12,458) | Yes |
| 11 | 100,890,199 | (15,778, 13,304) | Yes |
| 13 | 88,722,703 | (26,717, 13,675) | Yes |
| 17 | 58,719,007 | (15,841, 14,591) | Yes |
| 19 | 40,882,807 | (26,793, 15,135) | \(7^2\,17^2\,2887\) |

Across 75 scaled strips covering 1,203 labels, both deterministic decoders recovered all 89 marks on the 71 strips with at most eight. The [Lucas witness](grid_record_ternary_witness.md) certified 85 primes there and agreed with FLINT. All 42 nonempty strips returned a single mark in at most 12 calls in the seeded run. The replay also checks synthetic supports of size zero through eight spanning the full 186,293,400 positions. A single low-priority run used 0.86 CPU seconds in the Python process. The viewer check calls Node.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_sparse.py
~~~
