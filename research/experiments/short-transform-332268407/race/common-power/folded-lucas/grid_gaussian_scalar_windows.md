# How much can the two ends of the input product reveal?

On the [scalar grid](grid_gaussian_scalar.md) a counter based on both ends of the input product fails for **every pattern of 1 through 255 primes**, even when given all row totals and the column totals split by parity. This includes the sparse outcomes of interest. The proof applies to a rule that must work for arbitrary selections from the full grid. It leaves open a calculation exploiting one fixed selection or other information about it.

I also determined the exact number of consecutive low bits needed to identify an arbitrary selection under the same observation model. **10,747,505 bits** after the known initial shift suffice. Removing one bit permits distinct selections with equal observations. Recovering the input selection still leaves its primality decisions open. [Single-threaded replay](grid_gaussian_scalar_windows.py)

## Actual checks

I used the [shared base-three test](grid_gaussian_scalar.py) and independently checked every selected label with FLINT and the individual Proth test. For each pair the products had identical lengths, row totals, parity-specific column totals and the following common bits.

| Labels on each side | Product length | Shared leading bits | Shared trailing bits | Prime counts |
|---:|---:|---:|---:|---|
| 24 | 27,350 | 830 | 1,372 | 0 and 1 |
| 26 | 29,156 | 833 | 1,372 | 1 and 0 |

Both examples have \(r=4,\ B=40,\ s=803,\ W=19\#/6\), twelve columns and d = 8 in place of 24. The only prime in each comparison was at \((h,t)=(0,2)\). The second example changes a binary carry at rows 1 and 2.

For a separate full-size control I supplied 32,768 row masks from SHA-256 of each two-byte row index in little-endian order. An integer product recursion evaluated the shifted input window. The reconstruction below recovered all 8,388,608 selection flags including 4,192,451 set positions. The supplied flags model input membership only. All checks together used about 1.5 CPU seconds on one low-priority thread.

## Observation model

Write \(T=2^{15},B=328,R=2^B,s=235387244,L=2^sW,c=1+2^{24}\). Use

\[
 N_{h,t}=1+Lv_{h,t},\qquad v_{h,t}=(1+3\cdot 2^{24+h})c_t u_t,\qquad
 u_t=\prod_{j\in t}(1+R^{2^j}),\qquad c_t=c^{\epsilon_t}
\]

where \(j\in t\) means a set bit, and \(\epsilon_t\) is the parity of the number of set bits. A selection has raw product M. The inputs available to the proposed counter are

* all row populations and each column's populations at each of the two parities,
* the bit length of M and its first **332,192,400** binary digits,
* its low residue modulo \(W2^{s+k}\), with \(k=328(T-2)+25=10,747,273\).

The last observation includes **246,134,517 trailing bits**. Because \(M=1\bmod L\), the equivalent k-bit word is
\[
 Z=(M-1)/L\bmod 2^k=\sum_{\rm selected}v_{h,t}\bmod2^k .
\]
This identity holds for every \(k\le s\). The [24-bit counter](grid_gaussian_scalar.md) uses the corresponding word of the **output gcd**, whose evaluation is the expensive step.

## Constructing equal observations

A balanced mask U has 256 entries in \(\{-1,0,1\}\) with sum zero. Put \(b(U)=\sum_h U_h2^h\). Choose two such masks E and O satisfying \(b(E)=c\,b(O)\). At row t write the signed mask
\[
 (-1)^{t+\epsilon_t}\begin{cases}E&\epsilon_t=0,\\O&\epsilon_t=1.\end{cases}
\]
Use the positive entries in the first selection and the negative entries in the second. The row totals match. For each parity there are equally many rows of each sign, so the split column totals match.

The difference in their sums of v is
\[
 3\cdot2^{24} c\, b(O)\sum_t (-1)^{t+\epsilon_t}u_t
 =3\cdot2^{24} c\, b(O)(2+R)\prod_{j=1}^{14}(-R^{2^j}).
\]
This is zero modulo \(2^k\). We may replace one mask by another of the same weight on any two rows of its parity with opposite signs. Both the totals and the displayed difference persist.

### Making the high bits match exactly

For a selection S denote its leading product by \(H_S=\prod_S Lv_{h,t}\). The two selections have equal H by the matching totals. Every selection satisfies
\[
 H_S\le M_S < (1+2^{-332192830})H_S.
\]
Indeed \(L>2^{332192811}\), the sum of reciprocal seeds is less than \(2/(3\cdot2^{24})\), and \(\sum_t1/u_t<2\) by \(u_t\ge R^t\). Sum the reciprocals of all \(Lv_{h,t}\) and exponentiate.

The masks below occupy at most 54 columns. In a free column there are 8,192 disjoint pairs of rows \(t,t+1\) for t even with even popcount. Choose 950,000 such pairs in free columns. Put the first label from each pair into both selections and switch one pair at a time in both. All low congruences and equal totals persist. Each switch multiplies H by the same odd integer \(C=c(1+R)\), between \(2^{352}\) and \(2^{353}\). The added labels contribute equally to both prime counts.

Write \(w=332192400\). Suppose the high observations differ at every stage. At stage i some normalized w-bit boundary \(m_i2^{e_i}\), \(2^{w-1}\le m_i<2^w\), lies between the two products. This also handles a change in bit length. Since both lie in the short interval above, \(d_i=e_{i+1}-e_i\ge351\) and
\[
 |2^{d_i}m_{i+1}-C m_i|\le2^{-332192830}C\,2^w<1 .
\]
The integer difference must vanish. As C is odd, the first mantissa would have to be divisible by \(2^{950000\cdot351}\), exceeding its bit length. Thus some stage matches exactly. The proof needs no giant product or actual enumeration of these stages.

## Which prime patterns could a counter recover?

Let \(f_t\) be the 256 binary primality flags in row t. If the counter works for every selection, the two counts in each comparison above agree. Subtract the equality for the original masks from that after a mask change \(U\to U'\) on opposite-sign rows t and u. This forces
\[
                     (U'-U)\cdot(f_t-f_u)=0 .
\]
The replay constructs 916 even and 482 odd changes. For instance start with \(O=e_i-e_j\), \(E=O+\operatorname{shift}_{24}O\), and use \(2^i=2^{i+1}-2^i\) on both sides of a difference. Telescoping runs of adjacent powers allow changes at the highest odd columns. Every support, balance and weight identity is checked with integers.

For each parity separately the matrix of changes has rank **254 modulo 65,537**. This lower-bounds rational rank. Every change is orthogonal to the vectors of ones and powers of two, proving equality. Hence \(f_t-f_u\) has coordinates \(a+b2^h\). The first two entries force b to be an integer. The bound of one in absolute value forces \(b=0\). Comparing via a common opposite-sign row gives the same conclusion for any two rows of equal parity.

Thus within either parity all row vectors must be identical or each row must be completely full or completely empty. Conversely these exceptional patterns permit a count from the margins if the pattern is known. In either case the number of prime labels is divisible by 256 since there are 16,384 rows per parity. This divisibility is conditional on the counting rule working. The actual number of primes remains unknown.

## Exact threshold for recovering the selected inputs

At \(k'=328(T-2)+256\) use
\[
 O=e_{232}-e_{231},\qquad E=e_{255}+e_{233}-e_{232}-e_{231}.
\]
Here \(b(O)=2^{231},\ b(E)=c\,b(O)\). The same comparison gives equal observations for different selections through \(k'\) bits. Its first differing low bit is exactly the next one since all common fillers are odd.

With one more bit, let \(b_t\) be the selected column mask at t and \(n_t\) its population. Set \(a_t=c_t(3\cdot2^{24}b_t+n_t)\). As in the [original decoder](grid_gaussian_scalar.md), digit m of the unscaled sum is \(X_m=\sum_{t\supseteq m}a_t\), without carries. Put \(j=T-2,\ l=T-1\). We have every digit before j and the low 257 bits of \(X_j\). The parity-specific column totals give
\[
 \sum_t(-1)^{\epsilon_t}a_t=\sum_m(-2)^{\operatorname{popcount}(m)}X_m
\]
by summing over the subsets of each t. After removing known digits and dividing by \((-2)^{14}\), this gives \(X_j-2X_l=a_j-a_l\). Remove the known populations and divide by \(3\cdot2^{24}\) to obtain \(b_j-cb_l\) exactly. Likewise \(X_j=a_j+a_l\) gives \(b_j+cb_l\bmod2^{233}\). Adding gives \(b_j\bmod2^{232}\). The difference gives \(b_j\bmod c\), and \(2^{232}c>2^{256}\), so the two residues uniquely recover \(b_j\). Recover \(b_l\) by subtraction, fill the last two digits and invert the superset sums.

This threshold concerns arbitrary **input** selections. The count obstruction 232 bits below it excludes this particular shortcut to the **output**. It gives no general time lower bound for a different algorithm.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_scalar_windows.py
~~~
