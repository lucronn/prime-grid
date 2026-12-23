# Reading the next seven bits of the paired grid

At depth **335,544,192**, each of the earlier **1,048,576** groups splits into 128 parts. Exactly **63** parts of every group have odd parity. The entire answer takes 128 bits. Calculation of the small source table and its checks took about one CPU second. The larger member of every pair has **101,008,868 digits**.

Each odd part still contains \(2^{335544165}\) positions. The last section gives a sharp limit on what can be located from these measurements alone. The [candidate test](grid_parallel_sqjointgoldhold.md) checks whether choosing the odd parts helps in practice.

[Replay](grid_parallel_sqjointgoldstep.py) · [Original paired tree](grid_parallel_sqjointgold.md) · [Descent and inherited pairs](grid_parallel_sqjointgoldlift.md)

## Rule and results

At depth j, put \(N=2^{j+3}\), \(n=8t+3\), \(m=N-n\), with \(0\le t<2^j\). A mark means an odd number of positive odd representations
\[
 n=a^2+2b^2,\qquad m=c^2+4d^2
\]
counted as pairs. The original tree shows that a mark is equivalent to \(n=ph^2,\ m=qs^2\) with primes p and q and even \(\nu_p(h),\nu_q(s)\). A genuine prime pair always qualifies. A mark can have two composite entries.

Choose a power of two K with \(1\le K\le j\), write \(j=H+r\) with \(H\) divisible by K and \(0\le r<K\), and set \(M=H+K-1\). Group by the bitwise AND \(t\mathbin{\&}M\). For every submask A of H, the parity table at addresses \(A+i,\ 0\le i<K\) is the **same**. It equals the parities at \(t=i\bmod 2K\) for the much smaller depth **\(K+r\)**. The table at \(i+K\) in that small grid is also identical.

For K = 128 and r = 0, bit i of the following word gives entry i, least significant bit first.

~~~text
53fd0a254edbcc325939807c66660bf4
~~~

| j | K | Larger entry digits | Earlier odd groups | Refined odd groups | log₂ positions per refined group |
|---:|---:|---:|---:|---:|---:|
| 335,544,304 | 16 | 101,008,901–101,008,902 | 8,388,608 | 92,274,688 | 335,544,277 |
| 335,544,192 | 128 | 101,008,868 | 1,048,576 | 66,060,288 | 335,544,165 |
| 333,447,040 | 128 | 100,377,562 | 524,288 | 33,030,144 | 333,447,014 |

In the last row \(j+1\) is prime and 1 modulo 8. Only the pair of cores 3 and 5 can come from a smaller depth by the [descent argument](grid_parallel_sqjointgoldlift.md). Two modular calculations place its mark in group 277,817,586. Its entries both differ from their cores. Removing that mark leaves **33,030,143** groups with odd counts of pairs of full class order.

## Why a short table repeats

Use \(X=1+u\) over \(\mathbf F_2[[u]]\). Exponents may be binary integers in \(\mathbf Z_2\), since coefficients through degree \(2^k-1\) use only the low k bits. Write \(\log_9\) for the inverse of \(x\mapsto9^x\) on \(1+8\mathbf Z_2\). This is well defined because \(\nu_2(9^{2^i}-1)=i+3\). Define
\[
 G_j=\sum_{\text{paths at depth }j} X^{\log_9(n/3)},\qquad P_j=u^{-j}G_j.
\]
The paths count the representations above, so even multiplicities disappear. We will prove
\[
 P_j(0)=1,\qquad
 P_{j+2}P_j-P_{j+1}^2\equiv0\pmod {u^j}\quad(j\ge1).                 \tag{1}
\]

For all \(j\ge K\), the ratios \(P_{j+1}/P_j\) therefore agree modulo \(u^K\). The Kth power of any unit is one modulo \(u^K\) by repeated squaring. Hence \(P_j=P_{K+r}\bmod u^K\).

The change \(y=\log_9((8t+3)/3)\) is an isometry of binary integers. Each bit of y is the corresponding bit of t plus a function of strictly lower bits. In the binomial basis modulo two, \(\binom ti\) is the product of bits selected by i. Thus either change of coordinates sends index i to itself plus terms of index strictly below i. Since \(G_j\) starts at degree j, all moments below j vanish in either coordinate.

For the block of K indices \(H,\ldots,H+K-1\), the coefficients of \(G_j\) equal those in the block starting at K for depth \(K+r\), by (1). In \(\binom yH\) the leading term is \(\binom tH\). Every correction loses a high bit, so even after multiplication by an arbitrary function of the low bits its index is below H. Such corrections vanish in the sum. The remaining low bits of y are a fixed permutation of those of t. Inverting that permutation and the binary binomial transform gives identical low tables with all H bits present. For each proper submask of H all low moments vanish. Subset inversion makes every exact high-bit group repeat that same table. This proves the rule.

## Proof of (1)

The two children of a signed representation are \((a\pm2d,c,a\mp2d,b)\). Signs can be reset at each step since they only permute the two absolute children. Take ratios \(B=b/a,C=c/a,D=d/a\), choosing signs congruent to one modulo four for the ratios. The children, indexed by \(s=0,1\), have
\[
 w=1+2(1-2s)D,\qquad
 (B',C',D')=(-C/w,\ 2/w-1,\ -B/w).
\]
The square of the first coordinate is multiplied by \(w^2\). After one step write \(B=1+4x,\ C=5+8y,\ D=1+4z\). The initial state \(B=C=D=1\) is treated separately. In the new coordinates
\[
\begin{split}
 w&=3+8z-4s-16sz,\\
 wx'&=-2-2y-2z+s+4sz,\\
 wy'&=-2-6z+3s+12sz,\\
 wz'&=-1-x-2z+s+4sz.
\end{split}
\]
With \(g_s=\log_9(w^2)\), define
\[
 SF=u^{-1}\sum_s X^{g_s}F(x',y',z'),\qquad
 F_0=X^{\log_9((1+2B^2)/3)} .
\]
Let L be the same normalized sum for the very first step at the initial state. Then \(P_j=LS^{j-1}F_0\).

**Weighted coefficients.** Use all series in the basis
\[
 u^{i+2l+2h+[i\ge2]}\binom xi\binom yl\binom zh,\qquad i,l,h\ge0,
\]
with coefficients in \(\mathbf F_2[[u]]\). Denote this module by V. Only finitely many basis elements contribute at any fixed ordinary degree. Reduction modulo \(uV\) means reduction of the coefficients after their displayed weights have been removed.

Give bit b of \(x,y,z,s\) respective costs \(2^b,2^{b+1},2^{b+1},2^b\). The only bit of s is bit zero. The coefficient of \(v^i\) in \((1+v)^f\) has cost at most i if every nonconstant monomial of the binary integer function f has coefficient c with \(2^{\nu_2(c)}\) at least its cost. Indeed factor the series over the bit monomials. Selecting one costs at least that many powers of v. Repeated bits collapse by idempotence. Products of bounded-cost functions have at most the sum of their costs.

Each numerator above meets this bound by inspection. In \(1/w\), expand geometrically about 3. Every nonconstant factor from \(w-3\) has \(2^{\nu_2(c)}\) at least four times its bit cost. This surplus covers addition of costs in products with the numerator. Consequently \(\binom{x'}i,\binom{y'}l,\binom{z'}h\) cost at most \(i,l,h\) respectively. Moreover x appears only in \(z'\), so any resulting x index is at most h.

For the logarithms, \(g_0=1+2\log(1+8z/3)/\log 9\) and \(g_1=2\log(1+8z)/\log9\). Coefficients of \(z^a,\ a\ge1\), have valuations at least \(3a-2-\nu_2(a)\ge a\). Their differences gain at least one more from \(1-3^{-a}\). Consequently \(g_s=g_0+s(g_1-g_0)\) meets the same bit cost bound, since the cost of a product of a z bits is at most \(2^{a+\sum b}\) when their indices are b. Likewise the exponent in \(F_0\) uses \(\log(1+(16x+32x^2)/3)/\log9\). The coefficient of \(x^a\) has valuation at least a, by expanding the logarithm. This covers twice the x cost, so \(F_0\in V\) and its coefficient at the constant basis vector is one.

**One surviving direction.** Summing in s selects the terms containing s and removes that bit, saving one unit of cost. This pays for division by u. For an input basis index \((i,l,h)\) and output x index I, the surplus in S is at least
\[
 l+h+[i\ge2]-[I\ge2].
\]
Since \(I\le h\), S preserves V and all columns vanish modulo \(uV\) except those of \(1,ux\). These two columns agree. Indeed \(x'=s\bmod2\), so \(S(ux)=X^{g_1}\). Dividing \(S(1)\) by that expression gives \((X^{g_0-g_1}+1)/u\), equal to one plus terms of strictly positive surplus. Here \(g_0-g_1\) has constant 1, and the extra binary valuation on every nonconstant z term gives at least twice its bit cost, which exceeds that cost by at least two. Thus after division by u a positive surplus remains. The common column has constant coordinate one and no x dependence.

At the first step \(w=3,-1\) and \(x'=-1/3,0\). Therefore \(L(1)=1\), \(L(ux)=X\), and all other columns vanish modulo u. It follows that \(LS=L\bmod u\) on V and \(P_j(0)=1\). For \(F,G\in V\), let \(D_b(F,G)\) be the determinant of the two rows \(LS^b, LS^{b+1}\) applied to F and G. Then \(u\mid D_0\). Since the images under S are proportional modulo \(uV\), alternating bilinearity in \(D_{b+1}(F,G)=D_b(SF,SG)\) gains a factor u at each step. Take \(b=j-1,\ F=F_0,\ G=SF_0\) to prove (1).

## Checks and limit on localization

The replay keeps \(B,C,D\) modulo \(2L\) and a cyclic L-bit distribution of \(\log_9(a^2)\), where L is a power of two. These precisions determine every transition and the terminal shift modulo L. It compares all 24 depths through j = 23 with the viewer's own prime lines and verifies 66 lifts there. It checks a further 649 transfers on cyclic tables through depth 128. At depth 128 the calculation used 16,384 states with 256 bits per parity row before bookkeeping.

Even knowing **every** moment through M, including the vanishing ones, cannot by itself force a mark into fewer than \(2^{j-\operatorname{popcount}(M)}\) slots. To see this, consider arbitrary binary mark arrays consistent with those moments. Fix the bits outside M to a single word. For every submask A of H and every odd entry i of the short table, mark just the one address with selected bits \(A+i\) and this outside word. This reproduces every measured moment indexed by a submask of M. Any index at most M using a bit outside M must miss a bit of H, since M contains every low bit. Summing over the missing bit gives zero, as required since that index is below j. Different outside words yield disjoint arrays. A set guaranteed to contain a mark from every compatible array must meet all of them. An odd group attains this bound.

This argument concerns what follows from the measured parities alone. The synthetic arrays need not satisfy the original quadratic equations. Using further arithmetic information could change the bound.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldstep.py
~~~
