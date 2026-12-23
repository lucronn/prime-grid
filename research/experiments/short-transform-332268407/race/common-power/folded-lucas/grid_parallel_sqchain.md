# A gap sieve and one Lucas chain for the 3-power strip

The merged sieve proved **25,986 additional labels composite** among the [149,053 survivors through four million](grid_parallel_sqfold.md). It leaves **123,067 pairwise coprime candidates**. Four of seven tracked pixels gave composite targets. A rational offset found one of those factors beyond the ordinary progression cutoff of 80 million.

For a single label, two checkpoints on one tripling chain reduced the arithmetic count by about 37% against the binary Lucas ladder. It took 13.18 ms versus 21.35 ms for seven 1,835-bit labels. A joint chain also returned the exact product of the primes on 45 reduced batches, including 40 with shared factors. The explicit joint residue at full size exceeds 5.317 decimal TB. The prime status of every remaining position is open.

[Replay and survivor function](grid_parallel_sqchain.py) · [Native comparison](grid_parallel_sqchain.cpp)

## Four pixel checks

Write
\[
 T=2\cdot3^{25}=1694577218886,\quad a=109051904,\quad Y=3^a,\qquad
 n_j=TY^2-(Yj+1)^2 .
\]
Use the 1,301,759 even integers \(|j|\le J=1301758\). Each pixel below is the smaller prime \(T-(j+1)^2\) in the [viewer](<../../../../../../Explore Prime Grid.html>).

| Pixel | j | Verified prime divisor of the large target |
|---:|---:|---:|
| 16,345,877 | −1,301,754 | 55,826,717 |
| 94,450,157 | 1,301,722 | 20,567,923 |
| 297,512,861 | 1,301,644 | 119,645,237 |
| 453,706,661 | −1,301,586 | 57,713,639 |

The three other tracked pixels, 31,966,877, 110,070,797 and 510,975,917, passed the merged screen. The code tests primality of each reported factor with FLINT and substitutes into the original target modulo that factor.

## Use a gap to find a shared divisor

If two different positions j,k share a prime \(p>4000000\), their values \(1+Yj\) and \(1+Yk\) are opposite modulo p, since \(p>|j-k|\) and \(p\nmid Y\). With \(h=|j-k|/2\),
\[
                 h^2=T\bmod p,\qquad
                 j,k=-Y^{-1}\pm h\bmod p.
\]
Scan \(1\le h\le J\). Divide every \(T-h^2\) by all powers of primes through \(\lfloor\sqrt T\rfloor\), on the two square-root progressions when they exist. Any remaining value above four million is prime. Each such p gives two possible indices and either one can be used even if its partner fails the previous screen or lies outside the strip.

On the original survivors there were 177 pairs with common prime divisors, touching 354 distinct labels. Including single hits gave 6,003 incidences, eliminating 5,899 positions. Every remaining label is coprime to *all* other labels in the entire original strip. The previous screen handles small primes and the gap argument covers all larger shared primes.

## Additional roots from small fractions

Put \(B=4000000\). Try \(d=1,2,3,\ 1\le h\le B,\ \gcd(h,d)=1\). The positive quantities
\[
                      |d^2T-h^2|<B^2
\]
can be divided by all prime powers through B in three passes. Every remaining prime \(p>B\) gives both positions \(-Y^{-1}\pm h/d\bmod p\). This includes every usable prime through \(4B\). For a root r of T modulo such a p, order \(0,r,2r,3r\) around a circle of length p. Two cyclic neighbors differ by at most \(p/4\le B\), giving \(dr=\pm h\bmod p\). Cancel any common divisor in d,h. The code checks equality of the full set of factor-position pairs through \(4B\) by ordinary progressions.

| Additional screen on the original 149,053 | Distinct incidences | Remaining labels | Native CPU s |
|---|---:|---:|---:|
| Direct to 16 million | 12,920 | 136,630 | 0.217 |
| Small fractions | 22,101 | 128,465 | 1.535 |
| Direct to 80 million | 26,798 | 124,468 | 1.185 |
| Union | — | 123,067 | — |

Times are one low-priority thread including each native prime sieve and its root preparation. They exclude compiling, the common input mask, output sorting and Python rechecks. The direct sieve to 80 million was faster than the small fractions and removed more candidates. The fractions added 1,401 distinct eliminations beyond 80 million. The largest factor found was 133,180,719,599 at \(j=-307574\).

For \(p>20B\), a represented prime occurs just once. A duplication would imply \(p\mid hd'\pm h'd\), with magnitude at most \(6B\), leaving only equal reduced fractions. The 4,385,681 such primes therefore have local comparison factor
\[
 1.01139575136 < \prod_p (1-2/p)^{-1} < 1.01139575152 .
\]
The native pass bounds each log term between \(2/p\) and \(2/(p-2)\), rounding outward to multiples of \(2^{-62}\). Under independent uniform residues for the unscreened j, the expected survival fraction is the reciprocal. The observed comparison factor was \(124468/123067=1.01138\ldots\).

Call **grid_parallel_sqchain.extended_indices(include_wider=True)** to get the sorted surviving j. Pack the full boolean mask in ascending j order, low bit first. Its SHA-256 is df3586ed75b0ba0f80be775f3ea6c025200c09e846227d5542f5dd74b2b70aba.

## Replace the long binary trace with two checkpoints

Write \(D_k(z+z^{-1})=z^k+z^{-k}\). The [original Lucas proof](grid_parallel_sqfold.md#individual-proof-and-prediction-control) assigns each label a rational seed \(t_j=c_j/\ell_j\), using the first small auxiliary prime where the label is a nonzero noncube. At a prime it gives \(D_{(n_j+1)/3}(t_j)=-1\). The same proof excludes any proper divisor greater than one congruent to either sign of one modulo Y.

Starting at \(t=t_j\), repeat \(t\mapsto t(t^2-3)\) modulo the candidate and save
\[
       X=D_{Y/3}(t_j),\qquad H=D_{Y^2/3}(t_j)
\]
after \(a-1,2a-1\) steps respectively. For \(j\) or \(-j\) put
\[
 C=D_{T-j^2}(H),\qquad U=D_{2|j|}(X),\qquad
 F_j=C^2+CU+U^2-3 .
\]
The last factor equals
\[
     (D_{(n_j+1)/3}(t_j)+1)(D_{(n_{-j}+1)/3}(t_j)+1).
\]
Indeed \(D_{u+v}+D_{u-v}=D_u D_v\) and \(D_{u+v}D_{u-v}=D_u^2+D_v^2-4\). These are polynomial identities over the integers.

At any prime p dividing a label, for **any** seed t, the roots of \(Z^2-tZ+1\) have order dividing \(p-1\) or \(p+1\) by Frobenius. If any factor \(F_k\) vanishes at p, a power of a root with exponent divisible by \(Y/3\) has exact order three. This forces \(Y\mid p\pm1\), so p must equal its label. Thus even the extra sign in a single test or any extra positions in a batch cannot give a false hit. Conversely at a prime label its own seed and position guarantee a zero.

The two checkpoints cost \(2(2a-1)=436207614\) modular products. The two terminal binary ladders and the factor take under 140 more. The binary trace at the original exponent uses over 691 million products with the same one-square and one-cross-product loop. These counts describe the explicit ladders.

## Different witnesses in a single chain

For any selected labels form \(M=\prod_j n_j\) and combine
\[
   A=\sum_j c_j M/n_j,\qquad B'=\sum_j \ell_j M/n_j.
\]
A product tree combines two triples \((M,A,B')\) by multiplying the moduli and using the other modulus as each summand's weight. Starting with \(M'=M\), divide \(M'\) repeatedly by \(\gcd(M',B')\) until they are coprime. A prime label p appears in no other label by the proper divisor exclusion, and \(p\nmid\ell_j\). Consequently it survives, and \(t=A/B'\bmod M'\) equals its assigned seed there. At a composite, any seed works for the exclusion argument. The modulus one case gives an empty prime product immediately.

Compute one pair of checkpoints modulo \(M'\) and take
\[
   \gcd\left(M',\prod_{i=0}^{J/2} F_{2i}(t)\right)
      =\prod_{j\ {\rm selected},\ n_j\ {\rm prime}}n_j .
\]
Every selected prime occurs once. The recurrence is a version of the [binary sphere sweep](grid_sphere_sharedtrace.md) with even indices:
\[
 C_i=D_{T-4i^2}(H),\quad L_i=D_{T-4i^2+8}(H),\quad
 E_i=D_{8i+4}(H),\quad U_i=D_{4i}(X),
\]
\[
\begin{aligned}
 C_{i+1}&=E_i C_i-L_{i-1},\\
 L_{i+1}&=E_i L_i-D_8(H)L_{i-1}+C_{i-1},\\
 E_{i+1}&=D_8(H)E_i-E_{i-1},\\
 U_{i+1}&=D_4(X)U_i-U_{i-1}.
\end{aligned}
\]
Initialize at \(-1,0\) from the defining traces and use \(D_s D_t=D_{s+t}+D_{s-t}\). Five products advance the state. Two evaluate \((C+U)^2-CU-3\) and one accumulates it. Including checkpoint generation and initialization, 441,415,054 products suffice after seed preparation.

For the whole merged set the modulus has more than \(123067\cdot345686378\) bits by pairwise coprimality and the interval bounds on each label. Writing that entire residue just once per tripling at 320 GB/s would take more than 114.9 years. The count excludes reads, computation, trace initialization and gcd. This limits the explicit joint representation, while a different way of computing the final gcd remains open.

## Reduced verification

For \(T=2\cdot3^f,\ f=3,5,7,9,11\), take \(a=f+3,f+4,f+6\) and every allowed even j. Both individual tests agreed with FLINT on all 2,673 labels, including 196 primes. Reading every first, third or seventh position gave 45 correct joint products, 40 with noncoprime input labels. Every step of the terminal sweep was also checked against both signed traces modulo \(5^3 7^2 17\).

Median CPU milliseconds over three rotated orders on seven labels at \(T=486\), using preselected witnesses and including the seed merge for the joint calculation:

| Bits | Binary Lucas | Individual checkpoints | Joint checkpoints |
|---:|---:|---:|---:|
| 161 | 0.349 | 0.202 | 0.150 |
| 618 | 2.174 | 1.253 | 2.700 |
| 1,835 | 21.346 | 13.181 | 39.591 |

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqchain.py
~~~
