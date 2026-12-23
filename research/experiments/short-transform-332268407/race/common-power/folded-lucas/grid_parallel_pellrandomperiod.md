# Prime detection with a random period and one convolution

For the 193,870,051 [signed positions](grid_parallel_pellnormread.md), one multiplicative convolution at a random period can isolate every prime with probability at least \(1-7.49\cdot10^{-14}\). This statement allows an absolute error of \(1/16\) in each scaled score. It applies to any fixed set of prime positions, including the empty set. The probability concerns losing an existing prime. The calculation still needs a way to evaluate the convolution efficiently on a group with more than \(2^{332192854}\) entries at the stated setting.

The [replay](grid_parallel_pellrandomperiod.py) checks the probability bounds by rational arithmetic and tests the convolution at 96 smaller periods. Across all 1,056 label occurrences, every composite was excluded. At two or three extra period bits all 304 prime occurrences met the conservative acceptance margin.

## A deterministic pass condition

Write \(Q=2^{332192807}\), \(A=2^{28}\), \(X=AQ=2^M\), \(M=332192835\). Use \(N=|1+rQ|\) from the signed positions, so \(Q-1\le N<0.750001X\). Set
\[
 T=M+R,\qquad L=2^T,\qquad B=\lceil T/2\rceil-h,\qquad U=2^B,
 \qquad D=T-B .
\]
Choose one uniform integer \(u\) in \([U,2U)\) and take \(F=2^D u\). The same F serves all labels. Below \(14\le R\le48,\ 0\le h\le70\). As \(N\) is odd and \(u<N\), a nonunit modulo F is composite.

On the units modulo F take \(G(1)=G(-1)=0\). For the other classes put
\[
 G(a)=\sum_{z\in\mathbb Z,\ z=a\bmod F}\frac1{z^2}
     =\left(\frac{\pi}{F}\right)^2\csc^2(\pi a/F).
\]
The [partial fraction identity](https://dlmf.nist.gov/4.22.E4) gives the last equality. Compute
\[
 S(N)=\frac{N^2}2(G*G)(N)
     =\frac{N^2}2\sum_{a\bmod F,\ (a,F)=1}G(a)G(N a^{-1}).
\]
An estimate within \(1/16\) that is **strictly below \(15/16\)** certifies primality. Indeed the positive terms include all integer pairs with \(xy=N\) and \(|x|,|y|>1\), since every proper divisor is below \(F-1\). Each sign choice gives \(\tau(N)-2\) ordered pairs, counting both factors positive or both negative. The prefactor makes their total exactly \(\tau(N)-2\), at least one for a composite. A successful position also has the independent [Proth or Lucas proof](grid_parallel_pellnormread.md#positions-and-independent-proofs).

At a prime N no exact product contributes. Write \(n_k=|N+kF|\). Counting all pairs at each other product, including the omitted residue classes in the upper bound, gives
\[
 S(N)\le\sum_{k\ne0}\frac{N^2\tau(n_k)}{n_k^2}.
\]
A true score below \(7/8\) guarantees acceptance throughout the numerical tolerance.

## Averaging the unwanted products

Since \(F=Lu/U\), one has \(n_k\ge |k|F(1-2^{-R})\) and \(n_k\le 3|k|L\). Retain the weight \(w(u)=(U/u)^2\) when averaging. Put \(y=\sqrt{3|k|L}\). The divisor pairing bound gives
\[
 \tau(n_k)\le 2\sum_{d\le y,\ d\ {\rm odd}}[d\mid n_k].
\]
For fixed d, \(g=\gcd(d,k)\) must divide N. Thus \(g=1\), or \(g=N\) when \(N\mid k\). If solvable, the congruence selects a single progression modulo \(d/g\). Its weighted sum over u is at most
\[
 1+\frac gd\int_U^{2U}(U/t)^2\,dt=1+\frac{Ug}{2d}
\]
by bounding the first term by one and using monotonicity for the rest. For each possible g sum over odd \(d/g\), using \(\sum_{j\le y,\ j\ {\rm odd}}1/j\le1+\tfrac12\ln y\). The additive one in the progression bound is charged once per odd d. Therefore
\[
 \mathbb E[w(u)\tau(n_k)]
 \le (1+[N\mid k])\left(1+\frac14\ln(3|k|L)\right)+\frac{y+1}{U}.
\]

Summing over nonzero k with weight \(1/k^2\) gives the following convenient upper bound
\[
 J=\frac{329}{100}\left(1+\frac{0.694T+2}{4}\right)+1+12\cdot2^h.
\]
Indeed \(2\zeta(2)<3.29\), \(\ln(3L)<0.694T+2\), and \(2\zeta(3/2)\sqrt{3L}/U\le 12\cdot 2^h\). The term involving \(\ln |k|\) costs less than \(0.51\) by summing at 2 and integrating from 2 to infinity, using \(\ln2<0.694\). The extra harmonic sum for \(N\mid k\) is at most \(N^{-2}\) times
\(3.29(1+\ln(3LN)/4)+0.51\), below \(2^{-100}\). The remaining \(3.29/U\) is also below \(2^{-100}\). These three errors fit inside the added one.

Markov's inequality now bounds the probability of losing a particular prime by
\[
 \frac{8J}{7(2^R-1)^2}\left(\frac N X\right)^2.
\]
For a nonempty grid the bound for a single fixed prime suffices to guarantee that some prime survives with the complementary probability. To cover every prime simultaneously, sum over all positions. The four progressions of magnitudes give
\[
 \sum r^2=1972588862597132390616970,\qquad
 \sum (N/X)^2\le A^{-2}\sum r^2+193870051\cdot3/X<27375170.
\]
No independence across positions is needed.

| Extra bits R | Random bits B | Fixed prime loss below | Probability of losing any prime below |
|---:|---:|---:|---:|
| 14 | 166,096,425 | 0.455 | Trivial bound |
| 16 | 166,096,426 | 0.02839 | Trivial bound |
| 27 | 166,096,431 | \(6.767\cdot10^{-9}\) | 0.32932 |
| 29 | 166,096,432 | \(4.230\cdot10^{-10}\) | 0.02059 |
| 30 | 166,096,433 | \(1.058\cdot10^{-10}\) | 0.005146 |
| 48 | 166,096,442 | \(1.539\cdot10^{-21}\) | \(7.49\cdot10^{-14}\) |
| 48 | 166,096,415 | \(1.461\cdot10^{-20}\) | \(7.11\cdot10^{-13}\) |

The last row takes \(h=27\). The others take \(h=0\).

## Checks and computational cost

The replay exhausts every u for \(A=16\) and \(Q=2^m\) on the signed grid. At \(m=5\) it uses \(B=3\), at \(m=7\) it uses \(B=4\). These controls use smaller R than the production estimates. FLINT classifies the labels directly. Arb encloses the scores at 128-bit precision and verifies absolute radii below \(2^{-70}\). The entries in the last two columns count prime occurrences with score at least \(7/8\), and periods with any such occurrence. A prime outside this margin can still pass for some numerical errors.

| m | R | Draws | Prime occurrences | Outside margin | Affected draws |
|---:|---:|---:|---:|---:|---:|
| 5 | 0 | 8 | 56 | 25 | 7 |
| 5 | 1 | 8 | 56 | 7 | 5 |
| 5 | 2 | 8 | 56 | 0 | 0 |
| 5 | 3 | 8 | 56 | 0 | 0 |
| 7 | 0 | 16 | 96 | 34 | 16 |
| 7 | 1 | 16 | 96 | 8 | 6 |
| 7 | 2 | 16 | 96 | 0 | 0 |
| 7 | 3 | 16 | 96 | 0 | 0 |

The 448 composite occurrences included 88 nonunits. At \(F=512\) a separate exact rational sum over both signed representatives with \(|z|<F\) for each class enclosed each unit score after allowing \(6(N/F)^2\) for the tail. To see the allowance, the omitted terms at each class sum to at most \(2\zeta(2)/F^2<4/F^2\), and the full kernel has total mass at most \(2\zeta(2)-2<1.3\). Bounding each of the two convolution error terms separately gives less than \(5.2(N/F)^2\). One low-priority CPU run used 0.36 seconds for the controls.

For an unscaled convolution entry, absolute error below \(1/(8X^2)\) suffices. The group has \(\varphi(F)\ge F/(1+\log_2 F)\) elements, since its j-th distinct prime divisor is at least \(j+1\) and \(F/\varphi(F)\le\prod_{j=1}^{\omega(F)}(1+1/j)=1+\omega(F)\). Here \(F\ge2^T\) and \(T+2<2^{29}\), so a literal transform has more than \(2^{T-29}\) entries. The short formula for each input and the narrow choice of periods leave that computational obstacle intact.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellrandomperiod.py
~~~
