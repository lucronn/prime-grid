# Reusing one known representation for 4,096 candidates

One random pair supplies a row of 4,096 new norms by addition. The
generation and screening stage on 16,384 small candidates took 1.48 ms
against 94.88 ms for separate [known-pair draws](grid_order_new_theta36_knownpair.md).
The measured **64×** applies only to that stage on the reduced inputs.
The full-size analysis still needs a budget of **5,450,000 individual
primality decisions** for a 50% guarantee. Independent screened coprime
draws require 5,386,595 decisions for the same probability.

The [replay](grid_order_new_theta36_liftpair.py) checks the following
bounds including sampling variation. The independent rows share one
fresh q. The decision budget counts one exact prime decision per
survivor until success or the cap. The last column charges a failure if
the total number of survivors exceeds the cap, even if the first one
is prime.

| Width | Random base pairs | Raw candidates | Expected survivors | Decision cap | Success above |
|---:|---:|---:|---:|---:|---:|
| 1,024 | 25,215 | 25,820,160 | 5,407,697.07 | 5,420,000 | 50.0930% |
| 4,096 | 6,324 | 25,903,104 | 5,425,068.61 | 5,450,000 | 50.0754% |
| 65,536 | 422 | 27,656,192 | 5,792,230.12 | 6,100,000 | 50.1041% |

## Generating the rows

Use \(X=2^{332192810}, W=9699690\), the usual product q of 216,697
certified 512-bit primes, \(S=4Wq,\ r=1+2Wq,\ K=\lceil X/S\rceil\).
Put \(A=r+KS,\ B=A+KS\). Draw one uniform positive pair in
\(A\le x^2+12y^2<B\) with norm r modulo S, using the
[CRT sampler](grid_order_new_theta36_knownpair.md#uniform-sampler)
before screening or testing coprimality. For \(0\le i<L\) take
\[
 n_i=(x+iS)^2+12y^2,\qquad n_{i+1}-n_i=2xS+(2i+1)S^2 .
\]
The second difference is constant. Every candidate lies in \((X,3X)\)
since \(B\le2X+3S,\ L\le65536\) and
\(R=\sqrt X/S>2^{55147515}\). All have the original congruence and
admit the same [order certificate](grid_radial_order_tree.md#certificate).

For each \(19<p\le Y=2^{24}\), precompute \(S^{-1}\bmod p\) and
any root \(u^2=-12\bmod p\) when it exists. Strike the index classes
\((\pm uy-x)S^{-1}\bmod p\) at split primes \(p=1\bmod3\).
At inert primes only \(p\mid y\) gives a strike, at \(-xS^{-1}\).
The strike lists for a whole row use the two starting coordinates.
One may form only surviving norms from the three initial coefficients.

## One position and two positions

Fix a good q in the [affine estimates](grid_affine_depth.md#prime-count-on-one-attempt).
Each prime in the initial progression has one positive pair. At index i
its preimage is \((x-iS,y)\). It is present unless \(x\le LS\) or
the prime is within \(4LS\sqrt X\) of the lower boundary A. These
exceptions remove at most \(1000L/R\) of all initial pairs. Indeed,
in each valid residue class modulo S, scaled by S, the first strip has
at most \((L+1)(2R+1)\) points. The thin annulus has area at most
\(4\pi LR/(4\sqrt{12})\) plus the two ellipse discrepancies bounded
below. Each class has over \(R^2/5\) initial points. Thus the
[unscreened marginal](grid_order_new_theta36_knownpair.md#counting-and-error-bounds)
gives a lower prime probability at every position
\(a>2.69503580\cdot10^{-8}\), including this loss.

Let \(\chi=(-3/\cdot)\) and \(w_p=(1-1/p)(1-\chi(p)/p)\).
At a prime \(p\nmid S\), a uniform residue pair avoids zero norm
with probability \(w_p\). For a gap \(h=j-i>0\), both labels avoid
zero with probability \(w_p\) if \(p\mid h\), and otherwise with
probability
\[
 v_p=\begin{cases}(1-2/p)^2 & p=1\bmod3,\\
                    1-2/p^2 & p=2\bmod3 .\end{cases}
\]
At split primes the two linear coordinates \(x\pm uy\) independently
avoid two values. At inert primes two different points are forbidden.
In particular \(v_p<w_p^2\).

### A finite upper bound on two simultaneous primes

Apply the [Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
at \(D=2^{55000000}\) using only primes \(p\nmid Sh\), with bad density
\(1-v_p\). The density bound for a pair of primes is
\[
 G(D)^{-1}+\text{error},\qquad
 G(D)=\sum_{\substack{d\le D,\ d\ {\rm squarefree}\\(d,Sh)=1}}
             \prod_{p\mid d}(v_p^{-1}-1).
\]

For the main term write \(b(m)=\sum_{s\mid m}\chi(s)\ge0\).
The local sum \(\sum_{e\ge0} b(p^e)/p^e=w_p^{-1}\).
Consequently the unrestricted double sum
\[
 J(D)=\sum_{mn\le D} b(m)b(n)/(mn)
 \ \le\ G(D)\prod_{p\mid Sh}w_p^{-2}.
\]
Indeed group by the squarefree support away from Sh, drop the size
restriction inside each group and use \(w_p^{-2}-1\le v_p^{-1}-1\).
For \(t\ge3000\),
\[
 \sum_{m\le t} b(m)/m
 =\sum_{s\le t}\chi(s)H_{\lfloor t/s\rfloor}/s
 \ge c\log(t/3000),\qquad
 c=\sum_{k=0}^{999}\left(\frac1{3k+1}-\frac1{3k+2}\right)>0.604 .
\]
Pair each positive term with the following negative one, retaining
only the first thousand pairs and using \(H_{\lfloor z\rfloor}\ge\log z\).
Apply the bound first to n, then integrate the m partial sum against
\(dt/t\) from 3000 to \(D/3000\). This gives
\(J(D)\ge c^2\log^2(D/3000^2)/2\).

To check the error, fix the initial class modulo S, and use coordinates
scaled by S in the norm metric \((x,\sqrt{12}y)\). For each squarefree
lcm d from two weights, expand its bad events into at most \(8^{\omega(d)}\)
signed lattice cosets. Each split prime contributes four lines less
their four intersection points and each inert prime contributes two
points. Every nonzero difference in one coset has integer norm divisible
by d in these scaled coordinates. Its length is at least \(\sqrt d\).

Orient a lattice along a shortest vector of length \(\lambda\). Its
parallel rows have spacing at least \(\sqrt3\lambda/2\), by translating a
neighboring row vector to have horizontal projection at most \(\lambda/2\).
In either quarter ellipse of radius at most \(2R\), replace each row
count by its length divided by \(\lambda\), losing at most one per row.
Integrating the vertical interval counts over the horizontal coordinate
then replaces the length sum by area divided by row spacing, costing
at most \(4R/\lambda\) after normalization. Subtracting the two quarter
ellipses costs at most \(24R/\sqrt d\), since \(d\le D^2<R^2\).
The reference density times the initial lattice count differs by
at most the same order, since each coset has index at least d.
Using \(R^2/5\) initial points, weights at most one in absolute value
and \(3^{\omega(d)}\) choices of the two support sets, the total
probability error is at most
\[
 \frac{1000}R\sum_{d\le D^2}\frac{\mu^2(d)24^{\omega(d)}}{\sqrt d}
 \ \le\ \frac{1000D}R(1+2\log D)^{24}<2^{-140000}.
\]
The last inequality uses the 24-fold divisor sum in place of the
squarefree weight. It holds uniformly over every initial CRT class.

With \(\prod_{p\mid q}w_p>1-2^{-492}\), the resulting two-prime
probability is bounded by
\[
 U_h=\frac{2(1+2^{-100})}
 {[(1-2^{-492})\,c\,\log(D/3000^2)\prod_{p\le19}w_p]^2}
 \prod_{\substack{p\mid h\\p>19}}w_p^{-2}.
\]
Thus a row contains a prime with probability at least
\(b=La-\sum_{h=1}^{L-1}(L-h)U_h\) by the first two inclusion-exclusion terms.

## Capping actual prime decisions

Set \(s=\prod_{19<p\le Y}w_p=0.2094370084\ldots\). Complete residue
counts for the screen and any two positions apply with relative error
below \(2^{-100}\). The screen modulus is under \(2^{24678239}\), so
the usual [ellipse count](grid_order_new_theta36_knownpair.md#counting-and-error-bounds)
has ample margin. Denote the survivor count in one row by Z. Up to
this rounding allowance \(E[Z]=Ls\), and
\[
 E[Z^2]\le Ls+2s^2\sum_{h=1}^{L-1}(L-h)
 \left(\prod_{19<p\le L}v_p/w_p^2\right)
 \prod_{\substack{p\mid h\\p>19}}w_p/v_p .
\]
The omitted primes above L all have \(v_p/w_p^2<1\).
For \(L=4096\) this gives \(\operatorname{Var}(Z)<696.17\).
Across J independent rows, at a cap C and excess \(t=C-JE[Z]>0\),
Bernstein's inequality gives a tail at most
\(\exp(-t^2/(2J\operatorname{Var}(Z)+2Lt/3))\). At 6,324 rows it
is below 0.000309. The success lower bound subtracts this and the
exceptional q and order-witness allowance from \(1-(1-b)^J\).
The calculation assumes no independence within a row.

## Reduced experiment

With \(X=2^{176}, W=6,\ q=1009\cdot1013\cdot1019\cdot1021\cdot1031\cdot1033\)
and screening through 997, all 131,072 norms over 32 rows agreed with
their coordinate formulas and the row sieve agreed with direct gcd
at every position. FLINT tested all 34,735 survivors and found 3,516
primes. A separate local replay enumerated both norm conditions at
small primes for four gaps. The timing comparison used three alternating
single-thread trials and excluded precomputation and primality testing.
The baseline uses separate CRT draws and a direct gcd per candidate.
The timings do not estimate a prize-size runtime.

## Timing through the final proof

The repeat trial measured 94.669 ms for individual draws and 1.509 ms for
the shifted rows through screening, a factor of 62.74. I also timed
generation, the same 997 screen, FLINT probable-prime checks and an
[order and discriminant certificate](grid_circle_certified.py) for
every passing label. Three trials each processed 16,384 candidates per
method, rotating the order. The ordinary progression used four independent
starts in the same interval with 4,096 terms of step S at each start.
The inputs differ by generator. Separate FLINT primality checks on
every survivor reproduced each list of proofs outside the timed section.

| Method | Survivors, three trials | Proofs, three trials | Median CPU ms per 16,384 |
|---|---:|---:|---:|
| Independent pairs | 13,311 | 1,336 | 149.038 |
| Shifted pairs | 13,032 | 1,312 | 50.858 |
| Ordinary progression | 11,938 | 1,253 | 50.563 |

The shifted rows were 2.93× faster than independent pairs and within
1% of the ordinary progression on this run. At full size a budget of
5,450,000 decisions in 365 days allows 5.79 seconds per decision even
before setup. The reduced timings provide no full-size rate.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_liftpair.py
~~~
