# Repeated spacing on the balanced exponent grid

The [balanced grid](grid_parallel_sqprimitive.md) started this experiment with 8,930,928 unresolved candidates. The new screens proved **1,784,698 more composite** and left **7,146,230**. This saves 19.98% of the individual primality decisions needed for an exhaustive scan of that set. Conditional on the set containing at least one prime, its prime fraction rises by exactly \(8{,}930{,}928/7{,}146{,}230=1.249740\) times, rounded. The prime count remains unknown.

One small prime, 1,422,061, caught 11,065 of the initial survivors by itself. After removing all short periods, **no single remaining prime divisor can occur at more than 6,397 surviving positions**, even for divisors of unrestricted size. Different primes can still remove many candidates collectively.

[Replay](grid_parallel_sqlines.py) · [C++ sieve](grid_parallel_sqlines.cpp) · [Period search and maximum](grid_parallel_sqperiod.py) · [Signed sources](grid_parallel_sqsplits.md)

## Measured results

Let \(H=83{,}048{,}203,\ R=52{,}397{,}582,\ 1\le r\le R\), and
\[
 \beta=(\log_2 3-1)/2,\quad k=\lfloor\beta r\rfloor,\quad v=H-r-2k,
 \quad U=3^r2^v,\quad N_r=1+36U^4.
\]
The labels have 100,000,003 to 100,000,005 decimal digits. The previous mask removed all \(\gcd(2r+1,2v+1)>1\) and all labels with a trial factor through one million. Every possible prime divisor p is \(1\bmod12\) by the explicit [twelfth root of unity](grid_parallel_sqgenerate.md). The [installed grid](<../../../../../../Explore Prime Grid.html>) supplied the next 473,571 such primes. An independent ascending sieve matched the viewer on every position.

| Through | Primes added | New composites | Remaining | CPU seconds |
|---:|---:|---:|---:|---:|
| 1,000,000 | — | — | 8,930,928 | — |
| 2,000,000 | 17,616 | 424,249 | 8,506,679 | 0.448 |
| 4,000,000 | 33,453 | 388,501 | 8,118,178 | 0.723 |
| 8,000,000 | 64,167 | 349,383 | 7,768,795 | 1.239 |
| 16,000,000 | 122,752 | 318,387 | 7,450,408 | 2.236 |
| 32,000,000 | 235,583 | 299,844 | 7,150,564 | 4.187 |
| Additional signed sources | | 1,403 | 7,149,161 | |
| Additional short periods | | 2,931 | 7,146,230 | |

The timed native passes include reading the trial primes, constructing the lines, matching positions, and independently checking each new hit in the original formula. They exclude compilation, producing the initial mask, loading the viewer, writing masks and the two additional screens. The 8.83 CPU seconds through 32 million are from one low-priority thread. There were 15,972,338 divisor incidences before removing overlaps and previously excluded candidates.

### Direct timing comparison

The interval \(1{,}000{,}000<p\le2{,}000{,}000\) used the same 17,616 primes in both methods. In a temporary copy of the [earlier C++ source](grid_parallel_sqprimitive.cpp), increase cutoff and bound to 2,000,000, skip primes through 1,000,000 in trial_screen, and OR its mask with the initial mask. The new sieve reads the initial mask directly. Both builds used Clang with C++17 and -O3. Three runs per method, in the order old, new, new, old, old, new, produced the same [two-million mask](grid_parallel_sqbalance.md) six times.

| Method | CPU seconds | Median |
|---|---|---:|
| Previous strips | 1.6083, 1.5136, 1.5141 | 1.5141 |
| Character lines | 0.4575, 0.4459, 0.4543 | 0.4543 |

The **3.33×** ratio applies to this trial interval. A separate run with signed-overflow checks reproduced the final mask. An independent native loop checked all 52,397,582 rounded floors, both coordinate ranges, and the 3,268 maximum below. The expensive final power \(5^{(N_r-1)/12}\bmod N_r\) has yet to be evaluated for a surviving prize-size label. This family has no measured end-to-end time for discovery.

## How one line covers many positions

For one prime p, the exact divisibility condition is
\[
 A^r B^k=T,\qquad A=81/16,\quad B=2^{-8},\quad
 T=-2^{-4H}/36 \pmod p.
\]
Change coordinates by the unimodular map
\[
 \xi=1330k-389r,\qquad \eta=15601k-4563r,\qquad
 r=15601\xi-1330\eta,\quad k=4563\xi-389\eta.
\]
Using \(0\le\beta r-k<1\), interval arithmetic bounds
\(-1329\le\xi\le3299\) and \(-16288\le\eta\le-1\).
The condition becomes \(a^\xi b^\eta=T\) with
\(a=A^{15601}B^{4563}\) and \(b=A^{-1330}B^{-389}\).

Initially \(a,b,T\) all have order dividing \(m=(p-1)/4\). For T this follows from
\((6/p)=(2/p)=(-1)^m\) since \(p=1\bmod12\). Maintain an affine parameterization of the grid with condition \(a^x b^y=t\) and common order bound m. For every prime \(q\le193\) dividing the current m, raise all three elements to \(m/q\). If both coefficients become one, either the target also becomes one or the prime has no hits. Otherwise swap the coordinates if needed so the first coefficient has order q. Enumerating q residues gives the unique line \(x=c+sy\bmod q\). Substitute \(x=c+sy+qz\) in the parameterization and the original equality. The new coefficients and target have order dividing \(m/q\). Repeat, including prime powers.

Shorten the two resulting lattice vectors by integer Gauss reduction, carrying the same changes through the equality. The weighted squared length \(12x^2+y^2\) accounts for the aspect ratio of the rectangle. Project its four corners to bound the two new parameters. Store powers along the shorter axis and match the other axis against them. The hash buckets keep every repeated power and compare the original modular values. Finally check \(1\le r\le R\) and the exact floor k. This used 1,531,825,980 axis entries across 473,571 trial primes. Every newly excluded label passed an additional direct divisibility check.

## Finding exceptional periods without a size limit on p

Let \(D=\operatorname{lcm}(\operatorname{ord}_p A,\operatorname{ord}_p B)\). If p divides even one label, \(T^D=1\). For every \(D\le16{,}384\) there is a multiple h of D with \(8192<h\le16384\). For example, double D until h enters this interval.

Since \(B^h=1\), \(4^{4h}=1\bmod p\). Since \(T^h=1\) and \(H\) is odd,
\[
 9^h=(-1)^h 4^{-(2H+1)h}=(-4)^h\bmod p.
\]
Consequently every such p divides at least one of just 8,192 integers
\[
 G_h=\gcd(4^{4h}-1,\ 9^h-(-4)^h).
\]
The largest had 465 bits. The replay factors each gcd above one million, verifies the product and checks primality of each factor. This identified 92 possible primes above one million. For the 84 through 32 million, a second search along the original strips reproduced 435,497 incidences, each already marked by the dense screen. The other eight appear below. The gcd condition is necessary and may give zero grid hits.

| Prime above 32 million | Incidences on all labels | New exclusions after signed sources |
|---:|---:|---:|
| 32,295,661 | 4,109 | 0 |
| 32,397,061 | 8,406 | 0 |
| 38,368,801 | 9,569 | 843 |
| 40,627,777 | 0 | 0 |
| 49,398,961 | 11,351 | 1,244 |
| 60,829,441 | 3,302 | 379 |
| 110,354,689 | 6,413 | 0 |
| 168,381,121 | 3,205 | 465 |

Both additional screens check every reported incidence in the defining formula. Prior exclusions are counted once. Of 21,953 additional composites from signed sources after the one-million screen, 1,403 were still present after the 32-million screen.

## A limit on any single repeated factor

The homomorphism \((r,k)\mapsto A^rB^k\bmod p\) has image of order D because the multiplicative field group is cyclic. Every hit belongs to one coset of its kernel, a lattice of index D. A prime hitting the final mask must have \(D\ge16{,}385\).

If n hits are noncollinear, triangulate their convex hull using all n points. It has at least \(n-2\) triangles and every nondegenerate triangle has area at least \(D/2\) by the lattice determinant. The entire strip \(1\le r\le R,\ 0\le\beta r-k<1\) has area \(R-1\). Thus
\[
 n\le\left\lfloor\frac{2(R-1)}{16385}\right\rfloor+2=6397 .
\]

For more than 6,397 collinear points take a primitive integer step \((s,t)\) along the line with \(s>0\). Their extent requires
\[
 s\le (R-1)/6397,\qquad |\beta s-t|<1/6397.
\]
Checking all 8,190 possible s using the certified interval of width \(2^{-64}\) for \(\beta\) leaves only \((1330,389)\) and \((2660,778)\), the same direction. Every such line has constant \(\xi\). Counting the survivors through 32 million on all 4,629 lines gives a maximum of **3,268 at \(\xi=407\)**. A second check using only trial primes through 20,000 already bounded these lines by 6,216. This covers the collinear case.

A single prime can therefore remove at most 0.08952% of the present set. This bound is specific to individual factors. It allows collective arithmetic identities, sieving by many primes together and new ways to evaluate the final power.

## Reproduction

The replay constructs the masks in a temporary directory. In Python call replay with a working directory Path and TRIAL to obtain the combined array. For \(r=1,\ldots,R\) access row \((r-1)\bmod15601\) and column \(\lfloor(r-1)/15601\rfloor\). A zero byte is an open candidate. The original bits indicate an exponent split and trial factor, respectively. Bit 2 marks a fresh exclusion from the two additional screens. Ignore padding after the final position.

| Screen | SHA-256 in row-major byte order |
|---|---|
| Through 32 million | cd31b40aace31b01a7904cb9fd52961c71ae70ba65cf1431ee77a0b69e3c8d86 |
| Combined | c56330f1024ceea6021068ec54cbbefc653ff5b4bc3dd6dda74d3c45d4216a28 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqlines.py
~~~
