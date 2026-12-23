# A prime-pair grid sharing the same exponent

The [6,723,555-label calculation](grid_parallel_transfer.md) extends to **21,362,916 additional distinct labels** with exactly the same exponent. I checked all 1,088 labels on 64 smaller mixed grids. The shared calculation identified all 17 primes. On these inputs it used 1.357 CPU seconds versus 0.169 seconds for separate tests. Its full-size modulus would exceed **887 decimal TB** with the new labels included. [Replay](grid_parallel_pairs.py)

## Construction

Keep the earlier integers
\[
 m=160044210,\quad R=2^m,\quad P=\prod_{5\le p\le2000000}p,\qquad
 L=P L_0,\quad H=12L,\quad W=1+RH^2,\quad \Lambda=L L_0^2,
\]
where the product is over primes and \(L_0\) contains the largest power below \(2^{30}\) of every prime from 5 through 65,536. Set \(C=RWL^2\).

There are 6,536 primes from 17 through 65,536. Take all unordered pairs with repetitions,
\[
 17\le a\le b\le65536,\qquad j=ab,\quad w=Lj,\quad u=Hw,\quad
 N_j=1+Cj^2=1+Rw^2+R^2u^2.
\]
Unique factorization gives \(6536\cdot6537/2=21362916\) different j. They run from 289 to 4,293,001,441. Interval logarithms at those endpoints give **100,000,003 to 100,000,017 digits**. The old multipliers \(w/L=36d+12+1/d\) are integral only for \(d=1\), which gives 49. Thus the grids are disjoint. Every new label equals 1 modulo P, and \(N_j\equiv17\bmod24\).

For \(T=2^{m/2}L\) the defining polynomial is \(1+j^2T^2+144j^2T^4\). It has no real linear factor. A rational quadratic split would have the form
\((1+cT+eT^2)(1-cT+fT^2)\) with \(c(f-e)=0,\ ef=144j^2\). If \(e=f\), then \(c^2=\pm24j-j^2<0\). If \(c=0\), the discriminant \(j^2(j^2-576)\) would be a square, but
\[
                   (j-1)^2<j^2-576<j^2
\]
for every \(j\ge289\). This checks a potential algebraic obstruction. Individual values can still be composite.

## One power and one exact extraction

We have \(w\mid\Lambda\) even for a diagonal pair. Let \(D=W\Lambda^2\) and \(Y=3^{2^{m-2}D}\). For a prime label, \(3\) is a nonsquare and \(\Lambda/w\) is odd, so \(Y^2=-1\bmod N_j\). Conversely, if a prime \(q\mid N_j\) divides \(Y^2+1\), the order of \(3^D\) modulo q is R. Thus \(q=1\bmod R\).

A proper factor \(q=1\bmod R\) would force \(N_j=(1+RA)(1+RB)\). Since \(w^2<R\) and \(u^2+1<R\), we obtain \(AB\le u^2\) and \(A+B\le AB+1<R\). Comparing the two digits gives \(A+B=w^2\) and \(AB=u^2\). This would make
\[
 (A-B)^2=w^2(w^2-4H^2)=w^2 L^2(j^2-576),
\]
impossible by the square gap above. This proof also works with \(R\) replaced by \(2^s\), \(s=110730957\), scaling the two digits by \(2^{m-s}\) and \(2^{2(m-s)}\), respectively. A supplied order witness still needs a producer.

For any subset of either grid, with M the least common multiple of its labels, the prime labels are exactly the factors of
\[
                       \gcd(M,Y^2+1).
\]
Each such factor is itself a label and occurs once, because no composite member can have it as a proper divisor. The power can be taken modulo M. This includes groups with shared divisors between composite labels. The [real norm formulation](grid_parallel_realnorm.md) gives a second calculation of the same result.

## Size of the common modulus

For any prime p dividing distinct pair labels, p exceeds two million and does not divide C or the corresponding j values. Every pair of such j values agrees up to sign modulo p. Choose a sign for each to put them in the same residue class. The resulting distinct signed values span less than \(2^{33}\). Therefore the number of labels hit minus one is at most \(\lfloor 2^{33}/p\rfloor\). Two labels cannot share \(p^2\), since that would give agreement up to sign modulo \(p^2>2^{33}\). It follows that the product of the pair labels divided by their lcm divides \((2^{33})!\). Consequently
\[
 \log_2 M>21362916\cdot332192810-33\cdot2^{33}
   =7096323627992424
\]
when all the pairs are included.

For two distinct new labels, any gcd divides the difference of their multiplier squares. For an old and new one it divides \((6d+1)^4-j^2d^2\), a nonzero integer of magnitude below \(2^{120}\). Thus the [previous bound](grid_parallel_transfer.md#cost-of-the-shared-power) below \(2^{175}\) applies across both grids. Under the same 16 GB batching and 320 GB/s bandwidth assumptions, one full-width write per binary square through Y on all 28,086,471 labels costs over 38,453 device-years.

## Independent controls

For each \(0\le i<64\) take \(L_0=\operatorname{lcm}(5,7,17,19,23,29,31)\), \(L=35L_0(6i+1)\) and \(m=4\operatorname{bitlength}(L)+42+4(i\bmod4)\). Combine old labels \(d=1,5\) with all 15 pairs of 17, 19, 23, 29 and 31. Three groups had multiple primes and 52 groups had shared divisors. FLINT proved two old labels and 15 new labels prime. The common result, separate Euler powers and an independent two-coefficient norm descent all agreed. The timings compare the two power methods on one low-priority CPU thread, excluding the independent checks.

The [larger smooth set](grid_parallel_smoothcount.md) includes these pairs. Its size and the pair count cannot be added together. None of the large candidate counts gives a measured discovery probability.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pairs.py
~~~
