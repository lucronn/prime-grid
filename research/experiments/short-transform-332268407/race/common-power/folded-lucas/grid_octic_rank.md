# An exact root count and a limit on fixed matrix ranks

For every [octic grid input](grid_octic.md) \(N=F(t)\), counting the roots of the **same octic** modulo \(N\), dividing by eight and taking parity gives an exact prime flag. At the visible prime \(F(4)=1,062,913\), direct enumeration gave the eight roots
\[
 4,\ 31483,\ 70861,\ 142710,\ 145812,\ 362537,\ 513601,\ 1010665 .
\]
The [replay](grid_octic_rank.py) also tests the count on small labels with known prime-power components.

The missing step is a cheap way to count global roots. The natural algebra of degree eight has the same rank for primes and composites in the grid. A broader class of fixed polynomial-matrix rank tests leaves **at least 3,809,652 of the 8,803,028 survivors** with the same rank profile as every prime under the explicit size bound below. This rules out narrowing that profile to a small candidate list using these ranks alone.

## Why the count is an exact flag

Put \(R=41524074,\ B=2^R,\ t=Bv\), where \(v=134217731+14j\) for \(0\le j<28758602\). Define
\[
 F(T)=28T^8-64T^7+88T^6-96T^5+58T^4-8T^3+1,
 \quad Q=8B^3,\quad N=F(t).
\]
We have \(N\equiv1\bmod Q\) by direct expansion. Also \(t\equiv4\bmod7\), so \(N\equiv5\bmod7\). Since \(v<2^{29}\), the bound \(N<32t^8\) gives \(4N<2^{8R+239}<Q^3\).

These three facts exclude perfect powers. The residue five excludes squares. If \(N=z^d\) with odd \(d\ge3\) and \(z>1\), the factor \(1+z+\cdots+z^{d-1}\) is odd, so \(Q\mid z-1\). Then \(z^d>Q^3\).

Every prime divisor \(p\) exceeds seven and satisfies \(p\equiv1,7\bmod48\). The [splitting calculation](grid_octic.md#the-only-possible-divisor-classes) gives exactly eight distinct simple roots of \(F\bmod p\). Each root lifts uniquely to each \(p^a\). The Chinese remainder theorem therefore gives
\[
 C(N)=\#\{x\bmod N:F(x)=0\bmod N\}=8^{\omega(N)},
 \qquad
 [N\text{ prime}]=\frac{C(N)}8\bmod2 ,
\]
where \(\omega(N)\) counts distinct prime divisors. The integer division precedes parity. Without the exclusion of powers this flag would detect all prime powers.

Write \(A=\mathbf Z/N\mathbf Z\). At each prime-power component order its eight roots in any way. Combining the first roots by CRT, then the second roots and so on, gives eight global roots whose pairwise differences are units. As 28 is invertible, evaluation at those eight roots identifies \(A[X]/(F)\) with \(A^8\) by the Vandermonde determinant. All other global roots arise from choosing among the eight coordinates separately at each local component. Equivalently, the choices partition the identity of \(A\) into eight orthogonal idempotents, with zero parts allowed. The rank-eight decomposition by itself gives no count of these partitions.

## Fixed polynomial matrices

Consider a family of **fixed** matrices \(M(T)\) over \(\mathbf Z[T]\). At each label consider the set of ranks of \(M(t)\) over the fields \(\mathbf F_p\) for \(p\mid N\), ignoring multiplicities and the names of the primes. A rank profile collects these sets for all matrices. Listing local ranks with prime names or multiplicity would already supply information about the unknown components.

The octic is irreducible over \(\mathbf Q\), checked in the replay. Let \(r\) be the rank of \(M(T)\) in \(K=\mathbf Q[T]/(F)\). Every minor of size \(r+1\) vanishes in \(K\), hence is divisible by \(F\) over \(\mathbf Z[T]\) by primitivity and Gauss's lemma. This proves the upper bound \(r\) at every \(p\mid N\). For \(r=0\) the rank is always zero. Otherwise choose an \(r\)-minor \(\Delta(T)\) nonzero in \(K\) and form the fixed integer
\[
 C_M=\operatorname{Res}(F,\Delta)\ne0 .
\]
If the local rank drops at a prime \(p\mid F(t)\), then \(t\bmod p\) is a common root of \(F\) and \(\Delta\). Hence \(p\mid C_M\). This is only a necessary condition for a drop. When \(\gcd(C_M,N)=1\), the selected minor is a unit modulo \(N\), and ordinary pivot-block elimination also gives an identity block of size \(r\) and a zero complement over \(A\).

For matrices of entry degree at most \(d\), suppose every entry has coefficient absolute sum at most \(H\). For a complex root \(\alpha\) of \(F\) each entry there has magnitude at most \(H\max(1,|\alpha|)^d\). Applying Hadamard's determinant bound in the product formula for the resultant gives
\[
 |C_M|\le M(F)^{dr}(\sqrt r\,H)^{8r},
 \qquad M(F)=28\prod_{F(\alpha)=0}\max(1,|\alpha|).
\]
Here \(M(F)\le\|F\|_2=\sqrt{25269}<160\) by the geometric-mean bound on the unit circle and Parseval's identity. Thus even a matrix of rank 10,000 with entry degree at most eight and absolute coefficient sums at most 256 has
\[
 |C_M|\le (160\cdot25600)^{80000}<2^{1760000}.
\]
The upper-bound integer has 1,757,263 bits.

## A finite ceiling after sieving

Allow any fixed collection with \(\log_2|\prod_M C_M|\le1760000\). Every full-size prime has over 332 million bits, so all such primes have the generic profile, the singleton set \(\{r\}\) for each matrix. Each surviving composite with a different profile must contain a prime dividing the product. Only primes above \(1,048,575\) remain, so the product permits at most 88,000 distinct eligible exceptional primes, using 20 bits per prime as a lower bound on their logarithms.

Set \(L=28758602\). A prime above the sieve cutoff meets at most \(8\lceil L/p\rceil\) positions because the stride \(14B\) is a unit and the octic has eight eligible residue classes. This bound decreases weakly with \(p\), so the largest possible sum over 88,000 primes uses the first 88,000 primes above the cutoff in the two allowed classes. A segmented prime census gives the following ceilings before accounting for overlap or already eliminated inputs.

| Eligible primes above 1,048,575 | Count | Sum of ceilings | Survivors outside the union, at least |
|---|---:|---:|---:|
| Through 11,974,663 | 88,000 | 4,993,376 | 3,809,652 |
| All below \(L\) | 212,925 | 7,138,080 | 1,664,948 |

The first line bounds the whole fixed collection, including any exceptional primes above \(L\) because replacing an eligible prime by a larger one cannot increase the ceiling. The second line illustrates the coverage of one larger finite range. The argument concerns rank information alone with a common resultant bound. It leaves open different input-dependent polynomial constructions, larger resultants, nonlinear counts and the [existing exact Euler test](grid_octic.md#a-grid-of-inputs-with-a-deterministic-witness).

## Checks

The replay evaluates \(F\bmod F(4)\) at all 1,062,913 residues. On 47 additional small controls it supplies the local components explicitly and checks the root formula by enumerating every local root and lifting it, including a multiple of \(97^2\) at \(t=14459\cdot2^3\). The normalized parities agree with FLINT primality on these controls.

| Root count | 8 | 64 | 512 | 4,096 | 32,768 | 2,097,152 |
|---|---:|---:|---:|---:|---:|---:|
| Number of controls | 6 | 14 | 14 | 11 | 1 | 1 |

For an explicit matrix the replay uses rows \((1,T,0),(T,T^2+T-18,0),(1,T,F(T))\). The selected two-minor is \(T-18\), the determinant is \(F(T)(T-18)\), and the resultant is \(F(18)=193\cdot1410334369\). Among 132 local rank tests, 130 returned two and both drops to one occurred at the two components of \(F(18)\).

Across 785 scaled inputs the Euler criterion agreed with FLINT on 12 primes and 773 composites. All 12 primes had eight roots by direct finite-field polynomial calculations. For the full grid, an independent sieve using FLINT polynomial roots at every prime through 1,048,575 confirmed all 5,080 and 5,133 contributing primes above seven in classes one and seven respectively. The resulting survivor bytes have SHA-256
~~~text
61f9981847fa6cb86821a58c5354b3d13734efafbe96ed0d8da03bfc59cbe485
~~~
The full-size checks cover the sieve, size inequalities and numerical ceiling. Evaluating the global root count at a full-size survivor remains open. One low-priority thread took 4.90 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_rank.py
~~~
