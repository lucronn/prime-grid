# A shorter cubic witness for the paired grid

Extending the [paired grid sieve](grid_parallel_sqjointgoldhold.md) from one million to 4,194,303 proved **48,315 additional candidates composite**. The **463,436** remaining candidates are pairwise coprime. Each now has a predetermined Lucas test that decides primality in one chain. Splitting the index saves 24.2% of the full modular products compared with a radix-five Lucas implementation. A scalar base-two screen still uses fewer operations and can give an inconclusive result at a prime. [Replay and survivor function](grid_parallel_sqjointgoldcube.py)

## Sieve and group check

Use
\[
 a=105852409,\quad P=3^a,\quad L=167772092,\quad
 A=3\cdot2^L,\quad B=1+2i,\quad
 m_i=1+4P(A+B),\qquad 0\le i<2^{22}.
\]
Every candidate has 101,008,868 digits, \(m_i<P^2\) and \(m_i\equiv1\bmod12\). For each prime \(p>3\) up to the maximum index gap the only forbidden residue of i is
\[
 -\left(4^{-1}3^{-a}+3\cdot2^L+1\right)/2\bmod p .
\]
The replay compares the first mask with the earlier sieve and independently checks each new root by substitution using FLINT. A prime dividing two surviving labels would divide their difference \(8P(i-j)\), hence would be at most \(2^{22}-1\).

Of the survivors, **227,876** have odd-group addresses. The 63/128 reference fraction predicts **228,097.41**. The test uses all survivors for the larger-entry search. Calling `screened_indices()` returns them in ascending order. SHA-256 of the 4,194,304 one-byte flags, one for each survivor, is

~~~text
4d2d57a8b5900fa56cb2a9f070230612c16985d7b604b187faa6781590411431
~~~

## Predetermined seed

Use the first prime \(\ell\) in the following list for which \(m^{(\ell-1)/3}\notin\{0,1\}\bmod\ell\), with \(m=m_i\).

| \(\ell\) | 7 | 13 | 19 | 31 | 37 | 43 | 61 | 67 | 73 | 79 | 97 | 103 | 109 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Still waiting after this prime | 154,408 | 51,622 | 17,102 | 5,657 | 1,867 | 635 | 195 | 69 | 24 | 8 | 3 | 1 | 0 |

These primes also cover all 511,751 survivors of the earlier sieve. The replay checks every choice against a table of explicit cubes. Take a primary Eisenstein prime \(\pi=h+k\omega\) of norm \(\ell\), with \(h=2,\ k=0\bmod3\), \(\omega^2+\omega+1=0\). Put
\[
 T=\frac{(2h-k)^2-2\ell}{\ell}\bmod m,\qquad
 s=(m/\ell)\in\{-1,1\},
\]
where s is the Legendre symbol. Write \(D_j(z+z^{-1})=z^j+z^{-j}\). Thus \(D_0=2,\ D_1(X)=X,\ D_{j+1}=X D_j-D_{j-1}\).

At a prime m the [signed cubic reciprocity test](grid_record_ternary_witness.md#lucas-criterion) gives \(D_{(m-1)/6}(T)=-s\). Indeed, \(T=\lambda+\lambda^{-1}\) for \(\lambda=\pi/\bar\pi\). At a primary prime \(\rho\) over m, cubic reciprocity and conjugation give
\[
 (\lambda/\rho)_3=(\rho/\pi)_3/(\rho/\bar\pi)_3=(m/\pi)_3\ne1 .
\]
Hence \(D_{(m-1)/3}(T)=-1\). The half-index trace is then \(1\) or \(-1\), and tripling it gives \(2s\) since \(\lambda=\pi^2/\ell\) and \((\ell/m)=(m/\ell)\). This forces the sign \(-s\).

## Split off the short index

Compute
\[
 W=D_{2P/3}(T),\qquad X=D_A(W),\qquad Y=D_B(W).
\]
Then
\[
 \boxed{\quad m\text{ prime}\ \Longleftrightarrow\
                 X^2+sXY+Y^2-3=0\bmod m .\quad}
\]

The [two-sign trace identity](grid_parallel_sqchain.md) gives
\[
 X^2+sXY+Y^2-3=
 (D_{A+B}(W)+s)(D_{A-B}(W)+s).
\]
The first factor vanishes at a prime by the signed test. Conversely, let p be any prime divisor of a passing m. At least one factor vanishes modulo p. Take a root z of \(Z^2-TZ+1\) in \(\mathbf F_{p^2}\). Frobenius fixes z or sends it to its inverse. For one choice of sign, \(z^{(2P/3)(A\pm B)}\) has trace \(-s\), so its square has trace \(-1\) and exact order three since \(p\ne3\). Thus \(3^a\) divides the order of z, and \(p\equiv\pm1\bmod P\). Because p is odd and P odd, \(p\ge2P-1>\sqrt m\). This holds at every p, proving primality even if the signs chosen at different divisors vary.

In fact, any such p must equal m by itself. Its cofactor would otherwise be an integer strictly between 1 and P, congruent to the same sign modulo P and odd. That excludes both 1 and \(P-1\). Thus there are no proper prime divisors that can pass either branch, for any trace T.

## Arithmetic and checks

Compute W by one doubling \(z\mapsto z^2-2\) and \(a-1\) triplings \(z\mapsto z(z^2-3)\). One more tripling and L doublings give X. A binary Lucas ladder at the saved W gives Y in at most 45 products since B has at most 23 bits. Evaluate the test as \((X+sY)^2-sXY-3\) in two more products.

| Schedule | Full modular products including squares |
|---|---:|
| Binary Lucas at \(2(A+B)\), then triplings | 547,249,005 |
| Radix-five Lucas at \(2(A+B)\), then triplings | 500,726,848 |
| Common triplings, long doubling branch and short ladder | 379,476,958 |

The counts omit seed setup and small-coefficient operations. The scalar screen using \(2^{(m-1)/3}\) has a 335,544,193-bit exponent and needs one fewer square than that bit count before the endpoint check. It can return one, leaving a prime undecided. The deterministic split test saves products relative to the Lucas schedules. There is no demonstrated improvement over running a scalar screen first and using the split test only when needed.

The replay checked both signs of the factorization against direct traces and matched FLINT on **3,818** scaled candidates including **433 primes**, of which **146** gave one at base two. On three 1,622-bit labels, median single-thread CPU times over six rotated rounds were 5.613 ms for binary Lucas, 6.326 ms for radix five and 3.887 ms for the split calculation. At 404 bits the times were 0.385, 0.601 and 0.261 ms. These are reduced tests.

For coprime labels, combine T by the Chinese remainder theorem, compute W and X once modulo the product, and read W and X modulo each label for the short ladder. All **240** reduced batches reproduced the FLINT prime indices. A single residue on the full product would require at least **19,437,907,386,323 bytes**. This prevents a practical direct batch on the available hardware. At full size the replay performs the sieve, assigns the witnesses and checks arithmetic counts. It does not execute a candidate's long chain.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldcube.py
~~~
