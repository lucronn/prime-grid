# Reading the strip from one triangular series

The [strip experiment](grid_reciprocal_strip_bounds.md) admits a binary coefficient calculation that uses the same triangular exponents for all 5,500,000 positions. One division by a power series suffices, and a finite product of sparse polynomials replaces that division. A scalar version keeps a fixed sparse denominator while repeatedly halving the target index.

In a reduced grid the scalar calculation recovered both field readings on 2,688 assigned positions. Two replays took 133.81 and 180.11 CPU ms. Direct FLINT primality checks took 0.152 and 0.196 ms respectively. The halving calculation starts with an exponentially large factor. An explicit bound below shows why masking rows together still leaves exponentially many terms in a natural numerator. [Replay](grid_reciprocal_series.py)

## Choosing one divisor from every pair

For odd n, every divisor has square 1 modulo eight. Hence
\[
 \sigma_2(n)=\sum_{d\mid n}d^2\equiv\tau(n)\pmod8,\qquad
 \sum_{n\ge1}\sigma_2(n)Q^n
 = Q\frac{d}{dQ}\log\prod_{d\ge1}(1-Q^d)^{-d}.
\]
Extracting the next binary digit of each coefficient would give the desired mark \(\lfloor\tau(n)/2\rfloor\bmod2\). A known row residue allows the halving to take place before combining terms.

Use \(R=qW,\ A_j=1+q c_j,\ n_{j,d}=A_j+Rd,\ 1\le d\le T=5000\) on the accepted rows indexed from zero. Every label is odd. Use the first 36 primes \(p=1\bmod4\), from 5 through 389. Assign a row to the first p with \((A_j/p)=-1\). Skip an unassigned row. Since \(p\mid W\), the same nonresidue condition holds in every column.

Every divisor pair of an assigned n consists of one quadratic residue and one nonresidue modulo p. A square label is impossible. Thus
\[
   b(n)=\frac{\tau(n)}2\bmod2
   =\sum_{d\mid n}[(d/p)=1]\bmod2.
\]
Because \((-1/p)=1\), we can identify opposite members of a residue class pair. Put
\[
   S_p=\{1\le r\le(p-1)/2:(r/p)=1\}.
\]
At p equal to 5 this tests just \(d=\pm1\bmod5\). A prime is marked. Every composite mark has form \(p' s^2\) for a prime \(p'\) and \(s>1\), since exactly one prime exponent is odd when \(\tau(n)=2\bmod4\).

## One sparse polynomial product

Define the following Jacobi series in characteristic two, with Laurent coefficients in z.
\[
\begin{aligned}
 \Theta(z,Q)&=\sum_{j\ge0}(z^{-j}+z^{j+1})Q^{j(j+1)/2},\\
 F(z,Q)&=\Theta(z,Q)/(1+z)=
           \prod_{m\ge1}(1+Q^m)(1+zQ^m)(1+z^{-1}Q^m).
\end{aligned}
\]
The equality is the Jacobi triple product, pairing the indices \(-j,j+1\). Write \(\partial=z\,d/dz\), differentiating before any reduction of z. Then
\[
 B(z,Q)=\frac{\partial F}{F}
   =\sum_{n\ge1}\left(\sum_{d\mid n}(z^d+z^{-d})\right)Q^n.
\]
This follows by expanding the two geometric series in each logarithmic derivative. For a chosen p, reduce the z powers cyclically modulo p and sum the coordinates in \(S_p\). Call that projection \(\lambda_p\). Each selected divisor contributes once.

Let \(K=R(T+1)-1\) and \(J=\lceil\log_2(K+1)\rceil\). Form
\[
      P=(\partial\Theta)\prod_{h=0}^{J-1}
          \Theta(z^{2^h},Q^{2^h})\pmod {Q^{K+1}} .
\]
Every factor only needs the displayed triangular exponents below the cutoff. The derivative has one monomial at each triangle, namely \(z^{-j}\) for j odd and \(z^{j+1}\) for j even. Frobenius gives
\[
   P=(1+z^{2^J})B+
       z(1+z)^{2^J-1}\pmod {Q^{K+1}},
\]
by writing \(\partial\Theta=zF+(1+z)\partial F\) and using \(F^{2^J}=1\bmod Q^{K+1}\).

For each p use the quotient by \(\Phi_p(z)=1+z+\cdots+z^{p-1}\). In this quotient \(1+z^{2^J}\) is invertible because p is odd. The cyclic projection of B has zero coordinate at residue zero, since the two terms of a divisor divisible by p cancel. Its representative with zero constant coordinate is unique modulo \(\Phi_p\), as the ambiguity is adding the same value to every coordinate. Use that representative to define \(\lambda_p\) on the quotient. The 36 quotients together require 6,500 base-field coordinates. The same P supplies all components.

For \(a=1,3\) use the [binary decoder](grid_reciprocal_binary.md) with \(\xi\) of order \(2^{23}-1\). Write the mask at p as
\[
 M_{a,p}=\sum_{j:\,\text{assigned }p}\xi^{ajT}Q^{K-A_j-RT}
      \xi^{aT}\sum_{i=0}^{T-1}(\xi^{-a}Q^R)^i.
\]
Its exponent at column d is \(K-n_{j,d}\) and its weight is \(\xi^{a(jT+d)}\). All shifts are strictly less than K, so the constant term in P contributes nothing. In the product of the 36 quotient rings, form the vector with components \(M_{a,p}/(1+z^{2^J})\). Multiply this vector by P and take **one coefficient at K**. Applying \(\lambda_p\) to each component and summing gives the requested field reading.

## Scalar denominator and binary sections

For the replay it is simpler to work with scalar series. For each \(r\in S_p\) put
\[
 \begin{aligned}
 f_{p,r}(k)&=p k(k-1)/2+rk,\\
 T_{p,r}&=\sum_{k\in\mathbb Z}Q^{f_{p,r}(k)},\qquad D=Q\,d/dQ.
 \end{aligned}
\]
The triple product writes \(T_{p,r}\) as the Euler factors \(1+Q^m\) for \(m=0,\pm r\bmod p\). The coefficient in \(D T_{p,r}/T_{p,r}\) sums d modulo two over divisors d in these classes. At an odd label each d contributes one, and \(p\nmid n\) eliminates the zero class. Hence the same reading equals
\[
       [Q^K]\sum_p M_{a,p}\sum_{r\in S_p}
                         \frac{D T_{p,r}}{T_{p,r}}.
\]
For p equal to 5 the sole denominator uses the exponents \((5k^2-3k)/2\).

Write \(\Lambda_b\sum c_iQ^i=\sum c_{2i+b}Q^i\). At each index k and fixed binary denominator U with \(U(0)=1\),
\[
 [Q^k]\frac{P_0}{U}
    =[Q^{\lfloor k/2\rfloor}]
           \frac{\Lambda_{k\bmod2}(P_0 U)}{U},
\]
since \(U^2=U(Q^2)\). On the initial step K is odd and M has only even powers. With \(U=T_{p,r}\) the new numerator is already factored as
\[
     (\Lambda_0 M)(\Lambda_1 U)(\Lambda_0 U).
\]
The replay works on the two sets of 23 binary planes jointly and discards all degrees above the current index. The scalar masks group all rows assigned to the same p. There are 1,625 possible scalar denominators. The mean number in an admissible raw proposal is \(\sum_{i=1}^{36}2^{-i}(p_i-1)/4=2.86687079\ldots\), counting zero for skipped rows.

## Coverage and costs

A raw row start is uniform before admission. Given admission, the 36 symbols are independent fair signs by the Chinese remainder theorem. The [wheel estimate](grid_reciprocal_flat.md) gives \(W/\varphi(W)>33.56713977\). Charging all 50,000 proposals, the chance of any admitted unassigned row is at most
\[
     50000/(33.56713977\cdot2^{36})<2.168\cdot10^{-8}.
\]
The [strip probability after square tails](grid_reciprocal_strip_theta.md#what-the-read-would-give) already charges the possible composite marks. Subtracting the level loss leaves a fresh capped experiment probability above **0.5001052242** of one or two prime ranks with witnesses and no extra marks. This calculation assumes the readings and [proof](grid_radial_order_tree.md#certificate) can be completed. Three or more marks can alias.

The sparse product version still has over \(2^{166096405}\) triangles just in its initial derivative. The scalar version has a separate limitation on cancellation. For any one p and r with a nonzero mask, combine duplicate addresses first and choose a remaining label n. Put \(N=332192810\). For \(1\le k\le 2^{N/2-4}\), we have
\[
 f_{p,r}(k)<256 k^2\le 2^N\le n .
\]
Exactly half these exponents are odd because \(f(k+2)-f(k)\) is odd. The function f is injective on integral k since \(0<2r<p\). Hence \(M_{a,p} D T_{p,r}\) contains a contribution of \(2^{166096400}\) different terms from this single label within the truncation.

For a distinct label with difference \(\delta\), coincidence requires
\[
          (u-v)\big(p(u+v)+2r-p\big)=2\delta.
\]
There are at most \(2\tau(2|\delta|)\) possibilities, by choosing the signed first factor. For every m, \(\tau(m)\le 4^6 m^{1/4}\). At a prime power of base at least 16 use \(e+1\le2^e\). At each of the six smaller primes use \(e+1\le4\cdot2^{e/4}\) by grouping e into blocks of four. Since \(|\delta|<2^{N+44}\), the other 5,499,999 labels together can collide with fewer than \(2^{83048251}\) terms. Thus **more than \(2^{166096399}\)** isolated terms survive in this numerator. This bound applies to explicitly forming the shifted derivative. Implicit binary section methods can avoid that intermediate, but the first factored section still needs a compact way of handling its triangular factors.

## Independent checks

* Across 36 levels, 36,864 coefficients of the Jacobi logarithmic derivative agreed with direct divisor residue vectors. The polynomial product also passed 4,572 coefficient tests through degree 127.
* All 18,432 odd scalar projections through 1,023 agreed after including the known zero-class term on multiples of p. The 9,048 nonresidue labels gave the required divisor-pair parity.
* At \(W=2\cdot5\cdot13\cdot17,\ q=3,\ T=4\), levels 5, 13 and 17 covered 384, 192 and 96 rows. Another 96 were unassigned. The 2,688 assigned labels gave 1,183 prime marks and 92 extra marks. The two mask readings 938,042 and 5,126,015 matched independent FLINT divisor counts. Timings above include mask evaluation, with assignments supplied.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_series.py
~~~
