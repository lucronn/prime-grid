# How far can the sphere recurrence isolate a candidate?

The exact parity for \(t=\pm1\bmod729\) is **even at all three large exponents**. At \(e=218103833\) the odd group at modulus 243 splits into the three groups \(1,242,244\) up to sign, with parities \(0,1,0\). The odd contribution is entirely in a class where the exponent of three in \(n+1\) is five. The [Lucas candidates](grid_parallel_sqchain.md) require that exponent to be at least 109,051,904. The even group can still contain primes.

An independent elliptic calculation matched all 81 entries across the three tables at modulus 81. I also simulated a quantum measurement of the group difference. At the required precision its probability is below \(2^{-313686330}\), even with perfect operations. A separate counting argument below shows that the measured binary and ternary congruences leave trillions of alternatives for every candidate.

[Recurrence and simulation](grid_parallel_sqphase.py) · [Independent elliptic method](grid_parallel_sqbranch.md) · [Counting proof replay](grid_parallel_sqnear.py)

## Results

Use \(e=2m+1,\ T=2\cdot3^e\) and \(n=T-t^2\) for positive odd \(t<\sqrt T\) coprime to three. A mark is the parity of positive representations \(x^2+y^2=n\) with x odd. Equivalently \(n=p s^2\) with p prime and \(v_p(s)\) even. Each cell counts marks up to sign at a fixed t residue. [Tree and mark formula](grid_parallel_sqfold.md)

| Exponent | Mod 9 | Mod 27 | Mod 81 | Mod 243 | Mod 729 | Odd cells of 243 at modulus 729 |
|---:|---:|---:|---:|---:|---:|---:|
| 209,592,651 | 1 | 1 | 1 | 0 | 0 | 113 |
| 218,103,833 | 1 | 0 | 1 | 1 | 0 | 119 |
| 536,870,879 | 1 | 0 | 1 | 0 | 0 | 125 |

The first five result columns give the parity at \(\pm1\). I verified every coarser group by adding its three children and compared all the tables through depth nine with explicit integer walks wherever the transfer applies.

## An exact projection in the direction needed by the Lucas tests

Set \(Q=3^h,\ B=3^{h-1}\), with \(h\ge2\). Start at \((t,x,y)=(1,1,-2)\). Each of the three moves flips one coordinate and applies \(A=3I-2\mathbf1\mathbf1^t\). All outputs are 1 modulo three. At depth \(m\ge\lfloor h/2\rfloor\), the norm \(6\cdot9^m\) vanishes modulo Q. Encode
\[
  t=4^k\bmod Q,\qquad r=x/t=1+3z,\quad s=y/t,\quad s^2=-1-r^2\bmod Q.
\]
Here \(k,z\bmod B\) are unique. Use the unique square root \(s=1\bmod3\). The order of four is B by \(v_3(4^d-1)=1+v_3(d)\).

Write \((\sigma_t,\sigma_x,\sigma_y)\) for the signs, with one minus. Set
\[
 u=3\sigma_t-2(\sigma_t+\sigma_xr+\sigma_y s),\qquad
 z'=(\sigma_x r-\sigma_t)/u,\qquad t'=tu .
\]
Each sign choice maps the directions onto one residue modulo three, respectively 2, 1, 0. For a displacement \(\delta\) in z, the displacement in r is \(3\delta\), and in s it is \(-3\delta\) modulo \(9\delta\), by subtracting the square equations. Substitution gives \(z'(z+\delta)-z'(z)=3\delta\bmod9\delta\) for all three signs. Thus each branch forgets precisely the last digit. In particular the \(3^k\) words of length \(k\le h-1\) reach every direction modulo \(3^k\) once. At earlier levels use the norm modulo \(3^{k+1}\) at depth k for each induction step. A word of length \(h-1\) on the normalized cone reaches its final direction independently of the starting direction.

The program stores a binary polynomial in the exponent k at each z. Each branch rotates by the exponent of u and XORs into its new row. To reduce the dimension, also start a walk with the even coordinate in the t position and add it to the original walk. Projecting this second walk onto t cancels the two odd coordinates in exchanged pairs. Its only survivor has \(t=\pm2b\), where \(a+b\sqrt{-2}=(1+\sqrt{-2})^e\), by the primitive norm equation \(x^2+2b^2=3^e\). Add this bit back at the end.

The difference state is invariant under exchanging the original and added even positions. Its three cyclic translates sum to zero. These properties persist since the sum of moves commutes with coordinate permutations. On each permutation orbit of ordered triples with distinct coordinates, these two conditions leave two degrees of freedom among six. On an orbit with two equal coordinates they leave one among three. There is no all-equal point on this cone modulo nine. Equivalently, view coefficients as a vector on the three pairs identified by the exchange, with their sum zero on a free orbit. The state dimension is at most \(B^2/3\).

The exceptional sequence has period B in depth once \(e\ge h\). Take \(\rho=\sqrt{-2}=1\bmod3\) modulo Q. The conjugate \(1-\rho\) vanishes on raising to e, and \((1+\rho)^2-1=2(\rho-1)\) has valuation one. This gives a single contribution to the signed class 1 in each period.

| h | Raw order for class 1 | After removing the diagonal | Certified order for the entire difference state |
|---:|---:|---:|---:|
| 2 | 2 | 1 | 1 |
| 3 | 21 | 12 | 14 |
| 4 | 182 | 157 | 158 |
| 5 | 1,641 | 1,560 | 1,563 |
| 6 | 14,762 | 14,521 | 14,523 |

The scalar orders use at least twice the indicated dimension bound, including B more dimensions for the diagonal when needed. For the vector, the replay fits eight scalar probes, takes the least common multiple and verifies the polynomial on the entire starting vector. This suffices at every later depth by linearity. The three large depth reductions at height six including certification took 3.10 CPU seconds on one low-priority thread. This experiment reaches six of the 109,051,904 ternary digits required for the indicated strip. The measured orders above are finite calculations.

## How many alternatives survive the same screens?

Put \(T_0=2\cdot3^{25},\ a=109051904,\ J=1301758,\ t=1+3^a j\) for even \(|j|\le J\). Consider every one of the **123,067 survivors** of the [merged screen](grid_parallel_sqchain.md). Even if the two congruence tables were available jointly, keeping the 25 binary digits used in the fold and all but the last **35** ternary digits leaves at least **4,678,436,599,214** other positions for each j. All these alternatives have over 100 million digits and survive every trial prime in the merged sieve.

Indeed choose \(\epsilon\in\{1,-1\}\) pointing toward zero in j, either at zero. Take
\[
 b=a-35,\quad k=1+3i,\qquad 0\le i<L=646998128145771,\qquad
 j'=3^{35}j+\epsilon\,2^{25}k,\qquad t'=1+3^b j'.
\]
The inequality \(2^{25}(3L-2)\le3^{35}J\) keeps \(|j'|\le3^{35}J\). Thus each \(T-t'^2\) has at least the lower size bound of the original strip. Since \(3\nmid j'\), its value plus one has exact three-adic valuation b. Each lies outside the original strip, agrees modulo \(2^{25}3^b\) in its signed t, and has a distinct absolute coordinate since each signed coordinate is 1 modulo three. The power \(3^b\) still exceeds \(4T_0\,3^{70}\), sufficient for the same Lucas order argument given a suitable witness.

For each prime \(p>3\), at most two classes of i are excluded. Only primes 1, 5, 19 or 23 modulo 24 can divide these labels since six must be a square. The following interval sieve gives a uniform lower bound for every possible choice of the two forbidden classes.

Maintain lower and upper densities \(\ell_i,u_i\) on **any interval of length at least \(2^i\)** after the processed primes. Initially both are one. For a batch of n primes at most \(2^k\), put \(s=\sum 2/p\). A class modulo p selects a consecutive interval of indices on its progression and preserves the earlier two forbidden classes per prime by invertibility. At input length \(N\ge2^i\), each such interval has at least \(2^{i-k}\) points when \(i\ge k\). Consequently a valid new lower bound is
\[
 \max(0,\ell_i-(s+2n/2^i)u_{i-k}).
\]
Use upper bound one at negative subscripts. For the upper update at \(i\ge k\), remove only classes still surviving their earlier primes in the same batch. A lower bound on the density in a class just before its prime is
\[
 d=\max(0,\ell_{i-k}-(s-2/p_{\max}+2(n-1)/2^{i-k})u_{i-2k}).
\]
Indeed the other earlier primes have total density at most \(s-2/p_{\max}\). Thus subtract \(d\max(0,s-2n/2^i)\) from \(u_i\). Leave the upper bound alone at \(i<k\). All right sides use the previous batch. The replay rounds outwards with denominator \(2^{42}\), and checks 350 small intervals directly.

For the 2,334,411 eligible primes through 80 million this gives density above 0.0192310 at length \(2^{49}\) or greater. The 4,385,681 additional primes from the rational sieve satisfy \(\sum 2/p<0.012\) by the replayed integer sum. Subtracting \(0.012L+2\cdot4385681\) proves the stated count. The count covers possible positions. It gives no assertion that their actual mark bits may be varied freely.

At the other extreme, *two* missing ternary digits and 27 binary digits would suffice for an individual raw parity. Suppose \(t'=1+3^{a-2}v\) up to sign and \(t'=\pm t\bmod2^{27}\). Then \(|v|\le9(\lfloor\sqrt{T_0}\rfloor+2)\). For a plus sign \(v=9j\bmod2^{27}\), forcing equality. For a minus sign \(v+9j+18=2^{26}\bmod2^{27}\), impossible by size since \(3^a=1+2^{25}\bmod2^{26}\). With only 25 bits the extra possibility is \(v=-9(j+2)\), which groups 19,640 survivors into 9,820 pairs. Getting the joint parity at that ternary precision remains open.

## Quantum phase experiment and its cost

Fix a primitive character \(\chi(4^k)=\exp(2\pi i r k/B)\) with \(3\nmid r\). In the direction transfer weight each branch by \(\chi(u)/\sqrt3\). For three inputs differing by \(B/3\) in z the outputs coincide branch by branch. Their u ratios are \(1+cB\bmod Q\), with respective slopes \(c=0,1,-1\bmod3\) across the three branches. Since \(4^{B/3}=1+B\bmod Q\), this block is a three-point Fourier matrix up to phases and permutations. Thus the whole transfer is unitary. Over a binary extension containing the roots of unity the corresponding unnormalized blocks are invertible as well.

For a precision \(h\) and depth \(2(h-1)\), flatten the word function \(\chi(t)\) by splitting after \(h-1\) letters. The first half gives every direction once. Each suffix selects a distinct final direction independently of its input. The resulting matrix, up to row phases and permutation, is the \(h-1\) step unitary times \(\sqrt B\). Its rank is exactly B. At \(m=109051916\), even the coarser \(h=m/2+1\) therefore needs rank \(3^{m/2}>2^{86421598}\) for an exact sum of separated first-half and second-half functions for this phase. Cancellation between different phases or a direct calculation of the answer is outside that bound.

For the actual measurement, take a uniform superposition of primitive characters and the first \(\lfloor h/2\rfloor\) branches, retaining directions and phases. The directions are injective there. Apply the remaining unitary steps and project both registers onto uniform vectors. Write \(c_j\) for the number of leaves with \(t=1+jB\bmod Q\), signing t to be 1 modulo three. Averaging primitive characters gives amplitude
\[
 \frac{2c_0-c_1-c_2}{2\sqrt{3^m B}} .
\]
This amplitude mixes three counts. Simulations at heights two through five conserved norm and matched explicit leaf counts to \(10^{-12}\). The replay also checked the complete phase matrices at those heights.

For \(h=a\) and \(m=a+12\), fewer than \(2^{22}\) possible signed labels lie in these three cells combined, since \(t=1+j3^{a-1}\) for even j. Each representation count is bounded by the divisor count of \(n<2^{345686398}\). To bound this count write each multiplicity factor as \(\prod_{k=1}^{v_p(n)}(1+1/k)\). Charge \(p^{1/24}\) against each term. The positive excess in bits for \(k=1\) is at most \(2^{24}/(24\log 2)\) by bounding the sum of \(\log(2^{24}/p)\) with the integral over all positive reals through \(2^{24}\). Later terms can only add excess for \(p<(3/2)^{24}\), at most 29 bits per such prime. Hence the total divisor count is below
\[
 2^{345686398/24+2^{24}/(24\log 2)+29(3/2)^{24}} < 2^{16000000}.
\]
The normalization exceeds \(2^{172843187}\). Squaring the resulting amplitude bound gives the probability above. This rules out using that particular projection as an affordable readout.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqphase.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqnear.py
~~~
