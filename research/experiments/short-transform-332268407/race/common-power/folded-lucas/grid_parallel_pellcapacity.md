# How many screened positions can a common modulus cover?

Let J be any subset of the [ternary positions passing the 262,144 screen](grid_parallel_pellseed.md).
Use \(N_j=1+2^s3^j,\ s=332192932,\ 1\le j\le T=67108863\),
and \(\alpha=\log_2 3\). If \(\log_2\operatorname{lcm}_{j\in J}N_j\le W\),
the [integer calculation](grid_parallel_pellcapacity.py) bounds
\[
 U(J)=\sum_{j\in J}\frac1{s+\alpha j}.
\]
This includes selections divided among pools with total log width at
most W, since the joint LCM divides the product of their moduli.

| W in bits | Threshold | Upper bound on U, rounded up |
|---:|---:|---:|
| 243,027,929,583 | 42,326 | 0.000182034878 |
| 10,000,000,000,000 | 7,984 | 0.001280230561 |
| 10,937,000,000,000 | 7,486 | 0.001344144841 |
| 11,000,000,000,000 | 7,486 | 0.001348318430 |

The function returns an exact fraction. With marginal prime probabilities
bounded by \(b/(s+\alpha j)\), the union bound for a fixed selection
is \(bU(J)\). The arithmetic bound on U uses no probability model.

## Charging each prime power once

For every prime power \(q^e\) dividing the joint LCM, charge
\(\log_2 q\) once. These charges total at most W. Every position
divisible by this power lies in one residue class modulo
\(d=\operatorname{ord}_{q^e}(3)\), by subtracting the label congruences.
All labels are coprime to three. With \(f(j)=(s/(s+\alpha j))^2\),
\[
 s^2 U(J)\le\sum_{j\in J} f(j)\log_2 N_j
 =\sum_{q^e}\log_2 q\sum_{j\in J:\ q^e\mid N_j} f(j).
\]

For fixed d the available charges, even over all prime powers of
period d, total \(\log_2\Phi_d(3)\). Summing over \(d\mid m\) gives
\(\log_2(3^m-1)\) by counting each prime power once. The cyclotomic
product formula and divisor inversion give the claim. Also
\[
 \log_2\Phi_d(3)
 \le\alpha\varphi(d)+\sum_{i\ge1}-\log_2(1-3^{-i})
 <1.585\,\varphi(d)+2 .
\]
Indeed \(\sum_{i\ge1}1/(3^i-1)\le3/4\). The code bounds
\(\varphi(d)\) from above by using only prime divisors through 47
in \(d\prod_{p\mid d}(1-1/p)\). Rounding the resulting bit bound
up gives \(C_d\).

## Weighted occupancy in one progression

For each \(m=720,1008,1680\), retain the classes modulo m surviving
trial primes \(3<p\le262144\) with \(3^m=1\bmod p\). This gives
293, 400 and 708 classes respectively. For each step d modulo m and
\(0\le k\le K=128\), count the survivors in k successive terms
starting at every offset and take the maximum. Let \(F_k\) be the
minimum of the three maxima for this d. These bounds depend only on
d modulo 5,040. They bound every prefix, even though different offsets
can attain different maxima.

Write \(n=\lceil T/d\rceil,\ Q=1024\). We need an integer \(V_d\)
bounding Q times the weighted occupancy. For \(n\le K\) the code uses
\[
 V_d=\sum_{i=0}^{n-1}(F_{i+1}-F_i)
 \left\lceil Q\left(\frac{s}{s+1.584\,i\lceil T/n\rceil}\right)^2\right\rceil .
\]
The ith zero-based position is at least \(id\), and
\(d\ge\lceil T/n\rceil\). The displayed weights dominate \(Qf\)
and decrease with i. Summation by parts therefore permits the upper
prefix counts \(F_k\) in place of the actual counts.

For \(n>K\) put \(B=\max_{0\le k\le K}(K F_k-kF_K)\).
Splitting into blocks of K bounds an arbitrary prefix of length r by
\((r F_K+B)/K\). Applying summation by parts again, and using
\(\sum_{i=0}^{n-1} f(id)\le1+d^{-1}\int_0^T f(z)\,dz\), gives
\[
 V_d=\left\lceil\frac QK\left(F_K(1+I/d)+B\right)\right\rceil,
 \qquad I=\left\lceil\frac{sT}{s+1.584T}\right\rceil .
\]
The code also caps each bound at \(Qn\).

## Combining the periods

For any threshold \(\lambda\ge6Q\), charge every bit \(\lambda\),
then allow each period its entire possible positive excess. This gives
\[
 U(J)\le\frac{\lambda W+\sum_{d=1}^{\lfloor T/6\rfloor}
            C_d\max(0,V_d-\lambda)}{Qs^2}.
\]
Longer periods contain at most six positions. The code minimizes over
integer thresholds from \(6Q\) to \(64Q\) using cumulative bit counts.
Values above \(64Q\) contribute their excess at every threshold.
The log brackets follow from \(2^{1584}<3^{1000}<2^{1585}\).
For \(D=\lfloor T/6\rfloor\), the total weighted charge fits in a
signed 64-bit integer since \(C_d<5d\) and
\(\sum C_d V_d<5QD(T+D)<2^{63}\). The final fraction uses Python
integers.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with numpy==2.5.5 --with python-flint==0.9.0 --python 3.12 python -B grid_parallel_pellcapacity.py
~~~
