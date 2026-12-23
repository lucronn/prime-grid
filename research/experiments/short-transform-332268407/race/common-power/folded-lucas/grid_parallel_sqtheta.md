# A split-prime wheel and 543 sparse circle tests

A new choice of scale gives **700,750,247 distinct candidates** with 100,000,003 to 100,000,021 digits and no prime divisor through **153,020,000**. Constructing the scale and checking three rational separation bounds took 1.275 CPU seconds. The last 543 circle tests took 0.152 seconds and identified 5,051 composites. They are exactly equivalent to divisibility by the corresponding primes. The family admits an exact base-three test. Its prime count remains unknown.

[Residue mask](grid_parallel_sqtheta.csv) · [Single-threaded replay](grid_parallel_sqtheta.py) · [Earlier angular method](grid_circle_rays.md)

## The scale and the indices

Use both the [694,031,743 smooth integers](grid_parallel_smoothcount.md) and the [6,723,555 Gaussian multipliers](grid_parallel_transfer.md). Write \(j=v/d\), with \(d=1,\ 289\le v<2^{33}\) for the smooth integers. In the Gaussian family \(d<2^{27},\ v=(6d+1)^2<2^{60}\). In both cases \(49\le j<2^{33}\) and v,d are coprime to six. The earlier \(L_0\) contains each prime from 5 through 65,536 to the largest power below \(2^{30}\), so \(d\mid L_0\) and \(L_0^2/j\) is an odd integer. Here use the new L
\[
 Y=153000000,\qquad
 P_+=\prod_{\substack{p\le Y,\ p\ {\rm prime}\\p=1\bmod4}}p,\qquad L=L_0P_+ .
\]
The product contains 4,301,294 primes. Its bit length is 110,344,058 and L has 110,486,801 bits. Put
\[
 m=111219208,\quad R=2^m,\quad X=2^{m/2}Lj,\quad N=1+X^2.
\]
These labels differ from the [random square-lift family](grid_parallel_squarelift.md). They use the complete original multiplier set with a new sieve. All N are 17 modulo 24 and \(2^{332192818}<N<2^{332192876}\). An odd prime divisor of N must be one modulo four because X is a square root of minus one there. Every such prime through Y divides X. This proves the common exclusion without generating individual labels.

## An exact power with a smaller binary factor

No proper divisor \(>1\) of any N can be 1 modulo R. The following certificates use just a few leading bits of a residue of \(L^2\). With \(\|\cdot\|\) denoting distance to the nearest integer, they give
\[
 \|t L^2/2^h\|>2^{-g}\qquad(1\le t\le2^f).
\]

| h | f | g | Precision p |
|---:|---:|---:|---:|
| 111,219,208 | 120 | 280 | 384 |
| 54,877,632 | 120 | 280 | 384 |
| 54,877,992 | 184 | 500 | 640 |

The replay takes the first p fractional bits of \(L^2/2^h\) and finds the nearest rational of denominator at most \(2^f\) by continued fractions. Its distance exceeds \(2^{-g}+2^{-p}\). Removing the truncation allowance proves the same separation by \(2^{-g}\) from every rational in that range. Multiplying the difference by its denominator gives the displayed inequalities.

A proper split \(N=(1+Ra)(1+Rb)\), \(a,b\ge1\), requires
\[
 L^2v^2=d^2(a+b+Rab).
\]
But \(a+b\le ab+1<N/R^2+1\) gives
\(d^2(a+b)/R<2^{332192876+56-3m}<2^{-280}\), contradicting the first certificate at \(t=v^2\).

Thus Euler's criterion and the order of three give
\[
 N\text{ prime}\quad\Longleftrightarrow\quad 3^{(N-1)/2}=-1\bmod N .
\]
At a prime, three is a nonresidue by \(N=17\bmod24\). Conversely the order at every prime factor must be divisible by R, forcing the factor to equal N. The same proof works with the common exponent \(R(LL_0^2)^2/2\), since the exponent changes by the odd square \((L_0^2/j)^2\).

## A theta strip with one possible coordinate

For each prime \(p=1\bmod4\) in \((153000000,153020000]\), choose positive \(A,B\) with \(A^2+B^2=p^2\), A odd and B divisible by four. The replay obtains them by squaring a Gaussian integer of norm p. For a fixed label count the signed lattice points
\[
 x^2+y^2=N,\qquad 0<Ax+By\le\sqrt{pX}.
\]
This is a coefficient of the two-square theta series restricted to that strip. Its value is **exactly** \([p\mid N]\).

Indeed put \(U=Ax+By,\ V=-Bx+Ay\). Then \(U^2+V^2=p^2(X^2+1)\). If \(|V|\le pX-1\), then \(U^2\ge p^2+2pX-1>pX\). If \(|V|\ge pX+1\), then \(U^2\le p^2-2pX-1<0\). This leaves \(U=p,\ V=\pm pX\), giving
\[
 (x,y)=\big((A\mp BX)/p,\ (B\pm AX)/p\big).
\]
One sign works precisely when \(X=\pm A/B\bmod p\), the two square roots of minus one. Then x is odd and y even. The same argument for any primitive Pythagorean direction with odd hypotenuse \(1<c\le153020000\) requires \(c\mid N\). A composite c in that interval has a prime factor below Y, so all those directions are empty.

For each row of the CSV strike the two classes \(j=\pm\text{root}\bmod p\), where \(\text{root}=A/(B\,2^{m/2}L)\bmod p\). For the rational positions solve \(36d^2+(12-j)d+1=0\bmod p\). There is at most one admissible d per root of this quadratic, since \(d<2^{27}<p\). Check smoothness by divisibility into the specified powers of \(L_0\).

| Population | Before the strips | Distinct exclusions | Remaining |
|---|---:|---:|---:|
| Smooth | 694,031,743 | 4,997 | 694,026,746 |
| Gaussian | 6,723,555 | 54 | 6,723,501 |
| Total | 700,755,298 | 5,051 | 700,750,247 |

Every incidence was distinct and each factor occurred to exponent one. For example, smooth \(j=1148990125\) gives the factor 153,000,121. Gaussian \(d=3525467\) gives 153,000,637. A separate sieve over all odd integers verified the split-prime count and both residues modulo the square of the factor in 0.430 CPU seconds. The main sieve visits integers one modulo four directly. The row at 153,001,973 struck 17 smooth labels, the largest count.

## Why sparsifying by a large power of two fails here

No solution on any of these circles has \(2^{83048420}\mid y\). More generally, take any integral direction \(A^2+B^2=c^2\) with c odd and \(c\le2^{32}\). No solution has \(2^{83048600}\mid Ax+By\). This includes directions picked separately after seeing the label.

For the first case use \(U=y,\ V=x,\ c=1,\ s=83048420\). For the second take U,V as in the signed strip and \(s=83048600\). If \(2^s\mid U\) then \(V^2=c^2\bmod R\), giving \(V=\epsilon c+2^{m-1}b\), \(\epsilon=\pm1\). At \(b=0\) we would have \(U=\pm c X\), whose two-adic valuation is \(m/2<s\). Otherwise substitution gives
\[
 c^2 L^2 v^2\equiv \epsilon c b d^2\bmod 2^{2s-m},
\]
since \(2s-m\le m-2\). Here \(|V|< c\,2^{166096438}\) gives \(|b|<c\,2^{166096440-m}\). Consequently
\[
 |c b d^2|/2^{2s-m}<c^2\,2^{166096494-2s}.
\]
For the first case this contradicts the second certificate at \(t=v^2\). For the second case it contradicts the third at \(t=c^2v^2\). Thus the dyadic strips supply zero throughout, while the offset strips above supply explicit composite certificates.

At reduced scale the replay enumerated signed points in 120 strips and checked all five Euler decisions against FLINT, including one prime. A fast full-size evaluation of the unrestricted circle parity remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqtheta.py
~~~
