# Sanity check on sharing a sweep across widely spaced circles

The same plane can check multiple prize-size candidate positions at once. In six reduced trials this recovered all 145 points and identified all 13 primes among 76 selected positions. In the largest trial, 22 direct Proth tests took **39.8 microseconds** versus **212 milliseconds** for the shared calculation. Even choosing the planes adaptively requires more than \(2^{110730951}\) of them if this method must cover every angle. That count alone has over 33 million decimal digits. [Replay](grid_parallel_sqplanes.py)

## Checks against the original goal

* The [installed viewer replay](grid_scan_viewer_check.cjs) reproduced 578,221 and 581,878 overlaps in disjoint samples. The total was 1,160,099 against 1,160,334.14 expected after matching small divisors and position, a difference of −0.58 reference standard deviations. The two halves display the same integers. [Comparison design](grid_scan_sanity.md)
* I regenerated the 134,213 prime pixels from two to four million and independently solved the divisibility conditions, reproducing the [screen schedule](grid_parallel_mirrorcheck.py) byte for byte. Of 700,755,298 positions, the two previous counts excluded 31,950,993 composites, leaving 668,804,305 unresolved. The screen saves 4.56% of tests if all positions would otherwise be tested. [Counts and controls](grid_parallel_mirrorcheck.md)
* The [parity replay](grid_parallel_squarelift.py) matched 103,045 primes in 524,288 small positions after power removal. Its complete producer took 7.649 ms against 0.671 ms for the ordinary progression sieve. The very small false-positive bound in the [random-scale analysis](grid_parallel_squarelift.md) concerns what happens **if** a parity is available. Neither the probability of at least one prime nor a cheap way of reading the parity at full size follows from that bound.
* The separate [coordinate exchange](grid_parallel_sqfamily.md) produced a 100,001,109-digit candidate. Its gcd with the product of the additional 134,213 viewer primes was one. Primality remains open.
* The [archived T4 verifier](../../broad-screen/cuda/verify.py) reproduced 27.401922131 seconds for 4,096 checked steps. Extrapolating linearly to 337,223,773 steps gives 26.1111 days per Mersenne test. The estimate of 110,663 T4-years assumes 1,546,929 independent tests with the [leading candidate's modeled odds](../../broad-screen/ranking.json). Those odds describe a different family. The two archived reports contain 5,449 distinct exponents. Even assigning every one the leading odds gives a modeled 0.244% chance across that sample.

## One plane for every index in a direction

Take integer \(J/2<j\le J\) and nonsquare integer \(D>4096\). Find all integers \(x>y>0\) with
\[
                      x^2+y^2=1+D j^2.
\]
The selected integer multipliers in the [square grid](grid_parallel_squarelift.md) have \(n_j=1+D j^2=17\bmod24\). At the prime 2,000,039 every draw has \(D=99042\bmod 2000039\), a quadratic nonresidue. This supplies the nonsquare condition uniformly. The 6,415,817 survivors with rational multipliers are outside the integer sweep.

Put \(R=\sqrt D,\ B=\lceil D^{1/6}\rceil,\ H=2B^2 J,\ U=32BJ^2,\ R'=\lfloor U R\rfloor\). For \(0\le i\le H/2\) use the orthogonal unit vectors
\[
 q=H^2+i^2,\quad h_1=H^2-i^2,\quad h_2=2Hi,\qquad
 E=(h_1,h_2)/q,\qquad F=(-h_2,h_1)/q.
\]
Rounding \(H\tan(\theta/2)\) to the nearest i gives angle error at most \(1/H\) by the derivative of twice the arctangent. Write
\[
 (x,y)=(R'j/U+u)E+vF .
\]
The radius is at most \(B^3J\) since \(D\le B^6-1\). Thus \(|v|\le B/2\), and the inward error is at most \(B^3J/(2H^2)=1/(8BJ)\). The outward error is at most \(1/(RJ)+J/U<1/(8BJ)\), using \(R>(B-1)^3\) and \(B\ge5\).

Map integer triples \((a,b,z)\) to the lattice
\[
 \left(\frac{A}{8BJq},\frac{BV}{2q},J\left(z+\frac{R'A}{Uq}\right)\right),
 \qquad A=ah_1+bh_2,\quad V=-ah_2+bh_1 .
\]
The determinant is \(1/16\). In dimension three the usual LLL bound with reduction parameters satisfying \(\delta-\eta^2\ge1/2\) gives a first vector of 1-norm at most \(\sqrt6(1/16)^{1/3}<1\). The replay scales the basis by \(32BJq\) and checks the strict integer inequality for each vector actually used. By the coordinate bounds, \(|ax+by+zj|<1\) for every point in that direction. This integer vanishes. The row transformation gives primitive \((a,b,c)\) with \(c=-z\), and \(a,b\) cannot both vanish.

## Solve an entire plane with two continued fractions

Let \(g=\gcd(a,b),\ p=a/g,\ q=b/g\), reusing q locally. Since \(\gcd(c,g)=1\), write \(j=gt\). Pick \(pr+qs=c\) and set \(x=rt+qv,\ y=st-pv\) for integer v. All solutions take this form. Then
\[
 d=p^2+q^2,\quad e=rq-sp,\quad f=r^2+s^2-Dg^2,\quad
 \Delta=e^2-df=D(a^2+b^2)-c^2,
\]
\[
 dv^2+2evt+ft^2=1,\qquad (dv+et)^2=d+\Delta t^2.
\]
In particular \(\gcd(v,t)=1\). If \(\Delta=0\), a solution requires d square, forcing D square. Otherwise there are two cases.

* For \(\Delta>0\), the distance from \(v/t\) to the root \((-e\pm\sqrt\Delta)/d\) on its side is \(1/[t^2(\sqrt{\Delta+d/t^2}+\sqrt\Delta)]<1/(2t^2)\). The solution is farther from the midpoint than the root.
* For \(\Delta<0\), the distance to \(-e/d\) is at most \(1/(2t^2)\), since \(2t|dv+et|\le t^2+(dv+et)^2\le d\).

Skip \(T=\lfloor J/g\rfloor=0\). Otherwise let \(Q=4T^2\) and \(l=\lfloor Q\sqrt{\max(0,\Delta)}\rfloor+1\). Take both rational approximations \((-Qe\pm l)/(Qd)\). For the appropriate sign the root or midpoint moves outward in the direction of the solution by a positive amount at most \(1/(4t^2)\). This gives strict error below \(1/(2t^2)\), including a possible tie in the second case. Legendre's continued-fraction criterion then includes every solution among the convergents. Stop once the denominator exceeds T and check the form and coordinates exactly.

The replay caches equal planes and deduplicates triples. A streaming version can instead assign each triple to its nearest direction using \(H y/(\sqrt{n_j}+x)\) with a fixed tie rule. For the selected nonsquare labels, sorting counts each positive representation exactly once. A single representation with coprime coordinates characterizes primality here. Gaussian factorization gives at least two representations for two distinct split primes, and a repeated prime in a proper power gives an additional imprimitive representation or no primitive one. All prime labels are 1 modulo four.

## Reduced tests

Independent direct enumeration checked every point over the entire band before restricting j to units modulo six. Trial division, FLINT primality and primitive parity agreed at every selected label. The last column counts labels with \(D=h2^m,\ h j^2<2^m\) for which the base-three Euler test is a primality proof. All 38 agreed. The solver also passed 3,888 independently generated planes through known points, including 74 negative discriminants, 258 axial planes, and 28 with multiple solutions.

| D | J | Directions | Distinct planes | Points | Selected | Primes | Proth |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 7,168 | 32 | 801 | 585 | 14 | 6 | 4 | 0 |
| 13,312 | 64 | 1,601 | 1,211 | 16 | 10 | 2 | 0 |
| 114,688 | 32 | 1,569 | 1,219 | 12 | 6 | 1 | 6 |
| 114,688 | 128 | 6,273 | 4,760 | 44 | 22 | 3 | 0 |
| 458,752 | 64 | 5,185 | 3,926 | 24 | 10 | 2 | 10 |
| 1,835,008 | 128 | 18,433 | 13,810 | 35 | 22 | 1 | 22 |

The largest trial's sole prime was 13,257,932,801 at \(j=85\). The direct CPU time averages 1,000 passes over those 22 labels. The sweep time includes its classification and excludes the independent controls. The timing ratio describes only this small implementation.

## Direction count at the target

For \(J=2^{33}\), at least \(662388488-386203538=276184950\) and at most \(694031743-386203538=307828205\) smooth survivors are in the upper band by the [population counts](grid_parallel_realnorm.md). The shared sweep visits \(B^2J+1>2^{110730970}\) directions since \(D>2^{332192811}\).

For comparison, the [individual Farey procedure](grid_circle_farey.md) visits between \(h^2/4\) and \(0.376h^2\) directions per label here, \(h=\lfloor n_j^{1/6}\rfloor\). Indeed, among the square of h by h positive integer pairs, the fraction with a common prime factor is at most \(\sum_p p^{-2}\le1/4+\pi^2/8-1<1/2\). At least \(\lfloor h/2\rfloor^2\) pairs are both even. Divide the coprime count by two up to the diagonal and endpoint corrections. At these sizes \(0.999(DJ^2/4)^{1/6}<h<1.001(DJ^2)^{1/6}\) and \(B^2J+1<1.003D^{1/3}J\). The separate sweeps therefore use **20,000 to 57,000 times** as many directions. These counts compare two infeasibly large geometric procedures. Each shared direction also entails the lattice calculation.

## Lower bound even if the planes are chosen adaptively

Fix any single surviving \(j>2^{32}\) in this band. Consider covering all real angles \(0<\theta<\pi/4\) on its circle by strips \(|ax+by-cj|<1\) with integer coefficients and \((a,b)\ne(0,0)\). Flip signs so \(c\ge0\). Put
\[
 \rho=\sqrt{D+j^{-2}},\quad \tau=1/j,\quad r=\sqrt{a^2+b^2},\quad
 X=\rho r,\quad \lambda=X-c,\quad \sigma=\max(\tau,\lambda).
\]
A strip meeting the circle has \(\lambda>-\tau\). After rotation its angles satisfy \(|X\cos\theta-c|<\tau\). Writing \(t=\cos\theta\) gives \(t\ge-1/2\), so the measure on the full circle is bounded by
\[
 \frac{4\sqrt2}{\sqrt X}
 \left(\sqrt{\lambda+\tau}-\sqrt{\max(\lambda-\tau,0)}\right)
 \le\frac{8\tau}{\sqrt{X\sigma}}.
\]
For the last step split at \(\lambda=\tau\), rationalizing the difference above that point.

First include **all** meeting strips with \(r\sigma\le A\). With \(k=\max(|a|,|b|)\) we have \(k\le Aj\) and \(8k\) normals per shell. For each normal, summing \(\sigma^{-1/2}\) over c costs at most \(2\sqrt j+2\sqrt{A/k}\). At most one integer c exceeds X, the nearest one below contributes at most \(\sqrt j\), and the others are bounded by summing inverse square roots of consecutive positive integers. Hence the entire angular measure of these strips is at most
\[
 \frac{64}{j\sqrt\rho}\sum_{k\le Aj}\sqrt{k}\left(2\sqrt j+2\sqrt{A/k}\right)
 \le\frac{128 A^{3/2}(j+1)}{\sqrt\rho}.
\]
Choose \(A=2^{-6}\rho^{1/3}j^{-2/3}\). This costs at most \((1+1/j)/4\), leaving length more than \(1/2\). Each remaining strip covers at most \(64/(\rho j)^{2/3}\). Consequently more than
\[
             (\rho j)^{2/3}/128>2^{110730951}
\]
planes are necessary. The proof applies to full angular coverage by these integer strips. It leaves open a method targeting only the unknown discrete solutions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqplanes.py
~~~
