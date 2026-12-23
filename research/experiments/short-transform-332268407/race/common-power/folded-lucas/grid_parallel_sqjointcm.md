# An exact Euler product test for primes one above a square

Let \(E(t)=\prod_{j\ge1}(1-t^j)\). For **every positive integer k**,
\[
 \boxed{\ [t^k]E(t)^2E(t^2)^2=2(-1)^k
       \quad\Longleftrightarrow\quad
       k\text{ is a square and }4k+1\text{ is prime}.\ }
\]
The coefficient with the opposite sign has a complete description too. It occurs exactly when \(4k+1=25p\) for a prime \(p\ne5\) one above an even square. Thus for the [fixed grid](grid_parallel_sqtheta.md) the exact target is the integer 2 at \(k=(Y/2)^2\).

I checked all 262,143 positive indices below \(2^{18}\). The exact product identified 113 primes and 33 opposite-sign composites. The signed test reduced modulo a power of two has a limitation. A verified 343-digit composite matches the required half-coefficient through **513 bits**. The [unweighted count modulo 12](grid_parallel_sqjointtwelve.md) gives a different, distributional guarantee on a fresh randomized grid.

[Replay](grid_parallel_sqjointcm.py) · [High-precision counterexamples](grid_parallel_sqjointcmalias.py) · [Level 32 newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/32/2/a/a/)

## Coefficients as signed circle sums

Let \(A(n)=[q^n]\,q E(q^4)^2 E(q^8)^2\). Jacobi's identities give
\[
 E(t)^2 E(t^2)^2
   =\left(\sum_{i\ge0}(-1)^i(2i+1)t^{i(i+1)}\right)
    \left(\sum_{j\in\mathbf Z}(-1)^j t^{j^2}\right)
\]
since the factors are \(E(t^2)^3\) and \(E(t)^2/E(t^2)\). Thus \(A(n)\) sums \(\chi_{-4}(x)(-1)^{y/2}x\) over \(x^2+y^2=n\) with x positive odd and y signed even. Here \(\chi_{-4}(x)=(-1)^{(x-1)/2}\). For \(n=4k+1\) nonsquare the sign \((-1)^{y/2}=(-1)^k\) is fixed, so
\[
                 S(n)=(-1)^k A(n)/2
                   =\sum_{x,y>0}\chi_{-4}(x)x
\]
with x odd on the same circle.

For a Gaussian integer with odd real and even imaginary parts put
\[
                \rho(x+iy)=\chi_{-4}(x)(-1)^{y/2}(x+iy).
\]
This is invariant under negation and multiplicative. The real parts multiply modulo four and the imaginary half-coordinates add modulo two. The sum over all Gaussian allocations at norm n gives \(A(n)\), since conjugate imaginary parts cancel. The sign convention selects each ideal once.

A prime three modulo four with odd exponent makes the coefficient zero. With even positive exponent its local factor has magnitude at least three. For a split prime \(p=a^2+b^2\) with a positive odd and b positive even, write \(\alpha=\rho(a+ib)\) and \(\beta=\bar\alpha\). The local factor at \(p^e\) is the Lucas number
\[
 U_{e+1}=(\alpha^{e+1}-\beta^{e+1})/(\alpha-\beta),\quad
 U_1=1,\quad U_2=\alpha+\beta=\pm2a.
\]
The parameters are coprime since \(p\nmid 2a\), the discriminant is negative, and the ratio is not a root of unity. Indeed the four Gaussian units would require a zero coordinate or equal absolute coordinates.

## Controlling the exceptional local factors

Apply Theorem 2.2 and Lemma 2.1(1) of Balakrishnan, Craig, Ono and Tsai to the Lucas pair. Their parameters are the trace and the norm p, corresponding to weight two. A unit term with index \(j>2\) has no primitive divisor. In the classification, for an even nonzero trace and odd prime norm one modulo four, the sole remaining possibility is \(j=3,\ p=(2a)^2+1\). [Variants of Lehmer's speculation for newforms, p. 7](https://arxiv.org/pdf/2005.10354#page=7) · [Primitive divisor theorem](https://doi.org/10.1515/crll.2001.080)

Now \(3a^2-b^2=-1\), so \((2b-1)(2b+1)=3p\). The smaller factor is at least three, forcing \(b=2,\ a=1,\ p=5\). Indeed \(U_3=-1\) there.

By the Lucas recurrence with even trace and odd norm, \(U_j\) is odd exactly for odd j. If \(|U_j|=2\) with \(j=2r>2\), the identity \(U_{2r}=U_r(\alpha^r+\beta^r)\) has an even second factor. Hence \(|U_r|=1\), r is odd and \(r>1\). The unit classification forces \(r=3,\ p=5\), but \(|U_6|=22\). Therefore a local factor of magnitude two requires \(e=1,\ a=1\).

A product of magnitude two now has one prime \(p=1+4u^2\) to exponent one, optionally accompanied by \(5^2\) for \(p\ne5\). The prime alone gives \(k=u^2\) and coefficient \(2(-1)^u\). In the other case \(k=25u^2+6\) has the same parity, while the factor at \(5^2\) reverses the sign. This proves both directions including nonsquare k.

## What five bits detect

For positive \(Y\) divisible by eight, \(n=1+Y^2\), let C count the positive representations with x odd and \(C_2\) count those with \(y=4\bmod8\). In each representation choose the sign of x making it one modulo four. Reducing \(x^2=1+Y^2-y^2\) modulo 64 gives this signed x equal to \(-7\bmod32\) at depth two and \(1\bmod32\) otherwise. Therefore
\[
                       S(n)=C-8C_2\bmod32 .
\]
A pass \(S=1\bmod32\) forces C odd. By [Gaussian factorization](grid_parallel_sqjointlevels.md), \(n=p h^2\) with p prime, \(p=1\bmod8\), \(t=v_p(h)\) even. Put \(f_q=v_q(h)\) for \(q\ne p\). Define
\[
 C=(1+t)\prod_{q\ne p,\ q\mid h}(1+2f_q),\quad
 H=(1+t)\prod_{q\ne p,\ q\mid h,\ q=1\bmod8}(1+2f_q).
\]
Then \(C_2=(C-H)/2\). Start with \(1+iY\) and count allocations with a strict majority of the original orientation at p. Flipping one Gaussian factor over a prime q multiplies by a ratio whose imaginary part is \(4\bmod8\) for \(q=5\bmod8\) and zero for \(q=1\bmod8\). Its real part is odd. Thus only the first kind toggles membership in the second group. In the signed count \(C-2C_2\), the alternating sum of \(2f_q+1\) choices at each such q is one. The other choices contribute their full counts, proving the formula.

The replay enumerates all partitions of \(\Omega(h)=t+\sum f_q\) through six, with both prime types at every part. For \(1\le\Omega(h)\le5\) none have \(4H-3C=1\bmod32\). At six the only possible exponent lists are \((1,1,1,1,1,1),(1,1,2,2),(1,2,3),(1,5)\), all with \(t=0\). Every passing composite therefore has at least **13 prime factors with multiplicity**.

## A 513-bit false hit with exactly 13 prime factors

Take \(h=5\cdot13\cdot17\cdot29\cdot37\cdot53=62840245\). The product of the six oriented Gaussian factors listed in the replay is \(g=2889-7382i\). Write \(g^2=U+iV\) and \(D=\prod_q(3a_q^2-b_q^2)\). At
\[
 Y_0=22236510393293032,\qquad Y=Y_0+8h^2 j
\]
we have \(g^2\mid 1+iY\). When \(p=(1+Y^2)/h^2\) is prime and exceeds h, all 729 representations give
\[
 S=D(U+VY)/h^2=S_0+8VDj,\quad
 S_0=24061460636792865 .
\]
Indeed the core has real part one modulo four, and the square factors contribute their \(U_3\) terms. Here \(V=-42653196\), \(D=-100179651\), and \(\nu_2(8VD)=5\). Hence one residue class of j attains \(S=1\bmod 2^K\) for each \(K>5\), subject to the prime-core condition.

For \(K=512\) take the least nonnegative solution modulo \(2^{507}\) plus \(171\cdot2^{507}\). FLINT proved the 1,087-bit core prime. Direct Gaussian enumeration found 729 distinct positive points, \(C_2=363\), and \(\nu_2(S-1)=513\). Three more cases attained exact valuations 65, 128 and 256. These examples use small divisors and address the general signed rule. The prize-scale wheel excludes them.

## The complementary weighted series

On \(n=17\bmod24\), put \(B(n)=\sum\chi_{12}(x)\chi_{-3}(y)y\) over positive odd-first representations. Its exact generating series is
\[
 B(n)/4=[u^{(n-17)/24}]
               E(u)E(u^2)^2 E(u^8)^2/E(u^4).
\]
For the x coordinate this follows from the pentagonal theorem with \(x=|6j+1|\). For \(y=4v\), sum over signed \(v=3j+1\). The identity
\[
 \sum_{j\in\mathbf Z}(3j+1)w^{3j^2+2j}=E(w)^2E(w^4)^2/E(w^2)
\]
follows by taking \(z\,d/dz\) of the quintuple product in the convention
\[
 \sum_j Q^{j(3j-1)/2}z^{3j}(1-zQ^j)
 =\prod_{r\ge1}(1-Q^r)(1-zQ^{r-1})(1-Q^r/z)
                (1-Q^{2r-1}z^2)(1-Q^{2r-1}/z^2).
\]
Substitute \(Q=w^2,z=w\) after differentiating. On the left pair the second terms by \(j\mapsto-j-1\). On the right only differentiation of \(1-Q/z^2\) survives. Divide both sides by two and use \(w=u^2\).

For primitive representations, the [local factors of \(2B\)](grid_parallel_sqjointcmcheck.md) give
\[
 \nu_2(A)=1+\nu_2(C),\quad
 \nu_2(B)=\nu_2(C)+\sum_{\substack{p^e\parallel n,\ e\ \mathrm{odd}\\p=2\bmod3}}
                                      \nu_2(b_p)
\]
where \(p=a_p^2+b_p^2\), \(b_p\) even. In either Lucas product an odd index contributes an odd factor. At an even index j the valuation is \(\nu_2(j)+\nu_2(\Re\alpha)\). This follows by splitting off the odd index, then doubling repeatedly. The real part of an odd power has the same valuation as the original real part by binomial expansion. Each even power has odd real part. In the B product the real part is even exactly when the character rotates the Gaussian prime by a quarter turn, at \(p=2\bmod3\). This proves the formulas. For odd C the unique odd prime exponent is above \(p=17\bmod24\). Thus \(\nu_2(B)\) recovers the [first odd group](grid_parallel_sqjointlevels.md) without reading every group separately.

The replay matched these identities on 5,103 eligible numbers below \(2^{20}\), including 1,296 primes. The Mersenne-modulus version has [sharp size bounds](grid_parallel_sqjointcmcheck.md). The [digit-split bound](grid_parallel_sqjointcmread.md) limits general linear readers of the B series.

## Cost of the exact coefficient

On all \(1\le k<2^{18}\), Euler products, a single Jacobi product and direct shared addition gave identical coefficients. On the 511 square indices alone a separate circle scan also agreed. Median local CPU times were respectively 14.038, 10.643, 1.496 and 6.487 ms. Direct FLINT primality on those 511 numbers took 0.041 ms. A separate Lucas check covered 163,875 local terms.

For the fixed 700,750,247 candidates one can test \(A(n)=2\) modulo a uniformly selected 192-bit prime. Every nonzero difference has magnitude below \(2^{332192877}\) by the signed sum, hence at most 1,739,229 distinct divisors of that size. The bounds \(x/\log x<\pi(x)<1.25506x/\log x\) at the two interval endpoints give union probability below \(7.0\cdot10^{-41}\) of any false pass. A deterministic order proof is still required after that randomized shortcut. [Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807)

The smallest target index exceeds \(2^{332192816}\). Even an individual walk from i equal to one to the square root of that index takes over \(2^{166096408}\) iterations. The exact coefficient characterization has yet to yield an affordable extraction algorithm.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointcm.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_sqjointcmalias.py
~~~
