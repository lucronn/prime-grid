# A random stride for the Gaussian parity query

Seven independent arithmetic progressions of length **8,388,608**
suffice to return a single genuine 100,000,001-digit prime with
probability **greater than 52.926258%**, provided one can evaluate
the required parity coefficients exactly. The test uses at most
**30 such queries**, followed by a separate primality proof if it
returns a number. The probability is over the starts and strides.
The bound assumes no independence of the prime events inside a progression.

This uses the [six-row Gaussian series and marginal bounds](grid_circle_cube.md).
The [fixed-stride calculation](grid_circle_windows.md) can share a
single cumulative count across adjacent positions. Here randomizing
the stride improves the pair estimate, while the query requires a
progression with a very large step. Efficient coefficient extraction
and practical proof at prize size are both open.
[Arithmetic checks and small replay](grid_circle_stride.py)

## The random progression

Take
\[
 q=9240,\quad \varphi(q)=1920,\quad X=2^{332192797},\quad
 H=X/64,\quad L=2^{23},\quad D=H/2^{34}.
\]
Choose A uniformly from \(X,\ldots,X+H-1\) and B independently
from \(1,\ldots,D\). Use
\[
             n_i=17+q(A+iB),\qquad 0\le i<L .
\]
All entries are strictly between \(qX\) and \(2qX\) since \(LD=H/2048\).
The base-ten logarithms of the two endpoints are approximately
100000000.20619 and 100000000.50722. Entries are distinct and 17 modulo 24.

A mark means an odd number of positive representations
\(x^2+y^2=n_i\) with x odd. Every prime is marked. A composite
mark requires \(n_i=p h^2\) with p prime and \(h>1\). For fixed B,
the start variable gives H consecutive indices. Thus the
[common prime and square-tail bounds](grid_circle_cube.md) apply at
each i. The replay rounds outwards to
\[
 a=2.09003687\cdot10^{-8}\le\Pr(n_i\text{ prime})
 \le b=2.0900488\cdot10^{-8},\qquad
 \Pr(n_i\text{ composite and marked})\le f=4.755\cdot10^{-10}.
\]
The same upper bound b applies per index to any consecutive interval
of at least H indices in this range. Its prime-counting estimate
uses the same worst endpoint errors divided by the interval length.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

## Counting two primes using one free variable

For \(i<j\), put \(d=j-i,\ U=A+iB\). The possible U lie in
a consecutive interval of length \(H+i(D-1)\le H(1+2^{-11})\).
At most \(H(1+2^{-11})b\) values give a prime \(p=17+qU\).
For each such U, extend the possible B to the whole range
\(1\le B\le D\). The second entry is \(p+qdB\).
Since \(p>qd\), the class p modulo qd is reduced. The
Brun–Titchmarsh inequality on \((p,p+qdD]\) bounds its prime count by
\[
 \frac{2Dqd}{\varphi(qd)\log D}
 =\frac{2Dq}{\varphi(q)\log D}\ C(d),\qquad
 C(d)=\prod_{\substack{\ell\mid d\\\ell\nmid q,\ \ell\text{ prime}}}
                     \frac{\ell}{\ell-1}.
\]
Each pair \((U,B)\) fixes A. Multiplying the two bounds and dividing
by HD counts the joint event directly.
[Montgomery and Vaughan, *The large sieve*](https://doi.org/10.1112/S0025579300004708)

Write P for the number of primes. In the sum for \(E[P(P-1)]\),
each squarefree \(r\) coprime to q contributes \(1/\varphi(r)\)
to \(C(d)\) whenever \(r\mid d\). For each i there are at most
\(\lfloor i/r\rfloor+\lfloor(L-1-i)/r\rfloor\le L/r\)
other j in its residue class. Therefore
\[
 \frac1{L^2}\sum_{i\ne j}C(|j-i|)
 \le\prod_{\ell\nmid q,\ \ell\text{ prime}}
       \left(1+\frac1{\ell(\ell-1)}\right)
 \le\exp\left(\sum_{k\ge13}\frac1{k(k-1)}\right)=e^{1/12}.
\]
Using \(q/(\varphi(q)\log X)<b\), this gives
\[
 E[P(P-1)]\le L^2 b^2\,
 2(1+2^{-11})e^{1/12}\frac{\log X}{\log D}
 <2.2L^2b^2 .
\]
The coefficient before rounding is below 2.174870.

## One output

Let F count composite marks. Since
\(\mathbf1_{P=1}\ge P-P(P-1)\) and \(\Pr(F>0)\le Lf\),
\[
 \Pr(P=1,F=0)\ge s=La-2.2L^2b^2-Lf>0.10370996,\qquad
 u=Lf=0.003988783104 .
\]
Check batches in order, skipping an even number of marks. Descend
only in the first odd batch and always return a mark from it.
A good batch with one prime and no composite marks necessarily
returns a prime. A composite return requires at least one
composite mark. If g and c are the actual per-batch probabilities
of returning a prime and a composite respectively, then
\(g\ge s,\ c\le u\). With seven independent batches the probability
of returning a prime is
\[
 \frac{g}{g+c}\left(1-(1-g-c)^7\right)
 \ge\frac{s}{s+u}\left(1-(1-s-u)^7\right)>0.52926258 .
\]
The expression increases in g and decreases in c, the latter
also evident from \(g\sum_{k=0}^6(1-g-c)^k\).

## One coefficient per branch

Let \(G(z)\) have binary coefficient at t equal to the Gaussian
mark at \(17+qt\). For a progression starting at a, with length
\(2^r\) and step B, read
\[
 [z^{a+(2^r-1)B}]\ G(z)(1+z^B)^{2^r-1}.
\]
Over the binary field,
\[
 (1+z^B)^{2^r-1}=\prod_{j=0}^{r-1}(1+z^{2^jB})
                 =\sum_{i=0}^{2^r-1}z^{iB}.
\]
Removing the last binomial while retaining the coefficient index
queries the upper half. If it is even, the lower half is odd, and
the index decreases by \(2^{r-1}B\). After 23 cuts the surviving
single index is marked. Seven initial queries plus these cuts
bound the total by 30.

## Scaled checks

For every queried subinterval the replay compared the six-row
shifted product with a direct sum over independent prime and
prime-times-square flags. The first test also used the HTML
visualizer's progression sieve. Each returned number was checked
by FLINT and three direct norm counts. The smaller control uses a
wider relative stride range to exercise eight strides. The second
keeps \(LD/H=2^{-11}\) as at prize size.

| X | L | D | Seed | Batches | Queries | Even | Prime outputs | Composite outputs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(2^{15}\) | 32 | 8 | 2310 | 140 | 425 | 83 | 56 | 1 |
| \(2^{22}\) | 8 | 4 | 9699690 | 21 | 60 | 8 | 13 | 0 |

The replay evaluated all 161 batches for coverage. Selecting only the
first odd batch in each group of seven returned 22 primes and left
one group empty. These scaled outcomes check the implementation.
The prize-size bound follows from the estimates above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_stride.py
~~~
