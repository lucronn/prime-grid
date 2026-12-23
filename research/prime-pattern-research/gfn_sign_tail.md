# How much can all the quadratic signs change a GFN survival product?

## Scope and result · December 21, 2026

This is the analytic test in the [ranking protocol](gfn_sign_ranking.md).
Take \(N=(256D)^{2^{23}}+1\) on the [primitive grid](gfn_doubled_order.md),
\(A=2^{24}, X=2^{79}\) and \(Y=\sqrt N\). The calculation works for
any finite \(Y\ge2^{256}\). For each prime \(X\le q=1+Ak<Y\)
write \(\epsilon_q=(-1)^k(D/q)\). The [fixed-sign model](gfn_sign_prefix.md)
preserves all actual quadratic characters and puts uniform independent
lifts above them at fresh primes. The conditional strike probability
is \(1/k\) on a positive sign, zero on a negative one. The random-unit
reference has strike probability \(1/(2k)\).

Assume GRH for the primitive Dirichlet twists specified below. Uniformly
for every such D, the **actual signs** satisfy
\[
 \left|\sum_q\log(1-\epsilon_q/(2k-1))\right|<.000072133 .
\]
The product inside this log sum is exactly the ratio of the two
modeled survival products. The bound is simultaneous over the grid.
The GRH statement uses no independence of signs and no prime labels.

For a probability model calibrated directly to that ratio, even
using the optimistic reference \(1.781072417990198\cdot79/332192807\)
and perfect knowledge of all these signs, a union bound for 15
positions gives **less than .000006354** gross. This requires the
stated per-position ceiling after selection. There is no theorem
here equating a survival product to prime probability. The bound
concerns this weighted statistic, leaving other uses of D, correlations
of the higher lifts, and other kinds of selectors open.

## Projecting the progression

Let d be the odd squarefree kernel of D. For q in the progression,
quadratic reciprocity gives \((D/q)=(q/d)\), since two is a square
and \(q\equiv1\bmod4\). Average the characters \(\xi\bmod 2A\)
with \(\xi(1+A)=-1\), multiplied by the Jacobi character
\((\,\cdot\,/d)\). Character orthogonality gives
\[
 E_\xi \chi(n)=
 \left(\frac n d\right)
 \bigl({\bf1}_{n\equiv1\bmod 2A}-{\bf1}_{n\equiv1+A\bmod 2A}\bigr).
\]
Indeed the two classes form the kernel of reduction modulo A,
and the ratio of any two selected characters is trivial there.
Every selected character is primitive at \(2A\) by its value on
\(1+A\), and the odd factor is primitive by squarefreeness.
Thus each twist is primitive and nonprincipal with conductor
\(f=2Ad<2^{57}\). GRH is needed only for these twists.

For \(k\ge K=2^{55}\) the difference between \(1/(2k-1)\)
and \(A/(2q)=1/(2k+2/A)\) is at most \(1/k^2\). The remainder
in the logarithm after the linear term is at most
\(1/[2(2k-1)(2k-2)]\). Summing over **all** integers k costs
at most \(2/(K-1)\). It remains to bound
\(\frac A2\sum_q\epsilon_q/q\).

## Smooth explicit formula

Set \(h=10^{-6}\). Let \(R_Z(v)\) be zero for \(v\le\log Z\),
rise linearly to one over length h, and stay one thereafter.
Use \(w=R_X-R_Y\) and
\[
 F(s)=\int_0^\infty w(\log t)\,\frac{t^{s-2}}{\log t}\,dt .
\]
The support is compact and bounded away from one. Integration
by parts twice in log coordinates gives decay \(O((1+|\Im s|)^{-2})\)
on any fixed strip, since the first derivative has bounded
variation. Applying Mellin inversion to \(-L'/L\) yields
\[
 \sum_n\frac{\Lambda(n)\chi(n)}{n\log n}w(\log n)
   =-\sum_{\rho}F(\rho)-\sum_{j\ge0}F(-\kappa-2j),
\]
where \(\kappa\) is the parity and \(\rho\) runs over nontrivial
zeros with multiplicity. The character is nonprincipal.

For \(\Re s<1\) separate the two ramps, using
\(1/\log t=\int_1^\infty t^{1-u}du\). The contribution at Z is
\[
 \int_1^\infty Z^{s-u}
      \frac{e^{h(s-u)}-1}{h(s-u)^2}\,du .
\]
At \(\rho=1/2+i\gamma\) with \(r=|1-\rho|\), the absolute value
is at most
\[
 \frac{1}{\sqrt Z\log Z}\min\{1/r,2/(h r^2)\}.
\]
Use either the integral of the exponential or its two endpoints.
Summing the trivial zeros costs at most
\(1/[Z\log Z(1-Z^{-2})]\) at that endpoint.

For detail on the contour, start at real part 2. Write
\(H(s)=(f/\pi)^{(s+\kappa)/2}\Gamma((s+\kappa)/2)L(s,\chi)\).
In the logarithmic derivative of its Hadamard product the real
constant after combining the convergence corrections vanishes
by the functional equation on the central line away from zeros.
At \(2+it\) this implies \(O(\log(f(|t|+2)))\) zeros per unit
band by positivity, the gamma estimate and absolute convergence.
Choose heights in each outer unit band separated from all zeros
by a sufficiently small constant divided by that logarithm.
Subtracting the derivative at \(2+it\) in the Hadamard formula
then gives \(O_M(\log^2(f(|t|+2)))\) on the horizontal segments
to \(-M-1/2\), since the distant differences sum with inverse
square weights. Their integrals tend to zero. On this left line,
for positive integer M, the functional equation, reflection and
absolute convergence on the right give logarithmic growth in
\(f(M+|t|+2)\) for \(L'/L\). The separated endpoint bound there is
\(2Z^{-M-3/2}/[h\log Z((M+3/2)^2+t^2)]\). The left integral
vanishes as M increases.

## Bounding the zeros with a finite integral

For real \(s>1\) put
\[
 D_\chi(s)=\Re H'(s)/H(s)
  =\sum_\rho\frac{s-1/2}{(s-1/2)^2+\gamma^2}.
\]
For \(s\ge2\), bound \(|L'/L|\) by
\(\sum_{n\ge2}\log n/n^2\le(\log2)/4+(1+\log2)/2<1.2\).
Use \(\psi(x)\le\log x\) for the digamma function.
Then \(D_\chi(2)<22\) and for \(u\ge\sqrt2\),
\(D_\chi(1/2+\sqrt{1/4+u^2})\le22+\frac12\log(2u)\).

Take \(T=4\cdot10^7,\ c=\arctan(Th/2)\).
For \(r\le 2/h\) use \(\arctan(T/r)\ge c\).
For larger r use monotonicity of \(r\arctan(T/r)\).
Together these give
\[
 \min(1/r,2/(hr^2))\le c^{-1}\int_0^T\frac{du}{r^2+u^2}.
\]
Below \(\sqrt2\) the summed integrand is at most
\(1.5D_\chi(2)/(1/4+u^2)\), by comparing each term at 2.
Above it the sum equals \(D_\chi(1/2+z)/z\) with
\(z=\sqrt{1/4+u^2}\). Replacing z in the denominator by u
and extending the upper integral down to 1 gives
\[
 C=\frac{66\arctan(2\sqrt2)+(22+\frac12\log 2)\log T+
                   \frac14(\log T)^2}{c}
 <360.990062 .
\]
Averaging the normalized characters costs no extra factor.

## Recovering sharp endpoints and rational primes

First project, then remove the two ramps from the prime terms.
Each transition strip contains at most \(Z(e^h-1)/A+1\)
progression integers. After scaling by \(A/2\) both together
cost at most \(e^h-1+A/X\). A square \(p^2\) contributes only
if \(p^2\equiv1\bmod A\). There are four classes for p.
Bound the sum of reciprocal squares in each by
\(1/X+1/(A\sqrt X)\) using spacing, then multiply by \(A/4\).

For powers of exponent at least three split the bases at
\(B=X^{1/3}\). For each base up to B the geometric sum starting
at its first qualifying power, weighted by reciprocal exponent,
is at most \(2/(3X)\). For larger bases summing from exponent
three costs in total at most \(1/[3(B-1)^2]\) by integral
comparison. Their combined scaled charge is below \(3A/(2B^2)\).

| Contribution after scaling | Upper bound |
| --- | ---: |
| Nontrivial zeros at X | .000071129174 |
| Trivial zeros at X | 2.535e−19 |
| Both zero sums at Y, using \(Y\ge2^{256}\) | 5.016e−32 |
| Two endpoint strips | .000001000001 |
| Squares | 1.287e−12 |
| Higher powers | 3.521e−9 |
| Local log corrections | 5.552e−17 |

The [160-bit ball check](gfn_sign_tail.py) obtains
.000072132695869234 as an outward ceiling before rounding
the individual entries. It also checks the log correction at
100 signed positions. Exact cyclotomic cancellation over the
group generated by −1 and 5 verified 504 unit projections
for A from 8 to 256 and 33,264 twists including nonunits.
Independent arithmetic checked the projections, 184 kernel
inequalities and the final ceiling.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_sign_tail.py
~~~

One low-priority M4 run used .10 CPU / .14 wall seconds,
peak RSS 33,619,968 bytes. The independent calculation used
.05 CPU / .07 wall seconds, peak RSS 16,908,288 bytes.
The prime discovery invoice receives zero savings. The next
test allows more than one binary lift at each progression prime.
