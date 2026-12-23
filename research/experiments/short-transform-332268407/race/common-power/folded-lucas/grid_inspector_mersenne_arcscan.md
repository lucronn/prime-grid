# Skipping dyadic square-root rows in the Mersenne line sweep

For \(N=2^n\), enumerate odd positive pairs
\[
       C^2+D=0\bmod 2N^2,\quad D\le7N,\quad C\le H.
\]
The algorithm below takes \(\widetilde O(N^{31/33}+H/N)\)
bit operations and polynomial space for H of polynomial bit length
in n. Here the tilde suppresses polynomial factors in n.
For \(n=2m,\ H=2^{P/2+m+2}\) the balance \(m\approx33P/190\)
gives exponent \(31P/95\) for this pair list.

Recovering the [line directions](grid_inspector_mersenne_lines.md)
requires additional work. A separate quartic argument below
enumerates the directions directly in
\(\widetilde O(2^{P/3-P/2428032})\) asymptotically.
Both bounds remain exponential. The latter uses an asymptotic
Weyl estimate. A [finite calculation](#finite-strides-for-the-median-grid)
with different parameters bounds the median sweep by
\(2^{145013574}\) times a polynomial cost.
[Reduced replay](grid_inspector_mersenne_arcscan.py)

## An exact quadratic on each row

Put \(T=2^{\lfloor(n-4)/33\rfloor}, R=T^{11}, B=N/R\).
Assume \(T\ge2\), handling smaller sizes directly.
Write \(D=d+Bz\) with \(0<d<B,\ d=7\bmod8,\ 0\le z<7R\).
Let r be the root of \(-d\) modulo \(2N^2\) that is one modulo
four, taken modulo \(N^2\). All C occur as the two signs of
\[
     f(z)=r-\frac{Bz}{2r}-\frac{B^2z^2}{8r^3}\pmod{N^2}.
\]
Fractions use inverses of odd denominators after extracting powers
of two. Indeed the cross and fourth powers after squaring have
valuations at least \(3\log_2 B-3\) and \(4\log_2 B-6\), both at
least \(2n+1\). Odd square roots are unique up to sign modulo
\(N^2\) by the valuations of their sum and difference.

The quadratic coefficient of \(f/N^2\) modulo one is
\(a=-r^{-3}/(8R^2)\). Its numerator is uniform among residues three
modulo four as d traverses the rows. In fact r modulo \(B/2\)
traverses the residues one modulo four bijectively by squaring
and negating modulo B. Also \(16R^2\mid B\), and inversion and
cubing permute these units.

## Flattening most rows

Write \(\|x\|\) for distance to an integer. On each row try
\(1\le k\le K=T^8\) for \(\|ak^2\|\le\rho=T^{-6}\).
At most \(O(T^{-2})\) of the rows lack such a stride.

To see this, couple a uniform real U modulo one to its nearest
grid value a. The change in \(Uk^2\) is at most
\(K^2/(4R^2)=\rho/4\). Count the events
\(\|Uk^2\|\le\rho/2\), whose expected number is \(K\rho\).
Conditional on the kth event, \(U=(j+t)/k^2\) with j uniform
modulo \(k^2\) and \(|t|\le\rho/2\). For \(i\le k\), the conditional
probability of the ith event is at most
\(\rho+\gcd(i,k)^2/k^2\) by equal spacing at each fixed t.
The variance is therefore at most
\[
 2\rho\sum_{k\le K}\sum_{i\le k}\gcd(i,k)^2/k^2
 \le 2\rho\sum_{k\le K}\sum_{j\mid k}1/j\le4\rho K .
\]
Chebyshev's inequality proves the claim. Search bad rows directly.

For each successful stride, split the row into progressions of
length at most \(J=T^2\) with step k. There are \(O(R/J+K)\)
runs. In the run variable replace the quadratic coefficient by
its centered residue and approximate that quadratic by the line
through its two endpoints. In units of \(N^2\) the error is at
most \(\rho J^2/4\). Widen the search interval by this amount.
An affine progression in a modular interval can be counted by the
difference of two floor sums, computed by Euclidean division.
Bisect only nonempty subintervals to emit the positions. Check
both exact root signs and emit every requested representative.
Stride searches, runs and direct bad rows cost
\(\widetilde O(N/T^2)\) in total before the retrieved positions.

## Bounding the widened output

For any \(0<\lambda<1/4\), the number of row positions satisfying
\(\|f(z)/N^2\|\le\lambda\) is
\(O(N(\lambda+T^{-2}))\).
Increase \(\lambda\) to at least \(T^{-2}\), using the trivial
bound if necessary. With \(e(x)=\exp(2\pi i x)\), let
\(S_h=\sum_{z<7R}e(hf(z)/N^2)\).
For \(1\le h\le T^2\), squaring and grouping by the index gap gives
\[
 |S_h|^2\le 7R+2\sum_{j=1}^{7R-1}
                   \min(7R,1/(2\|2hja\|)).
\]
Here \(2hja\) is uniform on a translated grid of size
\(2R^2/\gcd(2hj,2R^2)\ge R/(7T^2)\).
Summing inverse distances from zero on that grid, with the nearest
two terms capped at \(7R\), bounds each mean by
\(O(T^2+\log R)\). Hence the row mean of \(|S_h|\) is
\(O(T\sqrt R)\).

The Fejér kernel of order \(L=\lfloor1/(2\lambda)\rfloor\),
\(L^{-1}|\sum_{i<L}e(ix)|^2\), is at least \(4L/\pi^2\)
on this interval and its Fourier coefficients are at most one.
The mean count is \(O(R/L+T\sqrt R)=O(R(\lambda+T^{-2}))\).
This proves the bound after summing over rows.
The affine filter retrieves only positions within
\(H/N^2+O(T^{-2})\), so the claimed work follows.
For \(H\ge N^2/4\) direct scanning with all representatives
also satisfies it.

## Going directly through the directions

Use the line sweep with
\[
 m=\left\lceil\frac{P/2+2}{3-1/33723}\right\rceil,\quad
 t=\lfloor(m-16)/33723\rfloor,\quad S=2^t,\quad N=2^{2m},
 \qquad A\ge4m+1.
\]
At levels \(\ell<m-t\) the original line estimate costs
\(O(N/S)\) visits. For higher levels fix odd v below \(2^\ell\)
and write \(u=u_0+2^b z\), \(0<u_0<2^b\) odd,
\(b=\ell-6744t\). There are \(S^{6744}\) z per row.
Use \(N'=2^{m+\ell}\) and \(H_\ell=2^{P/2+\ell+2}\).

The root of \(-u^2-6v^2\) modulo \(2(N')^2\) is a quartic in z
modulo \((N')^2\). Start with the constant root, then set each
coefficient by canceling the corresponding degree of the squared
polynomial plus \(u^2+6v^2\), dividing by twice the odd root.
The coefficient of degree j has valuation at least
\(jb-(2j-1)\) for \(1\le j\le4\) by induction. All remaining
terms after squaring have valuation at least \(5b-8\), sufficient
since \(5b-2(m+\ell)\ge m-33723t\ge16\).

For fixed degree \(j=2,3,4\) and every real a, there exists
\(1\le k\le K\) with \(\|ak^j\|\le K^{-\delta}\) for all sufficiently
large K when \(\delta<1/(2^{j-1}+1)\).
For completeness, choose \(\delta'>\delta\) below the same threshold.
If there is no hit, Erdős–Turán discrepancy with cutoff
\(K^{\delta'}\) forces some \(h\le K^{\delta'}\) with
\(\left|\sum_{k\le K}e(hak^j)\right|\gg K^{1-\delta}/\log K\).
Approximate ha by a reduced fraction of denominator
\(q\le K^{j-1+\delta'}\) with error at most
\(1/(q\lfloor K^{j-1+\delta'}\rfloor)\) by Dirichlet.
If \(q\le K^{1-\delta'}\), take \(k=hq\), giving error
\(O(K^{-\delta'})\). Otherwise the classical Weyl inequality
bounds the sum by
\[
 O_\epsilon\left(K^{1+\epsilon}
 (1/q+1/K+q/K^j)^{1/2^{j-1}}\right),
\]
a contradiction for small enough \(\epsilon>0\).

Take nominal lengths \(S^{a_j}\) with
\((a_4,a_3,a_2,a_1)=(6744,182,11,1)\).
At degree j try all strides up to \(K=S^{a_j-a_{j-1}}\).
Use the best one for the leading coefficient divided by \((N')^2\).
Since
\[
           a_j-a_{j-1}>(2^{j-1}+1)(ja_{j-1}+1),
\]
a fixed admissible \(\delta\) makes the error from dropping
the centered leading term at most \(1/S\) on runs of length
\(S^{a_{j-1}}\). Translation leaves the leading coefficient
unchanged. Short last runs retain the full stride budget.
Repeat through degree one. Each node makes at most twice as many
children as its stride budget. The products telescope, giving
\(O(S^{6744}/S)\) work per row up to polynomial factors before
retrieval. At every finite size the actual dropped error can be
used, preserving correctness even below the asymptotic threshold.

The final filter admits only roots within
\(H_\ell/(N')^2+6/S\) of zero modulo one. By the preceding row
count, the number of distinct D at that level is
\[
 O\left(H_\ell/N'+N'/S+(N')^{31/33}\right)=O(N/S).
\]
Indeed \(3m-P/2\ge t+2\) and \(\ell\ge m-t\), so there are also
only constantly many C representatives per root. A positive
direction representing D gives an ideal of norm D in
\(\mathbf Z[\sqrt{-6}]\), so there are at most \(\tau(D)\)
directions. Since \(\tau^4\le\tau_{16}\) by the prime-power
inequality \((1+x)^4\le1+15x\) for \(0\le x\le1\), summing ordered
16-factor products gives
\(\sum_{D\le7N}\tau(D)^4=O(N(1+\log N)^{15})\).
Hölder bounds the retrieved directions by
\(\widetilde O(N/S^{3/4})\). Check the actual level, coprimality,
root bound and the original line recovery on each retrieval.
Here \(t=P/202336+O(1)\) and
\(2m-3t/4=P/3-t/12+O(1)\), giving the stated exponent.

## Finite strides for the median grid

We can give an explicit bound at \(P=435043069\), avoiding
unspecified constants in the Weyl estimate. Change the nominal
length exponents to \((a_4,a_3,a_2,a_1)=(6164,150,9,1)\). Set
\[
 d_0=5a_4+3=30823,\quad
 m=\left\lceil\frac{P/2+2}{3-1/d_0}\right\rceil=72507963,\quad
 t=\lfloor(m-16)/d_0\rfloor=2352,\quad S=2^t.
\]
The nominal count \(2^{2m}/S=2^{145013574}\) is within 22 bits
of the [proved lower bound on the list](grid_inspector_mersenne_spread.md#the-counts)
on this grid before extra odd primes. Each unit in this work
estimate can require polynomially many bit operations. The list
itself is far too large to process.

### A small fractional power with explicit constants

At degree \(j=2,3,4\) write
\[
 K=S^{a_j-a_{j-1}},\qquad R=S^{j a_{j-1}+1},
 \qquad s=j-1,\qquad X=RK^s .
\]
For every real \(\alpha\) there is \(1\le k\le K\) with
\(\|\alpha k^j\|\le1/R\) at these parameters.

Suppose otherwise. Put \(U_h=K^{-1}\sum_{k=1}^K e(h\alpha k^j)\).
Use the trigonometric polynomial
\[
 A(x)=\sum_{l=1}^{R-1}\sin(\pi l/R)e(lx),\qquad
 B(x)=(\cos(2\pi x)-\cos(2\pi/R))|A(x)|^2.
\]
Its mean is \(b_0=(\cos(\pi/R)-\cos(2\pi/R))R/2\ge3/R\),
using the sine difference formula and \(R\ge4\).
Indeed
\[
 \cos(2\pi x)A(x)=\cos(\pi/R)A(x)
             +\tfrac12\sin(\pi/R)(1+e(Rx)).
\]
The coefficients of \(|A|^2\) have magnitude at most \(R/2\)
by Cauchy–Schwarz. Thus every coefficient of B has magnitude
at most \(b_0+\pi/R<3b_0\). The mean of B on the K points
\(\alpha k^j\) is nonpositive, so
\(R^{-1}\sum_{h=1}^R |U_h|\ge1/(6R)\).

Define \(J(y)=\min(1,1/(2K\|y\|))\), taking \(J(0)=1\).
Differencing s times and averaging over h gives
\[
 (6R)^{-2^s}\le
 2^{2^s-1}\left(\frac sK+
    \frac1X\sum_{n\le X}\tau_j(n)J(n j!\alpha)\right).
\]
For detail, squaring an interval sum normalized by K gives at
most twice the mean absolute normalized first difference sum
for shifts \(0,\ldots,K-1\). The intersections are intervals.
Repeated Cauchy–Schwarz gives the factor \(2^{2^s-1}\).
The fraction of tuples with a zero shift is at most \(s/K\).
For the others the final slope is \(j!\alpha h\prod_i r_i\)
with positive shifts \(r_i\), so a geometric sum gives J.
Each product \(n=h\prod_i r_i\) occurs at most \(\tau_j(n)\)
times, where \(\tau_j\) counts ordered j-factor products.

Dirichlet approximation gives a reduced \(b/q\) with
\(1\le q\le j! X\) and \(|j!\alpha-b/q|\le1/(q j! X)\).
If \(q\le K/j!\), then \(k=j!q\) works, since the error in
\(\alpha k^j\) from \(b k^{j-1}\) is at most \(k^{j-1}/(j!X)\).
Otherwise each block of q consecutive n gives a translated grid
of spacing \(1/q\) perturbed by at most \(1/q\).
The sum of \(J^{5/4}\) per block is at most \(4+10q/K\).
Indeed after four nearest points, the remaining distances in
pairs are at least \(l/q,\ l=1,2,\ldots\), so the decreasing
integral of \(\min(1,q/(2Kx))^{5/4}\) suffices. Thus
\[
 \sum_{n\le X}J(n j!\alpha)^{5/4}
 \le (X/q+1)(4+10q/K)\le 2^{10} X/K.
\]
On prime powers \(\tau_j^5\le\tau_{j^5}\) follows by consecutive
ratios from \((1+(j-1)x)^5\le1+(j^5-1)x\) on the unit interval.
Summing the latter divisor function gives at most
\(X(1+\ln X)^{j^5-1}\). Hölder now forces
\[
          (6R)^{-2^s}\le
           2^{20}(1+\ln X)^{(j^5-1)/5}K^{-4/5}.
\]
The [integer check](grid_inspector_mersenne_spread.py) contradicts
this even replacing 6 by 8 and \(1+\ln X\) by
\(2^b,\ b=\operatorname{bitlength}(\log_2 X)\).
The margin is \(4\log_2 K-5\cdot2^s(\log_2 R+3)-100-b(j^5-1)\).

| Degree | log₂ K | log₂ R | Positive margin |
|---:|---:|---:|---:|
| 2 | 18,816 | 7,056 | 4,109 |
| 3 | 331,632 | 65,856 | 4,408 |
| 4 | 14,144,928 | 1,413,552 | 10,814 |

### Counting retrieved directions directly

The quartic expansion still works since
\(5(\ell-a_4t)-2(m+\ell)\ge m-d_0t\ge16\)
at \(\ell\ge m-t\). The three proved strides give total error
at most \(3/S\). As above, generation before retrieval costs
a constant times \(2^{2m}/S\) stride trials and runs, with a
polynomial cost for each.

For \(i=m-\ell\) in the range \(0\le i\le t\), retrieved roots
have normalized distance to zero at most
\[
      2^{P/2-2m-\ell+2}+6/S\ \le\ (2^i+6)/S .
\]
Apply the [uniform root estimate](grid_inspector_mersenne_spread.md#distribution-of-the-dyadic-root)
to the entire level, fixing u and varying v for the count even
though the algorithm fixes v. Each level has at most
\(2^{2\ell}(2(2^i+6)/S+2^{-1259968})\) retrieved pairs.
Summing over i gives fewer than \(24\cdot2^{2m}/S\), each with
at most two possible positive representatives. The lower levels
have fewer than \(16\cdot2^{2m}/S\) initial lines altogether.
This proves the finite estimate without relying on a measured
speed ratio or an asymptotic crossover. The 782-bit reduction
from the raw median grid concerns the enumeration bound alone.

## Reduced checks

At \(m=9,P=37\) a reduced quadratic run with \(R=16,K=16,J=4\)
and \(\rho=1/32\) checked 95,948 of 229,376 possible D values.
All 5,006 output pairs matched a separate lift at every D.
At \(m=19,P=77\), twenty sampled rows using the proof parameters
\(T=2\) checked 2,308 of 286,720 positions and found all six pairs.
The quartic controls checked 6,400 positions at \(m=40\) with
shortened runs and retained every one of 422 target hits. These
controls check the arithmetic. The large-degree asymptotic saving
has no measured prize-scale runtime.

~~~sh
rtk proxy nice -n 19 python3 -B -u grid_inspector_mersenne_arcscan.py
~~~
