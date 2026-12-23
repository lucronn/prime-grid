# Independent check of the five-support price

## Protocol · 2026-12-19

Use the [five-test intersection](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint.md)
at \(q=1024,\ B=2\) for the [7,997 full draws](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md)
with the extended wheel. Reconstruct each main term
using only primitive real quadratic characters, finite
log-sine or sawtooth sums, and the exact logarithm
of the grid scale up to floating-point roundoff.
Identify the branch characters by evaluating all
characters at a single permissible residue. Build the
wheel by sieving all odd integers through \(2^{23}\).
Include the unsieved correction through the same
limit and give an elementary upper on the remaining
tail. Check every branch size, distinctness of all 16
branches, wheel population and the reported upper
of .000170438 per draw. Treat the floating-point
calculation as an independent numerical check.

For the priority rule, take
\(l=.00010137560,\ m=.000170438\) as exact decimal
inputs. Test the first crossing of .502 at 11,599
draws. Try certifying a positive derivative over
the entire interval in 128 equal boxes by fixed-point
integer bounds. Reject the monotonicity certificate
on a nonpositive lower bound, or the proposed
crossing on any disagreement. Use one brief
low-priority process. Charge the same one proof
and independent replay. The cost of evaluating
the five supports is outstanding.

## Character product

Write \(P=5\cdot7\cdot11\cdot13=5005\) and \(U=24P\).
Use each of the 128 fundamental discriminants
\[
 d_0=e\prod_{d\in I} d,\qquad
 e\in\{1,-4,8,-8\},\qquad
 I\subseteq\{-3,5,-7,-11,13\}.
\]
Their characters comprise all quadratic characters
of the units modulo \(U\). Take one residue \(a=7\bmod24\)
for each of the 16 possible vectors of Legendre
signs at the four primes in \(P\). Evaluation at
\(a\) is nontrivial since \(\chi_{-4}(a)=-1\).
Exactly 64 characters take value \(+1\) at \(a\).
They contain every adaptive generator and have
the same cardinality as the intended group.
The calculation distinguishes all 16 kernels.

For \(f=|d_0|>1\) and the primitive character
\(\chi=\chi_{d_0}\), pair \(j\) with \(f-j\) in the
finite Fourier expression for \(L(1,\chi)\). The result is
\[
 \begin{cases}
 -2 f^{-1/2}\displaystyle\sum_{0<j<f/2}
       \chi(j)\log(2\sin(\pi j/f)) & d_0>0,\\[4pt]
 \pi f^{-3/2}\displaystyle\sum_{0<j<f/2}
       (f-2j)\chi(j) & d_0<0.
 \end{cases}
\]
For \(d_0=1\) start with the zeta residue one.
In every case remove the Euler factors at \(p\mid U\)
by multiplying by \(1-\chi(p)/p\). Let \(R_a\) be
the 32nd root of the product over the kernel.

## Independent wheel

The odd sieve found 142,543 wheel primes. The
logarithm sum gives \(\ell=3,043,926\) bits.
Set \(K=166490646,\ X=(M2^{K-\ell})^2\). Use
the old density \(\delta\) recomputed on the
extended wheel \(M\), with a factor \((1-1/p)^2\)
at each real split prime and \(1-1/p^2\) at
each real inert prime. Begin the branch factor
\(W_a\) at \(1/\delta\). Multiply by \(1-p^{-2}\)
for each \(p\mid M,\ p\nmid U\). In the following
two cases multiply again by \((p-1)/(p+1)\).

* \(p=1\bmod24\) and all four Legendre signs are positive.
* \(p=7\bmod24\) and the sign vector is that of \(a\).

These are the primes giving value one on the full
kernel. The second multiplication changes the local
factor to \((1-1/p)^2\). For unsieved real split
primes outside the two cases include the correction
\((1+p^{-2})/(1-p^{-2})\). There were 139,434 such
primes through \(V=2^{23}\). The remaining tail is
between one and \(\exp(2/(V-1))\), since the next
logarithms sum to at most
\(\sum_{j>V}2/(j^2-1)\).

The complete principal term per grid is
\[
 \frac{7\cdot1024}{\Gamma(1/32)(\log X)^{31/32}}
                    \sum_a R_a W_a .
\]
The 16 contributions before the tail ranged from
.00001065091694 to .00001065121591. The total with
the two tail choices was .00017041697469524 to
.00017041701532583 per grid, or 1.36282454663 to
1.36282487157 over 7,997 starts. This numerical
reconstruction uses binary floating point. The
[finite estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint.md) additionally
covers rounding, smoothing and analytic errors.

## Probability boundary

Let \(x\) be the probability a grid is occupied,
\(v=2l-m\), \(g(x)=1-(1-x)^n\) and \(h(x)=g(x)/x\).
For the strategy giving priority to a singleton, the
extremal function is
\[
 F(x)=\tfrac12\{g(x)+v h(2x-m)\},\qquad l\le x\le m .
\]
Set \(H(y)=-h'(y)\). Since \(h(y)=\sum_{j=0}^{n-1}(1-y)^j\),
the function \(H\) is nonnegative and decreasing.
On a box \([a,b]\), one has
\[
 2F'(x)\ge n(1-b)^{n-1}-2v H(2a-m),\qquad
 H(y)=\frac{1-[1+(n-1)y](1-y)^{n-1}}{y^2}.
\]
The code uses a denominator of \(10^{32}\) and
represents all 129 box endpoints exactly. Powers
are rounded down after every multiplication for
the derivative bound, so both terms of the
difference give a lower bound after their signs.
It rounds \(H\) up. For the endpoint test both
rounding directions are used. The minimum is
at \(l\) whenever all computed derivative bounds
are positive. There \(F(l)=(g(l)+g(v))/2\).

| Draws | Uniform derivative lower | Outward interval for \(F(l)\) |
|---|---:|---:|
| 11,598 | 78.94 | .50199399565003264372 to .50199399565003264373 |
| 11,599 | 78.65 | .50202074303276213250 to .50202074303276213251 |

For fixed \(x\), both summands in \(F(x)\)
increase with \(n\). Therefore 11,599 draws give
the first crossing for these two moment inputs.
After .002 joint read loss the lower bound is
.50002074303276213250 before any further errors.
It assumes one successful acquisition, a proof and
independent replay within the stated annual budget.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryaudit.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -c 'from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryaudit import boundary; boundary()'
~~~

The original run took .19 M4 CPU seconds, .21 wall
and 54,198,272 bytes peak RSS. Review caught a
missing factor of two on \(vH\) in the derivative
test. The corrected threshold replay took .02 CPU
seconds, .03 wall and 17,465,344 bytes peak. The
two runs together used **.21 M4 CPU seconds** and
.24 summed wall. Both produced the same endpoint
values. The table uses the corrected derivative.
No production grid was evaluated.
