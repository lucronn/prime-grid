# How many CM square-root decisions would suffice?

If we could cheaply decide the [third CM level](proth_cm58octic.md)
on the current **13,886,960** unresolved numbers, six randomly
ordered final proofs plus one independent repeat have a **50.67%**
lower estimate under the assumptions below. At the sixth level,
one final proof plus a repeat gives 50.69%. The numerical bounds
on the relevant prime sums are unconditional. The incidence
of composites in the actual family and the prime supply are
modeled. The root decisions still need an affordable algorithm.
[Interval arithmetic replay](proth_cm58depth.py)

Let \(M=332\,192\,870,\ Y=2^{M/2},\ B=2^{24},\ T=2^{26}\).
Every label \(n=1+58(2^u s)^2\) is below \(2^M\).
For \(k=2,\ldots,6\) put \(f=2^k\).
By the [curve calculation](proth_cm58.md), a label passes
precisely when all prime factors have form \(p=x^2+58f^2y^2\).
Every prime label passes. Counting only the factors \(p\le Y\)
gives the same decision. Indeed at most one larger factor occurs,
to exponent one. Dividing the ideal of \(1+2^u s\sqrt{-58}\)
by its known principal factors of slope zero modulo \(f\) leaves
a principal ideal of the same slope. The last factor must
therefore pass too. The ideal classes used here are detailed below.

| \(k\) | Upper reference ratio \(R\) | Repeat allowance \(e\) | Tries \(r\) | Success lower | Maximum ratio multiplier, rounded down | T4 seconds per survivor |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 8.06030 | 0.10484 | 12 | 41.58% | — | 0.11773 |
| 3 | 1.96223 | 0.05322 | 6 | 50.67% | 1.084 | 1.11147 |
| 4 | 0.72033 | 0.02743 | 3 | 52.15% | 1.335 | 1.60834 |
| 5 | 0.31774 | 0.01460 | 2 | 53.83% | 1.805 | 1.77396 |
| 6 | 0.15549 | 0.00832 | 1 | 50.69% | 1.089 | 1.93958 |

The replay uses unrounded quantities. A lower estimate below
50% is inconclusive. The budget reserves 1,000 seconds setup,
\(r+1\) runs at 2,300,000 T4 seconds each in 31,536,000 seconds.
The last column must cover the entire selection process,
including transfers and retries. Additional local research
time is separate.

## False passes

Use the two [count-moment assumptions](proth_diffusion_fareybalance.md).
The total number \(H\) of primes in the pool has
\(1.5\le\lambda=\mathbb E H\le2.2\) and
\(\mathbb E[H(H-1)]\le1.1\lambda^2\).
For the squarefree false passes remove the largest prime of
each composite, leaving a nonempty set of distinct permitted
primes \(B<p_j\le Y\). Write \(a_j=\log p_j/(M\log 2)\)
and \(L=\sum a_j\). Necessarily \(L+\max a_j\le1\).

Assume that the expected number of squarefree false passes
is at most \(c\lambda\) times the following reference sum over
all such sets
\[
             \sum \frac{1}{1-L}\prod_j\frac2{p_j-1}.
\]
This is the earlier cofactor model with a new restriction on
the primes. It assigns two possible local unit residues to
each removed prime and uses inverse-log prime density for the
cofactor. The table uses \(c=1\). The assumption concerns an
aggregate and allows correlations. It is unverified for the
fixed archive. It is especially consequential at level three,
where 8.5% inflation exhausts this lower guarantee.

Let \(\nu=\sum 2/(p-1)\) and \(m=\sum 2a_p/(p-1)\) over
these permitted primes. For a set of size \(j\),
\(1/(1-L)\le j+1\), hence \(1/(1-L)\le1+(j+1)L\).
Allow repetitions and unrestricted ordered tuples weighted by
\(1/j!\) in this last bound. Summing gives the upper ratio
\[
                  R=e^\nu[1+(\nu+2)m]-1.
\]
For repeated factors assume each individual incidence of
\(p^2\mid n\) has probability at most \(2/(p(p-1))\),
as for two simple unit lifts. Bound the expected number of such
passes by \(2T\sum_{p>B}1/(p(p-1))\) over permitted primes.
Put \(d=f\sqrt{58},\ h=\sqrt B\). For each positive point
\((x,dy)\) of squared norm \(p>B\), \(x\) odd, use the rectangle
\([x-1,x+1]\times[d(y-1),dy]\). The interiors are disjoint,
the areas are \(2d\), and the radii lie between \(h-1-d\)
and \(\sqrt p(1+1/h)\). Integrating inverse fourth powers
over the exterior quarter-plane gives the bound
\[
 e=\frac{2TB}{B-1}\frac{\pi(1+1/h)^4}{8d(h-1-d)^2}.
\]
This deliberately charges all such lattice points.

For \(r\) random distinct attempts the previous hypergeometric
minorant now gives the success floor
\[
 \max\left(\frac{4\lambda-1.1\lambda^2}6,
           \frac{6\lambda-1.1\lambda^2}{12}\right)
        -\beta_r(c\lambda R+e),\qquad
 \beta_r=\frac{2(2r-1)}{3(3r-2)(3r-1)} .
\]
It suffices to check \(1.5,20/11,2.2\) by piecewise concavity.
For a 50% floor the admissible multiplier is
\((7/(120\beta_r)-2e/3)/R\) in the successful rows.

## A finite prime-sum bound from the ideal classes

Take \(K=\mathbb Q(w),\ w^2=-58\). Its integers form
\(\mathbb Z[w]\), with units \(\pm1\) and two ordinary
ideal classes by reduction of forms at discriminant \(-232\).
Write \(\mathfrak p=(29,w)\), a nonprincipal prime of norm 29
since 29 cannot equal \(x^2+58y^2\).
It satisfies \(\mathfrak p^2=(29)\).
Every integral ideal of odd norm has exactly one description
\[
  I=(gb+cw)\mathfrak p^{-j},\quad
  j=0,1,\quad g=29^j,\quad b>0\ {\rm odd},\quad c\in\mathbf Z,
  \quad NI=gb^2+(58/g)c^2 .
\]
Indeed \(I\mathfrak p^j\) is principal for exactly one \(j\).
The generator then belongs to \(\mathfrak p^j\), and odd norm
fixes the parity of \(b\). There is no coprimality restriction
on \(b,c\). Record \(j\) and \(t=c/(gb)\bmod f\).
Multiplying the generators and dividing by 29 when both types
are nonprincipal gives addition of \(j\) modulo two and the law
\[
                  t*t'=(t+t')/(1-58tt')\bmod f .
\]
Doubling raises the valuation by one, so 1 generates this
cyclic group of order \(f\). The combined group has
\(h_0=2f\) elements. Conjugation inverts the group element.
The identity split primes are exactly the desired forms.

For a fixed group element the number of ideals of norm at most
\(X\ge1\) is \(\pi X/(4f\sqrt{58})+O(4\sqrt X)\), with
absolute error at most \(4\sqrt X\). For each positive odd
\(b\le\sqrt{X/g}\) the length in \(c\) is
\(2\sqrt{(X-gb^2)g/58}\). Counting one congruence class modulo
\(f\) costs at most one in error per row. Replacing the sum
of this decreasing length over positive odd \(b\) by half its
integral costs at most its initial value, before division by
\(f\). This gives the stated bound.

For a character \(\chi\) of this group put
\[
 L_\chi(s)=\sum_{I\ {\rm odd}}\chi(I)(NI)^{-s}
          =\sum a_\chi(n)n^{-s},\qquad
 -L'_\chi/L_\chi=\sum\Lambda_\chi(d)d^{-s}.
\]
The Dirichlet series and Euler products here are absolutely
convergent at real \(s>1\). Conjugation pairs the terms, giving
real coefficients and positive Euler products. The principal
character has residue \(L_*=\pi/\sqrt{232}\) at one, half the
Dedekind zeta residue since the prime at 2 is omitted.

For every nonprincipal character
\(|\sum_{n\le X}a_\chi(n)|\le 8f\sqrt X\).
Partial summation gives
\[
 \left|L_\chi(1)-\sum_{n\le X}a_\chi(n)/n\right|\le24f/\sqrt X,
 \qquad
 \left|\sum_{n\le X}a_\chi(n)\log n/n\right|\le56 f.
\]
The second estimate uses \(\log X/\sqrt X<1\) and
\(\int_1^\infty(1+\log t)t^{-3/2}dt=6\).
The log derivative identity writes the second sum as
\(\sum_{d\le X}(\Lambda_\chi(d)/d)\sum_{n\le X/d}a_\chi(n)/n\).
The [elementary prime-power bound](proth_diffusion_fareybudget.md)
gives \(|\Lambda_\chi|\le2\Lambda\) and
\(\sum_{d\le X}|\Lambda_\chi(d)|/\sqrt d\le12\sqrt X\).
Thus
\[
 \left|\sum_{d\le X}\Lambda_\chi(d)/d\right|
       \le344f/L_\chi(1)<1000f .
\]
The last inequality uses the certified values below. For the
principal character the earlier error bound of 1,200 about
\(\log X\) increases by at most \(\log 2\) on omitting 2.

Average over all characters to obtain nonnegative coefficients
\(\Lambda_0\) supported on prime ideal powers in the identity
class. Put \(E=\max(1210,1000 f)\). The preceding bounds imply
\[
 \left|\sum_{d\le e^y}\Lambda_0(d)/d-y/h_0\right|\le E.
\]
By partial summation and identification of the constant
using the Laplace transform as in the
[quadratic calculation](proth_diffusion_fareybudget.md),
\[
 \left|\sum_{d\le e^y}\frac{\Lambda_0(d)}{d\log d}
       -\frac{\log y}{h_0}-C_f\right|\le\frac{2E}{y},\qquad
 C_f=\frac{\gamma+\log L_*+\sum_{\chi\ne1}\log L_\chi(1)}{h_0}.
\]
The sum starts at \(d=2\). Specifically the Laplace average
with rate \(s-1\) is the average of the log Euler products.
The pole gives \(-\log(s-1)/h_0\) and the average of
\(\log y\) is \(-\gamma-\log(s-1)\).

Take \(y=\log Y\). Each permitted rational prime contributes
\(2/p\) in the last sum. Subtract the contributions from
permitted primes through \(B\) and the inert prime ideals of
norms \(3^2,5^2,7^2,11^2,13^2,17^2,19^2,23^2\).
All other prime powers have nonnegative coefficients. Converting
to \(2/(p-1)\) costs at most \(2/(B-1)\) by telescoping.
For the first moment use
\(m\le(y/h_0+E)B/((B-1)M\log 2)\).

## Evaluating the constants

At each positive odd \(b\), subtract the integral in \(c\)
divided by \(f\) from its progression sum. The discrepancy at
real \(s\ge1\) is bounded by total variation \(2(gb^2)^{-s}\).
Consequently the discrepancies can be summed at \(s=1\).
The integral contribution for each class before taking the limit is
\[
 \frac{\sqrt\pi\,\Gamma(s-1/2)}
      {f\sqrt{58}\,\Gamma(s)}
      g^{1-s}(1-2^{1-2s})\zeta(2s-1).
\]
After dropping a common term independent of the class,
the correction for \(g=1\) relative to \(g=29\) is
\(\pi\log(29)/(4f\sqrt{58})\). This genus correction matters.

Poisson summation of the reciprocal quadratic at \(s=1\)
gives the discrepancy for each row
\[
 \frac{\pi}{bf\sqrt{58}}
 \frac{2\rho\cos(2\pi tgb/f)-2\rho^2}
      {1-2\rho\cos(2\pi tgb/f)+\rho^2},\qquad
 \rho=\exp(-2\pi gb/(f\sqrt{58})).
\]
The replay stops before \(b=56f\). Bounding the remaining
geometric tail by extending to all integers, using
\(2\rho/(1-\rho)\le4\rho\), gives less than \(10^{-17}\)
per class. The replay encloses this error with Arb and applies
the real parts of all character weights. All nonprincipal
values exceed 0.75. An independent calculation summed by
Fourier frequency times \(b\) and recovered the same minima
and logarithmic products at \(f=8,16,32,64\).

| \(f\) | Minimum nonprincipal value | \(C_f\) | Permitted primes through \(B\) | Upper \(\nu\) | Upper \(m\) |
|---:|---:|---:|---:|---:|---:|
| 4 | 1.019252 | −0.02591645 | 67,312 | 1.981622 | 0.062518 |
| 8 | 1.019252 | 0.07731397 | 33,598 | 0.996339 | 0.031285 |
| 16 | 1.019252 | 0.13600142 | 16,765 | 0.503966 | 0.015695 |
| 32 | 1.019252 | 0.16842703 | 8,331 | 0.258117 | 0.007952 |
| 64 | 0.999561 | 0.18588297 | 4,152 | 0.135621 | 0.004185 |

The single-thread low-priority M4 replay used 0.358599 internal
CPU seconds, 0.56 elapsed and 41,713,664 peak resident bytes.
Independent calculations and development were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58depth.py
~~~
