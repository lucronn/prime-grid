# Prime-rate ceilings for the aligned sections

Fix a complete block, legal slope, slot, full tile and an
accepted [aligned direction](prime_norm_direction.md). In the
chosen coarse class draw uniformly among actual points for the
requested suffix. The following bounds apply to the probability
that the **label of the drawn point** is prime. All rows and
their clipped lengths count, including rows with no hits.

| \(q\) | \(r\) | Lower exponent \(E\) | Sieve exponent \(y\) | Fixed passing suffix |
| ---: | ---: | ---: | ---: | ---: |
| 41,690,024 | 14,000,000 | 175,935 | 85,000 | < .000685 |
| 41,777,000 | 14,000,000 | 262,900 | 130,000 | < .000448 |
| 41,777,000 | 14,250,000 | 12,900 | 6,300 | < .00925 |
| 41,777,993 | 14,263,908 | 240 | 106 | < .562 |

For all four constructions, drawing the dyadic suffix
uniformly gives an upper bound **.00000831** in every case,
even at a fixed passing odd suffix. This requires the tile,
direction and coarse class to be drawn independently of the
dyadic suffix conditional on the odd one. The bounds are
unconditional in the number-theoretic sense. They provide no
lower bound on prime yield or proof of an individual label.

## The clipped rows and their mixture

Use the [raw offset equation](prime_norm_curved.md) with
\(F=2^qW,\ W=3z,\ w=111070072,\ J=2^{w-q-640}\),
\(K=J/4,\ S=2^{q-2}z,\ D_r=2^{w+r-2q-1}\).
Write \(H=(a,b)\) for the odd-odd direction, primitive in the
odd kernel, and \(V=\|H\|_\infty\). The direction bounds with
cutoffs \(s=500,500,500,256\), respectively, give
\[
 KV/S>256,\qquad K/(D_r V)>2^E.
\]
Fix \(c_0\bmod z\) and write the requested address offset as
\(c=c_0+zj,\ 0\le j<2^r\). Both guards are constant. In the
raw equation the forced residue modulo four is fixed, and the
right side after division by \(8F\) changes by
\[
 \frac{mzj}{8F}=S D_0 j,\qquad D_0=2^{w-2q-1}.
\]
Thus all these requests have exactly the same affine lattice
modulo \(S\). Along each of its rows the remaining condition
is \(f(t)=D_0 j\bmod D_r\), where \(t\) is the integer
parameter in direction \(H\). The quadratic coefficient of
\(f\) is \(6(a^2+12b^2)\) and its linear coefficient is odd
by the choice of dyadic slope. A difference of values is the
parameter difference times an odd number. Hence there is one
progression modulo \(D_r\) for each request. Their disjoint
union is the single progression modulo \(D_0\).

Let \(R\) count rows meeting the real rectangle and \(l_i\)
their lengths in parameter units. The determinant coordinate
\(a v-b u\) has step \(S\) and range of length at most \(5KV\).
The length as a function of that coordinate is a trapezoid
of height at most \(4K/V\) and integral \(JK\), by the
unit Jacobian in determinant and parameter coordinates.
Bounding the grid error by its total variation gives
\[
 R\le 5KV/S+1,\qquad
 \sum_i l_i\ge JK/S-8K/V.
\]
These estimates allow either endpoint convention. Put
\(B_*=\sum_i l_i/D_r\). Each progression count differs
from \(l_i/D_r\) by at most one. Thus the actual count
\(B_j\) at every dyadic request satisfies
\[
 |B_j-B_*|\le R,\qquad R/B_*<4\cdot 2^{-E},\qquad
 R/B_j<8\cdot 2^{-E}.                                      \tag{1}
\]

Uniform sampling on the coarsened union chooses \(j\) with
weight \(B_j\). Conditional on it the point is uniform, just
as in the requested sampler. By (1) the variation from
choosing \(j\) uniformly first is at most
\(4\cdot 2^{-E}/(1-4\cdot 2^{-E})<2^{-236}\).
On the union (1) applies with \(E+r\) in place of \(E\).
This change of law keeps the original \(q\), direction and
coarse point, including when the latter is very atypical.

## A sieve on each nonempty progression

Use \(D=D_r\) for a fixed request and \(D=D_0\) on the
union. Let \((X,Y)\) be the first physical point of a
nonempty clipped progression. Its successive labels are
\[
 P(n)=4(X+FDan)^2+3(Y+4FDbn)^2,\qquad 0\le n<L_i ,
\]
where \(L_i\) is the actual integer count. Put
\(A=a^2+12b^2,\ h=4bX-aY\). The leading coefficient is
\(4(FD)^2 A\) and the discriminant is \(-48(FD)^2h^2\).
Here \(h\) is odd. At a prime \(p\equiv1\bmod3,\ p\nmid m\)
the direction is nonzero since \(\det(H,B)=z\) for its
odd-lattice companion \(B\). There are two roots modulo
\(p\) when \(p\nmid Ah\), and one when \(p\) divides exactly
one of \(A,h\). The latter cases give a linear polynomial
or a double root. If \(p\) divides both, the starting point
is parallel to the isotropic direction modulo \(p\), and all
labels are divisible by \(p\). Such a row contributes no
primes since \(p\le A\) is smaller than every label.

On all other rows use the indicated split primes and write
\(\nu(p)\) for the root count. On squarefree products of these
primes extend \(\nu,\ \rho(p)=\nu(p)/p,\ g(p)=\nu(p)/(p-\nu(p))\)
multiplicatively. Include 1. With \(Z=2^y\), let
\(G(Z)=\sum_{d\le Z}g(d)\) on this support. All labels
exceed \(Z\). The Selberg square bounds the number of primes by
\[
             \frac{L_i}{G(Z)}+Z^2(1+\log Z)^2 .              \tag{2}
\]
Indeed take
\[
 \lambda_d=\frac{\mu_{\rm M}(d)}{G(Z)}
    \prod_{p\mid d}(1+g(p))
    \sum_{\substack{j\le Z/d\\(j,d)=1}}g(j)
\]
on the support through \(Z\), with \(\mu_{\rm M}\) the
Möbius function. Expanding the product gives a subsum of
\(G(Z)\), so \(|\lambda_d|\le1\) and \(\lambda_1=1\).
Sum \((\sum_{d\mid P(n)}\lambda_d)^2\). The main density is
\[
 \sum_{\ell\le Z}\frac1{g(\ell)}
     \left(\sum_{\ell\mid d}\lambda_d\rho(d)\right)^2
 =\frac1{G(Z)}
\]
by Möbius inversion, since the inner sum equals
\(\mu_{\rm M}(\ell)g(\ell)/G(Z)\). Counting complete residue
classes and the last partial interval costs at most
\(\nu([d,e])\) per pair. The total error is at most
\((\sum_{d\le Z}2^{\omega(d)})^2\le Z^2(1+\log Z)^2\)
by the ordinary divisor sum. This proves (2).

## Uniform lower bound for the sieve denominator

Write \(\chi=\chi_{-3},\ L=L(1,\chi)=\pi/(3\sqrt3)\),
and \(r(n)=\sum_{d\mid n}\chi(d)\). Then
\[
 \sum_{n\le Z}\frac{r(n)}n
 =\sum_{a\le Z}\frac1a\sum_{d\le Z/a}\frac{\chi(d)}d
 \ge \sum_{a\le Z}\frac{L-a/Z}{a}\ge L\log Z-1 .
\]
The nonzero character values alternate, so the first
omitted term bounds the remainder in each inner sum.

First split the \(k+1\) copies of \(p^k\) at each one-root
prime as \(p^i p^j\), \(i+j=k\). Place the first power in
an unrestricted divisor factor and retain the second.
This costs the geometric series \((1-1/p)^{-1}\).
Now group by the radical of the retained split part outside
the wheel. It is at most \(Z\) since it divides the original
integer. Dropping the remaining size restrictions, the sum
over positive retained powers at a one-root prime is
\(1/(p-1)=g(p)\). At a two-root prime it is
\((1-1/p)^{-2}-1\le g(p)\). Summing the retained radicals
therefore costs at most \(G(Z)\). The unrestricted wheel
primes contribute
\[
 \prod_{p\mid m}(1-1/p)^{-1}(1-\chi(p)/p)^{-1}
   =\frac{m}{\varphi(m)}\,\frac{L}{\mu}<\frac{29 L}{\mu},
 \qquad \mu>1.1157479383
\]
by the [wheel mean](prime_norm_wheel.md).

The remaining loss is below 1.55. Inert primes above
\(2^{21}\) cost at most \(\prod_{n>2^{21}}(1-1/n^2)^{-1}
=1+2^{-21}\). For one-root primes through \(2^{32}\) use
the [two-sided Mertens bounds](quadratic_line_radius_strip_square_budget.md)
over all primes above \(2^{21}\). Beyond that range there
are fewer than \(2^{23}\) prime divisors of \(A|h|\), since
\(A\le13V^2,\ |h|\le5V 2^{166096420}\) and
\(V<2^{502}\sqrt z\) imply \(\log_2(A|h|)<2^{28}\).
The combined factor is at most
\[
 \frac{32}{21}
 \frac{1+1/(2(32\log2)^2)}{1-1/(2(21\log2)^2)}
 \exp\left(2^{-21}+\frac{2^{23}}{2^{32}-1}\right)<1.55 .
\]

Thus \(L\log Z-1\le G(Z)\cdot 1.55\cdot 29L/\mu\).
With \(\mu_-=1.1157479383\), summing (2)
and using (1) bounds the fixed-request prime fraction by
\[
 U(y,E)=\frac{29\cdot1.55 L}{\mu_-(L y\log2-1)}
        +8\cdot 2^{2y-E}(1+y\log2)^2 .
\]
For the uniform dyadic draw use
\(U(7000000,E+r)+2^{-236}\), where \(E+r\ge14175935\).
These are analytic bounds. The sieve support and weights
are never constructed by the sampler. A subsequent ranking
or rejection step that changes the point law would require
its own analysis.
