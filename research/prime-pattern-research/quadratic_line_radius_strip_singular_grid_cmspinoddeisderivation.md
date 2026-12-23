# A scalar ideal convolution and what squaring discards

## Question · 2026-12-19

Starting from the [four-class series](quadratic_line_radius_strip_singular_grid_cmspinoddeisray.md),
try to evaluate the parity of a requested additive mask
without visiting the high prime-ideal coefficients.
Use the [local orientation](quadratic_line_radius_strip_singular_grid_cmspinoddeistorus.md)
to distinguish the information needed for one parity
from that needed for a full table of low prefixes.
Test one further Frobenius square and one lost address
bit. Count which high coefficients enter the scalar
unchanged. The calculations here are on paper.

## Removing the explicit prime series

Work in the binary algebra of formal sums on integral
ideals of \(R=\mathbb Z[\sqrt2]\) prime to six, with
\(U_I U_H=U_{IH}\). Write \(nI\) for the absolute ideal
norm. Define
\[
 Z=\sum_I U_I,\qquad
 \partial U_I=[nI=7\bmod8]U_I,\qquad
 P U_I=[nI=7\bmod24]U_I .
\]
Every odd ideal norm in this ring is \(1\) or \(7\bmod8\).
Indeed a split odd prime is \(1\) or \(7\bmod8\), and
an inert one contributes its square. Thus the bit in
\(\partial\) is additive under ideal multiplication, and
\(\partial\) is a derivation in characteristic two.

The unit coefficient of \(Z\) is one. Differentiating
its Euler product coefficientwise gives
\[
 \frac{\partial Z}{Z}
   =\sum_{\mathfrak q:\,n\mathfrak q=7\bmod8}
                         \frac{U_{\mathfrak q}}{1+U_{\mathfrak q}} .
\]
Even powers have norm \(1\bmod24\). Odd powers have the
same residue as the original norm. Therefore
\[
 \mathcal P=P\left(\frac{\partial Z}{Z}\right)
   =\sum_{\mathfrak q:\,n\mathfrak q=7\bmod24}
                   \frac{U_{\mathfrak q}}{1+U_{\mathfrak q}^2}
\]
is exactly the odd prime-power series in the four-class
calculation. All sums are finite at a fixed ideal.
Multiplication by \(Z^2=\sum_H U_{H^2}\) commutes with
\(P\), because every \(n(H^2)=1\bmod24\). In the ray
group ring put \(J=X+X^3,\ X^4=1\). The full series is
therefore
\[
        \mathcal F_4=Z^2(1+J\mathcal P)
                    = Z^2+J P(Z\,\partial Z).                 \tag{1}
\]
In particular a scalar on any selected grid subset
\(\mathcal S\) is
\[
 \sum_{(x,y)\in\mathcal S} [U_{(x+y\sqrt2)}]\,Z\,\partial Z
      =\sum_{(x,y)\in\mathcal S}
           \#\{H\mid(x+y\sqrt2):nH=7\bmod8\}\pmod2 .          \tag{2}
\]
Every selected norm is seven modulo 24. Complementation
exchanges the two classes modulo eight, so (2) is the
[complementary ideal-pair bit](quadratic_line_radius_strip_singular_grid_cmspinoddideal.md),
including common content. This provides a scalar formula
in terms of the all-ideal series. Its convolution still
asks which products of two ideals lie on the given mask.

## A last squaring and two small tests

In \(X=1+z,\ z^4=0\), \(J=z^2+z^3\). Thus \(J^2=0\).
Squaring **all** of (1) gives \(Z^4\), independent of
its entire \(J\)-part. Squaring only the labels at each
index gives the indicator of square ideals, zero at
each selected norm. Extracting the coefficient of
\(z^2\) before squaring instead returns exactly the
high-index convolution (2). For arbitrary input in the
\(J\)-part two different scalars can therefore have
identical squared data at *every* index. At the earlier
steps in the ray calculation the square map can still
coarsen a label on an already selected set of terms.

Here are two tests on actual [additive masks](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md).
Use \(T=2^K,\ D=2^d,\ q=2^s,\ B=2^b\).

* **Two leaves in one grid.** Take \((K,d,s,b)=(7,4,3,1)\),
  \(x_0=9,\ y_0=52\). The other height is \(100\).
  The signed slots \(25\) and \(73\) at that height
  agree modulo the full stride 16 and both pass the
  selector at three. At \(25\) the ideal is
  \((5)^2(1+4\sqrt2)\), of absolute norm \(5^4\cdot31\).
  The ideal \((5)\) is prime in \(R\), and the other
  factor has prime norm 31. Half the ideal divisor
  count is three, so the bit is one. At \(73\) the norm
  is \(14671=17\cdot863\), with exact exponent one at 17.
  A prime above 17 is inert in the CM extension because
  its residue field has size \(17=2\bmod3\). The bit
  is zero. Both absolute norms are \(15\bmod32\).
* **Two different root answers.** In the single-height
  law take \((K,d,s)=(6,3,1),\ y=16\). The low signed
  root is \(5\bmod8\). The two starts \(5,21\) agree
  modulo 16, losing just one bit of the stride 32.
  In \(|x|<\sqrt{512}\) the first start retains only
  \(x=5\), of prime norm 487. The second retains only
  \(x=-11\), of norm \(391=17\cdot23\), since \(21\)
  fails the selector. The two scalar parities are one
  and zero. Both retained norms are \(7\bmod24\).

These tests disprove a universal replacement by the
shared additive digits or the squared label alone.

## Distinct positions and private centered ideals

For the production grid write \(K=166490646\),
\(d=111490646\), with the stated bounds on \(s,b\).
If two positions generate the same ideal, put
\(\xi=x+y\sqrt2,\ \xi'=x'+y'\sqrt2\).
Both are positive in the first embedding with negative
norm. The unit group therefore gives
\(\xi'=\epsilon^{2j}\xi,\ \epsilon=1+\sqrt2,\ j\in\mathbb Z\).
On a common grid the difference in \(x\) is a multiple
of \(2^{K-s}\), and that in \(y\) a multiple of
\(3\cdot2^{K-b-2}\). At a single height the latter
difference is zero. Consequently with
\[
                  h=\min(K-s,K-b-2)
\]
we have \(\epsilon^{2j}=1\bmod2^h\), since the odd
norm makes \(\xi\) a unit there.

At \(\pi=\sqrt2\) normalize \(v_\pi(2)=2\). For
\(j\ne0\),
\[
 v_\pi(\epsilon^{2j}-1)=
 \begin{cases}
  2,&j\text{ odd},\\
  2v_2(j)+3,&j\text{ even}.
 \end{cases}
\]
Indeed \(\epsilon^2-1=2\epsilon\) and
\(\epsilon^4=17+12\sqrt2\). After the first squaring,
each new square adds two to the valuation. Odd powers
and inversion preserve it. Thus \(|j|\ge2^{h-1}\)
would be necessary. Each positive generator lies between
\(1/(2\sqrt2 T)\) and \(2\sqrt2 T\) by integrality of
the nonzero norm and the same upper on the absolute
conjugate. Hence \(\epsilon^{2|j|}<8T^2\), giving
\(|j|<K+2\), a contradiction. No ideal repeats on a
production grid.

A centered position \(|x|<y\) is stronger. Its ideal
occurs at just that position **across all grids**.
Indeed odd \(j\) flips \(x=1\bmod4\), since
\(\epsilon^{\pm2}=3\pm2\sqrt2\). The two nearest
nonzero allowed translates have heights
\(17y\pm12x>5y\ge5T/4\). More distant even translates
have greater heights along the same half-orbit, by
strict convexity of the sum of the two positive
exponentials for the height. The position itself
determines the unique grid by the band partition and
Euclidean division of the signed coordinate.

## What the scalar still depends on

Write \(W=T^2\) and consider the map
\[
       A\longmapsto
       \sum_{(x,y)\in\mathcal S}
                   [U_{(x+y\sqrt2)}]\, Z^2 A                 \tag{3}
\]
with binary input coefficients supported on norms
\(7\bmod24\). The actual input of (1) is \(\mathcal P\).
Every nonunit ideal prime to six has norm at least seven,
since five is inert. As each selected norm is below
\(2W\), a coefficient of \(A\) with \(nI>2W/49\)
can only enter (3) with the unit term of \(Z^2\).
Its exact multiplier is the parity of appearances of
\(I\) on the mask, one or zero by the preceding proof.

For the actual prime-power input this says in particular
that a prime ideal of norm above \(2W/49\) contributes
only **bare**, without a nontrivial square or a higher
odd power of the same prime. Every prime in the
[credited central interval](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
\([W/8,W)\) is above this threshold. The entire central
contribution from those primes enters with coefficient
one per selected prime ideal. Composite terms at the
same large norms can still arise from smaller prime
coefficients multiplied by squares. For arbitrary high
prime-ideal input bits, no collection of the lower
coefficients together with Frobenius squares fixes
the scalar on a mask containing such a prime.

There are two useful scopes for the linear response.

* With all high ideal coefficients free, every centered
  position supplies a private column in (3), since
  \(2y^2-x^2>y^2\ge W/16>2W/49\). For \(|x|<y\)
  the two allowed classes modulo three give at least
  \(4qy/(3T)-2\) positions at height \(y\). Summing
  over the bands gives at least
  \[
        \frac43 qB\left(\frac58-\frac3{8B}\right)-2B .
  \]
  This gives at least 101,019 positions at \(s=14,b=3\),
  and is positive for all three priced production grids.
  Choosing one private column per grid exhibits an
  identity submatrix. The rank of the map to all root
  scalars is then the full grid count \(T^2/(4DqB)\).
* If only the high **prime-ideal** coefficients are
  free, use the same earlier Dirichlet GRH supply
  hypothesis. More than \(2^{221490616}\) distinct
  rational primes occur in the credited progression
  and interval. Each has a centered signed generator,
  giving one private prime-ideal column. A grid has at
  most \(4qB\) positions. Hence the rank is greater
  than \(2^{221490616}/(4qB)\) in this input model.
  The two ideals above a rational prime are separate
  formal inputs here.

The ranks quantify dependence on variable input
coefficients. In the actual prime series all those
prime coefficients are prescribed. The ranks give no
time bound for a direct identity exploiting that fixed
input. Equation (2) is one such exact alternative
description, with its additive-mask evaluation cost
still open. There were no timed computations, fitted
models, production powers or accelerator runs.
