# Predicting a coordinate residue on the dyadic circle

## A uniform mean for one slot · 2026-12-19

Fix the entire [grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) and any slot.
Write \(k=166096404,\ X=2^{2k},\ d=k-2047,\ D=2^d\),
\(W=\prod_{3\le p\le1129}p\) over odd primes,
\(m=2DW,\ K=2^{k+449}\). Only the anchor \(0\le a<K\)
is random. The label \(N=A+ma\) has \(N=7\bmod24\),
\(N=1\bmod W\), \(3X/4<N<7X/8\). Here \(A\) includes
the slot's shift. Use \(2^{1589}\le W<2^{1590}\),
\(X/256\le mK<X/128\) and
\(12.59689<R=m/\varphi(m)<12.59690\).

Let \(H_b(r)\) count all positive odd pairs with
\[
      4x^2+3y^2=N,\qquad x=r\bmod2^b .
\]
For every **fixed odd** \(r\) and \(100\le b\le k-5000\),
including \(b=2k/3+64\), the unconditional result is
\[
 \begin{split}
 G&=2\prod_{5\le p\le1129}\left(1-\frac{\chi(p)}p\right),
       \qquad \chi(p)=\left(\frac{-3}p\right),\\
 \mathbb E_a H_b(r)
    &=(1\pm2^{-80})\frac{\pi G}{2\sqrt3}\,2^{-b}
                   < 8\cdot2^{-b}.                         \tag{1}
 \end{split}
\]
Even residues give zero. The upper bound also covers any
primitive restriction. The expectation counts representations,
including multiple points on the same label.

**Proof.** A positive pair contributes once exactly when its norm
lies in the shell \([A,A+mK)\) and equals \(A\bmod m\).
The shell in the positive quadrant has area
\(\mathcal A=\pi mK/(8\sqrt3)>2^{-11}X\). Modulo \(W\)
there are \(GW\) solutions to \(4x^2+3y^2=1\). At three
there are six. For \(p\ge5\) the conic has \(p-\chi(p)\)
points by summing the quadratic character of
\((1-4x^2)/3\) over \(x\). Indeed
\(\sum_x(\frac{x^2-c}p)=-1\) for nonzero \(c\), by counting
the \(p-1\) factorizations of \(c=(x-y)(x+y)\).
Also \(6/R\le G\le 2R/3<8.4\), using
\(1+1/p\le(1-1/p)^{-1}\).

For each odd \(x\), \((A-4x^2)/3=1\bmod8\) has four
square roots modulo \(2D\), forming two classes modulo \(D\).
This follows by lifting the two opposite odd roots modulo
four one bit at a time in the squared congruence, whose
modulus is one bit longer. In a square with sides of length
\(L_0=2^{k-100}\), each fixed wheel pair contributes
\[
  \left(\frac{L_0}{2^b W}\pm1\right)
  \left(\frac{2L_0}{DW}\pm2\right).
\]
First count the \(x\)'s by CRT, then the two \(y\)-progressions
for each such \(x\). Both relative rounding errors are below
\(2^{-350}\). The second estimate is uniform even for the
largest allowed \(b\).

Tile \([0,2^k)^2\) by those half-open squares. The two
monotone quarter-ellipse boundaries and the axes meet fewer
than \(16\cdot2^{100}\) squares, using both neighbors at
a grid edge. The areas of the inner and outer covers thus
differ by less than \(2^{-96}X\). Summing the counts over
\(GW\) wheel pairs and dividing by \(K\) gives
\(2G\mathcal A/(2^bDWK)\) to relative error below \(2^{-80}\).
This proves (1) with the actual width and wheel. No distribution
of primes or of the shifts is required.

## What anchor information buys

For any advice with at most \(2^q\) possible messages and
a list of at most \(L\) residues per message, the chance of
meeting even one point anywhere on the cube is at most
\[
       2^{24} L\,2^q(1+2^{-80})\frac{\pi G}{2\sqrt3}\,2^{-b}.
                                                               \tag{2}
\]
Freeze all independent random coins. Take the union over
all potential messages, guesses and slots before averaging.
Adaptive choice of \(q\) individual bits is included. The bound
also applies to a search that receives only a hit or miss per
probe, by taking the all-miss path. Richer returned information
requires accounting for the additional branches.

For a prime label exactly one positive pair occurs by the
[primitive norm count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearorbit.md). A uniform odd residue
therefore has conditional chance exactly \(2^{1-b}\).
Using (1) directly for any fixed residue and dividing by
the [GRH marginal](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) loses a factor near the
reciprocal prime density. The bounds below remove most of
that loss. The sieve is used **in the proof**. No large
list of trial primes has to be generated.

Allow a predictor to see the top \(s\) and bottom \(t\)
anchor bits, with \(0\le s,t\le10^6\). After fixing those
bits, write \(a=a_*+2^t z\), \(0\le z<K'=K/2^{s+t}\).
Allow arbitrary cell-dependent integers \(u,v\) and guess
\[
                   x=uz+v\bmod2^b.                          \tag{3}
\]
This includes arbitrary lookup by the observed bits, as
well as affine maps of the entire anchor. With the anchor
averaged over the full draw, under Dirichlet GRH,
\[
 \Pr(\text{guessed residue hits}\mid N\text{ prime})
   <\begin{cases}
        18\cdot2^{1-b} & 100\le b\le10^6,\\
        2500\cdot2^{1-\min(b,52000000)} & b>10^6 .
      \end{cases}                                            \tag{4}
\]
The denominator uses the marginal prime probability after
averaging over the cells. A separate prime estimate within
each advice cell is unnecessary. For \(s=t=0,\ b\le10^6\)
the constant 18 can be replaced by 17.

Hence at \(b=100\), even allowing two million endpoint bits,
a half-chance needs more than \(2^{93}\) such guesses per
slot on average over the \(2^{24}\) slots. Indeed the union
bound is \(2^{24}L(1+2^{-25})(R/\log X)18\,2^{1-b}\)
for lists of common length \(L\), or use the sum of the
fixed list caps in place of \(2^{24}L\). These results
allow slot-dependent guesses and any fixed grid.

## Counting the affine restriction

Put \(g=\min(b,v_2(u))\), taking \(g=b\) for \(u=0\),
\(\lambda=b-g,\ g'=\max(1,g)\). Require \(x=v\bmod2^g\)
and \(x\) odd. An inconsistent cell contributes zero.
For \(\lambda>0\) invert \(u/2^g\bmod 2^\lambda\) to get
\(w\). Define
\[
  A'=A+ma_*,\quad L_1=D2^{t+\lambda},\qquad
  c=m2^t w/2^g
\]
and use \(c=0\) if \(\lambda=0\). The combined congruences
are precisely the wheel pair, the required \(x\) progression
and
\[
       4(x-c/8)^2+3y^2=A'-cv+c^2/16\bmod 2L_1.             \tag{5}
\]
Indeed the original norm minus \(A'\) equals
\(m2^t z\), and the extra congruence prescribes \(z\)
modulo \(2^\lambda\). The coefficient \(c\) is divisible
by at least \(2^{2954}\), so completing the square is
integral and preserves the low parity conditions.
Use the shell \([A',A'+mK/2^s)\).

Here is an elementary complete-sum bound for (5).
Let \(\ell=\log_2 L_1\) and \(\Gamma_\ell\) be the odd
pairs modulo \(2^\ell\) obeying (5) one bit higher.
For \(B\ne0\bmod L_1\),
\[
 \left|\sum_{\Gamma_\ell}
   \exp(2\pi i (Jx+By)/L_1)\right|
           \le32\sqrt{L_1}\,2^{v_2(B)/2}.                  \tag{6}
\]
There are \(2^\ell\) pairs. Each step above level two
allows either next bit of \(x\) and forces the next bit
of \(y\). Divide out the common power of two of the
frequencies and the modulus, with the corresponding lift
multiplicity. For a remaining primitive phase modulo
\(2^q\), \(q\le6\) is trivial, including reduction to
modulo two. For \(q\ge7\) set \(j=\lceil(q+1)/2\rceil\)
and \(h=q-j\). Over a solution modulo \(2^j\) the next
\(h\) bits of the coordinates obey one linear condition
with coefficients \(4(x-c/8),3y\bmod2^h\). Quadratic
terms vanish because \(2j\ge q+1\). The sum over this
fiber vanishes unless
\[
             3yJ=4(x-c/8)B\bmod2^h
\]
using the reduced frequencies. Then \(B\) is odd and
\(4\mid J\), so \(x-c/8=\alpha y\bmod2^{h-2}\) for a
fixed \(\alpha\). Substitution into (5) gives
\((4\alpha^2+3)y^2=A'-cv+c^2/16\bmod2^h\).
There are at most four \(y\)'s and four \(x\)'s per
\(y\) modulo \(2^h\). At most \(16\cdot2^{j-h}\)
base solutions and \(2^h\) lifts per base survive.
Thus the sum is bounded by \(16\cdot2^j\le32\sqrt{2^q}\),
which gives (6) on restoring the common power.

For a squarefree \(d_0\) coprime to \(2W\) require in
addition \(d_0\mid4x^2+3y^2\). The fraction of pairs
accepted at a prime \(p\mid d_0\) is
\[
    f(p)=(1+\chi(p))/p-\chi(p)/p^2 ,
\]
by the two lines through zero when split and the unique
origin otherwise. Extend \(f\) multiplicatively. There
are \(GW d_0^2 f(d_0)\) wheel and auxiliary residue pairs.
For each such pair, in a rectangle \(I\times J_0\) the
coordinate progressions have steps \(2^{g'}Wd_0,Wd_0\).
Their intersection with (5) has size
\[
    \frac{2|I||J_0|}{L_1 2^{g'} W^2d_0^2}
                       \ \pm\ 2^{500}\sqrt{L_1}.             \tag{7}
\]
To see this, expand the two progression counts modulo
\(L_1\) by finite Fourier inversion. The zero \(y\)
frequency gives twice the product of the progression
counts divided by \(L_1\), as each admissible \(x\)
has two partners. Rounding their lengths costs less
than \(2^{463}\). For a progression of length \(U\)
and step \(v\) its Fourier sum in absolute value is
at most \(\min(U,1/(2\|jv/L_1\|))\) at frequency \(j\),
where the norm denotes distance to the nearest integer.
The \(x\) sum of these bounds divided by \(L_1\) is at
most \(2^{g'}U/L_1+1+\log L_1<2^{460}\), since the
odd part of the step permutes frequencies. For \(y\)
omit zero, multiply by \(2^{v_2(j)/2}\) and group by
valuation. The normalized sum is at most
\((1+\log L_1)\sum_{i\ge0}2^{-i/2}<2^{31}\).
Equation (6) gives (7).

Use outer tiles of side \(2^{k-100-s}\). Their total
area exceeds the shell area by a relative amount below
\(2^{-80}\) by the same edge count as in (1). There are
at most \(2^{200+2s}\) tiles. On this common cover
the count for \(d_0\) is \(V f(d_0)\) with absolute error
\[
         2^{2300+2s}\sqrt{L_1}\, d_0\,2^{\omega(d_0)},       \tag{8}
\]
where \(V\) is the area main term for \(d_0=1\),
\(\omega\) counts distinct prime factors and
\(V/K'\le(1+2^{-80})\pi G\,2^{-\lambda-g'}/(2\sqrt3)\).
Using a common cover allows signed sieve coefficients.

## An upper sieve with an explicit constant

For level \(Z_0=2^h\) take squarefree divisors \(d_0\le Z_0\)
coprime to \(2W\). The Selberg upper bound has main term
\(V/J_*\) for
\[
    J_*=\sum_{d_0\le Z_0}\prod_{p\mid d_0} f(p)/(1-f(p))
\]
with the same restrictions. For completeness set
\(h_*(d)=\prod_{p\mid d} f(p)/(1-f(p))\).
In the majorant \((\sum_{d\mid N}\lambda_d)^2\) set
\(\sum_{d:r\mid d}\lambda_d f(d)=\mu(r)h_*(r)/J_*\)
by inversion, where \(\mu\) denotes Möbius.
Then \(\lambda_1=1\), and the main quadratic form
\(\sum_{d,e}\lambda_d\lambda_e f([d,e])\) is the sum of
the squared prescribed values divided by \(h_*(r)\),
hence \(1/J_*\). The weights satisfy \(|\lambda_d|\le1\):
the inverted numerator in absolute value is
\(\prod_{p\mid d}(1+h_*(p))\) times the partial sum of
\(h_*(v)\) for \(v\le Z_0/d,\ (v,d)=1\), all included
in \(J_*\). Every prime label exceeds the sieve level.

At all odd primes above the wheel,
\(h_*(p)=\sum_{j\ge1}(1*\chi)(p^j)/p^j\), using
Dirichlet convolution and the character modulo three.
These terms are nonnegative. Grouping by the squarefree
support and removing the Euler factors through 1129 gives
\[
 J_*\ge\frac{3G}{4R}\sum_{n\le Z_0}\frac{(1*\chi)(n)}{n}
     \ge \frac{3G}{4R}
         \left(\frac{\pi}{3\sqrt3}\log Z_0-1\right).         \tag{9}
\]
The removed product is
\(\prod_{p\mid 2W}(1-1/p)(1-\chi(p)/p)=3G/(4R)\).
For the last inequality use the alternating nonzero
terms of \(\sum\chi(n)/n=\int_0^1(1+u+u^2)^{-1}du\).
Truncation at \(Z_0/j\) costs at most \(j/Z_0\)
before weighting by \(1/j\).

In (8) summing the absolute remainders over two sieve
indices costs the extra factor
\[
       \left(\sum_{d\le Z_0}d\,2^{\omega(d)}\right)^2
                 \le Z_0^4(1+\log Z_0)^2 .
\]
Use the divisor bound \(2^{\omega(d)}\le\tau(d)\) and
sum over divisors. Take
\[
   h=\left\lfloor\frac{k-2b-\lambda-3t-6s-4096}{8}
       \right\rfloor .
\]
At the precisions used below \(h\ge136000\). Dividing
by \(K'\), the total error is below \(2^{-b-1100}\).
Combining (8) and (9), and dividing after averaging the
cells by the marginal lower \((1-2^{-100})R/\log X\)
from the two GRH endpoints, gives at most
\[
          (1+2^{-70})\frac{2k}{h-3}\,2^{1-b}.
\]
For \(b\le10^6\), substitute \(\lambda\le b\) and
\(s,t\le10^6\). For larger \(b\) truncate (3) to
\(\min(b,52000000)\) bits before using the estimate.
This proves (4). Every step bounds the success event
itself, so a model selecting among a fixed menu of
maps must pay at most the union of their success bounds.

## A sharper blind estimate at high precision

For constant odd \(r\) all bits can be kept, including
at the proposed \(2k/3+64\) cut. Put
\[
  j=\max(b,\lceil d/2\rceil),\quad E=k-j-1133,\quad
  h=\lfloor(E-300)/4\rfloor .
\]
Then \(E\ge3867\). The conditional prime hit probability
for the fixed residue is at most
\[
               10\frac{2k}{h-3}\,2^{1-b}.                  \tag{10}
\]
At the proposed cut the multiplier of \(2^{1-b}\) is
below 241. This applies over the random anchor at
each fixed slot.

To prove it, split \(x=r\bmod2^b\) into classes
\(x=x_0\bmod2^j\). With a fixed sign \(y_0\) for the
root at \(x_0\) modulo \(D\), the corresponding branch
is exactly
\[
     y=y_0-4x_0(3y_0)^{-1}(x-x_0)\bmod D.
\]
Indeed the quadratic increments in the norm are zero
modulo \(2D\), and the two signs exhaust the partners.
After fixing a wheel pair this is a lattice coset of
determinant \(\Delta=2^jDW^2\le2^{2k-E}\).
Choose a shortest nonzero lattice vector \(v\);
\(\|v\|\le2\sqrt\Delta\) by the planar lattice bound.
It is primitive within the lattice. Parallel lines
along \(v\) are spaced \(\Delta/\|v\|\) apart, so at
most \(5\cdot2^k/\sqrt\Delta\) intersect the shell.
The total number of used lines divided by the sum
of the area main terms is at most \(2^{14-E/2}\),
since \(\mathcal A>2^{-11}X\) per coset. That sum
of main terms equals \(K\pi G\,2^{-b}/(2\sqrt3)\).

On each line the shell cuts at most two integer
intervals in the parameter \(z+iv\). If
\(\det(v,z)=0\), at most one positive primitive point
can lie on it. Otherwise omit from the sieve all
prime divisors of \(Q(v)\det(v,z)\), where
\(Q(v)=4v_x^2+3v_y^2\) and choose \(z\) in the shell.
At any other prime beyond the wheel the polynomial
\(Q(z+iv)\) has discriminant \(-48\det(v,z)^2\),
hence two roots at split primes and none at inert
primes. Use the same upper sieve on split primes
with fraction \(2/p\). Its \(h_*(p)=2/(p-2)\)
dominates the split factor in (9). Omitting all
inert primes costs a factor at least \(1-1/1129\)
in (9), by the sum of inverse squares. For the
omitted split primes, their product divides an
integer of magnitude below \(2^{4k+6}\). The loss
in (9) is bounded by multiplying by
\(\prod(1-1/p)^2\) over those primes. Through
\(2^{29}\) use the [inverse Mertens bound](quadratic_line_radius_strip_square_budget.md);
above this point count at most \((4k+6)/29\)
divisors of that size among the distinct primes.
The retained fraction is at least
\[
 (1-1/1129)
 \left(\frac{12.59689}{1.782 L(1+1/(2L^2))}\right)^2
 \exp\left(-\frac{2(4k+6)}{29(2^{29}-1)}\right)>.11,
 \qquad L=29\log2 .
\]
The remainder per line is at most
\(2Z_0^2(1+\log Z_0)^2+1\), counting both intervals
and all residue classes for the paired sieve weights.
Multiplication by \(2^{14-E/2}\) gives a total error
less than \(2^{-75}\) times the area main term. Use
(1) for the sum of the actual interval lengths in
integer points, then (9) with the .11 factor and
the same GRH marginal. This proves (10).

## Cost implication

At \(b=2k/3+64\), even a free test of each fixed
guess needs more than \(2^{b-10}\) guesses for
half odds by (10), since \(2^{24}R/\log X<.918\).
With \(q\) bits of unrestricted advice the same lower
bound is divided by \(2^q\). The constant-precision
and affine estimates concern coordinate guesses,
not arbitrary arithmetic circuits for the full word.

One way to evade the list cost is to learn a whole
prefix by an exact count over a dyadic class, then
split only occupied classes. For a known singleton
slot each child query could give one new bit, but
at this cut even \(b\) serial queries would have
only 0.151–0.166 projected T4 seconds apiece within
the acquisition budget, before locating the slot.
A useful next test would have to reuse the parent
count in both children or recover many bits per
query while including the nonprimitive cancellations.
There is no measured implementation for this step.
This is an analytic calculation with no label collection,
training, benchmarking or new prime proof.
