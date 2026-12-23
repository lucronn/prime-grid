# Sparse recovery after a partial wheel projection

## Question and scope · 2026-12-19

Can we impose just some odd factors and some low binary bits,
then list the few nonzero outputs in the selected class? Allow
all cancellations within a physical coefficient, or even within
an entire compatible child of the [whole-wheel tree](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Give the projection itself zero cost. Test the listing price at
one operation per nonzero output and \(10^{15}\) operations per
second. A projection intended to group slots must be able to
retain two different padded slots of the same root in one bin.

Except with probability below \(2^{-16}\) across 386 starts,
listing a useful grouping bin within the full search allowance
requires an **omitted odd factor below \(2^{501}\)**. A useful
bin contains a marked output of the sampled root. This bound
allows the projection to depend on all starts and answers. A
second count gives the obstruction even with every norm residue
free when a direct root-orbit sweep supplies the signed residues.
Both arguments count outputs. They leave open evaluating an
individual parity without recovering the support.

## Uniform roots at one height

Use \(K=166490646,\ d=111490646,\ \ell=47693,\ q=2^{16}\),
\(\nu=K-\ell-18,\ P=2^\nu\), and the 3,352-prime wheel
\(2^{\ell-1}<M<2^\ell\). Put
\[
 T'=M2^{K-\ell},\qquad R'=T'/q=4MP,\qquad J=MP .
\]
Condition on any sampled even height \(y\) prime to three in
\([175T'/1024,T')\). The legal roots \(0<x_0<R'\) satisfy
\[
 x_0=1\bmod 4,\qquad
 x_0^2=1+2y^2-2^d\bmod 2^{d+1},\qquad
 (2y^2-x_0^2,M)=1 .
\]
The oriented solutions form one class modulo \(2^d\). Indeed
two such roots have sum of valuation one, so their difference
is divisible by \(2^d\), and a shift by \(2^d\) preserves the
square. The sampling law is uniform conditional on \(y\).
Writing
\[
 h_p(y)=\#\{u\bmod p:2y^2-u^2\ne0\bmod p\}\ge p-2 ,
\]
the number of possible roots is exactly
\[
 N_y=2^{\nu+2-d}\prod_{p\mid M} h_p(y).
\]
There is no restriction at three on \(x_0\). The physical
positions \(x=x_0+iR'\) use \(-2q\le i<2q\), the strict cone
\(|x|<\sqrt2 y\) and \(3\nmid x\). Each physical position
determines its unique root modulo \(R'\). The following uniform
bound avoids an estimate of the distribution of wheel primes.
\[
 \frac{1}{M}\prod_{p\mid M}h_p(y)
 \ \ge\prod_{\substack{5\le n\le65535\\ n\ \mathrm{odd}}}
                (1-2/n)=3/65535>2^{-15}.
\]

## Projections and the price of a sparse bin

For \(D\mid M\) and \(a\ge0\) project the address
\(e=(x-1)/4\) modulo \(2^aD\). Equivalently retain \(x\)
modulo \(2^{a+2}D\). Give the oriented congruence above for
free, replacing \(a\) by \(a'=\max(a,d-2)\). Since two padded
addresses differ by \(J(i-i')\) and \(0<|i-i'|<2^{18}\),
every grouping projection satisfies \(a'\le\nu+17\).
Larger depths already separate every pair of slots in a root.

Consider either of the following sets of outputs at a fixed
height, across **all** legal roots.

* Take the marked physical positions after the exact row
  coefficients have been reduced modulo two.
* Put \(j=\max(0,a'-\nu)\). Take the odd depth-\(j\) child
  parities after summing all positions in each child. A child
  determines a single bin since its \(x\)-period is \(2^jR'\).

In either case each output determines one root. The argument
holds for either choice, or for any fixed marking law with
that property. The law must be defined over the whole
conditional population before selecting a particular root.
In the second convention a useful bin must contain an odd
child of that root. The two conventions can even be chosen
adaptively here. If the physical list fits it covers every
odd child too, and otherwise only the child list can qualify.
In either case a bin qualifying at size \(U\) can serve at
most \(U\) distinct roots. There are at most
\(2^{a'+2-d}D\) bins by the known low congruence. Consequently
for fixed \(D,a'\), with \(Q=2^{\nu-a'}M/D\),
\[
 \Pr(\text{some mark of the draw is in a bin of size}\le U
       \mid y)
 \le \frac{U2^{a'+2-d}D}{N_y}<\frac{2^{15}U}{Q}.
 \tag{1}
\]
This counts all possible branches at once. No uniformity
assumption on the locations of the marks enters the bound.

For \(a'\le\nu\) there is also an exact fiber count. Each
nonempty bin of legal roots has
\[
 H=2^{\nu-a'}\prod_{p\mid M/D}h_p(y)
\]
members by CRT. If \(Z\) of them have odd root answers, the
conditional chance of drawing one of those odd answers in
that bin is \(Z/H\). Averaging gives
\(\Pr(\text{draw is odd and }Z<\theta H\mid y)\le\theta\).
Counting bins as in (1) also handles the extra 17 binary bits
where a root can meet several different bins.

For comparison, when \(a'\le\nu\) an explicit scan before
parity cancellation has a deterministic lower bound. In any
bin meeting a legal root, every block of \(3Q\) consecutive
grid positions cycles through the omitted wheel residues
and the class at three. Exactly \(2H\) positions per block
pass both tests. The width of the open cone in units of
\(R'\) is at least \(2\sqrt2\cdot175\cdot64>3(2^{13}+1)+1\).
Since the bin spacing is \(R'/Q\), it contains more than
\(2^{13}\) complete blocks. Thus even after granting all
wheel tests, scanning every legal position costs more than
\[
 2^{14} 2^{\nu-a'}\prod_{p\mid M/D}(p-2)
\]
visits. The per-call cap below requires \(\nu-a'\le51\)
and at most twelve omitted primes. For the thirteen smallest
possible odd primes above three the product already satisfies
\[
 (3\cdot5\cdot9)(11\cdot15\cdot17)(21\cdot27\cdot29)
 (35\cdot39)(41\cdot45)>2^{7+11+14+10+10}=2^{52}.
\]

### Adaptive selection of the odd and binary parts

For a threshold \(Q\ge2^b\), sum (1) using
\(Q^{-1}\le2^{-b/2}Q^{-1/2}\). The sum of the latter weights
over every possible grouping projection, counting each
effective depth only once, satisfies
\[
 \sum_{D,a'} Q^{-1/2}
 \le \frac{2^{17/2}}{1-2^{-1/2}}
       \prod_{p\mid M}(1+p^{-1/2})<2^{128}.
\]
Indeed the prefactor is below \(2^{11}\). In ascending order
\(p_i\ge2i+3\), so
\[
 \sum_{p\mid M}p^{-1/2}
 \le\sum_{i=1}^{3352}(2i+1)^{-1/2}
 \le\int_0^{3352}(2u+1)^{-1/2}\,du
 =\sqrt{6705}-1<81 .
\]
The product is below \(\exp(81)<2^{117}\), using
\(\log 2>9/13\) from the first three positive terms of
\(2\operatorname{arctanh}(1/3)\).

Across \(386<2^9\) draws the probability that **any** useful
grouping bin with \(Q\ge2^b\) has at most \(U\) outputs is
less than \(2^{9+15+128-b/2}U\). This union covers adaptive
ordering, selection and repeated use of the projections.

* At 43,595 seconds per call the operation cap is below
  \(U=2^{66}\). Take \(b=468\) for an exception below \(2^{-16}\).
* Allocate the entire 17,612,443-second search allowance to
  one bin. The cap is below \(U=2^{74}\). Take \(b=484\)
  for the same exception.

In the latter case a usable sparse bin thus requires
\(M/D=2^{a'-\nu}Q<2^{501}\) outside the exception. This
allows any implicit implementation of the partial projection.
It gives no upper bound on the cost of retaining those factors.

## Free norm residues and explicit odd orbits

Suppose an explicit projection visits every primitive
\(D\)-th root orbit up to Frobenius, inversion and cubing.
With \(k\) distinct prime divisors of \(D\), CRT gives all
\(2^k\) Legendre sign vectors for the primitive exponents.
The three actions change signs by a subgroup of size at most
eight, so at least \(2^{k-3}\) orbits must be visited, as in
the [whole-row count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Even at one operation per orbit the strict annual cap requires
\(k\le76\). Equal per-call pricing requires \(k\le68\).

Now grant the full value of \(2y^2-x^2\bmod M\) as well as
the chosen signed residues \(x\bmod D\). At a prime dividing
\(D\) the norm is determined by \(x\). At any omitted prime
there are at most \((p+1)/2\) possible norms, including the
case \(x=0\bmod p\). The number of odd bins is bounded by
\[
 D\prod_{p\mid M/D}\frac{p+1}{2}
 \le M\,2^{-(3352-k)+15},
\]
since \(\prod_{p\mid M/D}(1+1/p)\le
\prod_{5\le n\le65535,\ n\ \mathrm{odd}}n/(n-2)<2^{15}\).
The norm residue is constant on each child used above.
After multiplying by \(2^{a'+2-d}\) and dividing by \(N_y\),
the bound for a fixed projection is
\[
 U\,2^{-(3352-k)+30+17}.
\]
There are fewer than \(2^{28}\) effective depths. At most
\(3353^{76}<2^{912}\) signed subsets are possible, encoding
their sorted prime indices and padding by zeros. With the
whole annual cap, the union probability is below
\[
 2^{74-3276+30+17+28+912+9}=2^{-2206}.
\]
For at most 68 signed primes the same annual listing cap
gives \(2^{74-3284+30+17+28+816+9}=2^{-2310}\).
Thus even all the extra square residues leave too many
outputs to list on a useful grouping bin for this orbit
strategy. Dropping some norm information can only merge bins.

These are unconditional counting results under the stated
sampling law. They require neither a prime-density model nor
independence among the outputs. The bounds cover explicit
recovery of a whole bin's support. Targeted sketches, a direct
evaluation of one requested parity, further discriminants
that change the bins, and methods exploiting identities of
the two theta factors remain open. This paper calculation
uses no production powers, timing run or new fitted data.

## Prime entries before the wheel match

For the projection \(a=\nu,\ D=1\), list every
physical address inside the cone at the chosen
\(y,x_0\bmod4P\) with \(3\nmid x\) and prime
\(2y^2-x^2\). Include even the tiny ones. Each
is an odd entry by the [reflected identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
Let \(Z\) count these addresses. Every successful
selection from the reflected search must use one
of them. Before the wheel restriction a low bin has
exactly \(M\) possible phases, of which some number
\(m(y)\) are admissible. For \(Z\le t\), at most
\(t\) admissible phases in that bin can yield a
success, since each position fixes its phase.

Across all heights, each with the same number of
low bins, the exact mean of \(m(y)\) is \(M\delta\)
by the [whole-wheel start count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Counting successful phases in the numerator and
all legal phases in the denominator thus gives
\[
 \Pr(\text{any successful selected row with }Z\le t)
                         \le\frac{386t}{M\delta}.
\]
The bound covers arbitrary ordering and stopping.
For \(t=2^{47671}\), the [wheel replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelhasse.md)
gives \(M>.8\cdot2^{47693}\) and the
[directed survival product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsign.md)
gives \(\delta>.18\). The debit is below .000640.
Thus **if** the conditional .5007047600 floor
is achieved, success from rows with more than
\(2^{47671}\) such projected prime addresses has
probability above .50006476. Only this last
consequence uses the floor and its assumptions.
Early exit cannot make a complete pre-wheel
prime-address list affordable on the successful
path. There is no claim that computing one addressed
bit requires generating the list. An independent
prime-researcher checked the fiber, norm and
projection constants.
