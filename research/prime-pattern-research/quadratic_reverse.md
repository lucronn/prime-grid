# Counting the occupied classes by reversing the average

[Protocol and inverse Gram experiment](quadratic_gram.md) ·
[Finite bounds and local controls](quadratic_reverse.py)

## Statement

Take the [original one-layer start law](quadratic_single.md).
Write \(n=166096422,\ X=2^n,\ h=2^{55365475},\
F=h^2,\ B=2^{25},\ R=13332059\), and let \(L\) be the
product of primes \(1,7\bmod8\) through \(B\). Take
\(A=F\alpha-1,\ Z=hL\beta\) in the prescribed intervals
of lengths \(\Delta A=X2^{-30},\ \Delta Z=X2^{-55}\).
Require \(A\) coprime to the odd primorial through \(B\)
and to \(\beta\). Write \(s=1+4i,\ 1\le |s|<2R\), with
\(m=|s|\). There is one signed choice per positive odd slope.
For positive representations of \(N_s=A^2-2Z^2s^2\) by
\(x^2+8y^2\), let \(H_s\) count all pairs and \(H_{s,c}\)
those in admissible column class \(c\) as in the
[Gram calculation](quadratic_gram.md). Set \(H=\sum_s H_s\).

For **each** slope the following bounds hold over uniform
accepted starts, even with all the following data fixed.

* Choose one of \(2^k\) equal subintervals of each of the
  two sampling intervals, \(k=100000\).
* Specify \(\alpha,\beta\bmod 2^k m\), with
  \((F\alpha-1,m)=1\).

For any of the \(C(m)\) admissible classes,
\[
 0.99986<C(m)\,E[H_{s,c}\mid\text{specified data}]<1.00004 .
\]
Consequently \(0.99986<E[H_s]<1.00004\) and
\(E[H]<13,332,593\). This is a count with multiplicity.
No distribution for primality or independence across slots
enters the proof. Even after those input digits are specified
every admissible class occurs somewhere among the completions.
An exact generator covering all representations cannot discard
a class solely from those digits. Occupancy for a single given
start and the distribution restricted to primes remain open.

## Reverse parametrization

Use four-square coordinates \(\lambda=(a,b,c,d)\) and define
\[
 Q=\|\lambda\|^2,\quad
 M_\lambda=\begin{pmatrix}a&c\\-b-d&b-d\end{pmatrix},
 \quad P=\operatorname{diag}(1,1/2)M_\lambda,\quad
 D=\det M_\lambda=a(b-d)+c(b+d).
\]
Here \(D\) denotes the bilinear value. We require \(Q=A\)
and \(D=Zs\). Restrict from the start to \(a=1\bmod4\),
\(c=2\bmod4,\ b+d=2\bmod8\). The
[Gaussian bijection](quadratic_single.md) gives exactly
one such point per positive representation when the gcd
conditions hold. This orientation also determines the column
class of \(P\). Counting all orientations and dividing by 16
inside a specific class could change the answer.

Put \(H_0=h/2,\ J=Lm,\ T=\sqrt X/h\). Write
\(\lambda=r+ht,\ 0\le r_i<h\). The dyadic seeds satisfy
\[
 Q(r)=-1\bmod 2h,\qquad D(r)=0\bmod h
\]
and the orientation. There are exactly \(h^2/16\). At \(h=8\)
the four possibilities have \(a=1,\ c=2,6\) and
\((b,d)=(3,7),(7,3)\). At every doubling the two next-bit
equations have independent rows \(r,\nabla D(r)\) modulo two,
of weights three and two respectively. Each bit pair has four
lifts. The remaining dyadic condition is linear,
\[
 r\cdot t=-(Q(r)+1)/(2h)\pmod {H_0}.
\]
Choose a projective right kernel \(v\bmod J\) and impose
\(M_{r+ht}v=0\bmod J\). At each prime of \(J\) a row or
column contains a unit once \(Q\) has passed the wheel, so
the kernel is unique by the determinant condition. There are
\(J\prod_{p\mid J}(1+1/p)\) possible kernels before the wheel.
For fixed \(r,v\), the three linear conditions cut out one
coset of a lattice \(\Lambda\) of determinant \(H_0J^2\) in
\(t\)-space. The two odd equations have independent unit
pivots on disjoint pairs of coordinates and \(h\) is a unit
modulo \(J\).

The real volume of the full region in \(t\)-space is
\[
 V=\frac{\pi^2}{\sqrt2}\frac{\Delta A\,m\Delta Z}{h^4}.
\]
Indeed put \(u=(a,c), w=(b-d,b+d)/\sqrt2\). The squared
radii in the two orthogonal planes \((u\pm w)/\sqrt2\) are
\((Q\pm\sqrt2D)/2\). Their Jacobian from \(Q,D\) has absolute
value \(1/\sqrt2\), and planar area is \(\pi\) times the
increment in squared radius. Both radii stay positive by the
original endpoint margin. Restricting to the two chosen bins
multiplies \(V\) by \(2^{-2k}\).

Write \(W=\Delta A\Delta Z/(h^3L)\). Summing volume divided by
determinant over the seed pairs gives, before the wheel and
any additional restrictions,
\[
 W\,\frac{\pi^2}{8\sqrt2}\prod_{p\mid J}(1+1/p).
\]
The remaining argument bounds the error in using this volume
on average, including the exceptional lattices.

## Local densities

At an odd \(p\mid J\), both rows of \(P\) are multiples of
a row vector \(w\) perpendicular to \(v\) modulo \(p\).
Write \(P=u w^t\), so \(Q=q_2(u)q_1(w)\) with
\(q_j(x)=x_1^2+jx_2^2\). The fraction of right kernels with
\(q_1(w)\ne0\) is \((p-\chi_{-1}(p))/(p+1)\). For those
kernels the remaining probability that \(Q\) is a unit is
\((1-1/p)(1-\chi_{-2}(p)/p)\). These are the elementary
binary norm counts over the field. For \(p\le B\) odd
outside \(J\), \(Q\) has \(p^3+p^2-p\) zeros modulo \(p\),
by the split four-variable quadratic form count, or summing
two binary norm counts. Thus the unit probability is
\((1-1/p)(1-1/p^2)\). Such primes are \(3,5\bmod8\).

Including the projective factor above, at every odd wheel
prime the resulting factor is
\[
 (1-1/p)(1-\chi_{-1}(p)/p)(1-\chi_{-2}(p)/p).
\]
Write \(\rho=\prod_{3\le p\le B}(1-1/p)>1/16\) over
primes. The unsplit main term with wheel is \(W\rho C_B\)
where
\[
 C_B=\frac{\pi^2}{8\sqrt2}
 \prod_{3\le p\le B}(1-\chi_{-1}(p)/p)(1-\chi_{-2}(p)/p).
\]

### Extra digits and the column class

At \(p^e\parallel m,\ p^j\parallel J\) one has \(j\ge e\).
Sum over all right kernels. Each matrix with unit \(Q\) and
determinant zero modulo \(p^j\) is counted once. Modulo
\(p^e\) fix a generator \(u\) of the desired column line of
\(P\), then \(P=u w^t\) uniquely. Prescribing the unit value
of \(Q\) leaves exactly \(p^{e-1}(p-\chi_{-1}(p))\) choices
of \(w\) by the binary norm count and smooth lifting.
At every further digit, prescribing a determinant digit leaves
\(p^3\) lifts by a unit cofactor. First give \(j-e\) zero
digits, then the \(e\) digits of \(D/(hJ)\) fixed by the
signed \(\beta\). The factor two between the determinants
of \(P\) and \(M_\lambda\) is a unit. Thus the exact extra
fraction over the odd part is \(1/(m\varphi(m)C(m))\).
If the right kernel is fixed as well, the two norm characters
must multiply to the prescribed character of \(Q\). Generally
this removes half of the left lines at a prime.

For the dyadic conditions use the homogeneous lattice of
differences in \(t\). Under an allowed shift \(t\mapsto t+z\),
\[
 \Delta\alpha=r\cdot z/H_0+2t\cdot z+Q(z),\quad
 \Delta(D/h)=\nabla D(r)\cdot z+h\big(D(t+z)-D(t)\big).
\]
To vary \(D/h\bmod 2^k\) choose \(z\) with \(r\cdot z=0\)
modulo \(H_0\) and the required gradient value, possible by
the independent rows. Shifts \(H_0 y\) preserve that digit
string and vary \(\alpha\) by \(r\cdot y\bmod2^k\).
Odd conditions can simultaneously be preserved by CRT.
Hence \(\alpha,\beta\) are jointly uniform modulo \(2^k\).
All the stated congruences are constant on cosets of
\(2^k m\Lambda\). In particular \(D/(hJ)\) is well defined
there since the odd rows of both the point and a lattice
difference kill the same kernel and their mixed determinant
is divisible by \(J\). The dyadic argument uses \(2^k\mid H_0\).

The desired main term is therefore
\[
 W\rho C_B\,\frac{2^{-4k}}{m\varphi(m) C(m)}.
\]
Its extra fraction exceeds \(2^{-400079}\), since
\(m<2^{25}\) and \(C(m)\le m/\rho<2^{29}\).
The proof below also works with any of the extra conditions
summed out.

## Averaging the dual lattices

Average uniformly over the normalized seeds \(r\) and all
right kernels \(v\), before the wheel. Let \(N(S)\) be the
mean number of nonzero dual vectors of sup norm at most
\(S/T\). Every such vector has the form \(w/(MJ)\), with
\(M\mid H_0\) the minimal dyadic denominator. Write
\(K=MJS/T\). A nonzero numerator requires \(K\ge1\).

For \(M>1\), \(w\) modulo \(M\) is an odd multiple of \(r\),
by the dual of the linear dyadic equation. In particular
\(D(w)=0\bmod M\) and \(Q(w)\) is minus that odd multiplier
squared. At most four multipliers are possible. Each residue
of \(r\) modulo \(M\ge8\) has at most \((h/M)^2\) lifts.
Thus the seed fraction compatible with \(w\) is at most
\(64/M^2\), also valid trivially for \(M=1,2,4\).

Modulo \(J\) the numerator has the form
\[
 (f v_1,\ g(v_2-v_1),\ f v_2,\ -g(v_1+v_2)).
\]
So \(D(w)=0\bmod J\), and the two pairs \((w_a,w_c)\) and
\((-(w_b+w_d)/2,(w_b-w_d)/2)\) lie along \(v\). At a prime
power \(p^j\parallel J\), if the common valuation truncated
at \(j\) is \(l<j\), a primitive pair after division determines
\(v\bmod p^{j-l}\), leaving \(p^l\) lifts. For \(l=j\) all
directions are allowed. The compatible fraction is at most
\(\gcd(J,w_a,w_b,w_c,w_d)/J\).

For a fixed integer value of \(D(w)\), at most
\(65K^2(1+\log K)\) numerators have height at most \(K\).
Write the first row \((w_a,w_c)\) as a positive multiple of
a primitive pair of sup norm \(b\). There are at most \(8b\)
pairs, \(K/b\) multiples and \(1+4K/b\) choices of the other
row on its affine line. Include the zero first row separately
with at most \(9K^2\) choices. To sum the gcd weight majorize
it by \(\sum_{d\mid J,\ d\mid w}d\). After division by \(d\)
the height is \(K/d\) and the determinant modulus is at least
\(MJ/d^2\). There are at most \(1+8K^2/(MJ)\) determinant
values. Summing \(1/d\) gives
\[
 N(S)\le4160\!\!\sum_{\substack{M\mid H_0\\K\ge1}}
 (1+\log K)(1+\log J)
 \frac{J S^2}{T^2}\left(1+\frac{8MJS^2}{T^2}\right).
\]
This is an absolute estimate on the entire dual sum, including
directions with many unusually short vectors.

The [wheel census](quadratic_single_bounds.py) gives
\(\log_2 J<24659607\). The two exponential factors
\(J/T^2,\ H_0 J^2/T^4\) are bounded by
\(2^{-30705865},2^{-6046256}\), respectively.
For \(1\le S\le 2^{703651+j}\), \(j\ge0\), the last display
is bounded by \(2^{100}(1+j)2^{-6046256}S^4\). The
[integer checks](quadratic_reverse.py) account for the
number of dyadic denominators and the logarithms.

### From frequencies to lattice counts

Use a convolution of eight uniform probability densities on
the four-dimensional cube of radius \(\delta=T2^{-k-400}\)
in \(t\)-space. Expand or contract the two bins in \(Q,D\)
at each endpoint by \(X2^{-k-390}\) before convolution.
On the relevant region \(\|\lambda\|_2<2\sqrt X\), a shift
of size at most \(8\delta\) in each \(t\) coordinate changes
each quadratic by less than this amount. The resulting two
functions bound the desired indicator from above and below.
The relative volume change is below \(2^{-330}\), including
\(m=1\). The Fourier modulus is bounded by the adjusted
volume times
\(\min(1,(\delta\|\xi\|_\infty)^{-8})\).

A condition on residue classes in the affine lattice can be
counted on a union of cosets of \(d\Lambda\). Each coset
has the same main volume divided by \(d^4\det\Lambda\).
By Poisson summation the absolute mean error in units of
volume divided by \(\det\Lambda\), even for a different
union at every seed, is at most
\[
 \sum_{j\ge0} 2^{-8j} N(2^{k+401+j}d).
\]
Indeed there are at most \(d^4\) cosets and the dual
frequencies lie in \(\Lambda^*/d\). The first term includes
the entire low-frequency cube. The sum converges by the
fourth-power estimate. This also justifies applying Poisson
to the smoothed compactly supported functions.

First impose the signature and exclude isotropic right
kernels at primes of \(J\). The remaining wheel primes have
bad density at most \(2/p\), independent by CRT. The sum
is below \(2\log16<6\). Sieve by the two Bonferroni
truncations at orders 128 and 129, omitting primes already
forced by \(m\). The gap in the independent factors is at
most \(6^{129}/129!<2^{-380}\) before conditioning on the
remaining wheel, whose survival exceeds \(\rho^2>1/256\).
Use one common upper or lower smoothing function throughout
each signed sieve sum, so the volume change is charged once.

Allow also an extra common prime \(B<p\le2^{500000}\).
The auxiliary modulus has at most
\(k+25+25\cdot129+500000=603250\) bits in its logarithm.
After \(130B^{129}\) wheel terms and a union over these
primes, the total mean Fourier error is below \(2^{-2720000}\)
in the above units. Even charging the inverse signature mass,
the projective factor below 16 and wheel conditioning leaves
more than two million bits of margin.

## Removing the second gcd

For \(B<p\le2^{500000}\), a common divisor of \(A,\beta\)
requires \(Q=D=0\bmod p\). These equations have at most
\(4p^2\) solutions. Over the algebraic closure evaluate
\(a+bz+cz^2+dz^3\) at the four primitive eighth roots.
The product for each reciprocal pair is \(Q\pm\sqrt2D\).
Both products must vanish, a union of four planes, each
containing at most \(p^2\) rational points by projection
to two independent coordinates. These primes are coprime
to \(hJ\) and to all specified moduli. The preceding
Poisson calculation therefore removes at most \(4/B\)
of the joint main term plus the charged absolute error.

For larger primes we give a separate bound, needed for
the lower estimate only. Put \(T_0=T2^{-600000}\). Discard
seeds with a nonzero dual of sup norm at most \(1/T_0\).
Their fraction is at most \(N(2^{600000})<2^{-3640000}\).
For a lower bound subtract their volume contribution and
use the same absolute Fourier bound on the retained seeds.

Let \(l_1\le\cdots\le l_4\) be the successive sup minima of
a retained lattice and take independent columns attaining
them. By Minkowski's second theorem
\(\prod_i l_i\le\det\Lambda\). Their index in \(\Lambda\)
is at most 24 by determinant expansion. The cofactor vector
of the first three divided by \(\det\Lambda\) is a nonzero
dual vector of height at most \(6l_1l_2l_3/\det\Lambda\).
Thus \(l_4\le6T_0\). In each of at most 24 cosets center
the parameter box at a point of the region if it has one.
Cramer's rule and coordinate differences bounded by \(3T\)
give radii \(72T/l_i\) in the four integer parameters.
All lengths exceed \(2^{599990}\), and their product summed
over the cosets is at most \(2^{40}T^4/\det\Lambda\) since
\(\prod l_i\ge\det\Lambda/24\).

The two quadratics in these parameters are coprime over
the rationals. The first is an invertible affine transform
of a positive definite rank-four form, the second is not
proportional to it. Their resultant in the fourth parameter
is a nonzero polynomial of degree at most four in the first
three. On the box its absolute value is below \(X^6\):
all four translated coordinates have magnitude below
\(2^{10}\sqrt X\), each parameter step has magnitude at
most \(\sqrt X\) per coordinate, and the four-by-four
Sylvester determinant suffices. The leading coefficient
of \(Q\) in the fourth parameter is positive and below
the same bound.

Exact zeros of the resultant cost a fraction at most
\(4/2^{599990}\) by the polynomial zero bound on a product
grid. Otherwise at most \(6n/500000<2^{20}\) primes in
this range divide it for a given triple of parameters.
Except when the leading coefficient vanishes modulo \(p\),
each such prime allows at most two final residues. The
exceptional primes divide a fixed integer, so there are
also at most \(2^{20}\) of those. For each of them apply
the degree-two zero bound to \(Q\) on the full box modulo
\(p\). It stays nonzero because the change of variables
has determinant a power of two times a divisor of \(24!\)
times a product of wheel primes. Each residue has frequency
at most \(1/p+2^{-599990}\) per coordinate. Thus the loss
is below \(2^{30-500000}\) of the parameter boxes.

The full annulus has \(V>2^{-86}T^4\). Including the box
factor, wheel and signature, this last error is below
\(2^{-99000}\) relative to the requested term. In particular
the narrow bins and low-digit conditions survive the large
gcd removal.

## Conditioning, constants and implications

The corresponding start count without a class constraint
is \(W\rho\,2^{-4k}/(m\varphi(m))\) before the second gcd,
up to relative error below \(2^{-100}\). This follows by
complete periods of the odd primorial times the specified
residue modulus in the two integer intervals. Both have
millions of spare bits after the restriction. As in the
[original acceptance estimate](quadratic_support.md), for
\(B<p\le2^{100}\) the extra common-prime probability is at
most \((1+2^{-190})/p^2\) by adding this prime to the periods.
For larger primes fix \(A\), with at most \(n/100\) such
factors, and charge \(2^{-100}\) plus the reciprocal length
of the restricted progression in \(\beta\) for each.
The relative loss is below \(3\cdot10^{-8}\).

For \(P_a=\prod_{p\le B,\ p=a\bmod8}(1+1/p)/(1-1/p)\),
\[
 C_B=\frac{\pi^2}{8\sqrt2}
 \prod_{3\le p\le B}(1-p^{-2})\,\frac{P_7}{P_1}.
\]
The product is between \(8/\pi^2\) and
\((8/\pi^2)/(1-1/B)\) by the integer tail. The existing
[integer floor sums](quadratic_support.md) put
\(\log(P_7/P_1)\) within 0.000084 of 0.346526030091.
The common one-sided remainder bound applies to both log
products. The finite checks use rational exponential and
square-root bounds. With numerator loss \(4/B+2^{-80}\)
and denominator conditioning factor at most \(1+4\cdot10^{-8}\),
the lower and upper endpoints round outward to
**0.99986832 and 1.00003652**. This proves the stated bounds.

A prime contributes exactly one normalized representation.
With \(K\) the true prime count, a uniform draw from all
incidences has prime probability \(E[K]/E[H]\), against
\(E[K]/R\) for a uniform start and slot. Even a free uniform
incidence sampler gains at most **1.000132×**. Other choices
of weighting require their own analysis.

For a fixed requested block, a uniform canonical seed and
right kernel hit an occupied pair for a given slope with
probability at most \(16H_s/(h^2J)\), even granting a free
completion oracle. The reverse average therefore gives a
small output count while blind seed proposals still fail.

### Updated stream price

Use the [same two prime-count moments](quadratic_support.md),
giving \(\Pr(K>0)\ge47/80\). Charge \(1/5000\) for any
composite parity hit, \(2^{-100}\) for sampling and
\(1.00004R/\text{cap}\) by Markov for output overflow.
Include all rejected work and index extraction in the
233.276105-day allowance. The table uses the 1 ms doubling
model, including two proof paths, 75 reserve days and
one millisecond per slot. The last column measures only
the bandwidth for one transfer of four full coordinates.

| Output cap | Conditional probability lower bound | Time per output at cap | GB/s |
|---:|---:|---:|---:|
| 153,000,000 | 50.0158% | 131.73 ms | 0.3153 |
| 160,000,000 | 50.3971% | 125.96 ms | 0.3297 |
| \(2^{28}\) | 53.7632% | 75.08 ms | 0.5531 |

Generate indices to flip parity in the same 1,666,508-byte
array. A complete generator within this price is still
missing. Direct search at equal independent rates remains
**400,722 T4-years** for 50%, including replay. Target
throughput and the prime moments remain projections.

## Reproduction

Use the [one-core Python command](quadratic_prefix.md) with
[quadratic_gram.py](quadratic_gram.py) and
[quadratic_reverse.py](quadratic_reverse.py). The latter
verified 5,440 dyadic lifts, 9,020 dual phases, 92,480
quotient classes, 48,832 pairs each for primal and dual
odd conditions, 46,074 distinct frequencies, 129,830
unrestricted points, 114,704 rank-one matrices, 3,596
joint cells and 14,208 next digits. Freezing the right
kernel missed 127 lines in the negative controls.

An independent prime-researcher enumeration used the full
dyadic seeds through 64, 87,296 lifts and 144,336 phases.
Odd controls included composite moduli 9, 15, 21, 25 and
45. The second agent directly enumerated matrices modulo
3, 5, 7, 9 and 11, with 16, 96, 384, 432 and 1,200
survivors, and checked the conditional lifts and image
counts. These are finite controls on the arithmetic. The
target-size result uses the bounds above.
