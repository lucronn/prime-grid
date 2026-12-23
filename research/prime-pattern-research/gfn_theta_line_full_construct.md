# Occupied divisor rows at full binary precision

## Protocol before controls · December 21, 2026

Use the third and fourth [one-band designs](gfn_theta_line_rays.md#physical-choices-and-supply).
Require the full 112 million binary places, all odd wheel primes with
their padding, the product residue at three, orientation and the
continuous product window for every start. Test whether a completed
rectangle at x equal to one proves more than \(2^{113000000}\)
occupied unit groups even after enforcing coprimality. Try the
43-million common shift at both powers of q and the six-million
reduction of J at as many of the 462,000 powers as the bound permits.
Record the boundary of the certificate and the limitation of the
39-million reduction. The product condition at the variable start
and the discrete coefficient lattice are separate requirements.

Use a Weil bound with common-divisor losses on the rectangle.
For shared factors check a short initial range by scaled rectangles,
then a divisor-function moment on arithmetic progressions. For the
upper tail try the thirteenth moment for unusually many divisors and
the [cofactor support bound](gfn_theta_line_square_tail.md#summing-the-root-multiplicity-over-its-actual-support)
for the rest. Require a positive lower bound after all losses.

Compare direct rectangle enumeration with unit inversion and scaled
rectangles at two small shifts and one held-out higher shift. Require
exact agreement on the sets, including common factors, and a detected
difference on dropping the mod-three test or the gcd test. Check the
divisor moment majorant for small powers and the integer inequalities
behind the physical bounds. Reject on any mismatch. These fixtures
test identities, with no training, target labels or fitted parameters.
Aim for less than one low-priority M4 CPU second, no GPU or cloud.

### Extension after the first controls

The original bound passed through \(q^{374000}\) and lost
3,427,886 bits against the main term at \(q^{462000}\) on the
six-million split. Try to cover **all** powers by averaging the odd
complete sum over products of the two Fourier frequencies. Use a
second moment on the entire odd part, a pointwise binary bound and
the second divisor moment to count product multiplicity. Extend
the cofactor tail by splitting the upper range and using moments
through order 15. Test the primitive sum reduction for every pair of
frequencies on small mixed moduli, the odd second moment and the
binary bound independently. Reject on any discrepancy or if the
error or discarded count reaches half the main term.

## What survives

In the [positive progression](gfn_theta_line_rays.md#physical-choices-and-supply)
put \(M=332192808,\ K=16259998,\ q=67108859\). Use the
indicated padded J and \(H=Qw,\ Q=J2^tq^r\), with all the
prescribed powers \(r=2b\). In both cases \(D=3Q=RP\),
\(R=2^{112000000}\), P odd. Every prime through \(Y=2^{26}\)
and no larger prime divides D. In particular
\(\varphi(D)/D>.031\) by the [finite wheel bound](cf_sieve.md#a-finite-sieve-calculation-without-constructing-the-primorial).
Take the single unit target \(u=1\bmod Q,\ u=2\bmod3\).

| h | t | r | Coprime occupied groups, strict lower bound |
| ---: | ---: | ---: | ---: |
| 166,096,403 | 43,000,000 | 2 | \(2^{123096364}\) |
| 160,096,403 | 49,000,000 | 462,000 | \(2^{111084416}\) |

These are counts of distinct \(A\bmod J\) with at least one pair
\((A,B)\) fulfilling \(AB=u\bmod D,\ (A,B)=1\) and the continuous
interval and orientation conditions for **every** permitted start.
To be an actual divisor pair for a fixed start still requires
\(AB-1=Qwk,\ k=1+3i\) in the specified lattice. A direct
computation of the latter condition can skip provisional positions.

The 43-million row clears the proposed \(2^{113000000}\) count.
At all 462,000 powers the six-million reduction misses that count
even before the gcd check. Indeed \(q^{100}>2^{2599}\) gives
\(Z/D<2^{111089048}/3\). With the error below, the rectangle
has fewer than \(2^{111089048}\) pairs. Its lower bound above
uses the full precision.

Use \(U=2^{M-2h+24}\) and the [oriented box](gfn_theta_line_occupancy.md#actual-orientation-and-another-five-million-bits)
\[
 J\le A<2J,\qquad JU/8\le B<JU/4,\qquad Z=J^2 U/8 .
\]
Its area satisfies \(2^{M+21}<Z<2^{M+23}\). Here \(A<B\),
\(1+H<AB<1+HK\), using
\(2^{23}(1+2^{-26})^2(1+2^{-30})^2<K\). The first digit
is \(x=1\). A fixes its unit group and B lies in an interval
shorter than D, so there is at most one pair per group.

## Averaging dual products instead of charging every wheel prime

For intervals of positive integer lengths \(I,B_0\le D\) with
\(I B_0\le Z\), let C count products congruent to any fixed unit
modulo D. We show
\[
 \left|C-\frac{I B_0\varphi(D)}{D^2}\right|
 <2^{150}\left(\sqrt D+\sqrt{Z/R}\right).                  \tag{1}
\]
This argument uses the large binary part and holds uniformly for
the shorter intervals obtained by forcing a common divisor.

Write \(K_m(a,b)=\sum_{x\bmod m}^{*}e^{2\pi i(ax+b/x)/m}\),
where the inverse is modular and \(K_1=1\). Complete both interval
indicators with Fourier coefficients normalized by D. The zero
term gives the displayed main term. Each centered nonzero frequency
a has weight at most \(\min(I/D,1/(2|a|))\) in the first interval
by a geometric sum, and likewise for the second. The two axes cost
at most \(2\tau(D)(1+\log D)\) together. Indeed the Ramanujan sum
has magnitude at most \((a,D)\) by the prime-power formula, and
\((a,D)\le\sum_{d\mid D,\ d\mid a}d\). Use \(\tau(D)\le2\sqrt D\).
All unbased logarithms below are natural.

With both frequencies nonzero, write \(d=(a,b,D)=p s\),
\(p\mid P,\ s\mid R\), and put \(a=d a',\ b=d b'\). Reducing
the units modulo \(D/d\) costs exactly \(\varphi(D)/\varphi(D/d)
\le d\). At each remaining prime power at least one of \(a',b'\)
is a unit. By inversion if necessary and a unit change of variable,
the two local arguments become 1 and their product. CRT therefore
gives, up to fixed unit twists depending on d and the target,
\[
 |K_D(a,ub)|\le 8d\sqrt{R/s}\,
             |K_{P/p}(1,\eta a'b')|,\qquad (\eta,P/p)=1 .
\]
For the binary part at \(2^e\) with \(e\ge2\), fix an odd x modulo
\(2^{\lceil e/2\rceil}\) and sum over the other digits. The inverse
expansion forces \(x^2\) equal to the second argument modulo
\(2^{\lfloor e/2\rfloor}\). There are at most four unit roots there,
so the sum is at most \(4\cdot2^{\lceil e/2\rceil}\).
The cases \(e=0,1\) are immediate.

For the odd part \(m=P/p\), orthogonality in the second argument
gives \(\sum_{n\bmod m}|K_m(1,\eta n)|^2=m\varphi(m)\).
For each choice of signs and block ceilings \(F,G\) on the two
absolute frequencies, group products \(|a'b'|=n\le L=FG/d^2\).
There are at most \(\tau(n)\) pairs. A partial last period costs
one complete period. By Cauchy–Schwarz the sum of the odd absolute
values at this d is at most
\[
  \sqrt{L(1+\log L)^3(L+m)m}.
\]
Here \(\sum_{n\le L}\tau(n)^2\le L(1+\log L)^3\), proved below.
Empty blocks with \(L<1\) contribute zero. Multiplying by the
binary and reduction bounds and summing over d now costs at most
\[
 8\sqrt D\, FG(1+\log(FG))^{3/2}
 \left(3+4(1+\log P)\sqrt{P/(FG)}\right).
\]
In fact the two sums have weights \(d^{-3/2}\) and
\(p^{-1}s^{-1/2}\). Sum the first over all positive integers
by integration and use a harmonic sum times a geometric series
for the second. The symbol p here ranges over all divisors of P.

Start each axis with the block from one through
\(\lceil D/I\rceil\) or \(\lceil D/B_0\rceil\), then double its
ceiling until it covers the centered range. The weights are at
most \(2/F,2/G\) including the first blocks. Thus \(FG\ge D^2/Z\)
and \(\sqrt{DP/(FG)}\le\sqrt{Z/R}\). There are four sign choices,
fewer than \(2^{28}\) blocks per axis, \(F,G\le D\),
\((1+\log(FG))^{3/2}<2^{44}\), and \(1+\log P<2^{28}\).
These give (1) including the axes.

For the original rectangle let \(\mu=Z\varphi(D)/D^2\),
\(d_0=h+t+26r+3\), and \(m_0=M+15-d_0\).
Then \(D<2^{d_0}\), \(\mu>2^{m_0}\).
The two \(m_0\) are 123,096,365 and 111,084,417.
The errors from (1) are below \(2^{110096567}\) and
\(2^{110554354}\) respectively. Write \(E=2^{110554400}\)
for a uniform upper bound.

The earlier pointwise calculation used
\(8\tau(D)\sqrt{D(a,b,D)}\) from the [prime and prime-power
bounds](prime_norm_joint_box.md) and CRT. Here
\(\tau(D)<2^{3958000}\) by the wheel prime count, the 112-million
binary exponent, q exponent, and the [padding factors](gfn_theta_line_lift.md#supply-and-calibrated-comparison).
For two nonzero frequencies, summing the common square-root loss
costs at most \(3(1+\log D)^2\) by summing \(d^{-3/2}\) as above.
An error exponent \(3958100+\lceil d_0/2\rceil\) leaves at least
4,100 bits of margin through \(r=374000\) on the second row,
4,075 at the next r, and a deficit of 3,427,886 at full precision.
The product average removes the dependence on the number of odd
wheel primes in the completion error.

## Removing pairs with a common divisor

Set \(N_0=M+27,\ X=2^{N_0}/Q\). Then
\(2^{m_0+14}<X<2^{123096433}\) and \(X/\mu<2^{14}\).
For a common divisor f write \(AB=c f^2<2^{N_0}\).
Such f are coprime to D, and every nontrivial f exceeds Y.
For each \((c,f)\) there are at most \(\tau(c)\) pairs by
choosing \(A/f\). We overcount by permitting all common divisors.

For integers \(j\ge1\) write \(\tau_j\) for ordered j-fold
factorizations including units. At each prime power of exponent e,
\((e+1)^k\le {e+2^k-1\choose e}\), since the successive ratios
satisfy \((1+1/e)^k\le 1+(2^k-1)/e\) for \(e\ge1\).
Hence \(\tau(n)^k\le\tau_{2^k}(n)\).
Summing over the first \(j-1\) factors gives
\(\sum_{n\le T}\tau_j(n)\le T(1+\log T)^{j-1}\);
likewise \(\sum_{n\le T}\tau_j(n)/n\le(1+\log T)^j\).

**Through \(2^{4096}\).** Scale both intervals by f and replace
the target by \(u/f^2\bmod D\). Each integer length is at most
twice its original length divided by f. By (1) the sum of these
counts is at most \(4\mu/Y+2^{4096}E\).

**From \(2^{4096}\) through \(2^{12000000}\).** Put
\(T=2^{87000000}<X/f^2\). At most three prime factors of c
with multiplicity exceed T. Group the rest greedily into blocks
of product at most T, starting a new block only when needed.
Each adjacent pair of blocks has product above T, so eight
blocks would give \(c>T^4>2^{N_0}\). By submultiplicativity
and taking the largest divisor count among the blocks,
\[
 \tau(c)\le8\sum_{a\mid c,\ a\le T}\tau_{128}(a).
\]
For fixed f the cofactor belongs to the one class \(f^{-2}\bmod Q\).
Among multiples of a the count is at most \(X/(f^2a)+1\),
zero if a shares a prime with Q. Since \(a\le T<X/f^2\),
the sum for this f is at most
\(16X(1+\log T)^{128}/f^2\). Summing over f costs
less than \(2^{-740}\mu\), using \(1+\log T<2^{26}\).

**From \(2^{12000000}\) through \(2^{98000000}\).**
Every prime dividing c exceeds Y, so
\(\tau(c)\le c^{1/26}<2^{11853571}\).
The number of c per f is at most \(X/f^2+1\).
This range costs at most
\((2^{-12000000}X+2^{98000000})2^{11853571}\).

**Above \(2^{98000000}\).** In each bounded range
\(2^a<f\le2^b\) there are at most
\(X2^{-a}+2^b<2^{b+1}\) cofactor and f pairs.
For the final unbounded range use
\(b=N_0-2a=110728835\) as the cofactor exponent instead.
The [square-support argument](gfn_theta_line_square_tail.md#summing-the-root-multiplicity-over-its-actual-support)
gives fewer than \(2^b\) pairs there too. Explicitly, put
\(P_0=\prod_{5\le p\le Y}p,\ m=3957807\) over primes.
We have \(f<2^{166096418}<RP_0\), so for each c there are
at most \(4\cdot2^m\) roots of \(cf^2=1\bmod RP_0\).
Only \(\varphi(P_0)/2^m\) classes of c modulo \(8P_0\)
are squares at all these odd primes and one modulo eight.
Covering the partial last period gives at most
\(2^b/2+4P_0<2^b\) pairs.

In every range \(c<2^{N_0-2a}\). Combine the separate bound on
the pair count with the root bound per c and Hölder's inequality.
The sum of \(\tau(c)\) over the pairs is at most
\[
 \left(2^{14(b+1)}\, 4\cdot2^m\,
       2^{N_0-2a+27(2^{15}-1)}\right)^{1/15},
\]
using the fifteenth divisor moment and
\(1+\log(2^{N_0-2a})<2^{27}\).

| Lower exponent a | Upper exponent b for pair count | Rounded-up log bound |
| ---: | ---: | ---: |
| 98,000,000 | 108,000,000 | 110,202,358 |
| 108,000,000 | 110,000,000 | 110,735,692 |
| 110,000,000 | 110,600,000 | 111,029,025 |
| 110,600,000 | 110,732,000 | 111,072,225 |
| 110,732,000 | 110,728,835 | 111,051,671 |

Adding all four ranges and the original E costs less than
\(\mu/2\). This proves the two group counts above.

## Limits and reproduction

For the [1,562-band design](gfn_theta_line_dyadic.md#physical-support-and-annual-prices)
with \(h=127096404,\ j=78025000,\ t=156025032\), even
\(J2^t\) has log above 283,121,436. The square-root term in
(1) exceeds the main term there. A direct construction in the
two classes \(\pm1\bmod 2^\ell,\ \ell=(j+t)/2=117025016\)
also fails. The signs must agree. Writing the partners as
\(\epsilon+2^\ell a,\epsilon+2^\ell b\) would force
\(a+b=0\bmod 2^\ell\), yet both a and b are positive and
both partners are below \(2^{205096432}\). Other classes on
that design remain unresolved.

The [checker](gfn_theta_line_full_construct.py) took \(J=5\cdot2^j\),
\(Q=8J\,7^r,\ U=32\). Enumerating products and dividing by all
candidate first partners agreed with unit inversion. Scaled
rectangles matched the complete sets for every possible common
divisor. The largest j was held out.

| j | r | Raw pairs | After mod 3 | After gcd |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 1 | 9 | 2 | 1 |
| 6 | 2 | 0 | 0 | 0 |
| 7 | 1 | 19 | 5 | 5 |
| 7 | 2 | 3 | 1 | 1 |
| 10 | 1 | 118 | 29 | 29 |
| 10 | 2 | 16 | 5 | 5 |

The extension checked 5,705 primitive reductions, nine odd second
moments and 511 binary sums. Combined M4 controls used .31 CPU /
.34 elapsed seconds, peak 17,219,584 bytes. No target operands,
GPU, cloud, training, inference or physical primality labels.
These deterministic counts have no sampling uncertainty.
Independent review checked the normalization, complete sums,
divisor losses, orientation, all five upper-tail exponents and
both lower bounds. It also supplied the six-million upper bound.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_full_construct.py
~~~

The [25-answer model](gfn_theta_line_rays.md#odds-costs-and-controls)
for 5,420,000 slots retains its conditional .504189345533 /
.500894710352 floors nominal / .99. Its 75-day allowance covers
setup, generation, retries and handoff. At twice the assumed tariff
one deterministic proof and independent replay leave 10,295,930.931
seconds for all answers and excess preparation. Explicit enumeration
at the stage above cannot fit. Credit 0% and 1.0000× against the
[matched campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
at 112,704.968230 / 113,828.111210 modeled T4-years. No qualifying
prime. Next test an aggregate at one fixed w that imposes the
coefficient lattice before listing individual provisional groups.
