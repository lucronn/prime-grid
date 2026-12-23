# How many discriminants must a sparse prime search consider?

## Protocol before the finite checks · December 21, 2026

Avoid the [complete reader](gfn_theta_line_circle_rectangle_adaptive.md)
by choosing a list of degrees d directly. Ask only
for a chance to encounter a genuine prime at one of
them. Give a selector the residue of w modulo the first
292,992 auxiliary primes above \(Y=2^{25}\), plus as
many as 65,536 extra bits of its choice. These can be
adaptive and arbitrarily expensive to compute. Allow
it to scan up to \(2^{83000000}\) distinct degrees
at each rank, for any orders from \(2^{54500000}\)
through \(2^{54600000}\). Grant free yes/no replies
on whether each listed rank and degree actually
delivers a primitive prime point. Price a negative
path and the cost of transferring extra information.
The measure is unconditional probability over the
true uniform starts, before any prime label model.
Require an upper bound below \(2^{-6000}\).
This is a restriction on the selector's information.
The integer w itself is available in the project.

First try counting possible u per v by a congruence.
Then use the primitive slopes \(v=\rho u+dm\) and
a two-dimensional Fourier majorant for the projected
box. Test \(L=2^{106517084}P\), retaining just
part of the binary modulus. Give a complete
local exponential-sum bound, including imprimitive
frequencies and the special binary prime. Use
the classical prime-modulus Weil bound if necessary.
Test interval and dual-boundary terms separately.
Pay for all possible slopes at a degree, including
a deliberately selected list of unusually high
multiplicity.

Check the primitive slope embedding, the enlarged
box and the reduction at fully enumerated small
candidate levels. Include even degrees, multiple
slopes and a composite of repeated prime factors.
On small prime and binary powers check complete
transforms against direct enumeration. Test the
full Poisson identity with a finite exact Fourier
expansion of the periodized tent kernel, all dual
endpoints and the normalization. Require a failure
for an omitted zero mode and for omission of a
boundary term of the nonzero-mode count. Save
larger orders and a new modulus for transfer.
Check the moment inequalities on flat and concentrated
subsets and the large exponents by integer arithmetic.
Target one low-priority M4 CPU second, no production
labels, GPU, cloud or training.

## A bound for sparse selection

Use the [same distinct, power-free supply](gfn_theta_line_circle_rectangle.md#counting-the-conjugate-pairs-directly)
of \(n=2^{23}\) ranks \(N=1+2^{112000000}Pw k_i\),
where \(k_i=1+3i,\ P=\prod_{5\le p\le Y}p,\ Y=2^{25}\),
and \(W>2^{171700000}\) step-six starts w. There
are no prior exclusions. Define
\[
 X=2^{166096418},\quad B_- =2^{54500000},
 \quad B_+=2^{54600000},\quad D=2B_+^2.
\]
The list can cover any orders \(B_-\le B\le B_+\)
at once. Let Q be the product of the first 292,992
primes above Y. On each residue class of w modulo Q,
the number of actual starts exceeds \(2^{164344589}\).
Indeed the [rounded product](gfn_theta_line_circle_rectangle.md#an-upper-bound-on-the-full-traversal)
through 292,986 has log below 7,355,254, and the next
six primes have fewer than 26 bits of logarithm each.

Grant an oracle that says whether a rank and degree d
contain an ordinary primitive **prime** point in an
allowed rectangle. Before its first success every
oracle reply is zero. Fix independent random coins
and the residue of w, then enumerate all possible
additional transcripts of at most 65,536 binary
answers, padding a terminated binary decision tree.
There are at most \(2^{65536}\) leaves. At each leaf
the all-negative path specifies a list of at most
\(T=2^{83000000}\) distinct degrees per rank. A real
success must appear on one such list. Extra replies
that give coordinates, direct comparisons with w or
information about composite points must be covered by
the transcript when they affect later choices.

The probability of any such prime hit is below
\(2^{-6097}\) over the original uniform starts.
This bounds even a ranking that knows all the auxiliary
residues and can use any functions of the start for
the additional bits. A selector using the full start
in an unrestricted way lies outside the hypothesis.

### The primitive slopes

A point needed to certify a prime position has
\(2u^2-v^2=dN\), ordinary content one, and
\[
 1\le d\le D,\quad |u|\le A=2X\sqrt d,\quad
 |v|\le V=X/B_- .
\]
Indeed \(v^2<N\), and the rectangle gives the V
bound. Any common prime of u and d divides v as well.
Thus \(v=\rho u+dm,\ \rho^2=2\bmod d\), with a
unique residue \(\rho\) for the point. The number
of possible slopes is at most \(2^{\omega(d)}\)
by lifting at odd primes and the absence of roots
modulo four. The single class at \(d=1\) is allowed.
Put
\[
 F(u,m)=\frac{2-\rho^2}{d}u^2-2\rho um-dm^2 .
\]
Its symmetric integral matrix has determinant \(-2\).
For a fixed rank each pair determines at most one w
by \(F=N\). It suffices to count **all** pairs in
the enlarged box satisfying
\[
 F=1\bmod L,\qquad L=2^{106517084}P,\quad
 154920000<\log_2 L<154920003.
\]
This enlargement discards the auxiliary condition
while retaining its full cost in the denominator
of the probability estimate.

For comparison, fixing v and using
\(2u^2=v^2+dN_0\bmod d\,2^{112000000}P Q\)
on one class \(N_0\bmod 2^{112000000}P Q\)
leaves at most one positive u per residue by size.
At typical odd d the naive charge still includes
every v through \(2^{111596418}\), an odd root
multiplicity and the binary valuation tails from
[integer recovery](gfn_theta_line_circle_recover.md#averaging-the-binary-singularity).
Even charging just one possibility per v would give
a union bound above one at the target list size.
The next estimate treats the two coordinates jointly.

## Counting one slope

For frequencies h and k write
\[
 S_L(h,k)=\sum_{\substack{u,m\bmod L\\ F(u,m)=1\bmod L}}
                      e((hu+km)/L),\qquad e(x)=\exp(2\pi i x).
\]
With \(K=\omega(P)=2063687\) the required bounds are
\[
 |S_L(0,0)|\le2^{30}L,\qquad
 |S_L(h,k)|\le2^{K+7}\sqrt{L\gcd(h,k,L)}.            \tag{1}
\]

At an odd prime p the determinant is a unit.
Insert the additive character for \(F=1\). At
nonzero frequency the zero multiplier contributes
nothing. Completing the two squares for a nonzero
multiplier t gives a product of quadratic Gauss
sums of magnitude p, with phase independent of t
apart from the completed constant, since the two
Legendre symbols of t multiply to one. The result
is a unit multiple of
\[
 \sum_{t\ne0\bmod p} e((-t+C/t)/p).
\]
Use the classical Weil bound \(2\sqrt p\) for a
prime-modulus Kloosterman sum with nonzero first
argument. At \(C=0\) the sum is \(-1\). At zero
frequency the point count is \(p\pm1\) by the same
Gauss calculation. See A. Weil, *On some exponential
sums*, Proc. Natl. Acad. Sci. 34 (1948), 204–207.
[Original paper](https://doi.org/10.1073/pnas.34.5.204)

### The binary factor

Write \(s=106517084\) locally. One diagonal entry
is odd, since a matrix with even diagonals would
have determinant zero or three modulo four. Pivot
there to obtain \(a x^2+2b y^2\) with odd a and b
by a change invertible modulo \(2^s\). This preserves
the common frequency valuation. Call the transformed
frequencies H and J. In the additive detection sum
a nonzero multiplier \(2^j z,\ z\) odd,
\(n=s-j\), requires \(2^j\mid H,J\) and reduces to
a product of two Gauss sums modulo \(2^n\) with
prefactor \(2^{2j-s}\). Their product has magnitude
at most \(2^{n+3/2}\) by differencing, since
\[
 \left|\sum_{x\bmod m}e((a x^2+c x)/m)\right|^2
 \le m\gcd(2a,m).
\]
For \(n\le5\) summing over the \(2^{n-1}\) odd z
therefore costs at most \(2^{j+n/2+4}\).

For \(n\ge6\) translation by half a period in the
first variable and a quarter in the second requires
\(2\mid H/2^j,\ 4\mid J/2^j\). Completing squares
leaves a phase \(e((-z+C/z)/2^n)\) with C independent
of z. Each zero-linear Gauss sum depends on z only
modulo eight since the ratio of two such units in
the same class is an odd square. Within a class
\(z=z_0+2^{\lceil n/2\rceil}r\) expand the inverse
to first order. Summing over r vanishes unless
\(z_0^2=-C\bmod 2^{\lfloor n/2\rfloor}\).
There are at most four roots there, since \(z_0\)
is odd. At most \(4\cdot2^{\lceil n/2\rceil}\)
terms remain, giving the same \(2^{j+n/2+4}\)
bound. Sum the geometric series through
\(j\le v_2(\gcd(H,J,2^s))\) and add the zero
multiplier, which contributes \(2^s\) only for
zero frequency. The binary bound is
\(2^7\sqrt{2^s\gcd(H,J,2^s)}\).
CRT now gives (1), using the [axial product](gfn_theta_line_circle_edges.md#after-subtracting-adjacent-values)
\(\prod_{p\mid P}(1+1/p)<9.382\) at zero.

### The dual box and its edges

Set \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\)
with value one at zero. Majorize the box by
\[
 8\,\operatorname{sinc}^2(u/(2A))
       \operatorname{sinc}^2((\rho u+dm)/(2V)).
\]
Each sinc is at least \(2/\pi\) inside. The Fourier
transform of the squared sinc is the triangular
function \((1-|t|)_+\), by convolution of two unit
intervals. Periodize on \(L\mathbb Z^2\). The
Jacobian d and the two scale factors give the count
upper bound
\[
 \frac{32 A V}{d L^2}
 \sum_{h,k\in\mathbb Z}
 \left(1-\frac{|dh-\rho k|}{a}\right)_+
 \left(1-\frac{|k|}{c}\right)_+
 |S_L(h,k)|,\quad
 a=\frac{dL}{2A},\qquad c=\frac{dL}{2V}.
\]
The periodization converges absolutely and locally
uniformly, by grouping the first coordinate into
classes modulo d and using the two one-dimensional
inverse-square tails. The transformed sum is finite.

For \(g\mid L\) count nonzero pairs with \(g\mid h,k\).
After division by g, a nonzero integer
\(z=dh'-\rho k'\) has at most \(2a/g\) choices.
Each fixes \(k'\) modulo \(d/\gcd(\rho,d)\ge d/2\).
At \(z=0\) exclude the origin. This gives at most
\[
        \frac{8ac}{dg^2}+\frac{2a}{g}+\frac{4c}{dg}.
\]
The last two terms pay for thin boxes even when a
side is too narrow for an area estimate. Bound the
square root of each frequency gcd by the sum of
square roots over its divisors. Use
\(\sum_{g\mid L}g^{-3/2}\le\zeta(3/2)<3\) and
\(\sum_{g\mid L}g^{-1/2}<2^{5000}\).
The latter follows by bounding the binary factor by
four and the odd product by \(\exp(2\sqrt K)\).
Since \(2^{5000}V<L\), substitution and (1) bound
the number of points on one slope by
\[
 2^{40}\left[\frac{AV}{dL}
        + 2^K\sqrt L
        + 2^{K+5000}\frac{A}{d\sqrt L}\right].       \tag{2}
\]

## A list concentrated on many-slope degrees

Let \(\mathcal T\) be any list of at most T distinct
degrees at this rank and put \(w_d=2^{\omega(d)}\).
For any integer \(r\ge1\), \(w_d^r\le\tau_{2^r}(d)\)
by comparison on prime powers, with \(\tau_j\)
counting ordered j-factor products. With
\(H_D=\sum_{m\le D}1/m<2^{27}\), Cauchy gives
\[
 \sum_{d\in\mathcal T}\frac{w_d}{\sqrt d}
 \le\sqrt T\left(\sum_{d\le D}\frac{\tau_4(d)}d\right)^{1/2}
 \le \sqrt T H_D^2 < 2^{41500054}.
\]
For the middle term of (2), Hölder gives
\[
 \sum_{d\in\mathcal T}w_d
 \le T^{15/16}\left(D H_D^{65535}\right)^{1/16}
 <2^{84748091}.
\]
Here the bound on \(\sum\tau_{65536}\) follows by
summing over all but the last factor and bounding
the final count by the remaining quotient. These
inequalities permit worst-case concentration on
high multiplicities.

Substituting \(A=2X\sqrt d\) into (2) gives upper
binary exponents 164,272,931, 164,271,820 and
132,205,200 for the three summed charges at one
rank and leaf. Allow two bits to add them, 23 for
ranks and 65,536 for leaves, then subtract 164,344,589
for the conditional starts. The resulting exponent
is \(-6097\). This holds in every Q class, hence over
the progression. The proof uses no distributional
assumption about prime labels or oracle independence.

## Finite controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_sparse.py
~~~

The [checker](gfn_theta_line_circle_sparse.py)
verified 215 primitive embeddings, 45 at even degrees
and 106 at degrees with multiple slopes. All 101
prime boxes supplied a point. There were 71 repeated
factor boxes and 255 nonprimitive hits. All 5,040
odd nonzero transforms matched the independent
Kloosterman expression, and 27,300 binary transforms
passed including 6,795 imprimitive nonzero frequencies.
In 1,000 cases a naive \(2\sqrt{2^s}\) ceiling failed
at a frequency with nontrivial gcd.

For the periodization check split the first residue
class into d classes modulo dL, giving independent
step-dL shifts on both axes. For a one-dimensional
cutoff \(t=m+\delta\) in Fourier coordinates, the
triangle numerator is the \(1-\delta,\delta\)
interpolation of the squared sine ratios of orders
m and \(m+1\), divided by \(t^2\). This real-space
sum matched the joint finite dual expansion on 25
boxes including 62 boundary frequencies. Removing
the zero mode failed all 25, and using only the
area term failed 20 of 65 divisor counts. Three
harmonic grids and 54 flat or concentrated subset
checks passed. These are finite controls on the
identities. The probability bound follows from the
analytic estimates above.

### Extension protocol before checking translated strips

Instead of a list of distinct degrees in one range
of orders, allow up to \(2^{78800000}\) separate
queries per rank. Repeat a degree as often as desired
and pick **either** u or v in an arbitrarily translated
interval of radius \(2^{85000000}\) per query.
Leave the other coordinate free inside the entire
rectangle. Take all \(1\le B<\sqrt N\) together.
Keep the same information and free oracle. Test
a probability below \(2^{-40000}\) by using the
class modulo Q in the congruence, subtracting two
bits of binary precision for each distinct prime
of d, and summing dual points in either order. Check
all three changes against small translated controls,
including positive and negative shifts, a nonunit
slope and an unequal pair of radii. Test replacing
the new unit right side by one as a failure control.

## Translated strips at every order

For this version allow arbitrary \(1\le B<\sqrt N\).
A query specifies d, one of the coordinates and an
interval for it of radius \(J=2^{85000000}\).
Grant a yes if **any** allowed order has a primitive
prime point at this degree with that coordinate in
the interval. Allow arbitrary repetitions at new
centers. The previous information and path convention
applies to all queries. The other coordinate is
bounded in magnitude by \(A_0=2X\sqrt d\) for every
order. In particular, any query for a single specified
coordinate value is covered.

Write \(j=\omega(d),\ M=PQ,\ K_*=2356679\).
Use in the proof only
\[
 L=2^{110300000-2j}M,\qquad
    166058314<\log_2 L+2j<166152000 .
\]
Here \(d<2N<2^{332192836}\) implies
\(j\le2063689+332192836/25<16000000\).
The binary power is positive and at most \(2^{112000000}\).
The disclosed class of w fixes \(N=N_0\bmod L\).
If \(N_0\) is a nonunit, N cannot be prime since every
prime in L is smaller than N. Otherwise (1) applies
with \(K_*\) in place of K. At odd primes the first
Kloosterman argument is now \(-N_0\), a unit, and
the local point count at frequency zero is unchanged.
The binary right side is still one. The two Euler
products used above retain their bounds since
\(\prod_Q(1+1/p)<1.01\) and \(\sqrt{K_*}<1536\).

Translating either squared sinc introduces only a
unit complex phase. If v is restricted take the two
half widths \(A=A_0,\ V=J\) as in (2). If u is
restricted take \(A=J,\ V=A_0\). In that case
first count nonzero \(k'=k/g\), and at each use
\(z=dh'-\rho k'\) in the one permitted class modulo d.
At \(k'=0\) require \(h'\ne0\). This gives
\[
       \frac{4ac}{dg^2}+\frac{2c}{g}+\frac{2a}{dg}.
\]
It exchanges the two boundary costs, so in both
orientations (2) holds with long side \(A_0\) and
short side J. In particular \(2^{5000}J<L\).

Multiply by \(2^j\) for the slopes. With
\(M_0=2^{110300000}M\) the three terms are bounded by
\[
 2^{40}\left[
 \frac{2XJ}{M_0}\frac{2^{3j}}{\sqrt d}
 +2^{K_*}\sqrt{M_0}
 +\frac{2^{K_*+5000}2X}{\sqrt{M_0}}\frac{2^{2j}}{\sqrt d}
 \right].
\]
The first quotient involving d is at most \(2^{54}\)
since only the 18 primes below 64 can increase it.
The last is at most \(2^{12}\) from the six primes
below 16. The three binary exponents are bounded
by 85,038,199, 85,432,719 and 85,428,993. The same
path union now gives
\[
 \Pr(\text{a prime hit}) <
 2^{85432719+2+78800000+23+65536-164344589}
 =2^{-46309}.
\]
This charges all \(2^{78800000}\) strip queries per
rank, even if they all revisit one d. It excludes
this restricted way of locating points from a short
description of w. A center computed directly from
the full start may require more information.

The translated check matched 40 periodizations on
20 placements and two right sides, including 168
endpoint frequencies. The area-only estimate failed
24 of 120 divisor counts. Substituting one for the
nontrivial right side changed all 20 sums. One
deliberately empty binary conic gave zero total
for four placements. The mixed modulus 24 also
tested a changed odd right side preserving one
modulo eight. The independent original check
matched 1,920 transforms, 18 periodizations and
108 divisor bounds, with maximum error
\(3.56\cdot10^{-14}\) on the periodizations.

The final run used .32 CPU / .34 wall seconds
on one low-priority M4 thread. With the earlier
runs .91 CPU / .98 wall seconds, peak 21,594,112
bytes. The independent control used .16 CPU /
.18 elapsed, peak 17,481,728 bytes. No full-size
integer, cloud, GPU or training runs.

For a complementary calculation, [averaging the
dual rows](gfn_theta_line_circle_dual_average.md)
removes the pointwise odd-prime estimate for whole
degrees at \(B\ge2^{54500000}\). It permits
\(2^{86050000}\) distinct degrees per rank with
success below \(2^{-53177}\). Both calculations
give the restricted search free information,
preparation, candidates, negative tests and oracle
responses. Even \(2^{46307}\) attempts with the
translated-strip guarantee cannot reach 50% by
a union bound on uniform attempts, regardless of
the price of a positive certificate.

Keep the [same budget](gfn_theta_line_circle_rectangle.md#controls-and-campaign-price)
of 10,295,930.931 seconds for acquisition and
overruns, 75 days for generation and reserves,
and 7,390,834.534344016 seconds each for one
deterministic proof and independent replay.
No measured time saving, 0% and 1.0000×. The
[matched search](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
still projects 112,704.968230 / 113,828.111210
T4-years at nominal / .99 density for just over
50% discovery with proof. Next examine selected
intervals whose centers follow the exact start by
a specified arithmetic rule. Charge evaluating
the rule and require coverage on actual prime
points before assigning a discovery benefit.
