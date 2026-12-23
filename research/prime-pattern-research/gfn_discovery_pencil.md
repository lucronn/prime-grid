# Can a new polynomial on the live two-list grid change prime density?

## Protocol · December 21, 2026

Take the [shift-four axes](gfn_shift_four.md#inventory-and-the-shared-calculation)
of 2,400 integers each. The input mask may be chosen arbitrarily.
Let G be a rational polynomial of degree at most 32 in each
variable taking integer values everywhere on the integer lattice.
Permit arbitrary rearrangements or new values in the entire
physical product range, requiring at least **1,562,424 distinct**
outputs on those inputs. This includes the two primary quotas
and relaxes actual catalogue membership. At a common sieve
through \(B=2^{79}\), ask whether a change of parameters could
improve the complete-period local survival product by even
0.5% relative to the native product XY. Score each finite
set of primes above B separately. These complete-period
factors need a separate assumption to predict physical prime
rates.

* On the actual axes try to force bidegree at most (3,3)
  by divided differences on densely sampled rows. Use 600
  samples first, then find the largest common bidegree cap
  certified by this count and its next failure. Check both
  quotas. A stronger integral-coefficient prediction from an
  independent pilot is total degree at most three. Check it
  separately, including a cubic attaining the interval test.
* Try to exclude a geometrically reducible generic level
  using the supply bound on univariate compositions. For
  other levels use a matrix of closed differential forms
  and charge exceptional prime and root pairs to a single
  integer resultant. Use the normalization of the other
  curves for a uniform point count. Include possible
  singularities, points at infinity, repeated factors, bad
  reductions and all progression positions above the cutoff.
  An unconditional log bound below \(10^{-8}\) is the
  target. Report failure of any required inequality.
* Check the matrix on exact reducible and irreducible
  examples, including a power, an exceptional fiber with
  disjoint components, and an example in which the number
  of bad pairs exceeds the number of bad primes. Compare
  point counts and native complete periods on small fields,
  saving the largest exponents for confirmation. Check that
  individual local improvements really can occur. Use the
  result only to assess this density mechanism. No training,
  candidate exclusions, new target labels or cloud work.

### Sharpening after the first spacing run

The heavy-row test passed through degree 181. Having 509
selected positions per row excludes a quartic on either
axis by spacing. The Y axis needs all 509 for this
particular bound. For integer-valued
G this leaves denominator at most 36 by the binomial
basis in two variables. Try to remove even the possible
quartic term \(x^2y^2\). The third finite difference
in each direction is small on many rows and should be
constant. With that coefficient fixed, bound the
quadratic coefficient at **each** possible row length
and sum the resulting upper counts for the number of
rows reaching each length. This may force the mixed
coefficient to vanish even when a single row threshold
does not. If so also derive a short certificate on
a few length ranges. In this case a reducible cubic or
quadratic fiber has a line component, simplifying the
generic irreducibility check.

### Controls before the local counts

The full occupancy sum was 861,564. Check a simpler
two-cut version independently and try strengthening the
degree range. For a true largest individual degree k the
opposite leading coefficient has degree at most k.
At high k try taking only k+1 observations, multiplying
the minimum spans across j gaps separately in each
interpolation denominator. At intermediate k use the
earlier equally spaced rank selection for that k alone.
Compare to the pure interpolation count at the next degree.

Test \(x+y,xy,x^2+y,x^2y-x,x^3+y^3\) and
\((x^2-1)y+3x\), with \(x^2\) as a deliberately
inadmissible control. Use all primes from 17 to 257
admitting each power. Use powers 2, 4 and 8 first,
then 16, 32 and 64. For the last cubic expect two
bad roots at 17 with power 8. Check the separate
local counts against the corresponding signed range
from normalization, omitting any guaranteed bad fiber
from that comparison. Use ordinary integer matrices for
the toy maps. The scale 36 is a unit in all test fields.

### A missing exceptional case on confirmation

The first local run matched the rank and point checks,
but its extra requirement of at least two common roots
in each group of powers failed. The prescribed \(3x\)
cubic has no such case in the second group. For its six
positions the remainders of \(48^n+1\) were 36, 85,
109, 250, 65 and 242. Keep the original group and record
that zero. Add a separate forced control on **each**
prime and power pair. Put \(a\) equal to the smallest
positive root of \(1+(16t)^n\) there and use
\((x^2-1)y+ax\). The two distinct roots \(a,-a\)
must cause rank drops and two powers of q in the
resultant. This is a constructed stress test after
inspection. Keep the original gain and loss counts
separate.

## The supply theorem

Write \(S=2400\). The two frozen lists range over
[237380,247387] and [219470,228725]. Put
\[
 I=[52097788600,56583591575],\qquad W=4485802975 .
\]
Choose one generating pair per distinct observed value
in I. These marked cells can lie anywhere in the square.
For globally integer-valued G, either degree hypothesis
in the table implies **total degree at most three**.

| Minimum marked cells M | Each degree at most | Alternatively, total degree at most |
| ---: | ---: | ---: |
| 1,562,424 | 351 | 651 |
| 1,578,221 | 355 | 657 |

Both thresholds in each row are sharp with this interval
and distinctness test. Requiring the outputs themselves
to be members of the screened catalogue could strengthen
the conclusions further.

### Restriction to rows

For an integer-valued univariate polynomial of true degree
k, the k-th finite difference is a nonzero integer equal to
k! times its leading coefficient. At \(k+1\) ordered inputs
with gaps at least g and values in an interval of width V,
subtract the interval midpoint and interpolate the leading
coefficient. The i-th denominator has magnitude at least
\(g^k i!(k-i)!\). Consequently
\[
 1\le k!|a_k|\le 2^{k-1}V/g^k .
\]
Write \(g_X(h),g_Y(h)\) for the minimum spans across h
successive gaps on the actual axes and \(g(h)\) for their
minimum. Every selected subsequence inherits these bounds.
On a row of m marks take every \(\lfloor(m-1)/k\rfloor\)-th
observation starting at the first. With m=600 the inequality
fails at all k from 4 through 32. At least 70 rows meet
this length at either quota. With m=509 it fails through
181. The binding case k=4 gives \(g(127)=438\) versus
\(g(126)=432\), with \(432^4<8W<438^4\). At least 182
or 190 rows meet this length since the count is bounded
below by
\[
 H_M(m)=\left\lceil\frac{M-(m-1)S}{S-m+1}\right\rceil .
\]
A coefficient of degree less than this many rows that
vanishes on every such row must vanish identically.

For large k only k+1 marks are needed. Define
\(P_0=1,\ P_i=\prod_{j=1}^i g(j)\). Now the i-th
absolute interpolation denominator is at least
\(P_iP_{k-i}\), so the upper bound for \(k!|a_k|\) is
\[
 T_k=\frac{Wk!}{2}\sum_{i=0}^k\frac{1}{P_iP_{k-i}}.
\]
At 107 and 108 these numbers are 1.43848 and .90589.
The [exact calculation](gfn_discovery_pencil.py) checks
\(T_k<1\) through 125 starting at 108. From 126 through
658, even multiplying the largest summand by k+1 suffices.
It is central because the consecutive ratios of P are
nondecreasing.

Take k the larger actual individual degree and orient
the grid to use that coordinate first. For \(k\ge108\)
each row with more than k marks kills the leading
coefficient. With both degrees at most k, at most k
rows can do this. Thus \(M\le k(2S-k)\), excluding
all k through 351 or 355 respectively. With a total
degree limit D, at most D−k rows can kill the leading
coefficient. This gives
\[
 M\le (D-k)S+(S-D+k)k=DS-k(D-k)\le DS,
\]
impossible for D=651 or 657 at the respective quotas.
For \(4\le k\le107\), the 509-mark calculation kills
that leading coefficient on more than k rows. So both
individual degrees are at most three.

### The mixed term

The third X difference \(6[X^3]G\) is an integer-valued
polynomial in Y of degree at most three. On the 182
or more heavy rows its magnitude is at most
\(4W/g_X(169)^3\), giving an integer cap of 62. In
the reverse orientation the cap is 86. For degree
1, 2 or 3, taking every 181st, 90th or 60th row gives
respective opposite spans (632,307,195) or (697,330,206).
The leading coefficient bound with V twice the respective
cap rules out all three degrees in both orientations.
Both cubic coefficients are constant. This leaves only
the mixed term \(X^2Y^2\) above degree three.

Set \(u=X-242383\), so \(|u|\le5004\), and write
\(G=c u^3+A(Y)u^2+\cdots\). Some row has at least 652
marks. Since \(g_X(217)=852\), \(|6c|\le29\).
The polynomial \(2A(Y)=\Delta_u^2G(0,Y)-6c\)
is integer-valued. If A is quadratic its leading
coefficient therefore has magnitude at least 1/4.
On a row of at least t marks choose three nodes with
successive gaps at least \(a=g_X(\lfloor(t-1)/2\rfloor)\).
Their second divided difference is
\(A(Y)+c(u_0+u_1+u_2)\). Hence
\[
 |A(Y)|\le W/a^2+29\cdot5004/2 .
\]
If there were \(2j+1\) such rows, choosing every j-th
one with \(b=g_Y(j)\) would give
\(1/4\le2(W/a^2+29\cdot5004/2)/b^2\).

| t | 2j | a | b | \((b^2-4\cdot29\cdot5004)a^2-8W\) |
| ---: | ---: | ---: | ---: | ---: |
| 150 | 650 | 261 | 1209 | 24,142,959,457 |
| 500 | 450 | 993 | 809 | 37,097,965,033 |

Both positive margins contradict the quadratic requirement.
The number of marks equals the sum over t of the number
of rows reaching t. The resulting ceiling is
\(149\cdot2400+350\cdot650+1901\cdot450=1440550\),
below both quotas. Using all t and replacing 5004 by
5004−a in the three-node sum gives 861,564. The shorter
certificate suffices. The integral-coefficient pilot also
passed separately with 354 rows of 350 marks, a cubic
coefficient bounded by six on the longest row and
quadratic magnitude at most 102,048 on those 354 rows.

### Sharpness and the distinction between a map and a list

Let \(X_0,Y_0\) be the minima and
\(J=\min I+10000(X-X_0)+(Y-Y_0)\). This is injective on
the grid since the Y span is 9,255. Its range above
the lower endpoint is at most 100,079,255. Adding
\[
 \prod_{i<k}(X-X_i)\prod_{j<k}(Y-Y_j)
\]
to J preserves \(k(4800-k)\) distinct values in I on
the union of those rows and columns. At k=352 and 356
these counts are 1,565,696 and 1,582,064. For the
total-degree counterexamples add only the first product
at k=652 or 658. The counts are 1,564,800 and 1,579,200.
These examples exploit arbitrary values off the chosen
cells. They do not give new information about their primes.

Degree three itself is attainable. For \(|u|\le2000\)
sort by \(u^3-3000000u\), keeping the first and subsequent
values more than 9,255 above the last kept. Of 962
coordinates 957 remain with minimum gap 9,826. The map
\(54340690087+u^3-3000000u+Y-224097\) gives 2,296,800
distinct values in [52340685460,56340691716]. The
counterexamples use the relaxed interval. Their outputs
would have to be screened and checked for eligibility.

## Bounding the exceptional levels

Write \(d=\deg G\le3\). Integer values on the whole
lattice give \(36G\) integral by the binomial basis in
each variable. Use \(F=36(G-t)\). Some complex fiber
is irreducible. To see this, any reducible degree-two
or degree-three fiber has a line component. There are
at most d possible directions from the top homogeneous
part. If infinitely many levels were reducible, G would
be constant on infinitely many distinct parallel lines.
Its directional derivative would then vanish on all
these lines and hence identically. A nonconstant rational
polynomial with such a direction has one over the rationals,
by solving the linear equations on the coefficients of
its two derivatives. Thus \(G=h(aX+bY)\) for coprime
integers a,b. The linear form attains all integers and
h is globally integer-valued. Distinct outputs require
at least M distinct integer arguments. The univariate
spacing test with \(g=\lfloor(M-1)/d\rfloor\) excludes
d=2 and 3, even using only that \(36h\) is integral.
A nonconstant linear G already has irreducible fibers.

### One polynomial detecting every bad level

For pairs of polynomials U,V of total degrees at most
d−1 consider the coefficient matrix of
\[
 F(U_Y-V_X)-UF_Y+VF_X .
\]
Its kernel gives closed forms \((U\,dX+V\,dY)/F\).
There are \(d(d+1)\) columns. At an irreducible complex
fiber the kernel has dimension one. Indeed, interchange
coordinates if needed so that \(F_X\ne0\). At the generic
point of \(F=0\) put \(g=U/F_X\). The equation modulo F
gives \(V-gF_Y=0\bmod F\). Write the form as
\(g\,dF/F+b\,dY\) with b regular there. Closedness forces
\(dg\wedge dF=0\bmod F\), so the restriction of g
has zero differential along the curve. In characteristic
zero a rational function on an irreducible complex curve
with zero differential is constant. Subtract this constant
times \(dF/F\). The two remaining numerators vanish modulo
F and have smaller degree than F, so both are zero.

Choose a nonzero minor \(m(t)\) of order
\(r=d(d+1)-1\le11\) at this fiber. It is an integer
polynomial of degree at most r. Modulo \(q>2^{79}\) the
map remains nonconstant because two marked integer
outputs differ by a nonzero amount less than q. If a
fiber over the algebraic closure has two distinct
irreducible components A and C, then \(dA/A,dC/C\)
give independent kernel elements, each with denominator
dividing F. For a power of just one irreducible A of
multiplicity at least two use \(dA/A,d(1/A)\), which
have different pole orders. The characteristic exceeds
the degrees. All numerators after conversion to denominator
F have degree at most d−1, even on degree drops.
Consequently every geometrically reducible fiber has
\(m(t)=0\bmod q\). A vanishing minor can overcount.

Put \(L=2^{23}\) and \(P(t)=1+(16t)^L\). Its
irreducibility follows from the power-of-two cyclotomic
polynomial by invertible rational scaling. As \(r<L\),
\(R=\operatorname{Res}(P,m)\) is a nonzero integer.
Every distinct common root at q contributes at least
one power of q to R. For instance, evaluation at those
roots gives independent left null vectors for the
Sylvester map modulo q by Vandermonde independence.
The determinant is divisible by q to at least that
nullity by integer diagonal reduction. The argument
allows vanishing leading coefficients of m.

Translate both input axes by the integer centers 242383
and 224097. Interpolate on four heavy Y rows using four
marked X nodes on each. Every Lagrange basis has coefficient
1-norm at most \(5005^3\) by multiplying the linear factors
and dropping integer denominators. Thus the coefficient
1-norm of \(36G\) is at most \(H=36\cdot16\cdot56583591575
\cdot5005^6<2^{124}\). Each matrix entry is a coefficient
of F times a difference of exponents of magnitude at most
three. Its 1-norm as a polynomial in t is at most
\(3(H+36)<2^{126}\). Hence
\(\|m\|_1\le11!2^{126\cdot11}<2^{1412}\).
All complex roots of P have modulus 1/16. Including the
leading coefficient of P in the resultant gives
\[
 |R|<2^{(1412+44)L},\qquad
 E=\lfloor1456L/79\rfloor=154605230 .
\]
Thus E bounds the number of exceptional **prime and root
pairs together**, with no need to build the resultant.

## Uniform complete-period comparison

For \(q>B=2^{79}\), P has no roots unless
\(q=1+2Lk\), in which case there are L by cyclicity.
In this case \(k\ge K=2^{55}\). The native product XY
has exactly q−1 preimages per root. At a geometrically
irreducible fiber of degree \(e\le3\), its projective
normalization has genus at most \((e-1)(e-2)/2\).
Hasse–Weil supplies at least \(q+1-2\sqrt q\) rational
points there. At most e lie above infinity. At most
\(e(e-1)\) lie over singularities, since a nonzero
partial derivative of the homogeneous equation cuts
a divisor of that degree on the normalization containing
every such branch. Remove all these points. At least
\(q+1-2\sqrt q-9\) distinct affine points remain.
The deficit against q−1 is at most \(2\sqrt q+7\).
Allow q missing points on each exceptional pair.

Let \(S_G(q)\) be the fraction of all \(q^2\) pairs
avoiding \(P(G)=0\bmod q\). For any finite set of
post-screen primes, \(\log(1+x)\le x\) gives
\[
 \log\prod_q\frac{S_G(q)}{S_{XY}(q)}
 \le \frac{1}{1-L/B}
 \left(\sum_{q=1+2Lk,\ k\ge K}
 L(2q^{-3/2}+7q^{-2})+\frac E B\right).
\]
This uses the same normalization and screening on both
sides. Summing over all integer positions by integral
comparison from K−1 gives the respective contributions
\(2/\sqrt{2L(K-1)}\) and \(7/[4L(K-1)]\).
Already this bounds the log gain by \(2.573\cdot10^{-12}\).

The [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
bounds the number of these primes through index x by
\(4(x+1/(2L))/\log K\) for \(x\ge K\). Integrate the
count against the negative derivative of each decreasing
power of \(2Lx\). The sum above is bounded by
\[
 \frac{12(1+1/(3B))}{\sqrt B\log K}
 +\frac{28(1+1/(2B))}{B\log K}.
\]
The exact calculation rounds square roots down and
uses the first ten positive terms of the atanh series
at 1/3 for \(\log 2\). With the exceptional pairs and
normalization the log gain is below **\(4.052\cdot
10^{-13}\)**. This needs no assumptions about zeros
of L-functions. For any finite prime set the fractional
gain is below \(4.053\cdot10^{-13}\). This retires a
0.5% improvement through these complete periods alone.
It says nothing about correlations specific to an
incomplete physical panel.

## Checks and costs

The six test minors in order were \(1,t,-4,-12t^3,
13122t^3,24t(t^2-9)\). The negative control \(x^2\)
lost rank on both distinct lines and a repeated line.
At level zero, \(x^2y-x\) has the disjoint components
\(x=0\) and \(xy=1\). An affine singularity test alone
misses this case. At 17 and power eight both roots
±3 of the exceptional pair caused rank loss and the
resultant vanished modulo \(17^2\).

| Powers | Fiber checks | Periods | Strict gains | Strict losses | Common roots | Forced double cases |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2,4,8 | 17,802 | 240 | 45 | 114 | 4 | 40 |
| 16,32,64 | 3,282 | 36 | 7 | 17 | 0 | 6 |

The finite-field checks compared each predicted rank
defect to matrix rank, each good count to the lower
bound and every native period to \(L(q-1)\) at its
toy exponent. All forced controls passed separately.
A second implementation regenerated the axes by a
largest-prime sieve and reproduced the occupancy sum,
both short inequalities and the nonuniform transition.
An independent smooth-number generator and calculation
gave the same integral degree cap and a log bound
below \(4.052\cdot10^{-13}\) for integral maps.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_pencil.py
~~~

Final M4 run 1.67 CPU / 1.68 wall seconds, peak
74,104,832 bytes. All four runs including the failed
extra control used 4.83 CPU / 5.21 wall seconds, peak
74,465,280 bytes. Independent degree checks used 1.07
CPU / 1.16 wall, peak 21,086,208 bytes. Independent
local analysis used .15 CPU / .19 wall, peak 20,070,400
bytes. No training, GPU or cloud work. Retain the
[full prices](gfn_skip_weave.md#campaign-sensitivity)
and 0% elapsed credit. The [wider list](gfn_wave_grant_limit.md#result)
would still need its actual sieve, proof and independent
verification. The next test needs an observable on
the realized short panels or a distinct way to reduce
the cost of their full tests.
