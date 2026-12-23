# Degrees that change with the full start

## Protocol before testing · December 21, 2026

Test two methods of selecting the degree in the
[rectangle](gfn_theta_line_circle_rectangle.md) from
the actual progression index. Keep the auxiliary class
of w and 65,536 bits of additional answers from the
[fixed-list experiment](gfn_theta_line_circle_sparse.md).
Allow full access to w inside every proposed function,
without charging the bits of its output against that
budget. Keep replies on whether a queried degree
contains a primitive prime point free. Price the union
of all possible paths before assuming a prime rate.

* Test exact nonconstant rational affine degrees in w,
  retaining every integer output in range, at every
  allowed order. Complete one norm per ordinate after
  restricting to an arithmetic progression of integer
  outputs. Target a probability below \(2^{-100000}\)
  even for \(2^{32000000}\) such functions per rank.
* Test arbitrary monotone integer degrees, including
  rounded affine and square-root functions. For
  \(2^{54500000}\le B\le 2^{54600000}\), allow
  \(2^{17000000}\) functions per rank. Extend to
  \(d<2^{160000000}\) at \(B\ge2^{54500000}\)
  with \(2^{200000}\) functions per rank. Aim for the
  same probability ceiling. Use the actual short
  traversal of u on a run with constant degree.
  Include the uniform binary transform, both sides of
  each Fourier box, incomplete runs, the clipping of
  the binary modulus, and many slopes on one degree.

Compare exact degree schedules to direct scanning on
small equally sieved inputs with no label fitting.
Reserve a larger shift and order for transfer. Check
the integer line, both signs of its slope, the norm
identity and the nonzero condition. Include definite,
indefinite and reducible cases. For the second method
check a clipped rounded line, a reversed line, a
square-root schedule and a step function with a long
plateau. Compare each actual hit to its run box.
Check dual packing by direct enumeration at even
and odd degrees including thin boxes, and require
failures if the boundary cost or the run-length loss
is dropped. Test the dyadic prices by integer
inequalities, with no physical-sized candidates.
Reject any formula on a failure in scope. Aim near
one low-priority M4 CPU second, no cloud or GPU.

### Additional protocol before the quadratic check

After the affine and run checks, try exact shifted
square-root outputs including both branches. At least
three admissible values determine the inverse parabola
\(j=A d^2+B d+C\). Test whether close triples bound
the coefficient denominator and whether integer values
force at most \(2^{\omega(m)+1}\) residue classes with
step at least \(\sqrt m\) for primitive denominator m.
Target \(2^{55000000}\) such inverse graphs per rank,
all orders, with success below \(2^{-100000}\) even
when we require only integrality of the degree.
Test quadratic roots at prime powers and mixed
moduli, coefficients with varying content, interpolation
in both orientations, incomplete intervals and an
example where dropping primitivity breaks the spacing
claim. Keep denominators above 100 for transfer.

## Information, inputs and results

Use the [same progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts).
Let \(X=2^x,\ x=166096418,\ s=112000000\) and
\(P=\prod_{5\le p\le 2^{25}}p\) over primes. At a
uniform odd step-six start w take all \(2^{23}\) ranks
\(N=1+2^sPw(1+3i)\). They are distinct over all
starts and ranks, have at least 100 million decimal
digits, are free of prime divisors through \(2^{25}\)
and have no proper powers. Use zero prior exclusions.
The width bound and the [rounded auxiliary product](gfn_theta_line_circle_rectangle.md#an-upper-bound-on-the-full-traversal)
give
\[
 W\ge \frac{2^{332192808-26}}{6\cdot2^s P}-1
 >2^{171789859},\qquad
 \log_2 Q<7355254+6\cdot26=7355410 ,
\]
where Q uses the first 292,992 primes above the sieve.
Indeed the last six are below 39 million. In each class
of w modulo Q, the valid starts number
\(J>2^{164434448}\). Write \(0\le j<J\) for the
index there. N is a positive affine function of j,
with relative spread below \(2^{-26}\) and
\(2^{332192808}<N<X^2\).

An oracle grants a yes if a queried degree d has a
primitive prime point in any of the specified orders B.
The [rectangle equations](gfn_theta_line_circle_rectangle.md#counting-the-conjugate-pairs-directly)
imply
\[
 2u^2-v^2=dN,\quad 1\le B<\sqrt N,\quad
 1\le d\le2B^2,\quad u<N,\quad
 0<v<\sqrt N/B,\quad (u,v)=1 .
\]
Here a prime hit cannot have \(v=0\), since then
\(N\mid u\). In particular \(v<X\sqrt{2/d}\).

For fixed random coins and auxiliary class, give the
selector another 65,536 arbitrary binary answers,
which can be adaptive. Complete each possible path
assuming negative answers from all prime-point queries.
At each of at most \(2^{65536}\) leaves the schedules
are fixed **as functions** of j. Their values may
depend on every bit of j through the specified rules.
The first success must occur on one such schedule.
Charge choices or feedback outside these functions
against the additional bits. In a union over leaves
use the original conditional denominator J throughout.
This handles the dependence of the rank and the
degree on the actual start. The bounds also include
the union over all \(2^{23}\) ranks.

| Schedules allowed per rank | Orders and degrees | Upper bound on panel success |
| --- | --- | ---: |
| \(2^{32000000}\) exact nonconstant affine | Every order, integer outputs | \(2^{-368860}\) |
| \(2^{55000000}\) inverse parabolas | Every order, integer outputs on either branch | \(2^{-151662}\) |
| \(2^{17000000}\) arbitrary monotone integer | \(2^{54500000}\le B\le2^{54600000}\) | \(2^{-237795}\) |
| \(2^{200000}\) arbitrary monotone integer | \(B\ge2^{54500000},\ d<2^{160000000}\) | \(2^{-104462}\) |

Each row is a separate budget. The last two permit
floors, ceilings, clamping and adaptive order choices
within the indicated ranges. The upper bounds use only
the start law and necessary conditions for prime hits.

## Exact affine degrees at arbitrary orders

Any real affine function with at least two integer
outputs on integer indices has rational coefficients.
Its integral outputs occur on an arithmetic progression.
Reparameterize it by t, so on that progression
\(N=N_0+ct,\ d=d_0+at\) with integer \(c>0,\ a\ne0\).
Put \(e=cd-aN\), a constant. Completion gives
\[
        (2aN+e)^2-8ac\,u^2=e^2-4ac\,v^2 .                  \tag{1}
\]
For a fixed positive v the right side cannot vanish
on a hit. If it did, ac would be a positive square
and \(8ac\) would be nonsquare, contrary to \(u>0\).
Zero e itself is possible, as at \(N=d=41,u=29,v=1\).

Split d into bands \(D=2^h\le d<2D\). There are
fewer than \(2^{29}\) bands since \(d<2X^2\). Set
\(T=2^{132000000}\). A band with at most T admissible
indices costs at most T starts. Otherwise the extreme
indices differ by at least T, hence
\[
 |a|\le D/T,\quad c\le X^2/T,\quad D\ge T,\qquad
 |e|\le 3DX^2/T .
\]
Write \(m=e^2-4acv^2\). Then
\(0<|m|<2^6 D^2 X^4/T^2\). Both embeddings of
\(2aN+e+\sqrt{8ac}\,u\) have magnitude below
\(16DX^2/T<2^{2^{30}}\) by \(u<2X\sqrt d\).

At most \(2^{34}\tau(|m|)\) pairs \((N,u)\) can
occur for this v. If \(8ac\) is a positive square,
the two integral linear factors give at most
\(2\tau(|m|)\) ordered signed choices. Otherwise
work in the full ring of integers of the quadratic
field. The displayed algebraic integer determines
the pair uniquely and generates an integral ideal
of norm \(|m|\). At most \(\tau(|m|)\) such ideals
occur by the split, inert and ramified prime-power
counts. In the imaginary case each ideal has at most
six generators. In the real case their absolute values
in one embedding lie between \(2^{-2^{30}}\) and
\(2^{2^{30}}\) since the product of magnitudes is at
least one. Distinct values differ by a unit ratio
of magnitude at least \((1+\sqrt5)/2>\sqrt2\):
after making the larger ratio positive, its trace
is an integer and its norm is \(1\) or \(-1\).
At most two signs occur per absolute value.
This gives the stated bound, even at nonsquarefree m.

For \(p\ge2^{22}\), \(l+1\le p^{l/22}\).
For the smaller primes \(l+1\le32\,2^{l/22}\)
by checking through 32 and then using
\((34/33)^{22}<2\). The [quotient count](gfn_aligned_supply.py)
gives \(\pi(2^{22})=295947\), hence
\[
 \tau(|m|)\le2^{5\cdot295947}|m|^{1/22}.
\]
Including v, the binary exponent of the count in
one large band is bounded by
\[
 x-h/2+1+34+5\cdot295947+
 \frac{4x+2(h-132000000)+6}{22}\le 131775537 .
\]
This decreases in h starting at \(132000000\).
Thus every band costs at most T. Adding 29 bits
for bands and \(32000000+65536+23\) for schedules,
leaves and ranks and dividing by J gives the first
result. A rounded rational line of reduced slope
denominator q can also be covered by q exact lines
on its q residue classes when the slope is nonzero.

## Exact inverse parabolas

A shifted, scaled square root of a nonconstant affine
function, at an exact integer output d, satisfies
\(j=A d^2+B' d+C,\ A\ne0\). Grant both branches.
Let \(D_*=2^{2x+1}\) and
\(T_*=2^{109200000}\). Fewer than \(T_*\) different
outputs cover fewer than \(T_*\) starts. Otherwise
sort the outputs in \([1,D_*)\). Some three consecutive
ones lie in a span at most \(6D_*/T_*\), since the
sum of spans is below \(2D_*\). Interpolate on that
triple. Its Vandermonde determinant is a product
of the three nonzero differences. Thus the coefficients
are rational and in lowest common denominator form
\[
       m j=a d^2+b d+c,\qquad
       (a,b,c,m)=1,\quad 1\le m\le(6D_*/T_*)^3.
\]
For any positive z the wheel implies
\[
 \omega(z)\le2063689+\frac{\log_2 z-48402916}{25}.
\]
To see this, charge \((\log_2 p)/25\) per distinct
prime and add all positive deficits through \(2^{25}\),
using the lower bound on P. Thus \(\omega(m)<27000000\).

The roots of \(a d^2+b d+c=0\bmod m\) lie in at
most \(2^{\omega(m)+1}\) classes of the common step
\(\prod_{p^k\parallel m}p^{\lceil k/2\rceil}\ge\sqrt m\).
If \(p\mid a\), a root requires \(p\nmid b\) by
primitivity, so the unique linear root lifts uniquely.
For odd \(p\nmid a\) complete the square. Roots of
\(y^2=b^2-4ac\bmod p^k\) lie in one class at
the indicated step if the right side vanishes, and
otherwise in at most two classes by dividing out the
even valuation \(2l<k\) and lifting the unit square
root modulo \(p^{k-2l}\). Restoring \(p^l\) fixes y
modulo \(p^{k-l}\). At \(p=2\) and a odd use
\((2ad+b)^2=b^2-4ac\bmod 2^{k+2}\). The same argument
with at most four unit roots fixes y at least modulo
\(2^{\lceil(k+2)/2\rceil}\). Dividing by two to recover
d loses one bit. Combine by CRT.

The real constraint \(0\le j<J\) cuts out at most
two intervals of length at most \(\sqrt{mJ/|a|}\)
each, by completing the square over the reals.
Consequently at most \(2^{\omega(m)+3}\sqrt J\)
admissible d occur. The full union is bounded by
\[
 2^{55000000+65536+23}
 \max(T_*/J,\ 2^{27000003}/\sqrt J)<2^{-151662}.
\]
This test only uses integrality. A rounded output
can occur at every index and needs the next argument.

## Rounded or arbitrary monotone degrees

Write a schedule as a set of pairs \((j,d)\) at
one rank and one leaf. Allow at most T distinct d
at each j, and let the indices giving any particular
d form at most T intervals of consecutive integers.
A collection of T arbitrary monotone integer functions
has these properties. A clipped or rounded affine
or square-root expression may use every bit of the
start without any restriction on its coefficients.
The schedules themselves, including all branches
on the negative path, obey the two conditions.

For \(d<2^{80000000}\) use **one** list of all
degrees there. The [averaged count, equation (4)](gfn_theta_line_circle_dual_average.md#a-different-modulus-at-each-degree)
at \(B_0=2^{54500000}\), with list size \(2^{80000000}\),
gives at most \(2^{159231408}\) starts per rank and
leaf. The five exponents before its \(2^{160}\) and
addition costs are bounded by 157,289,976, 159,231,244,
149,416,000, 155,149,051 and 151,128,318. Including
the leaves and ranks, the probability is below
\(2^{-5000000}\) for this whole low region. This
is the only step requiring the lower bound on B.

### A translated box for each constant run

For \(D=2^h,\ 80000000\le h\le160000000\), use the
band \(D\le d<2D\). Put \(R=X/D,\ V=2X/\sqrt D\).
For each run I at d, let \(j_0\) be its first index
and set \(r=1+D|I|/J\). Every point for this run lies in
\[
 \left|u-\sqrt{dN(j_0)/2}\right|\le A=rV,\qquad |v|\le V .
\]
Indeed \(0\le u-\sqrt{dN(j)/2}\le v/\sqrt2\), and
\(\sqrt{N(j)}-\sqrt{N(j_0)}\le X|I|/J\) by the
affine progression and its relative spread below
\(2^{-26}\). Multiplication by \(\sqrt{d/2}<\sqrt D\)
gives the remaining displacement. The number of runs
is at most TD and \(\sum_I |I|\le TJ\), so
\(\sum_I r\le 2TD\).

At an ordinary primitive prime point \(\gcd(u,d)=1\).
Take the [slope](gfn_theta_line_circle_sparse.md#the-primitive-slopes)
\(\rho=v/u\bmod d,\ \rho^2=2\bmod d\), with at
most \(w_d=2^{\omega(d)}\) choices. Substitution
\(v=\rho u+dm\) gives the integral form
\(F=(2u^2-v^2)/d\) of determinant \(-2\). For any
binary power \(L\le2^s\) count all points in the
translated box with \(F=1\bmod L\). Each pair and
degree determines at most one start at the rank.
The [binary Fourier and periodization calculation](gfn_theta_line_circle_sparse.md#the-binary-factor)
bounds the count at each slope by
\[
 \frac{32AV}{dL^2}
 \sum_{\substack{|dh'-\rho k|\le a,\ |k|\le c}}
    2^7\sqrt{L\gcd(h',k,L)},\qquad
 a=\frac{dL}{2A},\quad c=\frac{dL}{2V}.
\]
Translation contributes only a unit complex phase.
Here \(a\le c\). The origin contributes at most
\(2^{12}AV/(dL)\).

### Packing the nonzero dual pairs

For \(g\mid L\) retain pairs with \(g\mid h',k\).
Write \(z=(dh'-\rho k)/g,\ t=k/g\). Then
\(z^2-2t^2=0\bmod d\), and this holds for every
difference of lattice pairs. For a nonzero pair
the integer norm cannot vanish, so the maximum
coordinate magnitude is at least
\(\lambda=\sqrt{d/2}\). Pack disjoint open squares
of side \(\lambda\) about all such lattice points
in the box, including the origin. Subtract that
one square to bound the nonzero count by
\[
 (1+2a/(g\lambda))(1+2c/(g\lambda))-1
 \le\frac{8ac}{dg^2}+\frac{6c}{\sqrt d\,g}.
\]
The boundary term benefits from the \(\sqrt d\)
spacing. Dominate the square root of the frequency
gcd by the sum of the square roots of its divisors,
using \(\sum_{g\mid L}g^{-3/2}<2\) and
\(\sum_{g\mid L}g^{-1/2}<4\). Substitution and
\(AV/d\le4rR^2,\ A/\sqrt d\le2rR\) bound the full
box per slope by
\[
             2^{20}(rR^2/L+\sqrt L+rR/\sqrt L).          \tag{2}
\]

### Summing over the runs

Use the smallest binary power at least
\(r^{2/3}R^{4/3}\), capped at \(2^s\). The three
terms in parentheses in (2) are bounded respectively by
\[
 r^{1/3}R^{2/3}+rR^2/2^s,\quad
 2r^{1/3}R^{2/3},\quad
 r^{2/3}R^{1/3}+rR/2^{s/2}.
\]
This modulus is chosen for the proof and costs the
selector nothing. Since \(w_d^3\le\tau_8(d)\), where
\(\tau_8\) counts ordered eight-factor products,
\[
 \sum_I w_d^3\le T\sum_{d<2D}\tau_8(d)
 \le 2TD(1+\ln(2D))^7<2^{197} TD .
\]
Use the seven reciprocal sums to bound the eighth
factor's range. Hölder gives
\(\sum_I w_d r^{2/3}<2^{69}TD\), which also covers
the one-third exponent. For the two clipped terms
use the wheel bound above to get
\(\omega(d)<6550000\), hence
\(\sum_I w_d r<2^{6550001}TD\).
As \(R>1\), the resulting count per band, rank and
leaf is at most
\[
 T\,2^{120}\,2^{\max\{(2x+h)/3,\,
                 2x-h-s+6550000,\ x-s/2+6550000\}}.      \tag{3}
\]
The first exponent increases with h, the second
decreases and the third is constant. Fewer than
\(2^{28}\) bands occur.

At \(B\le2^{54600000}\) one has \(h\le109200001\).
The three maxima are at most \(441392837/3\),
146,742,836 and 116,646,418. For \(T=2^{17000000}\)
the probability bound from (3), including bands,
leaves and ranks, is \(2^{-713386/3}\). Using
\(h\le160000000\) and \(T=2^{200000}\) instead gives
\(2^{-313387/3}\). Adding the low-degree charge
gives the two stated bounds. If the schedule only
counts \(2^{80000000}\le d<2^{160000000}\), the
second result holds at every B, since (3) used
just the intrinsic \(v<X\sqrt{2/d}\).

## Reproduction and interpretation

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_mobile.py
~~~

The [replay](gfn_theta_line_circle_mobile.py) used
\(N=1+5\cdot 2^s w k\) for \(k=1,4\), with nine
starts of step 42, preserving their class modulo
seven. At shift three, orders 3 and 5 supplied
58 primitive points in 36 boxes, six prime. At
the held-out shift five, orders 9 and 13 gave
36 points in 36 boxes, four prime. All inputs
were identically pre-sieved through five. Direct
division and a separate sieve agreed. The checker
uses every translate of the specified degree
shapes, indexing the relevant ones by a hit to
verify each necessary identity. The counts give
coverage controls, with no fitted ranking.

All 470 affine checks passed, including 188
fractional slopes, 188 definite cases, 188 real
nonsquare cases and 94 split cases. The zero-v
failure control gave a vanishing right side at
\(N=9,d=2,u=3\). In 376 moving boxes, 87 involved
long plateaus. Dropping the run-length term lost
35 points. The 924 dual checks covered 21,100
nonzero pairs with 594 empty boxes. Dropping the
boundary term failed 99 boxes. The inverse
quadratic checks covered 1,356 modular equations,
1,129 triples and 113 examples with both branches.
In 29 cases the number of roots modulo m exceeded
the bound for the compressed classes. At denominator
105 the nonprimitive polynomial \(105d^2\) fails
that bound.

An independent audit corrected the interpolation
checker's exponent for the factor six and the extra
bit in \(D_*\) from three to four. The same
27-million upper bound on the prime count passes.
The final low-priority M4 run used .10 CPU /
.13 elapsed seconds. Including both earlier
checks .33 CPU / .40 wall seconds,
peak 23,609,344 bytes. No training, GPU, cloud
or physical candidates. The proofs count all
starts at which success is possible even with free
generation, evaluation, negative reports, filtering
and proof. Ordinarily a rational affine or square-root
evaluation requires the coefficient representation
and polynomial integer arithmetic including a floor
or square root. More general monotone schedules can
cost more. No query in these models needs to be
implemented to reject their projected affordability.
Even \(2^{99998}\) fresh attempts under the weakest
stated guarantee cannot reach half by a union bound.

Keep the [same budget](gfn_theta_line_circle_rectangle.md#controls-and-campaign-price)
of 75 days for generation and reserves, 7,390,834.534344016
seconds each for a deterministic proof and independent
replay, and 10,295,930.931 seconds for acquisition
and overruns. The [matched projection](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
remains 112,704.968230 / 113,828.111210 T4-years
at nominal / .99 density for just over 50% discovery
and proof. Measured time saving 0%, 1.0000×.
Next test modular degree schedules with many disjoint
runs per value or rounded functions whose output
degrees exceed the cutoff in (3). A full-start rule
with arbitrarily fragmented degree sets remains open.
