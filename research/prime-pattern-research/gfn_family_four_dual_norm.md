# A two-curve primality test for real quadratic bases

## Protocol · December 23, 2026

The [homogeneous grid](gfn_discovery_homogeneous.md) buys
a deeper progression for the same number of possible divisor
positions, but lacks a short conclusive proof. Try a different
norm at degree $D=2^{24}$ using two ordinary elliptic curves.
The current fourth-power production family has a $2^{24}$
divisor progression. Target $2^{25}$ here. Compare the
possible one-bit benefit before doing any large primality tests.

Take $m=D/4$, $\alpha=s(a+b\sqrt2)$, $X=\alpha^m$, and
$P=\operatorname{Norm}_{\mathbf Q(\sqrt2)/\mathbf Q}
(X^2+\sigma\sqrt2 X+1)$ with $\sigma=\pm1$.
Use even positive $a$, positive $b$, $3\nmid\gcd(a,b)$,
and a prime $s\equiv7\bmod8$ coprime to $G=|a^2-2b^2|$.
Write $F=s^m$. Test whether $F^2>4P^{1/4}$ allows a pair
of point orders F, one each on the curves with coefficients
$(0,-1)$ and $(4,2)$ in $y^2=x^3+Ax^2+Bx$. A test needs
both a necessity and a sufficiency proof.

* Reconstruct both imaginary quadratic norms and prove the
  conditions for the traces, including the signs. Check
  the two-curve criterion against proved primes on the complete
  panel $m=2,4,8$, $s=7,23,31$, $2\le a\le 12$, $1\le b\le 9$,
  both signs, retaining only the stated conditions. Try
  sequential abscissas to get points and verify the orders
  independently. Reject damaged witnesses and compare the
  base-three necessary test to the same labels. Retain a
  proof path only if all prime examples have valid certificates.
  Include counterexamples to weakening the Hasse argument to a
  single curve. Reuse no unclassified search outcomes.
* A geometry pilot with $b\le10000$ suggested over two
  million signed candidates for nine s at a loose upper height.
  Recount the pilot and check distinctness. For a plausible
  fast reduction require the same eleven fields, precision
  ratio, independent coefficient envelope and signed transform
  length as the current fourth powers. Analyze the natural
  radix $\alpha^8$ on four coordinates. Count admissible
  candidates over **all** prime s, with no b cap. Independently
  repeat the count. Relax the geometry to any integral
  common divisor large enough for the same Hasse argument.
  Check the effect of duplicates. Test an optimistic common
  price and depth 86 against depth 85. Retire this geometry
  for a full campaign if even the raw supply fails the
  equal-odds quota. Use one low-priority thread, no GPU.

### Extension after the first count

The first ceiling of 28,008 uses $s\equiv7\bmod 8$. Testing
all common divisors in the same size rule gave 822,536 after
normalization. An independent enumeration caught two omitted
signed duplicates from rounding a bound too early. Also check
the sharper integral matrix bound, and recompute the exact
threshold for the number of digits.

Allow any $s$, including even s, and use a separate point
of prime-power order for each prime in the required order.
Check that the point of prime order and its endomorphism image
span the two-dimensional torsion, including the split and
ramified cases. For primitive $(a,b)$ with a even, test the
extra factor $2^{m/2}$ in both coordinates of $(a+b\sqrt2)^m$.
Prove maximality for simultaneous rational torsion on the two
specified curves. Recount over the enlarged intervals, by
rows and by pairs. Require exact agreement. Use the full panel
$m=2,4,8$, $1\le s\le32$, $1\le a\le12$, $1\le b\le9$,
primitive pair, even $sa$, both signs and the strict size
test. Check dependent-point failures, order and curve faults,
and every prime example against separate arithmetic.

For a first screen apply the known divisor progression to
all admitted candidates through $2^{32}$. Compare the count
before and after this screen with the earlier depth model at
85 and 86 bits. Report the extra enrichment required at
matched odds in the most generous remaining pool. Give no
timing credit for omitted arithmetic. Use one low-priority
thread per run. No large primality tests.

### Fresh screening windows

The extra power of two adds 179,722 entries before the first
screen and 142,067 after it. The negative sign has a small
lead at 32 bits. Freeze those two flags now. On candidates
surviving through 32 bits, test the new group versus the
ordinary size group and the negative sign versus positive
through 34, then 36 bits. A candidate flag must beat the
pooled survival rate by 1% relative in each disjoint window
to merit a new experiment. The second window starts with
the survivors of the first. Count the complete populations,
including the paired signs. Shared factors can correlate
these observations. Use only a descriptive rejection test.

Try reusing the same power across every occurrence of a
primitive pair and across every occurrence of s. Check every
first-screen bit against the separate dense computation.
Report the exact number of powers required, along with setup,
joins and host times. A reduction in powers qualifies only
as a screening result. Do not transfer that ratio to the much
larger primality tests.

### Matched timing after the grouped pilot

The scalar Python grouped powers at 32 bits took 1.19 CPU
seconds versus .37 for the entire vectorized direct check.
Use vector operations on both paths and compare against an
optimized direct test using eighth roots too. Include all
preparation of keys and joins on every timed call. Use one
warm-up per arm with an exact bit check, then six alternating
pairs on the same 15 primes through 32 bits. Report median
CPU and elapsed time, the least favorable paired speedup and
whether every grouped time beats its matched direct time.
Keep the full raw grid in both paths. Check the two subsequent
windows on the grouped path against the scalar pilot and an
independent count. Keep the same candidate policy.

## Decision

On the 1,001,974 signed entries of the most generous grid,
the [grouped screen](gfn_family_four_dual_norm.py) took
**75.35 ms versus 306.44 ms** in a matched CPU comparison.
This saves 75.4% of the time for the first 15 progression
primes. The much longer primality tests use different moduli
for different candidates.

There is a certificate using two curves. The largest common
torsion available on these curves also puts a tight restriction
on the grid. After a small screen, at most **712,997** entries
remain in the relaxed geometry and **522,062** in the integral
one. The one-bit density scenario needs 1,522,712. Retire this
geometry as the sole source for that scenario. Retain the
certificate and the measured reuse of small powers.

## The integer and its progression

Let $m\ge2$ be a power of two. In the expanded family use
$\alpha=s(a+b\sqrt2)$ with positive integers $s,a,b$, even
$sa$ and $\gcd(a,b)=1$. Let $X=\alpha^m=x+y\sqrt2$, with
conjugate $Y$. Write $G=|a^2-2b^2|$, $H=s^2 G$,
$K=XY=H^m$ and $t=2\sigma y$. Direct expansion gives

$$
\begin{aligned}
P&=K^2+1+2t(1-K)+2t^2\\
 &=(1+t)^2+(K-t)^2\\
 &=(1-K+t)^2+2x^2 .
\end{aligned}
$$

The integer is odd and $P\equiv1\bmod s$. With odd $sa$,
$K$ is odd and P is even. For a prime $p\mid P$, reduce in
$\mathbf F_{p^2}$, choosing one of the two images of
$\sqrt2$ for which the defining quadratic vanishes. Its
product with the opposite-sign quadratic is $X^4+1$.
Consequently $\alpha$ has order $8m$. Thus
$8m\mid p^2-1$, so $p\equiv\pm1\bmod 4m$ since one of
$p-1,p+1$ has exactly one factor of two. Now 2 is a square
in $\mathbf F_p$, so the same order already occurs there.
Every prime divisor is **one modulo $8m$**, at least one
modulo 16. At $m=2^{22}$ the modulus is $2^{25}$.

In $\mathbf F_9$, when $\alpha$ is nonzero and $m\ge4$,
$X=\pm1$, giving $P\equiv2\bmod3$. A zero input gives
$P\equiv1\bmod3$. At $m=2$ the first rule has exceptions.
Use the actual residue for the base-three Euler test. Since
$P\equiv1\bmod4$, the expected sign at a prime is positive
for 1 modulo 3 and negative for 2. The initial small panel
caught 96 positive signs at $m=2$.

## Certificate

Set $c=2$ if a is even and $c=1$ otherwise. Put
$F=(cs^2)^{m/2}$. In the original restricted panel one may
instead use $s^m$. For $P>1$ and **$F^8>256P$**, primality
is equivalent to the following point checks. Use the known
prime powers $\ell^e$ exactly dividing F. Only the small
input s and the power of two determine this list. Since P
is odd and one modulo s, it is coprime to F.

Use the curves $E_d:y^2=x^3+Ax^2+Bx$ with $(A,B)=(0,-1)$
for $d=1$ and $(4,2)$ for $d=2$. For each curve and each
$\ell^e$ give one affine point Q modulo P. Require it on
the curve with $2B(A^2-4B)x(Q)$ a unit. In projective
abscissas require $[\ell^e]Q$ to have zero denominator and
unit numerator, and $T=[\ell^{e-1}]Q$ to have unit
denominator. Then require the following.

* At two, $x(T)$ must be a unit.
* For odd $\ell$ with $-d$ a square modulo $\ell$, take one
  root u and require the difference of $x([u]T)$ and
  $x(\psi_d T)$ to be a unit after clearing denominators.
  The two image abscissas for input w are $-w$ and
  $-(w^2+4w+2)/(2w)$ respectively.
* For odd $\ell$ with $-d$ a nonsquare the order check suffices.

All equalities and unit checks apply at every prime divisor p.
The verifier uses
$x(2Q)=(x(Q)^2-B)^2/(4y(Q)^2)$ and
$x(U+V)x(U-V)=(x(U)x(V)-B)^2/(x(U)-x(V))^2$
in homogeneous form, with fixed difference Q for addition.
These identities extend to infinity in projective coordinates.
A simultaneous zero in the addition pair at equal finite
abscissas would require zero difference or a difference with
abscissa zero. The entry checks exclude both. The prover
uses separate affine additions on small known primes.

### Why the checks suffice

Over each $\mathbf F_p$, the curves have endomorphisms
$\psi_d^2=[-d]$. On the first use $(w,v)\mapsto(-w,iv)$
with $i^2=-1$. On the second use the degree-two isogeny
$(w,v)\mapsto(v^2/w^2,v(1-2/w^2))$ to the curve with
coefficients $(-8,8)$. Divide those coordinates by
$\lambda^2,\lambda^3$ with $\lambda^2=-2$ to return to the
original curve. Its square kills the full two-torsion,
since the other two nonzero points of order two map to
$(0,0)$. The square has degree four and hence differs from
doubling by an automorphism. Its differential multiplier
is $\lambda^2=-2$, which fixes the sign in characteristic
$p\ge17$ since automorphisms act faithfully on differentials
there.

On odd prime torsion, dependence of $T,\psi_d T$ would
make T an eigenvector with eigenvalue solving $u^2=-d$.
Comparison of abscissas checks both signs at once. At two,
$\psi_1$ swaps the points at $w=\pm1$, and $\psi_2$ maps
either point with nonzero abscissa to $(0,0)$. Hence the
two points span the prime torsion in every case. Lifting
the two independent columns to $\ell^e$ preserves a unit
determinant. Both curve orders are multiples of $F^2$.

For clarity, the Frobenius $\pi_d$ has the form
$u_d+v_d\psi_d$ with integral coefficients and
$p=u_d^2+d v_d^2$. Here is a derivation using the standard
Tate module trace and determinant theorems for elliptic
curves. On the rational 7-adic Tate module the polynomial
$z^2+d$ is irreducible, so the centralizer of $\psi_d$ is
its two-dimensional span with the identity. Frobenius lies
in this span. Its half-trace $u_d$ is integral because
$(0,0)$ has order two. The trace of $\pi_d\psi_d$ is the
integer $-2d v_d$, giving rational $v_d$. The determinant
equation and squarefree d give integral $v_d$. Faithfulness
of the Tate module gives the equality of endomorphisms.

If P is composite, take $p\le\sqrt P$ dividing P. Both
traces equal $p+1\bmod F^2$. Their difference is bounded
by $4\sqrt p\le4P^{1/4}<F^2$ by Hasse. Thus they agree,
forcing $v_1^2=2v_2^2$ and making p a square. This is
impossible.

### Why a prime supplies the points

At $p=P$ both curves have full rational two-torsion and
a rational half of $(0,0)$. On the first use $(i,1-i)$.
For a primitive 16th root z in the field, on the second
use $(z^2+z^{-2},2(z+z^{-1}))$. Thus 8 divides both
orders, giving $u_d\equiv1\bmod4$. The two norm
representations above are unique up to conjugation and
units by Euclidean division in the Gaussian and
$\mathbf Z[\sqrt{-2}]$ integers. For the first take the
odd real coordinate. Both t and K are multiples of four.
The signs therefore give $u_1=1+t$, $u_2=1-K+t$,
$v_1=\pm(K-t)$ and $v_2=\pm x$.

For primitive $(a,b)$, no odd prime divides both coordinates
of $(a+b\sqrt2)^m$. Modulo any such prime the quadratic
algebra is a field or a product of fields, so only zero
can have a vanishing power. If a is odd, the constant
coordinate stays odd. If a is even, b is odd and
$(a+b\sqrt2)^2/2$ is integral with odd constant coordinate.
It follows that **$\gcd(x,2y)=F$**. Both coordinates are
multiples of F, and $F^2\mid K$. Hence both Frobenius
maps act as the identity on full F-torsion. For each
prime power choose a lift of a vector outside the at most
two eigenlines. At two use a point with nonzero abscissa.
This proves existence.

For primitive $(a,b)$ the expanded F is maximal for
simultaneous rational torsion on this pair of curves.
For each odd prime $\ell\ne P$, the integral characteristic
polynomial $z^2+d$ of $\psi_d$ has distinct roots over an
algebraic closure modulo $\ell$. Its action on
$E_d[\ell]$ is therefore nonscalar. At two the explicit
action gives the same conclusion.
Consequently $1,\psi_d$ are independent modulo every prime
power away from P, by reducing and then dividing out common
prime factors. If both Frobenius maps are the identity at
a given order coprime to P, that order divides both
$u_1-1=t$ and $v_2=\pm x$. It divides F.

### Small exact checks

The initial panel gave 47 primes out of 572 inputs. All 94
point checks passed and 188 damaged certificates failed.
In the wider panel the FLINT primality verdicts gave the
following totals. Some inputs also occur in the first panel.

| m | Admitted | Proved prime | Euler passes | Point checks | Dependent points rejected | Damaged certificates rejected |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 2,184 | 324 | 324 | 1,266 | 1,018 | 2,532 |
| 4 | 2,470 | 265 | 265 | 1,018 | 1,155 | 2,036 |
| 8 | 2,552 | 144 | 144 | 550 | 697 | 1,100 |

Every one of the 733 primes supplied both sets of points.
The largest prime tested was 269 bits. The witness search
started at abscissa 1 and reached at most 45. Euler agreement
on this panel is an observation. The proof requires the
order and independence checks. Composite controls
22,702,600,307,733,809 and 405,623,193,882,833 pass the
large-order check on the first and second curve respectively
with $F=961$ and $529$. These synthetic examples test the
single-curve inference in isolation.

## Which 100-million-digit inputs fit?

Write $\zeta=(1+i)/\sqrt2$. The absolute norm of
$X+\sigma\zeta$ in $\mathbf Q(\zeta)$ is P. For $j=m/8$
take $J^j=-\sigma\zeta$, so $J^{4j}=-1$. In
$\mathbf Z[\zeta][J]/(J^j+\sigma\zeta)$ the further relation
$J=\alpha^8$ gives a quotient of index P by the norm
identity. Thus there is a natural signed transform with
$4j=2^{21}$ scalar slots, using four coordinates per
digit. This construction supplies a reason to test the
radix. A fast reduction still needs an implementation.

Let Q be the product of the [eleven existing fields](gfn_discovery_rotated_carry.py)
and $L=\lfloor\sqrt{Q/5450}\rfloor$ from the
[precision rule](gfn_discovery_parity_check.py).
Impose the same independent component boxes and infinity
norm limit L on multiplication by $\alpha^8=A+B\sqrt2$.
This is a design constraint. Different representations or
correlated digit limits could change the comparison.

* The spectral radius is $r^8$, where $r=s(a+b\sqrt2)$.
  Every basis therefore needs $r\le L^{1/8}\approx951425.3923$.
* On a lattice stable under $\sqrt2$ the sharp bound is
  $A+2B\le L$. Indeed the integral matrix U for $\sqrt2$
  has trace zero and $U^2=2I$. Every row has an off-diagonal
  entry. A positive diagonal entry gives a row of $AI+BU$
  with absolute sum at least $A+2B$. Otherwise all diagonal
  entries vanish and one row must have absolute sum at
  least two in U, since a signed permutation cannot square
  to $2I$. The power basis of $\zeta$ attains the bound
  using $\sqrt2=\zeta-\zeta^3$.

Put $v=s|a-b\sqrt2|=H/r$. If $v<2$ the bound
$P\le(r^m+1)^2(v^m+1)^2$ excludes the target within the
spectral cap. Otherwise $|t|/K<2^{-m}$, giving
$|P/H^{2m}-1|<16\cdot2^{-m}<2^{-100}$. Interval logarithms
at 160 bits locate the first admissible integer **H at
833,544,587,590**. Consecutive integer heights below
$992960^2$ have disjoint intervals since the relative gap
of their powers exceeds $1/992960^2$.

The Hasse test is equivalent here to $G<c^2s^2$. In fact
$F^8/H^{2m}=(w/(G/c))^{2m}$ with $w=cs^2$ and $G/c$
integral. If $G/c\ge w$ the test fails. Otherwise the log
ratio exceeds $2m/w$, enough for a factor of 512 when
$w\le1151^2$. Above that, use $w^2/H\ge1151^4/992960^2$.
For the original $F=s^m$ use the same argument with $c=1$.

At fixed H, $t=\sigma(r^m-(H/r)^m)/\sqrt2$ recovers the
sign and r uniquely. P is strictly decreasing in t throughout
this short relative interval. The irrationality of $\sqrt2$
then fixes both integer coordinates. Taking s as their
full gcd removes all duplicates. For the original prime
selection even an unnormalized pair cannot support two
distinct s, since both squares would divide H, whereas
$H<s^4$ for each.

### Enumeration

The loose nine-prime pilot has 2,313,544 signed presentations
at $913000^2\le H\le992960^2$, before enforcing $s\nmid G$.
That condition removes 4,600. The pilot lets r exceed the
radix limit by a large margin. With the spectral cap the
original restricted test has just 28,000 entries across
469 contributing primes, with at most 918 each. The 28,008
earlier ceiling used a relaxed lower root of 912,980.

For the expanded test use $h=951426$, the strict upper
bound for r. The difference $r-v\ge2s$ gives
$s\le(h^2-H_{\min})/(2h)$. At fixed primitive pair solve
$H_{\min}\le s^2G$, $G<c^2s^2$, $r^8\le L$ for an interval
in s. The integer checker tests both ends of the upper
cut. For the independent count, fix s and b and intersect
two intervals for $a^2$ with the bound on the smaller of
$a,b\sqrt2$. An independent third count using intervals
for b at fixed s and a agreed. There are 1,859,178 signed
presentations at $c=1$ before parity, 1,372,970 after it,
and 822,252 after removing duplicates.

| Allowed orders | Spectral ceiling | Integral ceiling | Spectral through 32 bits | Integral through 32 bits | Spectral through 36 bits | Integral through 36 bits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original restricted | 28,000 | 20,054 | | | | |
| All s with $F=s^m$ | 822,252 | 600,126 | 651,038 | 475,161 | 585,244 | 427,187 |
| Include extra two-power | 1,001,974 | 733,650 | 793,105 | 580,789 | 712,997 | 522,062 |

## Shared powers and selection tests

At a progression prime q take $r_0^2=2$ and a primitive
eighth root z with $z+z^{-1}=r_0$. At sign $-1$ the two
ways to vanish are

$$
(a+b r_0)^m\in s^{-m}\{z,z^{-1}\},\qquad
(a-b r_0)^m\in -s^{-m}\{z,z^{-1}\}.
$$

At $+1$ reverse the signs. All s are smaller than q.
In 500,987 unsigned rows there are just **20,400 distinct
s and 21,702 primitive pairs**. Per q the grouped test
needs 63,804 powers in place of 1,001,974. The inverse
powers use the longer exponent $q-1-m$. Both tests reuse
their work across the two signs.

The vectorized comparison through 32 bits used six
alternating timed pairs after one warm-up each. Every
call included preparation and all lookups. Both arms used
the same 15 preselected q, roots and input list. Each
matched every bit of the separate quadratic computation.

| One low-priority M4 thread | Direct median | Grouped median | Ratio | Worst paired ratio | Wins |
| --- | ---: | ---: | ---: | ---: | ---: |
| CPU seconds | .306437 | .075353 | 4.06668× | 4.05425× | 6/6 |
| Wall seconds | .306457 | .075354 | 4.06689× | 4.05278× | 6/6 |

The speedup compares two dense screens on the full input.
Other screens can skip rejected rows or use different data
layouts. Above 32 bits the checker splits the second operand
at 27 bits and reduces the high product before shifting.
For operands below $2^{36}$ each addend is below $2^{63}$.
A separate Python integer pass agreed on all survival
counts. Each of 167 steps also matched a direct quadratic
norm on 257 fixed pairs with both signs. The independent
enumeration and screen took 2.85 CPU / 2.88 wall seconds,
peak RSS 83,279,872 bytes.

| New window | New q | Starting | Survivors | Lift for extra power of two | Lift for negative sign |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 to 34 bits | 28 | 793,105 | 753,028 | +.015492% | −.002885% |
| 34 to 36 bits | 124 | 753,028 | 712,997 | +.012344% | +.021734% |

Lift uses the group's conditional survival divided by pooled
conditional survival, minus one. Neither flag reaches 1%.
The extra two-power is useful for admitting 127,753 further
survivors. These screens give no primality labels at the target.

## Matched gross odds

Use the [trimmed plan](gfn_family_four_prune_price.md)
only for its scale of 1,540,626 jobs. It selected depth
84.8125. For a separate round-depth sensitivity take a
constant log failure rate in magnitude $h_0=\log(2)/1540626$
at 85 bits. Grant the [depth-proportional model](gfn_discovery_homogeneous.md)
$h_1=h_0(86/85)$ at equal progression positions. Assume
equal heights, independent outcomes and a common price.
This gives **1,522,712** jobs at 50% gross success, a
1.16277% reduction, allowing 1.17645% higher price per job
at break-even.

Even if every 36-bit survivor reached the deeper cutoff at
zero cost, the two projected probabilities $1-\exp(-nh_1)$
are 27.7155% and 21.1518%. Matching 50% requires respectively
2.136× and 2.917× the assumed per-entry log rate. These
are scenario requirements.

For a mixed list let n of the new entries each contribute
86 units of log rate alongside old entries contributing
85. The remaining old quota is
$\lceil(85\cdot1540626-86n)/85\rceil$.
The saving at equal prices is $\lfloor n/85\rfloor$ jobs.
Even with free passage through every later screen, that
gives 8,388 jobs (.54445%) at the spectral ceiling and
6,141 (.39860%) under the integral constraint.

Actual yield, selection effects,
screening to 86 bits, reduction, proof generation and
independent verification remain unpriced. Keep the existing
93,490.705158 conditional T4-years at .500089126765061 modeled
delivery. The next test for shared powers is a matched
comparison on an existing campaign grid after its previous
grouping and removal of rejected rows.

## Reproduction

Use the [one-thread host prefix](gfn_family_four_flags.md#reproduction)
in the research directory. The run generates all of its inputs.

~~~sh
probe gfn_family_four_dual_norm.py
~~~

The full replay used 14.36 CPU / 14.39 wall seconds and
136,626,176 bytes peak RSS on one low-priority M4 thread.
Pilots and independent runs extra. No GPU or cloud use.
