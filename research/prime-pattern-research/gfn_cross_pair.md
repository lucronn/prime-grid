# Reciprocity across two generalized Fermat inputs

## Protocol · December 21, 2026

Consider \(A=2^a,\ L=A/2,\ \zeta=\zeta_A,\ N_B=1+B^L\).
Write \(x_B=1-B\zeta,\ x_{C,g}=1-C\zeta^g\), g odd.
Both B and C are nonzero even integers. A pair of directed
residue symbols might reveal more than the
[fixed rational symbols](gfn_rational_axis.md), especially
if a common prime changes an expected reciprocity identity.

A prime-researcher derived a recursion for the dyadic pairing
and checked 4,008 direct products including 140 overlaps. A
second prime-researcher gave the shared-place calculation
and a conditional incidence bound. Before the parent runs,
fix these controls.

* At a=4 through 6 use every even positive B and C through
  64, 48, 32 respectively with \(B\le C\), both signs
  of C and all odd g, including diagonal cases. Add 7536
  at a=5 and the pair 82,122 at a=4. Include every
  occurrence of a prime in the [bounded panels](gfn_conjugate_spin.py)
  and report unresolved rows. Test the closed sum, both
  directions of the tame product and the oriented common
  divisor sizes. Check the error count when the quartic
  sign, multiplicity or shared unit correction is dropped.
  Compare a separate tree traversal to the closed sum on
  every retained positive diagonal and all odd orientations.
* At physical order 24 enumerate only the possible nonzero
  orientations using the proved support restriction. Check
  every pairing of valuations 1 and 4 through 10 on two
  inputs each. Require exact reciprocity after swapping,
  the predicted count, agreement with the recursion and
  recovery from two monomials. For small orders with the
  same separation property use short complete residue
  classes to test both directions of the signature rule.
* For the individual self-symbols test an independent
  formula summing conjugate uniformizers. Use every
  positive even B through 64 at a=4 through 9, all
  orientations other than one. Test signed corrections
  for valuations one and two and count failures on removal.
  At a=4 through 10 use every even B in one period of
  the proposed residue and require equality of the full
  self-vector exactly when the shifted squares coincide.
  Verify the period by another lift at each order.
* Reject an algebraic claim on a single mismatch. These
  checks use no fitted labels. Reprice the most favorable
  detection of common primes using the current separate
  shallow lists and nominal quotas. Do not infer any
  target primality verdict from a complete product.

## What one comparison can measure

Write \(\langle x,y\rangle_a\) for the index in base
\(\zeta\) of the dyadic Hilbert symbol
\(\operatorname{Art}_y(x^{1/A})/x^{1/A}\), with arithmetic
Frobenius. The object computed below is
\(P_g(B,C)=\langle x_{C,g},x_B\rangle_a\).
When the marked ideals are coprime, write \(S_g(B,C)\)
for the index of the A-th residue symbol of \(x_{C,g}\)
on the ideal of \(x_B\), with multiplicities. At \(a\ge4\)
the [rational result](gfn_rational_axis.md) implies
\[
 S_g(B,C)=S(B^g-C;B),\qquad
 P_g(B,C)=g S_{g^{-1}}(C,B)-S_g(B,C)\pmod A .
\]
Here \(S(r;B)\) uses the rational numerator r. Indeed
\(\zeta=B^{-1}\) in the marked quotient and the symbol
of B is trivial. For a negative representative of g one
can directly use \(1-C B^{-g}\). The second equality is
Hilbert reciprocity with the change of orientation on C.
Even for a composite the map on invertible residues is a
multiplicative character. A check of this equality works
on composites too. The cheap formula for P below gives
a difference of two symbols. One directional value can
still require computing a nontrivial rational symbol.

### Overlapping marked places

For \(G_g=\gcd(N_B,B^g-C)\) use a positive g modulo A.
For a prime q dividing both norms write \(n=v_q(N_B)\),
\(m=v_q(N_C)\). The two residues have exact order A,
so there is just one odd g modulo A with \(C=B^g\bmod q\).
At this g the equation lifts modulo \(q^{\min(n,m)}\)
because \((C/B^g)^L=1\) there and its root one modulo q
is simple. If \(n>m\) it cannot lift any further, by
raising to L. Thus \(v_q(G_g)=\min(n,m)\) and
\[
 \gcd(N_B,N_C)=\prod_{g\ {\rm odd}\bmod A}G_g
\]
with pairwise coprime terms. A common rational prime
at two different marked places gives the ordinary pair
of local contributions at that g.

At a shared place the units of \(x_{C,g}\) and \(x_B\)
after division by \(q^m\) and \(q^n\) reduce to
\(u=(N_C/q^m)/L\) and \(v=(N_B/q^n)/L\) modulo q.
The other conjugate factors multiply to L by the product
of \(1-\xi\) over nonidentity L-th roots. The odd-place
factor of the Hilbert product is consequently
\[
 \left((-1)^{mn}u^n/v^m\right)^{(q-1)/A},
 \quad\text{read in base } B^{-1}.
\]
This remains valid in the diagonal case. At equal
multiplicity n, when \(C=B^g\bmod q^{n+1}\), the unit
ratio is g by the geometric sum, giving
\((-g)^{n(q-1)/A}\). Negate the sum of all odd-place
indices to get P. The infinite places are complex.

## The dyadic correction from short monomials

Set \(s=v_2(B),\ t=v_2(C)\) and assume \(a\ge4\).
Run over coprime positive odd \(m,n\) with
\(w=mt+ns\le a\). For each set
\[
 X=C^m B^n,\quad d=mg+n\bmod A,\quad
 b=\log_2\operatorname{ord}(\zeta^d),\quad T=1-X\zeta^d.
\]
Define
\[
 U=
 \begin{cases}
 (1-X)^L&b=0,\\
 (1+X^{2^{b-1}})^{2^{a-b}}&b\ge1 ,
 \end{cases}
 \qquad J=(1-U^{-1})/A\bmod A .
\]
Use the inverse modulo \(A^2\) before dividing.
Then the exact correction is
\[
 \boxed{P_g(B,C)=
 \sum_{m,n}\left(-m^{-1}J+[b=2,\ w=2]\,A/2\right)\pmod A .}
\]
Its summands depend only on \(X\bmod 2A\). In fact
\(J=\log U/A\bmod A\) because \(U=1\bmod 2A\).
For b=0 this gives \(\log(1-X)/2\); for \(b\ge1\)
it gives \(\log(1+X^{2^{b-1}})/2^b\). In each case
changing X by \(2A\) preserves J, using \(4\mid X\)
and the valuation gained by each squaring.

### Derivation

Let \(x=C\zeta^g,\ y=B\zeta,\ F=1-x,\ G=1-y,\ T=1-xy\).
In additive notation Steinberg at \(F/T\) gives
\[
 \langle F,G\rangle
  =\langle F,T\rangle+\langle T,G\rangle+\langle T,-x\rangle .
\]
Use \(1-F/T=xG/T\), \(\langle F,x\rangle=0\)
and \(\langle T,T\rangle=\langle T,-1\rangle\).
The two children replace \((x,y)\) by \((x,xy)\) and
\((xy,y)\). The exponent pairs start at \((1,0),(0,1)\).
Their sums visit every coprime positive pair \((m,n)\)
once, by the subtractive Euclidean algorithm on the
coordinates in each parent basis. A node with \(w>a\)
and both its children contribute zero by the
[dyadic endpoint](gfn_conjugate_spin.md#dyadic-precision-at-the-endpoint).
Indeed T has depth w, the child companions are units
and the normalized valuation of x is even. This proves
finite termination without discarding a boundary term.

At a node write the left parent as \((p,q)\), so
\(pn-qm=1\), and put \(h=pg+q\). The third term is
\[
 \langle T,-C^p B^q\rangle+h\langle T,\zeta\rangle.
\]
The norm of T is U from its cyclotomic conjugates.
Local reciprocity and skew symmetry give
\(\langle T,\zeta\rangle=J\). By lifting the exponent,
the valuation of the integer quotient defining J is
\[
 v=\begin{cases} w-1&b=0,1,\\
 w2^{b-1}-b&b\ge2 .\end{cases}
\]
If d is odd then \(b=a\) and \(v\ge a\). Otherwise
m and n have the same parity, hence both are odd and
h is odd. Here \(v\ge b\), and \(mh=pd-1\) gives
\(hJ=-m^{-1}J\bmod A\).

For the rational term first take \(b\ge2\). Both inputs
come from the field of order \(2^b\). The
[all-place transfer](gfn_symbol_lift.md) applies to every
odd-place tame unit, including the quotient at a shared
place. The extensions there are unramified, so the same
uniformizer works upstairs. By the product formula this
raises the lower dyadic value to \(1+2^{b-1}\) if
\(a>b\), preserving both signs.

* At \(b\ge4\) the [rational theorem](gfn_rational_axis.md)
  gives one. At b=3 it gives one for odd rational units.
  For two, depth at least four suffices directly. At w=3
  use Steinberg at \(X\zeta_8^j\) with j odd and norm
  one modulo 64. The cube of the desired pairing is
  trivial. At w=2 replace X by \(4\) or \(-4\) modulo
  16, absorbing the sign into j. Projection gives
  \(H_3(2,1-4\zeta_8^j)=H_4(2,1-2\zeta_{16}^j)^2=1\),
  where H denotes the multiplicative Hilbert symbol.
* At b=2, depth at least three suffices. For w=2 replace
  T by \(1-4i\) modulo eight. The comparison with five
  in the rational proof applies at b=2 and the norm 17
  gives the trivial sign for minus one. At the only
  odd place of norm 17, \(2^4=-1\); hence the dyadic
  value with two is minus one. Here \(m=n=p=1,q=0\)
  and \(v_2(C)=1\). This is the extra sign in the formula.
* For \(b\le1\) both arguments are rational. In the
  fourth-root field, split odd places cancel in conjugate
  pairs. At an inert odd prime r the exponent
  \((r^2-1)/4\) is divisible by \(r-1\). Transfer the
  resulting trivial pairing to the higher field.

### Physical support and information

At \(a=24\) only \(b\le4\) can contribute because
\(2\cdot16-5\ge24\). Therefore \(mg+n=0\bmod 2^{20}\).
Two contributing pairs would have determinant divisible
by \(2^{20}\), with absolute value at most \(23^2\).
It must vanish, so the coprime pairs coincide. The
quartic correction cannot cancel the unique term at
\(b=w=2\), where \(v=2\). For each pair the admissible
b start at zero and end just before \(v\ge24\). They
give one orientation at b=0 and \(2^{b-1}\) at each
positive b by solving for g.

| \((s,t)\) | Nonzero orientations out of 8,388,608 |
| --- | ---: |
| (1,1) | 188 |
| (1,4) through (1,10) | 44, 38, 28, 26, 20, 20, 16 |
| (4,4) | 12 |
| (5,5) or (6,6) | 8 |
| Equal shifts 7 through 10 | 2 |

At (1,1) the counts by b are 63, 63, 34, 20, 8.
The [direct and sparse driver](gfn_cross_pair.py)
checked 3,072 nonzero evaluations near the two strip
endpoints over all 64 ordered shift pairs. All agreed
with the unreduced tree, the predicted valuation and
\(P_g(B,C)=-gP_{g^{-1}}(C,B)\).

For fixed \(s\le t\) the whole correction panel is
equivalent to two ordinary residues
\[
 BC,\quad B^3C\pmod{2^{a+1}}.
\]
Indeed \(g=-1,-3\) isolate \((m,n)=(1,1),(1,3)\)
at b=0. The logarithm on \(1+4\mathbb Z_2\) is an
isometry, so the values recover the two products. A
product already zero at this precision needs no recovery.
Conversely set \(k=a+1-s-t\). Division of both products
by \(2^{s+t}\) and inversion of the first odd part give
\(B^2\bmod 2^k\). If \(2s\ge k\) then both squares
vanish at that precision. Otherwise the odd part of
\(B^2\) is known modulo \(2^{k-2s}\). Dividing the
squared odd part of BC by it and restoring \(2^{2t}\)
recovers \(C^2\bmod2^k\). Every X follows since m,n
are odd. Swap B and C for \(s>t\).

The first odd part and the smaller-valuation square
can be chosen independently, giving exactly
\(2^{a-s-t+\max(0,a-2-3s-t)}\) panels in unrestricted
fixed classes when \(s\le t,\ s+t\le a\). The odd squares
modulo \(2^j\) are precisely one modulo eight for \(j\ge3\).
Four smaller separated panels at \((a,s,t)=(9,1,1)\),
\((9,1,2),(9,3,1),(10,2,2)\) gave 1,024, 256, 64 and
64 signatures. Every one of the 25,600 residue pairs
passed both directions. With a known anchor of valuation
one, \(g=-1\) alone gives B modulo A. That residue
suffices to recompute the entire correction against
any even anchor.

## Price of actual common support

For distinct positive physical bases, every oriented
common divisor is much smaller than either target. Map
integer pairs \((u,v)\) with
\(\max(|u|,|v|,|u+v|)\le1672\) to \(u+gv\bmod L\).
There are \(3\cdot1672\cdot1673+1>L\) points. Taking
a difference gives a nonzero pair of height at most 3344
with \(u+gv=jL\). Modulo \(G_g\), \(B^u C^v=(-1)^j\).
Clear denominators. Both resulting monomials have total
degree at most 3344. The difference is nonzero since
multiplicatively dependent distinct integers in the
strip would be distinct powers of one integer, with
ratio at least two. Thus \(G_g<2^{133761}\), and a
nontrivial overlap certifies both inputs composite.

At \(g=1,1+L\) the odd divisor divides \(B-C\) or \(B+C\).
Removing a factor two puts the result below \(2^{40}\).
At \(g=-1,L-1\) it divides \(BC-1\) or \(BC+1\). For
\(q=1\bmod A\) prime dividing either, the cofactor is
\(\pm1\bmod 2^{s+t}\), since \(s+t\le20\). It cannot
be one since \(BC\) has exact depth between two and 20.
It is at least \(2^{s+t}-1\). The strip maximum then
puts q below 78, 75 or 72 bits in the sense \(q<2^b\)
for shift one, mixed lists or shift four respectively.
At \(g=1\pm A/4\) the divisor divides \(B^2+C^2\),
whose quarter is below \(2^{79}\). The planned sieve
already covers all these cases.

For the other g give the algorithm a free indicator
of **any** common prime after the 79-bit cut. Condition
on the observations and selected list through that cut,
with all higher signs fixed. Extend the [fresh-lift
model](gfn_prime_dependence.md) above it. Write
\(q=1+Ak,\ k\ge K=2^{55}\).
The [joint hit bound](gfn_sign_prefix.md) for two primitive
odd valuation vectors with minor gcd h is
\(\gcd(h,k)/k^2\) or zero. The row bounds
\(\sum_C(h-1)/(65535-h)\le c\) hold with
\(c=.884\) on [shift one](gfn_symmetric_budget.md)
and .534 on [shift four](gfn_shift_four.md).
Thus for a list of size M the expected number of
unordered pairs sharing such a q is at most
\[
 \frac{M(M-1+65535c)}2\sum_{k\ge K,\ 1+Ak\ {\rm prime}} k^{-2}.
\]
This uses no independence across q for the union bound.
Each grid is treated separately. Conditional calibration
for actual higher primes is an assumption.

The sum is at most \(1/(K-1)\) without a prime theorem.
For a sharper bound, take \(\Delta=K/32\) and apply the
interval Brun–Titchmarsh inequality on
\((A(K-\Delta)+1,Az+1]\) for \(z\ge K\). The count is
at most \(4(z-K+\Delta)/\log\Delta\) since
\(\varphi(A)=A/2\). Integrating against \(2/z^3\)
gives \(4(1+1/32)/(K\log\Delta)\).

| List | Size | All integers upper | Progression upper |
| --- | ---: | ---: | ---: |
| One, shallow | 3,814,565 | .00020501 | .000024400 |
| One, nominal quota | 1,653,816 | .00003929 | .000004677 |
| Four, shallow | 3,717,087 | .00019356 | .000023037 |
| Four, nominal quota | 1,653,856 | .00003877 | .000004614 |

For the shallow list the event only counts primes above
the 79-bit cut. For a deep quota it counts pairs within
the intended list, fixed before higher observations. Even
a free comparison can save fewer than \(10^{-5}\) full
jobs in expectation on either nominal list by eliminating
both members of every shared pair. This concerns actual
shared divisors under the given model. A predictor using
the separate directed symbols needs its own validation.

## Direct checks

| a | Resolved magnitudes | Local product checks | Nonzero P | Shared places | Errors dropping multiplicity | Errors dropping L | Errors dropping quartic sign |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 32 | 8,448 | 2,184 | 396 | 488 | 34 | 612 |
| 5 | 10 | 1,760 | 496 | 32 | 310 | 4 | 60 |
| 6 | 4 | 640 | 156 | 10 | 0 | 0 | 12 |

The driver reports the 29 unresolved magnitudes separately.
It also matched all 544 positive diagonal tree traversals.
An independent run matched 4,008 products, including 140
overlaps. A second independent run matched 3,120 pairs
and 2,880 shared-place controls including 720 extra
cancellations. At \(a=4,B=82,C=122\) the two different
common primes 17 and 593 occur at g=9 and 11 respectively.

## All individual self-symbols reduce to a shifted square

There is a stronger result when \(C=B\), \(g\ne1\bmod A\).
This concerns each **directed** product \(S_g(B,B)\) itself.
Take \(a\ge4\) and any nonzero even B. Put \(x=B/2\).
The entire vector distinguishes exactly
\[
 \boxed{(x+A/8)^2\bmod A.}
\]
In particular the single coordinate at \(g=3\) suffices.
This includes shift one, which needs a correction to the
[square law at higher valuations](gfn_conjugate_spin.md).

### Evaluating a coordinate

Write \(g-1=J u,\ J=2^t,\ D=A/J,\ u\) odd in \([1,D)\).
At \(D=2\) the numerator at the marked place is two
and the rational result gives zero. For \(D\ge4\) let
\(v=u^{-1}\bmod D\) be the least positive inverse,
\(\delta=[(u^{-1}\bmod 2D)>D]\) and \(\eta=[v\ge D/2]\).
Write \(s=v_2(B)\), \(R=B/2^s\), and
\(\epsilon_D(k)=(-1)^{\lfloor 2k/D\rfloor}\). Then
\[
 S_g(B,B)=-\frac u4\sum_{j\ge1}
     \epsilon_D(vj)\frac{B^{Jj}}j+\mathcal E\pmod A ,
\]
where the correction is
\[
 \mathcal E=
 \begin{cases}
 L&s=2,\ t=1,\\
 -L/2&s=1,\ t=2,\\
 (L/2)(R-3+2(\delta+\eta))&s=t=1,\\
 0&\text{otherwise}.
 \end{cases}
\]

To derive it, reduction at \(x_B\) replaces the numerator by
\(1-\zeta^{g-1}=\prod_{h\equiv u\bmod D}(1-\zeta^h)\)
with \(1\le h<A\). By conjugating the
[absolute uniformizer formula](gfn_upper_unit.md#absolute-formula-by-lifting-the-local-pairing),
each h contributes
\(-h\sum_{k\ge1}\epsilon_A(h^{-1}k)B^k/(4k)\).
Indeed applying the inverse automorphism to the denominator
multiplies its root exponent by \(h^{-1}\), and transporting
the result back multiplies the index by h.
Write \(G_k=\sum_h h\epsilon_A(h^{-1}k)\).

If \(J\mid k\) all signs agree and
\[
 G_k=(Ju+(J-1)L)\epsilon_D(vk/J).
\]
Keep the \(Ju\) term for the main series. Otherwise write
\(k=2^r j\) with j odd and \(r<t\). Put \(P=J/2^{r+1}\),
\(H=PD\). Group the h by their representatives \(h_0\)
below H. The \(2^{r+1}\) lifts spaced by H alternate
in sign since their inverses modulo \(2H\) change by H.
Their signed sum is \(-L\epsilon_{2H}(h_0^{-1}j)\).
Consequently the residual weight is always divisible
by L. As \(sk-v_2(k)\ge3\) except at \(s=1,k=1,2,4\)
and \(s=2,k=1\), only those four corrections survive.

For those k with \(r<t\) we have j=1. The residual
weight divided by L is
\[
 -\sum_{i=0}^{P-1}\epsilon_{2H}((u+iD)^{-1})
       \equiv P-2+2\delta\pmod4.
\]
For a proof let \(\rho=1/u\) in \(\mathbb Z_2\). Modulo
H the inverses permute \(v+iD\). To find the parity
of the number in the upper half modulo \(2H\), subtract
the sums and divide by H. Expanding reciprocals gives
\[
 \frac{\sum_i (u+iD)^{-1}-\sum_i(v+iD)}H
 \equiv \frac{\rho-v}{D}
       -\frac{(\rho^2+1)(P-1)}2
 \equiv\delta+P-1\pmod2 .
\]
For the discarded degrees \(j\ge2\), \(D^j\sum i^j\)
is divisible by \(2PD\) since \(4\mid D\) and
\(\sum_{i<P}i^j\) is divisible by \(P/2\) for \(P\ge2\)
by pairing halves inductively. At \(P=1\) the sums vanish.
This proves the sign count. At \(r\ge t\) the residual
weight divided by L is \((J-1)\epsilon_D(vk/J)\).
Substituting the four possible terms gives the displayed
correction, including cancellation of all three at \(s=1,t\ge3\).

### Recovering all coordinates from the first

Set
\[
 Y=x^2+L[x\bmod4\in\{1,2\}]\pmod A.
\]
At \(g=3\) the first sign change in the series is invisible
since its error valuation is at least \(A/2-a+1\ge a\).
The correction therefore gives exactly
\[
 S_3(B,B)=\log(1-4Y)/4\bmod A.
\]
This determines Y by the 2-adic log isometry on
\(1+4\mathbb Z_2\). Conversely all coordinates with t=1
have an odd linear coefficient in \(x^2\) and only even
coefficients at higher degrees. Replacing \(x^2\) by Y
in their series absorbs the variable L correction. The
remaining \(L(\delta+\eta)\) applies precisely at odd Y.
For \(t\ge2\) each coefficient of the series in \(x^2\)
is even and the sole remaining correction at t=2 needs
only the parity of Y. Thus Y determines the whole vector.
Finally
\[
 Y=(1+A/4)\left((x+A/8)^2-(A/8)^2\right)\bmod A
\]
since \(A^2/16\) is divisible by A. The multiplier is odd,
which proves the shifted-square claim.

The [self-symbol replay](gfn_self_spin.py) matched 15,936
conjugate sums and 546 direct products. Removing the three
corrections failed 2,016 times in each case. At a from
4 through 10 complete periods gave 4, 7, 12, 23, 44, 87
and 172 classes. Ordinary squares split 2, 4, 8, 16, 32,
64 and 128 cases relative to the first representative of
each class. All shifted-square groups and period lifts agreed.

A prime-researcher independently verified 1,082 direct
products, 16,144 conjugate sums and 96,320 physical-precision
coordinates in 1,120 equality comparisons. Ordinary squares
failed 64 comparisons. At a=24, B equal to 2 and \(-2\)
gives first indices 2,406,973 and 10,795,581, while
\(-2-A/2\) ties 2. At fixed s from one through ten the
number of unrestricted classes is \(2^{23-2s}\), by
counting odd squares after removing \(2^{2s-2}\).
The formula supplies the entire self-panel from information
already in the candidate. No ranking credit follows.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cross_pair.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_self_spin.py
~~~

The two M4 runs used 1.08 CPU / 1.19 wall seconds on one
low-priority thread, peak RSS 41,058,304 bytes. Independent
runs used .16 CPU seconds for the recursion and support,
.18 for shared places, and .43 for self-symbols.
No GPU, cloud work or target verdict. Retain the
[complete order budgets](gfn_order_remainders.md),
0% credited savings and 1.0000× speedup.


