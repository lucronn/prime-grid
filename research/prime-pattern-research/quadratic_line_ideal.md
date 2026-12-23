# From a wrapped interval to a sum over small ideals

## Protocol · 2026-12-18

Try the prime-researcher proposal for acquiring a
[progression parity](quadratic_line_stride.md).
Work over \(F=\mathbb Q(\sqrt2)\) and
\(E=F(\theta),\ \theta^2=2+\sqrt2\).
Test an additive bit on totally positive base
generators \(a+b\sqrt2\) with odd norm,
\[
  \ell=(a-1)/2+\lfloor(ab\bmod4)/2\rfloor\bmod2 .
\]
Verify its multiplication and unit laws exhaustively
modulo eight. Lift by relative ideal norm and check
the coefficient of the binary logarithmic derivative
of the odd ideal series. Compare with the earlier
[finite Frobenius identity](quadratic_heath.md).
Check prime powers, repeated primes, and the last
necessary column using synthetic exponent vectors.
Try to pair complements before summing. Compare
the hyperbola, primitive allocations and ordinary
divisor parity, including ties. A single failed
prime bit rejects the identity on its stated domain.

For \(k=7,8,\ j=k-2\) and both signs, enumerate
all smaller odd cyclic ideal divisors by deriving
roots of \(x^4-4x^2+2\) modulo their norms up
to \(2K^2\). Work first where both input gcds pass.
Test the one-class reduction of the known line
generator, the rank interval count by two Euclidean
floor sums after wrapping, the cutoff by a raw-index
suffix, and the linear gcd for prime multiplicities.
Compare direct interval hits for every start and odd
step, including partial blocks. Use both the full
gcd-valid set and an additional small wheel to
remove composites. Check against independent FLINT
labels, counting higher powers explicitly. Test
all small cyclic sums before reducing modulo two.
Measure setup, incidences, skips and final work.
Control omissions using an intentionally uncorrected
divisor parity and planted repeated factors.

For the target, bound the surviving row count
before label incidence even if every noncyclic
ideal and every wheel divisor through \(2^{26}\)
is dropped free. Use coprime \(a,b\) in a box
with \(a>4b>0\), \(a\) odd, and the ideal
\((a+b\theta)\). Check the count with exact
small boxes and roots. Compare with the maximum
number of unitary incidences under the wheel
and with the 23-call price. Charge the universal
setup even when shared by every query. Use one
low-priority core, no full-size powers or new
prediction data.

### Refinement before measurements

Also count the complete set of odd ideals by a
fourfold Dirichlet convolution with the even
characters modulo 16. Split off variables above
the fourth root and bound the signed tails. Sieve
out prime ideals over every prime through the
wheel and over \(AD\), then charge all remaining
square factors. Require a bound for distinct
ordinary congruences, with explicit constants.
Cross-check the coefficients by a local Euler
product through 4,096. Compare with the separate
prime-researcher four-dimensional box proof.

Use toy wheel 31, all prefix lengths, and the
two-coordinate boxes \(8\le H\le64\) at powers
of two with \(5H\le a<6H,\ 0<b<H\). For the
Frobenius control use all exponents zero through
seven in three slots, every character assignment
with total weight one, and both two and three
columns. Include synthetic ties at equal norms.
For the rotation use a separate exhaustive check
of floor sums on progressions of period 32.

### Predeclared extension after the first replay

The first run had 22 raw incidences and 64,318 rows
without one. Strengthen the support test to require
genuine unitary lifts on screened inputs somewhere
in the full raw range. Use five distinct primes
in class 15 modulo 16 between \(2^{26}\) and
\(2^{27}\) that cannot divide \(AD\). Count by
a progression sieve, remove the upper bound for
all proper orders in \(A\), and check the simple
root lifts. Apply the degree-five wheel lower and
degree-four upper bound to each residue and to
the exceptional gcd progressions. Test whether
at least \(2^{90}\) rows have real incidences.
Independently check a short prime range by trial
sieving. This concerns a universal table, not
the subset useful in one specific short block.

## An odd ideal character with a fixed value on the line

Use the [real line notation](quadratic_line_start.md),
\(t=\sqrt2,\ \xi=A+td,\ \gamma=1+K\theta^2+c\theta\).
Multiplying the relative norm of \(\gamma\) by the
unit \(t-1\) gives \(\xi\). Thus the relative ideal
norm of \((\gamma)\) is \((\xi)\) and its absolute
ideal norm is \(N\).

The base ring is norm Euclidean with a unit of norm
minus one, so every ideal admits a totally positive
generator. Its odd ideals have odd real coefficient
\(a\). Put \(r=b/a=ab\bmod4\). On multiplication
the slope becomes \((r+s)/(1+2rs)=r+s\bmod4\)
because \(rs(r+s)\) is even. The second bit of
\(r+s\) acquires the carry \(rs\bmod2\). The change
from multiplying real coordinates to taking the
real coordinate of the product adds the same carry
to \((a-1)/2\bmod2\). The two cancel. This proves
additivity of the proposed \(\ell\). It vanishes on
the totally positive unit generator \(3+2t\), so
it defines a bit on ideals. Pull it back by relative
ideal norm to \(\lambda\) on odd ideals of \(E\).
For every raw input, \(\lambda((\gamma))=1\) since
\(A=7\bmod8\) and \(8\mid d\).

Use the multiplicative ideal algebra over
\(\mathbb F_2\), truncated by absolute norm. Write
\(Z=\sum_I[I]\) over odd integral ideals including
the unit ideal, and \(\partial[I]=\lambda(I)[I]\).
The derivation and the Euler product give
\[
  \frac{\partial Z}{Z}=
  \sum_{\mathfrak p}\lambda(\mathfrak p)
                   \sum_{e\ge1}[\mathfrak p^e].
\]
An odd prime ideal of degree greater than one in
this cyclic quartic field has relative degree two
over the base. Its weight is therefore zero.
A contributing \((\gamma)=\mathfrak p^e\) must
have \(e\) odd and \(N=p^e\). The [size and valuation
argument](quadratic_line_masks.md) forces \(e=1\)
at target height. Conversely rational primality
makes \((\gamma)\) a prime ideal of weight one.
This supplies the exact bit on the **raw** line.

Frobenius gives \(Z^{-1}=\prod_{j=0}^{26}Z^{2^j}\)
through the target norms. Multiplying by \(Z\)
leaves \(Z^{2^{27}}\), whose first nonconstant
term has norm at least \(17^{2^{27}}>4K^4\).
The least odd prime ideal norm is 17 by the
residue degrees modulo 16. On screened labels,
24 inverse factors suffice since all contributing
prime ideals then have norm above \(2^{26}\).

## Cancel the complementary factors first

One inverse tuple contributes
\(H=I_0J^2,\ J=\prod_{j\ge1}I_j^{2^{j-1}}\).
The numerator at a multiple \(G=(\gamma)\) of \(H\)
has weight \(1+\lambda(I_0)\). Summing over the
higher tuple gives the squarefree indicator of
\(J\), as \(Z^{-1}\) is ideal Möbius inversion
modulo two. For the highest possible \(J\) the
one-fewer-factor product suffices because
\(NJ\le\sqrt{NG}\), writing \(NI\) for ideal norm.

For fixed \(J\), pair \(I_0\) and \(G/(J^2I_0)\).
Their weights differ by one. Equivalently choose
the smaller of \(U=I_0J\) and \(G/U\), by norm.
On a tie choose \(\lambda(U)=0\). This last choice
is independent of \(J\) for a fixed \(U\). Regroup
by \(U\). The sum over squarefree
\(J\mid\gcd(U,G/U)\) vanishes unless the gcd is
the unit ideal. Hence a query counts **unitary
ideal divisors up to the square root**, with that
tie convention, and takes parity. Independently
there are \(2^{\omega(G)}\) unitary divisors, all
paired, which verifies the same result on this
family. The smaller side has \(NU<2K^2\).

The long product has disappeared. The remaining
cost is finding or summing those smaller divisors.

## One residue and two floor sums

Since \(\theta\) and \(2X\) are units at every
odd ideal \(U\), divisibility of \(\gamma\) is the
single congruence
\[
             c=-K\theta-\theta^{-1}\pmod U .
\]
There is either no integer in this class or one
ordinary residue modulo the positive generator
of \(U\cap\mathbb Z\). This can be determined by
integer lattice reduction on the ideal basis.

After both input gcds, each rational prime of \(N\)
occupies just one degree-one ideal in \(G\).
Indeed \(t=-A/d\) and the [line witness](quadratic_line_start.md)
uniquely specifies \(\theta\) there. Unramified
simple roots lift uniquely. Every divisor \(U\)
then has cyclic quotient \(\mathbb Z/q\) with
\(q=NU\), where \(x=\theta\bmod U\) satisfies
\(x^4-4x^2+2=0\bmod q\). Conversely such a root
defines the ideal by evaluation. Each row gives
a single ordinary raw index \(i_0\bmod q\), since
\(c=c_0-2Xi\). Put \(i=i_0+qz\). Then
\[
  (U,G/U)=1\quad\Longleftrightarrow\quad
  \gcd(q,N(i_0)/q+zN'(i_0))=1,
  \qquad N'(i_0)=-16Xcd .
\]
Taylor expansion modulo \(q^2\) proves the formula.
The small replay expands this linear gcd by CRT and
inclusion-exclusion on the known row primes. On
the full raw domain without the gcds, use the ideal
gcd and expand exclusions \(U\mathfrak p\mid G\)
for \(\mathfrak p\mid U\), again single classes.

The inequality \(q^2<N(i)\) cuts out a suffix
since \(N(i)\) increases. The tie can be included
if needed. For each surviving progression in this
suffix with \(i=u+hz\), the [stride order](quadratic_line_stride.md)
has rank \((i-a)s^{-1}\bmod R\). For a prefix of
length \(B\), put \(v=hs^{-1},w=(u-a)s^{-1}\).
Its count over the allowed \(z\) is
\[
 \sum_z\left(\left\lfloor\frac{vz+w}{R}\right\rfloor-
             \left\lfloor\frac{vz+w-B}{R}\right\rfloor\right).
\]
Two [Euclidean floor sums](pell.py) evaluate it
without visiting the individual ranks. Shift the
start for an arbitrary interval. In the miniature
cyclic implementation we split at the gaps in the
precomputed eligibility list. Computing or storing
that list is charged separately. The universal
raw ideal identity needs no such gaps.

## How many rows are there before looking for incidences?

The two-coordinate control uses
\(U=(a+b\theta)\) with the declared box, \(a\)
odd and \(\gcd(a,b)=1\). Its norm
\(q=a^4-4a^2b^2+2b^4\) is coprime to \(b\).
The root \(-a/b\bmod q\) determines the row.
Equality of rows forces the determinant to vanish
since its magnitude is below \(q\), giving the same
primitive pair. A four-variable proof by the agent
uses \(H=2^{41524099}\) and coefficients in
\([20H,21H),[0,H),[0,H),[0,H)\) on
\(1,\theta,t,\theta'\). Each embedding lies between
\(14H\) and \(27H\). A same-ideal quotient unit
has all embeddings in \((1/2,2)\), so the absolute
norm of its difference from one is below one.
This already gives distinct ideals in the size range.

### Count all ideals and remove unusable ones

A sharper count uses \(T=K^2=2^{166096416}\),
below every square root in the target. Let
\(A_E(y)\) count all odd integral ideals of norm
at most \(y\). For the even quartic character
\(\chi\bmod16\), \(\chi(3)=i\), the coefficient
sequence is the convolution of
\(1_{\rm odd},\chi,\chi^2,\bar\chi\) by the three
possible odd residue degrees. We use the bound
\[
 |A_E(y)-c_E y|\le10^5 y^{3/4}
 (1+\log\max(1,y))^2,\qquad
 c_E=\tfrac12 L(1,\chi^2)|L(1,\chi)|^2>1/8.
\]
To prove it, for \(y\ge1\) put \(h=y^{1/4}\).
When the three nonprincipal variables are at most
\(h\), count odd choices of the first variable
with error at most one per triple, totaling at most
\(h^3\). The resulting three character sums can be
extended to infinity with individual errors at
most \(16/h\) by periodicity and partial summation.
Each partial or complete sum has absolute value at
most 16 by the same argument. When any nonprincipal
variable exceeds \(h\), take the first such variable
and sum it last, costing at most 16 per fixed triple
of remaining variables. Their product is below
\(y/h\), giving at most \((y/h)(1+\log y)^2\)
triples per choice. These errors fit the displayed
constant, also for \(y<1\) by zero count there.
The rational real-part sums through 4,096 with
the \(16/4096\) tails give \(c_E>0.20782\).

Remove every prime ideal over \(p\le2^{26}\)
or \(p\mid AD\). Their total reciprocal norm
is below 2.622. For degree one use the [wheel
mass](quadratic_line_window.md) below 2.005.
For degrees two and four bound the additional
mass by \(2\sum_{n\ge7}n^{-2}+\sum_{n\ge3}n^{-4}
\le3/8\). Above the wheel use the [large gcd
bounds](quadratic_line_supply.md) to add less
than \(4(0.0601+0.00003714)\). Each individual
weight is at most \(1/17\), so the survival product
is above \(\exp(-2.622\cdot17/16)>1/32\).

Use Bonferroni through degree 63. The omitted
product error is at most \(3^{64}/64!<2^{-160}\).
There are fewer than \(2^{31}\) prime ideals in
the sieve by the elementary bit counts on \(AD\)
and the wheel size. There are fewer than \(2^{1960}\)
terms. For divisibility by an ideal \(V\) use
\(A_E(T/NV)\). Even the sum of the displayed
errors using \(y\le T\) is below \(2^{-100}T\).

To enforce squarefree rational norm, for each
remaining \(p\) remove ideals divisible by a
degree-two or degree-four prime ideal or by a
product of two degree-one prime ideals, possibly
equal. There are at most ten choices per \(p\)
of norms between \(p^2\) and \(p^4\). Through
\(p\le T^{1/8}\) the remaining argument of
\(A_E\) is at least \(T^{1/2}\), so its bound
is at most twice the main term. The loss is at
most \(20c_E T/2^{26}\). For larger primes the
absolute fourfold divisor bound \(y(1+\log T)^3\)
costs at most \(10T(1+\log T)^3/(T^{1/8}-1)\).
This leaves more than \(c_E T/64>T/512\), hence
**over \(2^{166096407}\) distinct cyclic rows**.
At fixed \(q\), different roots yield different
ordinary congruences for \(c\) because \(q\) avoids
\(AD\). Indeed \(t=2(c^2-r)/A\) and
\(\theta=-(1+K(2+t))/c\) recover the root.

One screened label has at most \(2^{12776647}\)
unitary divisors by its bit length and the wheel.
Thus the fraction of this universal table incident
to any screened slot in a query of length at most
\(2^{26}\) is below \(2^{-153319734}\).
This retires uniform row sampling and explicit
listing before testing incidence. A generator
that starts from actual incidences is outside
this argument.

### Requiring a genuine screened lift somewhere

The progression sieve found 455,472 primes
\(p=15\bmod16,\ 2^{26}<p<2^{27}\). The
prime-researcher agent obtained the same count
by sieving with all odd divisors and checked every
\(AD\) residue by scalar powers. The [replay](quadratic_line_ideal.py)
used only prime divisors and vector powers. Both
found zero divisors of \(AD\). Alternatively,
\(D\) has no such prime and the [proper-order
bound](quadratic_dyadic_choice.md) on \(A\) loses
at most \(\lfloor2750535/26\rfloor\) primes.
Full order would force \(p\ge 2\cdot166096417+1\).

Take five distinct such primes and one of four
roots at each. For \(q\) their product, \(q<2^{135}\),
so at least \(2^{117}\) raw indices lie in this
class per sign. Each prime has exactly one forbidden
further lift excluding \(p^2\) by the simple derivative.
The [wheel product bounds](quadratic_line_window.md)
give a degree-five lower fraction
\(l=0.12651-2.005^6/6!\) and a degree-four upper
\(u=0.12654+2.005^5/5!\). Let
\(E_j=\sum_{h=0}^j\binom{3957718}h\) and
\(G=2\cdot3610184+6643856+5\). Each extra exclusion
progression has step coprime to the wheel.
The [finite endpoint calculation](quadratic_line_supply.md)
now leaves at least the fraction
\[
 l-u(2\cdot0.00003714+0.0601+5/2^{26})
 -\frac{E_5+G(1+E_4)}{2^{117}}>0.01151516 .
\]
Here the \(p^2\) exclusions act on the progression
index after division by \(q\). The gcd exceptions
above the wheel are coprime to \(q\). Thus more
than \(4^5\binom{455472}5-1>2^{97}\) rows have
genuine unitary incidences somewhere in the
screened population. Even the analytic order
subtraction leaves more than \(2^{95}\). This
test grants deletion of every globally empty row.
It gives no count of nonempty rows in one short
query. The five-prime hits are composites, and
their contributions must ultimately cancel.

## Checks and decision

All 1,024 character products and 32 unit checks
agreed. The 1,792 synthetic ideal cases included
264 ties. Removing the final inverse column gave
24 misses and 72 false hits. At \(17^2\cdot31\)
the ordinary half-divisor count is three and the
unitary count two. There were 67,584 rotation
prefix checks, 19,200 linear gcd tests and 4,096
matching Dirichlet and Euler coefficients.
The boxes produced 25, 96, 410 and 1,647 distinct
cyclic ideals.

At \(k=7,8\) the two tables contained 6,409
and 25,757 rows, taking 0.01201 and 0.04594 CPU
seconds to build. Evaluating both signs with
all checks took 0.01956 and 0.07913 CPU seconds
including setup. Among the 64,332 signed rows
only 22 raw incidences occurred and 64,318 rows
had none. The 12 inputs included ten valid for
both gcds and three primes. Every one of 184
wrapped prefixes agreed in integer count and
prime parity, with no power exceptions.

The last low-priority M4 run used 0.63 CPU seconds,
0.76 wall seconds and 80,084,992 bytes peak.
The agent's independent progression sieve and
power check used 0.47 CPU seconds. Two earlier
development runs used 1.18 CPU seconds total.
No GPU, Colab, target power or prediction holdout.
Use the [same replay command](quadratic_line_supply.md)
with the filename above.

Even just one bit per globally incident row would
require over \(2^{94}\) bytes. Streaming one such
bit per row once at 320 GB/s costs over a billion
years. This rules out that explicit table under
the [237.80337-day allowance](quadratic_line_stride.md)
shared by selection, including any reusable setup
beyond the reserve. The identity is exact. A
fast way of performing the aggregate before
enumerating its terms is still needed.
