# Joint Jacobi tests from cheap binomials

## Protocol · December 20, 2026

A [single low-degree sign](prime_norm_window_wheel_earlysquare.md)
has a height obstruction. Products of many binomials can
have high degree and enormous coefficients even when
their factors cost little. Use \(A=2^s,\ m=2A,\ s\ge3\),
\(y=3^{(N-1)/m}\) with \(r\ge s+1\) as before.
Test signs of \(1\pm y^j\) for \(1\le j\le D\).
Ignore zeros only when analyzing the sign vector. For
any operational rejection require an exact proper gcd
or a proved sign disagreement. A zero modulo the entire
input is not evidence of compositeness on its own.

1. Establish independence of the odd root indices at
   primes with the required congruence and selected
   base-three root. Use the prime-researcher agent's
   dyadic support tree to test the exact first degree
   where a nontrivial sign relation exists. Predict
   \(D=A/4+1\). Quotient out the identities obtained
   by ordinary polynomial multiplication. Compare
   explicit sign columns with masks, exact ranks and
   a separate doubling check. Validate every degree
   through that first dependency at \(s=3,\ldots,10\).
   Use the first \(A/2+48\) trial-proven primes with
   \(\nu_2(p-1)=s+2,\ p=17\bmod24\), within the
   first \(2^{17}\) odd cofactors. Require full odd
   column rank for the empirical check, retaining misses.
2. Compare the number of products to reach the necessary
   powers with the remaining \(s\) squares. Check two
   attainable tests at \(s-1\) products, the final pair
   and the order-sixteen three-symbol identity. Test
   the exact first-degree relation and the two short
   schedules against known labels on a disjoint set of
   small reciprocal examples. Measure actual composite
   rejection, surviving work and the price per Jacobi
   sign needed to break even. Count a full product as
   one square initially, then 1.5 squares. Keep the
   common prefix and charge the correct continuation
   from stored powers and an independent full replay.
3. For operational controls use every \(20\le r<64\)
   and \(u=3,9,\ldots,225\). Remove known \(u=123\)
   fifth powers for \(5\mid r\), then screen by all
   primes through 1,024. Set \(s=8\). Verify each
   label by independent base-three and base-six Euler
   powers. Compare every rule to its full continuation
   at the same labels. A test missing one prime fails.
   No production inference from these small hit rates.
   No holdout reuse for model fitting, GPU or cloud.
   Aim below four seconds on one low-priority M4 thread.

### Pair differences before measurement

The literal power list alone misses differences of two
powers already in memory. For instance at \(D=A/4\),
\(y^D\pm y\) supplies the two signs at \(D-1\) for
a square unit \(y\). Thus the sharp \(D+1\) relation
is accessible in \(s-1\) products using one more
product \(y^{D+1}\). Check it at that cost. As a
generous upper bound on joint rejection, use every
positive difference of the exponents
\(0,1,2,4,\ldots,A/2\) at \(s=8\), with both signs.
Test every kernel relation on those symbols via binary
elimination. Count actual symbols, proper gcds and
unusable zero entries. Charge a flat full set of symbol
evaluations and compare the composite rejections with
the final pair alone. These sign-only schedules prove
a surviving label by completing the original chain.

### Independent replay after the first run

The full difference set rejected 308 of 310 composites,
at a point only one square from the end. Reproduce every
individual decision using a second implementation. Use
FLINT primality and direct trial remainders for the small
population, and FLINT Jacobi symbols of shifted powers
rather than a linear solve. Test the agent's exact claim
of \(s-1\) independent relations beyond free polynomial
identities on the pure squares. Check \(s=3,\ldots,12\)
by binary elimination. Use the two-symbol comparison first,
then increasing \(a=1,2,\ldots,A/8\) in powers of two.
Stop at the first failed relation and charge every symbol
computed through that relation. Compare the two-stage
price including screening and all positive replays, and
report the two unrejected composites. This replay is
an audit on the same data, not another holdout.

For an indicative price check, time seven FLINT Jacobi
calls at each of 8,192, 32,768, 131,072 and 524,288 bits.
Use independently generated odd denominators and reduced
numerators with seed 338. Report setup separately and
the median and extremes. Compare with the per-symbol
break-even budget without extrapolating the pilot timings
as a bound on a GPU implementation.

## Result

The joint rule rejected **308 of 310 composites** and kept
all 97 primes. It operates one square from the end. The
second implementation agreed on all 407 screened labels,
cutting 23,606 sign evaluations to 3,571. At the reference
square price, even this schedule needs a mean below 577 µs
per Jacobi symbol before storage and other charges. The
local pilot already took 2,124 µs at 131,072 bits. The
positive result concerns exact rejection on small labels.
It supplies no validated discovery speedup.

### Independent prime signs

Take \(\zeta\) primitive of order \(m=2A\) and
\(F_\infty\) the dyadic cyclotomic tower. In the square
class group of \(F_\infty\), index the odd elements
\(1-\zeta^j\) by \(1\le j<A\), \(j\) odd. Inversion
changes the element by a root of unity and hence preserves
its class. The following independence argument and tree
were proposed by the prime-researcher agent.

The kernel of the map from these formal sign vectors to
square classes is invariant under the transitive 2-group
of odd multipliers modulo inversion. Any nonzero kernel
has even size. Counting its orbits gives an even number
of fixed vectors, one of which is zero. By transitivity
the other would be the all-ones vector. However
\[
 \left(\prod_{1\le j<A,\ j\ {\rm odd}}(1-\zeta^j)\right)^2
       = 2\cdot(\text{root of unity}),
\]
by multiplying also over inverse representatives and
evaluating \(X^A+1\) at one. If that product were a
square, a fourth root of 2 would lie in the abelian tower,
impossible by nonnormality of its real quartic field.
Thus the \(A/2\) classes are independent.

The [Frobenius argument](prime_norm_window_wheel_earlysquare.md)
applies to each nonempty product. These are units away
from two, so neither the three twist nor an odd Gaussian
prime twist from the formal quarter shifts can turn a
nonsquare into a square. The standard multiquadratic
degree criterion then gives every joint sign pattern
under the stated prime and selected-root conditions.
The exact progression \(p=N\) might have additional
arithmetic restrictions. We use these universal relations
only where the hypotheses prove them.

### Sharp degree threshold

Use node \(j\), \(1\le j<A\), for the sign class of
\(1-\zeta^j\). The plus sign at exponent \(j\) maps to
node \(A-j\) because minus one and \(\zeta\) are squares
in the tower. With \(r\ge s+2\), \(y\) is a square
even at the actual selected root. At \(r=s+1\) use
the known factor \(\chi(y)=-1\) for odd inversions.
The local tests below use \(r\ge s+2\).

The children of an even node \(j\) are \(j/2\) and
\(A-j/2\), by the difference of two squares. Leaves
are the independent odd indices. Each child has a
unique parent unless it is the root \(A/2\). The
support of \(j=2^k v\) with \(v\) odd can alternatively
be computed by reducing
\(v+\ell m/2^k\), \(0\le\ell<2^k\), up to inversion.
This gives the same disjoint leaf sets.

Put \(D=A/4\). At any degree cutoff \(d\le D\) simplify
every minus-even factor by the identity
\(1-X^{2k}=(1-X^k)(1+X^k)\). The remaining symbols are
low odd leaves \(j\le d\) and high nodes \(j\ge A-d\).
If some high node is selected, take one with no selected
ancestor. Repeatedly follow \(x\mapsto A-x/2\) until an
odd leaf is reached. After the first step every index
lies strictly between \(A/2\) and \(3A/4\). The selected
node itself may also be odd. In both cases this path
has a leaf that cannot cancel. The low leaves are already
independent. Thus the rank is \(d+\lceil d/2\rceil\),
with only the ordinary polynomial identities removed.

For \(A\ge16\), at degree \(D+1\) the sharp extra
relation is
\[
 \chi(1+y^4)=
 \prod_{j=D-1,D+1}\chi(1-y^j)\chi(1+y^j).
\]
Indeed \(1+y^4\) and \(1-y^{A-4}\) differ by a
square at the prime endpoint. Factor the latter at
exponent \(2D-2\) and replace the plus term there by
the minus term at \(2D+2\), using inversion and
\(y^A=-1\). This relation survives the ordinary
minus-even simplification because the \(D\pm1\)
terms are odd and the plus term at four is separate.
At \(A=8\) instead use
\(\chi(1+y^2)=\chi(1-y^3)\chi(1+y^3)\).
The first nontrivial degree is therefore \(D+1\).

### Stored powers and the number of tests

A chain of \(g\) products or divisions of monomials in
\(y\) has exponent diameter at most \(2^g\) starting
from 0 and 1. This includes forming signs of sums and
differences of any two stored powers because dividing
out a common monomial changes the sign by a known
factor. The degree threshold requires \(g\ge s-1\).
It is attainable. With \(y^D\) available, form \(y^{D+1}\)
by one product and use \(y^D\pm y\) for the factors at
\(D-1\). No inverse is needed. A three-symbol alternative
uses \(y^{3D/2}=y^D y^{D/2}\), giving
\[
 \chi(1+y^D)=\chi(1-y^{3D/2})\chi(1+y^{3D/2}).
\]
The final pair simply tests agreement of
\(\chi(1-y^{A/2})\) and \(\chi(1+y^{A/2})\), since their
product should be \(\chi(2)=1\).

Let \(M=A/2\), and take the positive difference set \(S\)
of \(0,1,2,4,\ldots,M\). All minus nodes in \([1,M]\)
are independent by the same right-path argument, since
after the first step a path from an even such node stays
strictly above \(M\). If \(j\in S,\ j\le D\), then
\(2j\in S\), so the corresponding plus sign adds only
a polynomial identity. The larger \(j\) are exactly
\(M\) and \(M-a\) for \(a=1,2,\ldots,D/2\) in powers
of two. At each of these latter differences use
\[
 \chi(y^M-y^a)\chi(y^M+y^a)=\chi(1+y^{2a}).
\]
This follows directly from \(y^{2M}=-1\) and
\(\chi(-1)=1\). Each constraint has its own new
plus symbol at a large difference. Together with the
final pair they give exactly \(s-1\) independent extra
checks when all symbols are nonzero.

For any other monomial chain with \(s-1\) gates,
all minus symbols at the observed differences and
the doubled small differences are independent as
distinct nodes in \([1,M]\). Thus only differences
above \(D\) can add prime-only relations. Only the
last gate can create one, and its new exponent is
within \(D\) of at least one operand (subtract the
first operand for either a product or a quotient).
Of the at most \(s\) earlier exponents including zero,
at most \(s-1\) therefore give a high difference.
The pure square chain attains that upper bound. More
general linear forms can use other relations.

### Measurements

The [rank and schedule replay](prime_norm_window_wheel_binomialsign.py)
verified 597,720 direct signs, 200,644 inversions,
1,012 doublings and 518 degree prefixes. For every
\(s=3,\ldots,10\) the sampled odd columns had full
rank \(A/2\). The rank at the boundary was
4, 7, 13, 25, 49, 97, 193 and 385 respectively,
one below the prediction from ordinary identities
alone. The largest trial-proven prime was 77,541,377.
Individual sign agreement uses an explicit inverse
check with Jacobi symbols and independent Euler signs.

The reciprocal comparison started at 1,672 raw labels,
1,663 after the algebraic skips and 407 after division
through 1,024. The 97 primes were verified independently.
All rules retained them. A proper gcd suffices to reject
a composite. A zero equal to the whole modulus skips
that relation. All nonzero mismatches have a proved
prime-only obstruction. The column of squares saved
includes the continuation when the comparison passes.
Each path pays the same prefix, with 33,651 full primary
squares and 6,857 base-six squares for all positive replays.
The two extra-product rules retain \(y^D\) for the
continuation and use one extra multiply on every input.

| Rule | Composites rejected | Symbols | Saved at 1 square/product | Saved at 1.5 |
|---|---:|---:|---:|---:|
| Final pair | 154 | 814 | 154 | 154 |
| Three signs | 151 | 1,221 | −105 | −308.5 |
| Sharp degree | 159 | 2,035 | −89 | −292.5 |
| All differences | 308 | 23,606 | 308 | 308 |
| Ordered independent checks | 308 | 3,571 | 308 | 308 |

The [second implementation](prime_norm_window_wheel_binomialaudit.py)
used FLINT primality, individual trial remainders,
separate modular powers and FLINT Jacobi symbols instead
of binary elimination. It checked the exact rank at
\(s=3,\ldots,12\) and agreed on all 407 decisions.
It rejected 306 by sign and two by gcd. The two missed
composites had \((r,u)=(40,81),(62,189)\). The observed
99.35% composite rejection lifts the prime fraction from
97/407 to 97/99 among those reaching the final square,
a 4.11× enrichment at that step alone. At zero symbol
cost this saves .76034% of the small full workload or
1.00766×. The final pair alone saves .38017%, or 1.00382×.

The schedules need below 1,265.66, 87.29 and 577.01 µs
per symbol for the final pair, all differences and
ordered checks respectively, at .0066899224 s per square
and these observed counts. The two extra-product rules
already lose at zero symbol price.

| FLINT bits | Setup for seven, µs | Minimum, µs | Median, µs | Maximum, µs |
|---:|---:|---:|---:|---:|
| 8,192 | 44 | 38 | 40 | 62 |
| 32,768 | 111 | 257 | 278 | 364 |
| 131,072 | 367 | 2,100 | 2,124 | 2,182 |
| 524,288 | 1,370 | 15,755 | 15,816 | 15,972 |

These are local timings on random inputs. At production
size the upper bound is one saved square per primary
even granting free storage, symbols and all rejections.
That is at most .0000003011% of the 332,192,807 squares,
or .14916 T4-day at 1,926,362 ideal primary trials.
Staggered screening and a full independent replay still
apply. The [direct .50 projection](prime_norm_window_queueprice.md)
near 138,000 years receives no speed credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_binomialsign.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_binomialaudit.py
~~~

Two runs used 1.48 CPU and 1.56 wall seconds on a
low-priority M4 thread, peak 33,570,816 bytes. No
production powers, GPU, training or cloud.
