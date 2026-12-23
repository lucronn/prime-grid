# Signs before powering by the odd part of a generalized Fermat base

## Protocol · December 21, 2026

Use \(N=1+B^L=1+FD,\ A=2L=2^{24},\
 B=2^s d,\ F=2^{sL},\ D=d^L\) on both current lists.
A prime input has \(x=-3^{F/2}\) with \(x^D=1\).
Getting x takes \(sL-1\) plain squares. A cheap
necessary test there might avoid most of the length
of an initial job. Grant all rotations by the actual
B on a target prime. Study quadratic signs of
\(1-B^b x^j\), including signs of differences of
available monomials. Compare with the earlier
[odd midpoint](prime_norm_window_wheel_oddsign.md),
which had no such large set of rotations.

* Give a comparison prime every prescribed abelian
  observation at the marked ideal, including the full
  [joint symbol data](gfn_joint_height.md). Derive a
  uniform obstruction with the formal mark and the
  selected odd component at that prime. Separate the
  actual integer equality, nonzero signs, exact zeros
  and ordinary polynomial identities. Seek a lower
  bound of \(\log_2 D-70\) multiplications even with
  free signs, rotations and inversions. Test the
  constants with directed interval arithmetic.
* Independently supplied pilots at A = 8,16 found
  reduced ranks 33,48,48,48 and 66,95,96,96 for
  \(D=25,125,625,3125\) and eight frequencies.
  Verify all via direct sign masks and test the
  proposed 41-term dependence. For a fresh check
  use \(D=7^k,\ k=2,3,4\) and A = 8,16. Test all
  horizons from one to 12. At \(J=\lceil D/(A+1)\rceil\)
  verify the explicit product of rotations, including
  the possibility that doubling alone explains it.
  Require the sufficient isolation condition never
  to predict independence at a rank loss.
* At A = 8, B = 10 a pilot found all 32 words on
  five signs at 384 comparison primes. Independently
  reconstruct the first 128 in that progression,
  then use the actual prime B = 20 as a fresh panel.
  Fix the four rational symbols through seven in
  base B, the progression \(p=N\bmod 210(N-1)\),
  a primitive x and signs at \((b,j)=(0,1),(1,1),
  (2,1),(1,2),(3,2)\). Collect the first 384 matches
  at B = 20, stopping at 400,000 progression positions.
  Prove every retained prime with FLINT. Test the
  doubling identity and the true base separately.
  No fitting or target labels. A missing word limits
  the finite test and requires a check of the scope
  of the asymptotic claim.
* Price depth separately from any change of arithmetic
  tariff. Keep every discarded input and proof overhead
  charged. No GPU, cloud or target power.

### Refinement after the first scan

The first scan reached both quotas and saw every
five-bit word. Two improvements came from the review.
The parity factor in the real signs cancels after
cubing, allowing arbitrary unit indices. Also varying
the dyadic embedding along with the jump index gives
a two-variable count for the actual number of queried
signs. Test the unrestricted lattice fiber formula
directly for A = 4,8,16, every reduced top pair with
m through eight and every lower or equal reduced pair.
Check that the zero fiber at primitive placements
forces the same term. Count the effect of wrongly
charging one preimage per residue.

On the same selected primes now compute the five
symbols of the literal integers
\(1-B^b(-3^{F/2})^j\) as an additional control.
Tabulate agreement with the original input and
the number of different rescaled sign words still
seen on that subset. This is a diagnostic of the
change of evaluation, using already explored primes.
Keep all zeros.

## Scope of the result

Write \(M=N-1=FD,\ K_0=\mathbb Q(\zeta_A)\),
\(R=\zeta_A^{-1}\), \(I=(1-B\zeta_A)\) and
\(H=\mathbb Q(\mu_M)\). In the marked quotient R
is the actual B. Let E be **any finite abelian extension
of \(K_0\)** containing H and \(3^{1/A}\), unramified
at every prime ideal in I. Grant the arithmetic Artin
action of I in E, with multiplicity. For instance take
the compositum of H, the abelian radical field of the
[joint-height test](gfn_joint_height.md) and the
cyclotomic field for \(M\operatorname{rad}(B)\).
The granted data can include any finite set of
additional rational or algebraic numerators prime
to I, with all A-th symbols. No GRH is needed here.

For a comparison prime p require the given action
at a degree-one marked prime, in particular
\(p=1\bmod M\). Define
\[
 x_p=-3^{(p-1)/(2D)}\bmod p,\qquad
 R_p=\left(3^{(p-1)/A}\right)^{-e^{-1}\bmod A}
 \pmod p ,
\]
where \(S(3;B)=\zeta_A^e\) and the
[rational formula](gfn_rational_axis.md) gives odd e.
At a prime input these are exactly x and B. On the
comparison primes we may require \(x_p\) primitive
of order D. Consider the nonzero quadratic signs of
\[
 f_{j,b}(x_p)=1-R_p^b x_p^j,\qquad
 j>0,\quad b\bmod A .
\]
Reversing a negative j costs only a monomial sign.
At \(j=0\) the value is in the rotation field, so
its sign when defined can be granted in E.

**Conclusion.** For any finite set of queries with
\[
                     12096\sum_{(j,b)} j < D
\]
every nonzero sign pattern respecting ordinary doubling
occurs at infinitely many of these primes. Count each
queried phase at a given j separately in the sum.
Specifically, split a pair with both coordinates even
by the polynomial identity
\[
 f_{j,b}=f_{j/2,b/2}\, f_{j/2,(b+A)/2}.
\]
Cancel repeated terms in each sign product modulo two.
Every assignment on the distinct surviving pairs with
j odd or b odd can be prescribed simultaneously.
The conclusion also holds on an adaptive path fixed
by replies and the granted data, by freezing its queries.

This is a restriction on tests deduced from these
formal prime conditions. It has no height or frequency
claim. With \(p=1+cM\), the exponent for \(x_p\) is
\(cF/2\), and \(R_p\) need not equal the literal B.
The assertion leaves open relations using \(c=1\)
and other properties of the actual input. Even a
literal sign granted in E is a different observation
from its evaluation at \(R_p,x_p\). A zero at an
actual prime can occur if the odd order is smaller.
The argument is solely about nonzero signs.

## Why the signs can be prescribed

Let \(\eta=\zeta_D\) and use the same polynomials at
\(\eta\) over H. Each splitting preserves the total
frequency weight with multiplicity. The union of the
reduced terms therefore has weight at most the
original sum. Normalize a reduced term to the real
element
\[
 a_{j,b}=i R^{-b/2}\eta^{-j/2}(1-R^b\eta^j).
\]
Take \(R=\exp(2\pi i/A)\) by choosing the embedding,
its half in the order-\(2A\) group, and the odd half
via inversion of two modulo D. All normalizing factors
are squares in H since \(4A\mid F\) and D is odd.

Suppose a nonempty reduced product \(\alpha\) of
these elements is a square in E. Let \(\tau\) fix
the dyadic roots and cube \(\eta\), possible since
\(3\nmid D\). Extend it to E over \(K_0\). If
\(\beta^2=\alpha\), each automorphism over H acts
on \(\beta\) by a sign and commutes with \(\tau\).
Hence \(\tau(\beta)/\beta\) lies in H. In particular
\(\tau(\alpha)/\alpha\) is a real square of an element
of H, so its sign is constant under all embeddings.
Indeed complex conjugation fixes or negates a square
root and commutes with every embedding of H.

An embedding with odd dyadic exponent u and odd-part
exponent t coprime to D gives \(a_{j,b}\) the value
\[
 2 i^{u-1}(-1)^{jt}\sin\!\left(\pi(ub/A+jt/D)\right).
\]
Here t can be even. In the ratio the factors outside
the sine cancel because \(3jt-jt\) is even. To compute
the ratio sign use the original pairs and their
cubed-frequency pairs, cancelling repeated pairs.
They stay reduced. The largest new frequency is three
times the old maximum and survives. The new weight
is at most four times the original one.

### Isolating a single sign change

Take one largest remaining pair \((m,b)\). Put
\(m_o=\operatorname{oddpart}(m)\). Vary odd u modulo
A and \(\ell\bmod m\), and consider the top jump at
\[
 T=\frac{D(A\ell-bu)}{Am}.
\]
Keep only \(\gcd(A\ell-bu,m)=1\). There are
\((Am/2)\varphi(m_o)/m_o\) choices. At the odd part
this follows from invertibility of A. At even m, b
is odd by reduction, so the constraint at two holds
automatically.

For a pair \((k,c)\) with \(k\le m\) a jump within
G of T requires
\[
 |Ak\ell+(mc-kb)u-Amn|\le GAmk/D
\]
for an integer n. A zero requires \(m\mid k\), then
\(k=m\) and \(c=b\) by the unit u. Count nonzero
values including possible neighboring jumps of the
chosen term. The linear map to residues modulo Am
descends to the lattice quotient by \((m,0),(b,A)\),
since it gains \(Amk,Amc\) on these generators.
The representatives \(0\le\ell<m,\ 0\le u<A\)
give all Am classes. Its image consists of multiples
of \(g=\gcd(Ak,mc-kb,Am)\), each with g preimages.
Thus at most \(2GAmk/D\) choices can be spoiled by
this pair, also after imposing the parity and gcd
restrictions. For total new weight T' it suffices that
\[
              4G T'/D < \varphi(m_o)/m_o .
\]
This count uses a different phase for each term and
does not lose an additional factor A in the separation.

Take \(G=18\). Every open interval of length 18
contains 17 consecutive integers. The odd part d
has at most nine prime divisors, all at least five,
since the first ten have product above \(2^{39}\).
For the first nine possible primes the sum of
\(\lceil17/p\rceil\) is 16. Thus on each side
there is a t coprime to D, including across zero.
Keep the same chosen u at both samples. The two
embeddings exist by CRT. Exactly one sine switches
sign, contradicting constancy.

### An explicit totient bound

We only need \(m<2^{2^{29}}\), true under the claimed
weight bound since \(m\le3\sum j\) and
\(M<2^{333192839}\). Put \(y=2^{30}\),
\(s'=1+1/\log y\). For the odd primes through y,
compare the inverse totient product to the Euler
product at \(s'\). The log correction is at most
\((s'-1)\sum_{p\le y}\log p/(p-1)\) by integration.
For \(\theta(y)=\sum_{p\le y}\log p\), the central
binomial coefficients on successive dyadic intervals
give \(\theta(y)\le y\log4\). Using the first powers
in the factorization of \(y!\) gives
\(\sum_{p\le y}\log p/p\le\log y+\log4\).
The additional sum of \(\log p/[p(p-1)]\) is at most
\(\sum_{n\ge2}2n^{-3/2}\le4\).
There are fewer than \(2^{29}/30\) larger prime
divisors, each costing at most \(1/y\) in the log.
Consequently
\[
 \frac{m_o}{\varphi(m_o)}
 \le (1-2^{-s'})(1+\log y)
 \exp\!\left(1+\frac{\log4+4}{\log y}
               +\frac{2^{29}}{30y}\right)<42.
\]
The [interval check](gfn_odd_checkpoint.py) gives
40.304263 as a rounded upper bound. Since
\(4\cdot18\cdot4\cdot42=12096\), the required
sign variation holds for every nonempty reduced
product. This proves square-class independence in E.

### Selecting the base-three root as well

The Artin element of I in E fixes H since
\(\mathrm N I=N=1\bmod M\). It acts on \(3^{1/A}\)
by \(\zeta_A^e=R^{-e}\). It extends with arbitrary
signs on the independent square roots because the
multiquadratic extension over H has full degree
even after adjoining E.

The degree of \(3^{1/D}\) over E is D. For any
prime \(r\mid D\), the real root \(3^{1/r}\)
generates a degree-r extension over \(K_0\) by
Eisenstein at three. It is nonnormal, since normality
would force the degree \(r-1\) of \(\zeta_r\) over
\(K_0\) to divide r. Hence E cannot contain that
root. Since \(\mu_D\subset E\), a proper Kummer
degree would give such a root for some r. The odd
degree persists after the quadratic extensions.
Independently prescribe the ratio on \(3^{1/D}\)
to be \(\eta^2\).

The total extension is abelian over H, as a compositum
of abelian extensions there. Chebotarev supplies
infinitely many unramified degree-one primes of H
with these actions, avoiding all zero coordinates.
Prime ideals of higher residue degree have density
zero. At the resulting rational primes p,
\(R_p=R,\ x_p^2=\eta^2\) after reduction, and
\(x_p^D=-3^{(p-1)/2}=1\) since e is odd.
Thus \(x_p=\eta\), proving the claimed simultaneous
support on the selected odd-order root.

## Depth and cost consequences

Start with 1 and x. A gate multiplies or divides two
available monomials. Grant inversion, signs, differences
for queries, scalar signs and all A rotations for free.
The magnitude of the x-exponent at gate i is at most
\(2^i\), indexing x by zero. With direct and inverted
forms available, each earlier exponent v paired with
the new u can yield frequencies \(|u+v|,|u-v|\)
whose sum is \(2\max(|u|,|v|)\). Include pairing with
itself and with the constant. The sum of the distinct
positive frequencies through g gates is at most
\[
 \sum_{i=0}^g(2i+3)2^i=(4g+2)2^g+1 .
\]
At \(g\le333192839\),
\(12096A(4g+4)<2^{67.875}\). Thus even granting
**every rotation of every pair difference**, the
independence result holds throughout
\(g\le\log_2 D-68\). Adding the \(sL-1\) squares to
obtain x puts the first possible extra constraint
within 68 multiplication steps of \(\log_2(M/2)\).
This is a gate bound for this monomial and sign model.
It does not cover a general circuit introducing sums
as new multiplicands.

There is a genuine relation near this scale. Put
\(J=\lceil D/(A+1)\rceil,\ r=D-AJ\). At physical
width \(0<r\le J\), since \(D>A(A+1)\). Whenever
\(x^D=1\),
\[
 \prod_{b\bmod A}(1-R^b x^J)=1-x^{AJ}=1-x^{-r}.
\]
The last expression has the sign of \(1-x^r\) at a
prime because \(-x^{-r}\) is a square. The polynomials
\(1-X^{AJ}\) and \(1-X^r\) have different simple
root sets, so their sign relation is beyond ordinary
polynomial doubling. A direct implementation needs
both powers and a product over rotations or an
equivalent evaluation. The relation alone supplies
no saving.

If \(g\le\log_2 D-k\), a single queried frequency is
at most \(2^{g+1}\). The number of binomial terms
needed for any extra constraint must therefore be
at least \(\lceil 2^{k-1}/12096\rceil\).
Grant rejection on every job and charge only the
saved steps at the [peak plain price](gfn_phase_transfer.md)
of 6.1468673 ms. The last column is the available
time per term for a serial implementation.

| Steps k | Minimum terms | Microseconds per term |
| ---: | ---: | ---: |
| 16 | 3 | 32,783.29 |
| 20 | 44 | 2,794.03 |
| 24 | 694 | 212.57 |
| 32 | 177,537 | 1.108 |
| 40 | 45,449,390 | .005410 |
| 48 | 11,635,043,681 | .00002536 |

The [earlier host timings](gfn_trinomial.md) were
already over 40 ms per individual Jacobi symbol
at 1,048,576 bits. A method evaluating a whole product
with one symbol still has to obtain that product.
The term bound is not a count of distinct library calls.

For the 1,653,856 nominal shift-four slots, 68 plain
steps each total 8.00105 T4-days, before any charge
for querying signs or for jobs that pass. At the
same illustrative plain price on **all** gates, even
the lower width \(332192806-1-68\) requires about
107,013 T4-years for that many chains alone. The
actual schedule uses a mixed tariff, shortens the
primary exponent using W and pays terminal powers.
A different cost per gate needs a separate comparison.
No time discount follows for the [50% campaign](gfn_order_remainders.md).

## Finite checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_odd_checkpoint.py
~~~

The [replay](gfn_odd_checkpoint.py) covered 6,888
linear maps, 523,264 lattice representatives and
3,696 primitive placements. Exactly 3,192 maps had
fiber size above one. Independent arithmetic at A = 8
and 16 checked 6,560 maps, 25,664 bounds on nearby
jumps and 14,832 direct floor comparisons. All 324
panels satisfying the summed sufficient condition
had an isolated jump. A second check verified 1,656
bounds with all phases combined and 10,692 lifts.

For the rank test take the sign ratio under cubing
at every unit t modulo D and each odd dyadic exponent
u modulo A. Subtract the first sign row at each u
over the binary field. The columns use every reduced
pair through the indicated frequency. Full rank
excludes any nonempty product constant at each u.
The driver tested 168 panels and the exact totient
version of the sufficient inequality at every possible
top frequency with \(G=3\) for these prime powers.
All ten panels covered by that sufficient check had
full rank. The complete eight-frequency results are

| D | A = 8, out of 48 | A = 16, out of 96 |
| ---: | ---: | ---: |
| 25 | 33 | 66 |
| 125 | 48 | 95 |
| 625 | 48 | 96 |
| 3,125 | 48 | 96 |
| 49 | 41 | 90 |
| 343 | 48 | 96 |
| 2,401 | 48 | 96 |

At \(A=16,D=125\) the unique dependence through eight
has 41 terms. All phases at one, then odd phases at
two, four and eight give \(1-x^{128}\). Its partner
is \(1-x^3\), equal because \(128=3\bmod125\).
All 14 rotation products matched independent powers
over small prime fields, including negative r in two
of the small cases. The other rank deficiencies need
not correspond to actual square products.

The finite progression tests used \(A=8,D=625\)
and the true aggregate indices of 2,3,5,7 in base B.
For \(B=10\) the input is \(73\cdot137\) and the
indices are (2,3,0,3). For \(B=20\) it is the prime
160,001, with indices (0,7,0,2). In each progression
keep a primitive x and exact matching indices, with
the rotation determined by the index at three.

| B | Positions | Probable primes | Primitive x | Proved matches | Five-bit counts | Literal rotation |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 55,422 | 9,914 | 7,927 | 128 | 1–8 | 0 |
| 20 | 217,855 | 33,256 | 26,519 | 384 | 7–23 | 1 |

Every one of the 32 words occurred at both bases.
All rows passed the doubling and Euler checks. The
independent B = 10 scan continued through 180,426
positions to 384 matches, with counts 6–21. For
the additional literal control the five fixed
integer signs were \((+,-,+,-,+)\) and
\((-,+,+,-,-)\) respectively. Two and eleven of
the comparison primes matched those additional signs.
The corresponding rescaled words were all distinct
within each subset. No zero occurred. These are
deliberately selected comparison primes and give no
estimate of enrichment among actual candidates.

The two single-thread low-priority M4 parent runs
took 1.45 CPU / 1.81 wall seconds, peak RSS 55,885,824
bytes. Independent checks took 1.18 CPU seconds.
No GPU, cloud or target-sized prime verdict. Credit
0% savings and 1.0000× speedup. A separate route
would need to exploit the defining integer equality
or use information beyond these binomial signs.
