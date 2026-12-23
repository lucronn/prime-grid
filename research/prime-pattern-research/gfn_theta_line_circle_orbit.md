# From joint ideal orbits to one primitive circle coefficient

## Protocol before the controls · December 21, 2026

On the [26-bit panels](gfn_theta_line_circle_joint.md)
test whether the Cartesian product of eight primitive
norm counts can be replaced by ideals in their common
multiquadratic field. Require pairwise coprimality with
all distinct Galois conjugates. Compare the number of
orbits with both the product at a common rank and the
number of distinct occupied slots. Include split prime
powers, mixed signatures and a stabilizer that persists
if primitivity is dropped.

For a binary prime **value**, test a different coefficient.
Correct the ordinary ideal Euler factors by a series on
squares, then try to remove all but the primitive
Gaussian series. Require exact agreement through eight
bits on every exponent profile whose exponents have
greatest common divisor one. Try the three-product
circuit below, then extend to 23 and 24 bits using a
Dirichlet logarithm. Determine sharp degree for integer
polynomials in the one primitive input, separately with
a small debit for two squared divisors. Use a separate
test for bypassing the gcd via ordinary circle points.
Compare with the [unweighted logarithm](prime_norm_window_wheel_factorial.md)
and the [ordered factor parity](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md#a-single-ordered-divisor-sum-modulo-sixteen).

Check literal primitive and ordinary circles against
small full Dirichlet products through 4,096, reserving
the upper half. Separately compare the common rank
in all eight fields using direct binary quadratic
forms. Use profiles through length 24 containing
powers unavailable in the short circle series.
Compare with direct local factors and ordered counts.
Require a discrepancy on uncorrected square inputs,
a mixed-rank calculation or an over-short polynomial.
Check whole-panel debits and all proof, replay and
extraction costs. No target arithmetic, GPU, cloud,
training or fitted rates. Aim for less than one
low-priority M4 CPU second.

### Additions after the first controls

The first implementation compared the compact circuit
at squares too. At 625 its answer differs from the
canonical logarithm, so record that counterexample
and require the claimed equality only on nonsquares.
Also test the [25-bit progression](gfn_theta_line_circle_cofactor.md)
with the 112-million shift. Add the 25-bit circuit,
check a fully homogeneous implementation and charge
the two [affine replies](gfn_theta_line_circle_sketch.md)
with all approximation and over-cap risks.

## What a primitive ideal counts

Let K be the compositum of the eight quadratic fields
of discriminants \(-4,-8,-7,-11,-19,-43,-67,-163\).
The six odd prime discriminants supply six independent
signs, by the distinct ramification primes. The two
binary signs are independent on the units modulo eight.
Thus \(G=\operatorname{Gal}(K/\mathbb Q)\) is elementary
abelian of order \(d=256\). Use the unramified indices,
in particular every divisor of a physical N. By the
[common split criterion](gfn_theta_line_circle_joint.md#one-support-containing-every-prime)
every prime N on either stated panel splits completely.
All physical inputs exclude proper powers. Being two
modulo three excludes even powers, and the base of any
odd power \(N=a^e,\ e\ge3\) must be one modulo
\(2^{112000000}\) by the odd geometric quotient, yet
\(a<N^{1/3}+1<2^{112000000}\).

For an integral ideal I of norm \(n>1\), impose
\((I,\sigma I)=1\) for every nonidentity \(\sigma\in G\).
Above any prime in n a prime ideal occurring in I must
have trivial stabilizer. An unramified nonsplit prime
has Frobenius of order two, so none can occur. Above a
split prime the action is regular, and using two different
prime ideals would violate the coprimality condition
by translating one to the other. Conversely choose one
prime ideal above each prime divisor p and use its full
exponent in n. Such choices meet every condition.
The action on them is free. The number of orbits is
\[
        [\text{every }p\mid n\text{ splits in K}]
                 \,d^{\omega(n)-1}.
\]
Restrictions to the eight quadratic subfields record
the eight signs of each local choice. Dividing out by
G changes these signs simultaneously at every p.
This identifies the orbits exactly with the Cartesian
product of the eight normalized primitive lists at n.
The compositum does not compress the number of witnesses.
For two distinct completely split primes the product
has 256 orbits and one occupied slot. No class-number-one
assumption on K was used.

## An ordinary coefficient corrected on squares

Here multiplication of series is **Dirichlet convolution**,
the unit is \(\delta_1\), and a local variable t stands
for the successive powers of p. The ordinary ideal series
A on unramified integers is the product of the 256
quadratic characters including the principal one.
At a split prime its local factor is \((1-t)^{-256}\).
At any other unramified prime half the characters are
negative, giving \((1-t^2)^{-128}\). These also count
ordinary ideals by the number of primes above p and
their residue degrees. In particular at \(p^2q\) for
distinct split primes \(A(p^2q)/256=\binom{257}{2}\)
is 128 modulo 256, a false byte.

Let Z indicate the squares on the chosen index set.
In the corrected series \(C=A/Z^{128}\) a nonsplit local
factor is one. At split primes it becomes
\[
     \left(\frac{1+t}{1-t}\right)^{128}
       =\exp\left(256\sum_{e\ {\rm odd}}\frac{t^e}{e}\right).
\]
Every nonconstant term is divisible by 256 because
\(8j-v_2(j!)\ge8\) at exponential order \(j\ge1\).
The linear coefficient is 256. Hence on every physical
slot \(C(N)/256\bmod256\) is exactly the prime indicator.
It also agrees with the primitive orbit count **modulo
256** there, since every composite has at least two
distinct prime divisors. Without the square correction,
a weaker six-bit comparison would hold except where
some \(p^8\mid N\). Indeed at \(p^e\) a nonzero ordinary
coefficient has valuation at least \(8-v_2(e)\) by
\(\binom{a+b-1}{b}=(a/b)\binom{a+b-1}{b-1}\), taking
\((a,b)=(256,e)\) or \((128,e/2)\). A nonsquare has an
odd exponent and each additional exponent below eight
contributes at least six more binary places. Using
\(\sum_{m>Y}m^{-8}\le1/(7Y^7)\) and the [large square
tail](gfn_theta_line_square_tail.md#summing-the-root-multiplicity-over-its-actual-support)
gives an eighth-power debit below \(2^{-160}\) on the
5,420,000-slot 26-bit panel. The corrected comparison
needs no debit.

## One primitive series suffices for the prime value

Take **only** the Gaussian field. On odd integers let
\(x(n)\) count positive primitive pairs with odd first,
even second coordinate and sum of squares n, and put
\(x(1)=0\). The local series for \(B=\delta_1+2x\) is
\((1+t)/(1-t)\) at split primes and one at inert primes.
Thus the exact Dirichlet logarithm
\[
 L(x)=\tfrac12\log B
     =\sum_{j\ge1}\frac{(-2)^{j-1}}{j}x^j
\]
has value \(1/e\) on an odd power \(p^e\) of a split
prime and zero elsewhere. At the target it equals the
prime indicator to any precision. This identity collapses
the orbit **prime value**, losing the joint support
information at composites. Its terms have integral
2-adic coefficients. Cancel powers of two from the
denominator exactly and invert the remaining odd part
modulo \(2^r\). All products can then be done directly
with r-bit entries.

### Exact and sharp degree on nonsquares

On every nonsquare n, the value of \(x^j(n)\) is
divisible by \(2^{v_2(j)}\). Rotate each ordered
j-tuple of nonunit factors decorated by their primitive
representations. A shorter orbit repeats a block an
odd number of times, since an even repetition would
square the product. Therefore the j-th term in L is
divisible by \(2^{j-1}\). Through r bits the first r
terms suffice. The following coefficient congruences
are necessary and sufficient for integer polynomials
\(\sum_{j\ge1} c_j x^j\) to give the prime value modulo \(2^r\)
on all completely split non-proper-power profiles.
The constant term only affects the unit index. For
every positive j the condition is
\[
                j c_j=(-2)^{j-1}\pmod {2^r}.
\]
Sufficiency follows from the rotation argument. For
necessity first test a split prime, then for \(j\ge2\)
test \(p q^{j-1}\) at distinct completely split primes.
No term above j contributes, and \(x^j(pq^{j-1})=j\)
since all j factors must be prime. Lower coefficients
are already constrained, proving the assertion by
induction. In particular degree r is necessary on this
abstract profile class. No lower bound for arbitrary
arithmetic operations or a smaller physical subset
follows.

At eight bits the following polynomial uses three
nonscalar products:
\[
 \begin{aligned}
     U&=x^2,\qquad V=U(U+2x),\\
     P&=(V+7x)(-16V+16U+32x)+30V+31U+x.
 \end{aligned}
\]
Its positive-degree coefficients are
\(1,255,172,-130,-48,-48,-64,-16\). They satisfy the
congruences. Three products are minimal by degree
doubling. Equality at squares was never needed. The
canonical coefficients and this circuit differ at
\(625=5^4\) on the short tests.

### A shorter binary polynomial on the screened population

Put \(h(n)=\sum_{p^e\Vert n}v_2(e!)\).
If \(h\le1\), n is squarefree or there is just one
exceptional exponent, either two or three. In fact
\[
 v_2(x^j(n))\ge v_2(j!)-h(n).
\]
Permute j nonunit factors. An orbit of the undecorated
tuple has size \(j!/\prod_m b_m!\), where \(b_m\)
counts copies of factor m. The common weight on an
orbit is integral. Assign each m to one prime dividing
it. For a fixed prime p the sum of the assigned \(b_m\)
is at most its exponent e, so \(\prod_m b_m!\) divides
the product of the exponent factorials.

For \(h\le1\) the j-th term of L has valuation at least
\(j-1+v_2((j-1)!)-1\). Keep the terms up to the last
j for which this bound is less than r. For \(j\ge3\)
the bound is attained on a product of one squared prime
and \(j-2\) other distinct primes, all split. Its
j-th power coefficient is \(j!/2\), with no higher
terms. Induction as before works with prime and
two-distinct-prime controls at orders one and two,
then \(j!/2\) at every subsequent order. This proves
minimal degree in the restricted class as well.

| Output bits r | Exact degree on nonsquares | Degree on \(h\le1\) | Nonscalar products for the shorter polynomial |
| ---: | ---: | ---: | ---: |
| 8 | 8 | 6 | 3 |
| 23 | 23 | 14 | 6 |
| 24 | 24 | 14 | 6 |
| 25 | 25 | 15 | 6 |

Degree six uses \(x^2,x^3\) and a product of \(x^3\)
with a cubic. At the larger widths form \(x^2,x^3,x^4\)
then use three Horner steps of radix \(x^4\), one for
each remaining block of four coefficients. The product
counts here are constructions. Minimality above concerns
degree and the exact three-product byte case.

## Debits on the two panels

On the [four long 26-bit starts](gfn_theta_line_circle_output.md#which-rows-pass)
and the [long 25-bit progression](gfn_theta_line_circle_cofactor.md),
let \(Y=2^b,\ b=26,25\) respectively. The latter has
over \(2^{171700000}\) choices of w, with the same
112-million binary shift and \(2^{23}\) slots. On
\(h(N)>1\) some \((pq)^2\mid N\), with \(p,q>Y\)
primes, possibly equal. At \(pq\le2^{192}\), a given
product charges at most \(1/(pq)^2+1/W\) for uniform w
by the single residue class. The [prime-square bound](gfn_theta_line_square_tail.md#two-different-guarantees-on-the-same-line)
gives
\[
   \sum_{p>Y}p^{-2}\le
       \frac{2\cdot1.25506}{Yb\cdot.69314}
       -\frac{\pi(Y)}{Y^2}
\]
using 3,957,809 or [2,063,689 primes](quadratic_line_interchange.md).
Square this bound for the two prime factors. For the
26-bit rows include \(2^{-190}\) for all rounding errors
and larger square factors by the same tail estimate.
At 25 bits the endpoint errors even for every possible
integer product through \(2^{166096418}\) cost less
than \(2^{-192}\) per slot, so one can take the entire
prime sum directly. The resulting risks for any slot
in the panel exceeding the h cutoff are at most
\(7.762\cdot10^{-12}\) and \(5.177\cdot10^{-11}\).

### Replacing primitive counts by ordinary circles

Let y count all positive odd-first, even-second points
on odd norms and let Z indicate all odd squares. Then
\(y=Zx\) by extracting the common gcd. For a degree-D
polynomial the homogeneous expression
\[
             \sum_{j=1}^D c_j y^j Z^{D-j}=Z^D P(x)
\]
can use the same block products. In a block with
\(j=4b+i,\ 0\le i<4\), prepare \(y^i Z^{D-j}\)
by repeatedly applying the square sum. This adds
\(4D-6\) such applications if all powers from each
\(y^i\) are built in order. These linear operations
require their own work. Multiplication by \(y^4\)
at each Horner step supplies the remaining powers.

For \(f^2\mid N\) each remaining index \(N/f^2\)
is a nonsquare and its h cannot exceed the original h.
The logarithm may take an odd prime-power value there,
but this requires \(N=p g^2\). For \(f=1\) the full
physical input has no proper powers. Thus outside this
one additional event the homogeneous value is the
desired prime byte or word. The [ordinary false-mark
argument](gfn_theta_line_square_tail.md#two-different-guarantees-on-the-same-line)
bounds **all** such \(p g^2\) with \(g>1\) collectively,
even if the ordinary bit happens to be correct. On the
25-bit row use the identical Brun–Titchmarsh inequality
through \(g=2^{192}\) with start exponent 171,700,000
and the smaller-wheel survival fraction \(>.031\).
Beyond that cutoff the sum of \(1/g^2+1/W\) is below
\(2^{-191}\). This gives additional risks at most
\(3.395\cdot10^{-8}\) and \(6.77623\cdot10^{-8}\).
Combined with the h debit use \(3.396\cdot10^{-8}\)
and \(6.782\cdot10^{-8}\) **once per panel**, valid for
all adaptive replies. Neither debit justifies a
deterministic composite exclusion.

## Two addresses and costs

Use the [two-affine-reply consumer](gfn_theta_line_circle_sketch.md)
with 24 then 23 bits on 5,420,000 ranks and 25 then 23
bits on \(2^{23}\) ranks. Linear weights at the final
coefficient, including the adaptive interval, can use
the shorter polynomial. Retain the fresh columns,
independent terminal choices, lower mean \(t=np_b\),
total mean at most 1.2, no prior exclusions, sampling
and execution assumptions of the [original progression](gfn_theta_line_linear.md#conditional-prime-model-and-the-number-of-replies).
For one through three marks, a conservative lower
score is
\[
     1-\exp(-t)-t^4/24-.0040042001-
       1.2^2/(Y-1)-2^{-128}-\text{combined debit}.
\]
In the independent comparison absence costs at most
the exponential term and four or more marks cost at
most the fourth factorial moment divided by 24. The
bound increases up to 1.2 since \(e^{-1.2}>1.2^3/6\).
Using the two respective total debits above, the
floors are .511285608537 / .508252345552 and
.604070610347 / .602970697149 at nominal / .99 density.
These use a weaker probability estimate than any
further splitting refinement of the consumer.

One proof and one independent replay at the
[generic tariff](gfn_theta_line_rays.md#odds-costs-and-controls)
each consume 7,390,834.534344016 modeled seconds. After
75 days for generation, incidents, retries and handoff,
the upper budget for both replies, setup excess, tag
operations and all data movement is 10,295,930.931
seconds. The coefficient algebra does not supply a
cheap extraction procedure. In particular the linear
term needs a weighted circle coefficient and higher
powers need multiplicative products at actual divisors.
The [short logarithm in the series of ones](prime_norm_window_wheel_factorial.md)
has a different input, admissible profile, output ring
and denominator cost. Its product count cannot by
itself price the new series. No end-to-end savings
credited, 0% and 1.0000× against the [matched campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations).
The next test is whether an affine section of the
degree-14 and degree-15 circle polynomials can be
evaluated without building the dense input series.

## Controls and reproduction

The [checker](gfn_theta_line_circle_orbit.py) tested
400 local exponents at degrees two through 256 for
both splitting types. All color subsets of binary
groups of orders two, four and eight passed the
singleton criterion. The set \(\{0,1\}\) is fixed by
the nonidentity translation one. The six direct
eight-field products were 1, 1, 256, 0, 0, 0 at
\(p,p^2,pq,9p,25q,169p\) with \(p=2753,\ q=6689\).
Multiplying separate totals changed the sum.

Literal circle lists and direct convolutions agreed
on all 1,001 odd nonsquares through 2,048 and 1,015
from 2,049 through 4,096. Homogenizing changed 45 and
46 byte coefficients, including 45 itself, whose
homogeneous value is eight. The physical event debit
is essential. The odd-power alias at 125 equals the
inverse of three. The 25-bit homogeneous block circuit
agreed with 15 square sums applied after the primitive
polynomial. Independent binomial inversion of local
products gave 484 ordered profile checks up through
32 prime factors counted with multiplicity. All eight
preceding-degree controls had nonzero residuals. These
are deterministic algebraic tests, with no fitted model
or transfer of small prime rates.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_orbit.py
~~~

Final M4 run .13 CPU / .14 elapsed seconds. All runs
including the square failure and the 25-bit extension
used .43 CPU / .50 elapsed seconds, peak 22,986,752
bytes. No target-size arithmetic, accelerator or cloud.
An independent recurrence inserted a new prime of
exponent e into m active factors, using a existing
and l new factors with multiplier
\(\binom{m+l}m\binom ma\binom{e-1}{a+l-1}2^a\).
The choices place the factors and distribute e positive
units, with a doubling for each old factor augmented.
Among the 1,211 partitions of weights 1 through 17,
all 1,121 profiles with exponent gcd one passed the
byte and full 25-bit circuits. All 46 eligible short
profiles passed degree 15 and degree 14 failed at
\((3,1^{12})\). This small separate calculation was
unmetered. The [sharper splitting comparison](gfn_theta_line_circle_sketch.md#conditional-probability-and-the-one-query-obstruction)
with the stated combined debits gives .99 floors
above .513945073940 and .639420667797 respectively.
