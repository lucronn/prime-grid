# Gaussian low bits at primes matching the signed power progression

## Protocol · December 20, 2026

The [endpoint sieve](prime_norm_window_wheel_quarticdyad.md)
leaves the inexpensive low-bit partition by \(r=\nu_2(y)\).
At a prime \(p=x^2+y^2\) with \(p=1\bmod8\), choose
\(x=1\bmod4\) and consider both signs of \(y\).
Can the [prime-modulus alternatives](prime_norm_window_wheel_quarticprogression.md)
force one of the classes \(r=2,\ r=3,\ r\ge4\) to be
absent? Two prime-researcher agents derived a shared
octic constraint. Test the stronger prediction that
the power progression **biases** those classes while
admitting all of them. Use the same GRH hypothesis for
the large-index tail only. State precisely the counting
measure, fixed exponents, eligible norms and signs.

* For dyadic Gaussian ray levels 4 through 9, verify
  generation, norm fibers and the exact subgroup fixing
  \(y\bmod16\). Verify the common octic action on all
  primes \(p=1\bmod8\) through 65,536 using direct
  positive squares and powers of \(g=-2\). Try the wrong
  sign at \(p=9\bmod16\), and require examples showing
  that \(y\bmod16\) cannot prescribe the next index bit.
  Check the commutator argument at small even and mixed
  radical degrees. Require arbitrary fixed \(y\bmod2^h\)
  compatible with the norm to have matching prime moduli
  without fixing the index.
* Derive the exact relative weights at \(k=\nu_2(p-1)\)
  and \(w=\nu_2(H)\) where \(H\) is the exponent step.
  Predict limiting proportions \(3/4,3/16,1/16\) as
  \(k-w\) grows. Verify by explicit cyclic translations
  through \(k=11\) including \(w\ge k\). Test all
  previously recorded small prime-modulus examples.
  Require conditional uniformity of every higher bit
  at each supported index. Separate the result for
  oriented prime ideals from rational primes.
* Test transfer to actual primes in the 633 signed
  quartic rows with \(t=(-1)^a s\). Use \(a=16,\ldots,27\)
  for the cost pilot and \(28,\ldots,51\) as a fixed
  second range, keeping larger exponents out of this
  test. These are new comparisons of a proposed statistic
  on public mathematical inputs. Earlier studies can
  have seen some of the same numbers. Check all rows
  with FLINT primality, using no preliminary factor
  filters. A prime's class is computed only after its
  label. Independently verify the pilot by Gaussian
  reduction from a square root of minus one. Stop at
  the pilot if the later run projects over ten M4 CPU
  seconds. No physical test, GPU or cloud.
* Rank the \(r=2\) half of the joint prefixes first.
  Primary metric is the fraction of prime representations
  recovered in that half. A random half has expectation
  0.5. Compare to the exact model with \(H=2\), and
  use 4,095 bootstrap draws of adjacent four-exponent
  blocks and 4,095 random blockwise exchanges of the
  two halves, seed 423. Require a lower 95% bootstrap
  endpoint above 0.5 and one-sided randomization score
  below .01 in the second range to support prioritizing
  that half. Also report the model residual and all three
  classes. No fitting or guaranteed exclusion from these
  comparisons. Check whether the partial count is itself
  usable on composites before pricing a shortcut.

* Derive the exact primitive false-positive condition on
  nonsquare quartics. Check it and a proposed second
  restricted parity for \(x^2+2y^2\) at \(a=8,9\).
  Require both restricted counts odd for the \(r=2\)
  signal. Compare to the same true prime class and
  classify all single-form leaks. Use direct positive
  coordinates, primitive pairs only and independent
  factor labels at these toy sizes. Verify a counterexample
  to extending the same rule to \(p=9\bmod16\).

### Randomization resolution before testing

Six four-exponent blocks have just 64 possible exchanges.
Their smallest exact one-sided score is 1/64, which
cannot reach .01. Keep the four-exponent bootstrap,
but use **all** \(2^{12}\) exchanges of adjacent
two-exponent blocks in the second range and all 64
corresponding exchanges in the pilot. Report both
block sizes and treat the exchangeability assumption
as a diagnostic. No change to the decision threshold.

### Follow-up after seeing the transfer failure

The second range recovered 183 of 395 primes. Test for
size bias when sampling the prime moduli. Weight a
matching root by \(2^{\nu_2(D_p)-1}\), proportional to
the number of compatible exponent positions with the
odd index part fixed. Predict that this exactly restores
the original half/quarter/quarter split in the limiting
ideal model for every fixed \(k\), with no corresponding
claim about the integer quartics. Check all cyclic
weights above. Compare unweighted and weighted samples
for all \(p=1\bmod32\) through 262,144 and all admitted
rows with \(|v|\le9\). Take \(m=1,c=1,H=2,e=6\)
(the even powers, with \(N\equiv1\bmod32\));
impose quadratically admissible roots and omit ramified
primes. Use an independent complete progression for
\(p<4096\). Report every class and the maximum weight.
Avoid using this finite comparison for inference about
a rare, large-index tail or changing the failed test.

## What the two populations show

The first half of the prefixes contained **183 of 395**
prime representations in the second integer range,
46.3291%. The prime-modulus calculation gives essentially
75% at these parameters. Reject transfer to the quartic
integers. A sampling effect accounts for **all** the
asymptotic excess in the auxiliary model when each
reachable root receives its dyadic multiplicity.

| Population | \(r=2\) | \(r=3\) | \(r\ge4\) | First share |
|---|---:|---:|---:|---:|
| Actual primes at \(16\le a\le27\) | 204 | 95 | 103 | .507463 |
| Actual primes at \(28\le a\le51\) | 183 | 117 | 95 | .463291 |
| Small prime moduli, admissible roots | 6,851 | 3,311 | 3,268 | .510127 |
| Same moduli, reachable roots | 2,804 | 692 | 208 | .757019 |
| Reachable, weighted by dyadic multiplicity | 5,608 | 2,768 | 2,952 | .495056 |

The two integer ranges have 7,596 and 15,192 labels
respectively. Pilot recovery had a four-exponent block
bootstrap interval [.480916,.559322] and two-exponent
block exchange score .40625. The second range gave
[.432558,.490291] and .900146. Its model residual was
−.286709. The full two-exponent counts are printed by
the [replay](prime_norm_window_wheel_quarticrayspin.py).
There are only six four-exponent blocks in the latter
sample. The bootstrap underrepresents between-sample
uncertainty if dependence extends further. There is no
evidence for the preregistered gain. The experiment
uses the primes as the population of outcomes. Reading
the class from the modular exponentiation here already
costs almost a full test at target size.

### The related prime-modulus question

Keep the hypotheses of the
[progression theorem](prime_norm_window_wheel_quarticprogression.md#conditional-result).
In its notation \(f(Y)=Y^4+sY^3+vY^2+1,\ g=-2\),
\(F(Z)=f(cZ^m),\ t=g^e,\ N=F(t)\). Use \(r\)
here only for the Gaussian valuation. Require
\(N\equiv1\bmod8\). Enlarge the rational modulus by
least common multiple with \(2^{h+1}\) and \(2^{k+1}\)
where \(h\ge4\) and \(k=\nu_2(N-1)\). Thus every
matching \(p\) has \(\nu_2(p-1)=k\).
All these data are fixed before letting the prime bound
tend to infinity. The signed quartics have
\(k=2a+\nu_2(v)\) at the tested and physical heights.

Write \(\beta\) for the distinguished root of \(F\),
\(L=\mathbb Q(\beta)\), \(\gamma=\beta/t\). Start
with degree-one prime ideals of \(L\) having the required
ray data, including the square sign of \(\gamma\), and
the remaining cubic type. Impose the further condition
\[
                    \beta\bmod\mathfrak p\in t\langle g^H\rangle
\]
for the exponent progression. A rational prime can
have several roots. Use one observation per ideal and
give the two Gaussian orientations weight \(1/2\) each.
All valuation events ignore this orientation. When
\(m=1\) and the other cubic is irreducible, there is
just one root and the same proportions apply directly
to rational primes. In general the projection preserves
positive density for possible classes, without that
multiplicity conclusion.

Every prescribed \(y\bmod2^h\) with \(4\mid y\)
occurs at positive density after this filter. For
each such residue there is a unique \(x=1\bmod4\)
modulo \(2^h\) with
\(x^2+y^2\equiv N\bmod2^{h+1}\), by the odd square
criterion and the four roots modulo \(2^{h+1}\).
With the subgroup index also prescribed, some low
classes can be impossible. Conditional on a supported
index and low class \(y\bmod16\), all its lifts are
equally likely. Two independent prime-researcher
reviews checked the field argument, the orientation
convention and the octic intersection below.

### Exactly two low bits interact with the index

Let \(G_h\) be the ray field of \(\mathbb Q(i)\)
modulo \(2^h\). The Gaussian integers have class
number one, so the group over \(\mathbb Q(i)\) is
the unit group modulo \(2^h\) divided by the four
global units. Its order is \(2^{2h-3}\). Each class has
a primary representative \(x+iy\) with \(y\) even
and \(x+y=1\bmod4\). The rational norm is defined
modulo \(2^{h+1}\), since changing either coordinate
by \(2^h\) does not change it at that precision.
Put \(z=1+2i\) and \(\delta=\bar z/z\).
The norm 5 generates the \(2^{h-1}\) residues equal
to one modulo four. The class of \(z\) has precisely
this order because \(z^2=-3+4i\) and each squaring
then increases the common two-adic order of the
difference from one by one. Similarly
\(\delta=1-4i/z\) has order \(2^{h-2}\).
Both \(z^2,\delta\) are one modulo four, so global
units do not shorten these computations. Thus they
give the two cyclic factors with generators \(z,\delta\),
and \(\delta\) generates the norm kernel. The latter
is also the commutator group over the rationals,
since complex conjugation \(\kappa\) at \(z\) gives
the commutator \(\delta\). The maximal abelian subfield
over the rationals is \(\mathbb Q(\zeta_{2^{h+1}})\)
by the norm map and degree.

Put \(\rho=2^{1/8}\exp(\pi i/8)\).
The field \(E=\mathbb Q(i,\rho)\) contains
\(\zeta_8\) since \(\rho^4=\sqrt{-2}\).
Over \(\mathbb Q(\zeta_8)\) the degree is four:
\(\sqrt{-2}\) cannot be square in an abelian field
containing \(\zeta_8\), since that would put the
non-Galois pure fourth root of 2 in it. The field
contains all conjugates. Over \(\mathbb Q(i)\) the
actions \(\rho\mapsto\zeta_8^j\rho\) act on
\(\zeta_8\) by the multiplier \(1+4j\bmod8\).
The composition on exponents is \(j+l+4jl\bmod8\),
a cyclic group of order eight. Thus \(E\) is abelian
over \(\mathbb Q(i)\), ramified only at two, and lies
in a dyadic Gaussian ray field by class field theory.
The action \(\sigma\) of \(z\) has odd exponent
because its norm is 5, and generates this group.
Since \(\kappa\rho=\zeta_8^{-1}\rho\), conjugation
inverts \(\sigma\). Thus \(\delta\) acts as
\(\sigma^{-2}\). The action already factors through
\(G_4\), by the two generator orders at that level.

For \(p=1\bmod8\) the ray class is \(z^{2u}\delta^v\)
for some integers \(u,v\) (local indices in this formula).
The imaginary coordinate divided by four is additive
modulo four on primary classes equal to one modulo four,
and equals \(u-v\bmod4\) here. The octic action is
\(\sigma^{2(u-v)}\). With
\(I_p=[\mathbb F_p^\times:\langle g\rangle]\) and
\(i_p=\nu_2(I_p)\), splitting in the fourth and eighth
root fields consequently gives
\[
\begin{array}{c|ccc}
 y\bmod16&4,12&8&0\\ \hline
 i_p&1&2&\ge3\\
 r&2&3&\ge4
\end{array}
\]
as \(p\) already splits in \(\mathbb Q(\zeta_8)\).
For example \(257\) and \(1217\) are both one modulo
32 with \(y=0\bmod16\), yet only the former admits a
sixteenth root of \(-2\). Replacing \(-2\) by \(2\)
in the octic test gave 401 mismatches in the small scan.

### Why higher bits stay free

Let \(T\) be the ray and quartic splitting compositum
over \(L\) in the progression proof. First impose only
finite index tests. Use a large cyclotomic field \(C\)
containing the required roots of unity, the real
discriminant square root and \(\zeta_{2^{h+1}}\).
Take \(R=C(\rho_n)\), with \(\rho_n^n=-2\), choosing
\(2^k\mid n\) and including all finite splitting tests.
Write \(\rho_n=2^{1/n}\exp(\pi i/n)\).
Its translations over \(C\) are exactly the even
exponents modulo \(n\). In fact \(\rho_n^{n/2}=\sqrt{-2}\)
is not a square in \(C\) by the fourth-root argument;
an odd prime root would also put an odd prime root
of \(-2\) in \(C\), impossible by Eisenstein and
nonnormality. Binomial irreducibility applies since
\(i\in C\).

Adjoin \(G_h\) to \(R\). Their compositum is still
metabelian over the rationals, as a subgroup of a product
of metabelian groups. Hence the
[irreducibility and translation proof](prime_norm_window_wheel_quarticprogression.md#the-exact-fraction-given-the-index)
applies over \(RG_h\) to \(\theta^d=\gamma\).
In particular \(L\) is disjoint from \(RG_h\), and
every automorphism of that field lifts fixing \(L,\theta\).
In the group of \(U=LRG_h(\theta)\) over \(L\),
commutators act by translations on the radicals and
by powers of \(\delta\) on the Gaussian field.
The lift of complex conjugation fixing \(\theta\)
inverts these actions. On \(T\) a compatible lift fixes
the real discriminant square root, thus has even cubic
action and centralizes the derived subgroup of order
dividing three. As in the progression proof,
\(U\cap T\) is abelian over \(L\). This also holds
without \(\theta\). In particular the only intersection
requirements for \(LG_h\) alone come from the abelian
norm field already included in the ray.

Two commutators give the needed independence even
in the presence of the common octic field.

1. Choose a cyclotomic multiplier \(u=5\bmod 2^{\nu_2(n)}\)
   and \(u=2\bmod n_{\rm odd}\), lifted to \(C\).
   A lift to \(R\) sends \(\rho_n\) to
   \(\zeta_n^m\rho_n\) for odd \(m\), because it negates
   \(\sqrt{-2}\). Its commutator with conjugation gives
   a translation by \(u-1-2m=2\bmod4\), using conjugation
   first in the commutator. Raising to \(n_{\rm odd}\)
   kills the odd component and generates all even
   two-primary translations. This preserves the cyclotomic
   coordinates, the odd radical tests and the common
   abelian field with \(T\). It can change the low
   Gaussian bits at the same time.
2. In the compositum take the commutator of conjugation
   and a lift of \(z\) on \(G_h\). Its restrictions are
   an even translation \(j\) and \(\delta\).
   The fourth power gives \((4j,\delta^4)\).
   Separately, lift translation 2 on \(R\) and the
   multiplier \(u\) above. Both fix \(i\), so their
   commutator is trivial on \(G_h\) and translates by
   \(2(u-1)\) up to sign. Its gcd with \(n\) is eight.
   It cancels \(4j\), proving that \((0,\delta^4)\)
   belongs to the derived group. This works even if
   5 divides the odd part of \(n\).

The second element fixes \(R,\theta\) and the intersection
with \(T\). Its powers act freely and transitively on
the \(2^{h-4}\) lifts of each allowed \(y\bmod16\)
at a fixed norm. Chebotarev counts group elements
uniformly for conjugacy-invariant events. For an oriented
residue, average its indicator and that of its conjugate,
equivalently use the two choices above each prime ideal
in \(L(i)\). This gives the uniform lift assertion,
including self-conjugate residues. Conditions merely
asking for one of the signs must count its orbit once.

### Density and the effect of counting visits

With \(k\) fixed, the first commutator gives every
even translation on \(\rho_{2^k}\) equally often
before the signed-power condition, at any fixed set
of odd index tests. The valuation of this translation,
capped at \(k\), is \(i_p\), by the splitting tests
for \(2^j\mid I_p\). Thus
\[
 \Pr(i_p=l)=
 \begin{cases}2^{-l}&1\le l<k,\\2^{1-k}&l=k.\end{cases}
\]
Put \(D_p=[\mathbb F_p^\times:\langle g^H\rangle]\)
and \(w=\nu_2(H)\). At any supported exact index
\(d=D_p\) the fraction surviving the exponent condition
is \(\gcd(2,d)/d=2/d\). Indeed the independent
translations on \(\theta\) have only the even constraint
from \(\sqrt\gamma\) in the common abelian quotient,
as in the preceding proof. Only the zero translation
works. This reasoning allows the Gaussian ray in the
finite tests. The tail argument of the
[progression theorem](prime_norm_window_wheel_quarticprogression.md#passing-to-the-true-subgroup)
uses GRH for the Dedekind zeta functions of
\(\mathbb Q(\zeta_j,(-2)^{1/j})\) to pass to exact
indices. It applies without change to bounded extra
indicators. A positive-density starting cell has
positive mass at some finite odd index.

Condition on any supported odd part of \(D_p\).
The extra relative weights for the \(l\) classes are
\(2^{1-\min(k,w+l)}\). Put \(q=k-w\).
At \(q\le1\) the three probabilities in order
\(r=2,3,\ge4\) are \(1/2,1/4,1/4\).
At \(q\ge2\) they are
\[
 \frac{(3/4,\ 3/16,\ 1/16+2\cdot4^{-q})}
             {1+2\cdot4^{-q}} .
\]
Indeed the mean of \(2^{-\min(l,q)}\) under the
prior is \((1+2\cdot4^{-q})/3\). The same result
holds upon mixing the odd parts. At \(q=2\) the
probabilities are \(2/3,1/6,1/6\). Each low class
has positive mass, with both orientations for the
first by conjugation. Within \(r\ge4\), the share
at any fixed \(r=j\ge4\) is \(2^{3-j}\). One
can establish each finite marginal even when the
original norm condition has lower precision, by
partitioning into its higher cyclotomic lifts and
using the same argument at each supported lift.

The limit \(3/4,3/16,1/16\) counts each reachable
root once. For a fixed prime and reachable root,
among \(p-1\) consecutive exponent steps \(j\)
there are exactly \(D_p\) solutions of
\(g^{e+Hj}=\beta\bmod\mathfrak p\), by cyclicity.
At a fixed odd part, weighting by the dyadic
multiplicity \(2^{\nu_2(D_p)-1}\) cancels the tilt
exactly, restoring \(1/2,1/4,1/4\). This weight is
bounded at fixed \(k\), so it also works after mixing
the odd parts. A proof for the unbounded weight \(D_p\)
would require additional control of the odd tail.
Neither way of counting proves a distribution for
the prime **values** of \(F(g^e)\) at growing heights.

The finite comparison used 19 signed rows. All 628
independent direct tests of progression membership
agreed, with maximum dyadic weight 256 over the full
sample. The group checks covered 43,680 primary units,
1,008 norm and low-digit fibers, 1,200 commutator
computations, 26,608 cyclic weights, 1,614 small
primes and the five earlier matching examples.

## What partial parity detects on actual integers

There is an exact way to isolate the first prime class.
On the [non-power quartics](prime_norm_window_wheel_quarticgaussian.md#why-the-count-gives-the-right-bit)
at \(a\ge8\), count **primitive** positive pairs in
\[
 A:\quad N=x^2+y^2,\quad y=4\bmod8,\qquad
 B:\quad N=u^2+2b^2,\quad b=2\bmod4.
\]
Both counts are odd exactly when \(N\) is prime in
the \(r=2\) class.

At a prime \(p=1\bmod16\) the two tags agree. In
the second representation \(u/b\) is a square root
of \(-2\bmod p\). Its Legendre symbol is
\[
 \left(\frac{u/b}{p}\right)=
 \left(\frac{p}{u}\right)
 \left(\frac{p}{b_{\rm odd}}\right)=
 \left(\frac{2}{u}\right)=(-1)^{b/2}.
\]
Here reciprocity uses \(p=1\bmod8\) and the final
equality uses \(u^2+2b^2=1\bmod16\).
The same symbol is \((-2)^{(p-1)/4}\bmod p\),
negative exactly for the first Gaussian class.
At 41 the two tags differ, since
\(41=5^2+4^2=3^2+2\cdot4^2\).

Both rings are norm-Euclidean. At a composite an
inert prime excludes a primitive representation.
Otherwise each split prime power must be placed
on one of its two conjugate factors, independently.
There are \(2^{\omega(N)-1}\) pairs after overall
conjugation, since the coordinates cannot vanish.
In the Gaussian ring choose each factor with real
part odd and imaginary part even. In the second
ring the real part is automatically odd.

For \(A\), reversing one factor toggles the tag
exactly if its imaginary coordinate is 2 modulo
four, because the imaginary difference is twice
that coordinate times the odd real part of the
remaining product. This is precisely an odd power
of a prime equal to 5 modulo eight. For \(B\),
the same argument uses an odd second coordinate,
equivalently an odd power of a prime equal to 3
modulo eight. The tag is invariant under overall
conjugation in either ring. If a toggle is present,
exactly half the pairs carry the tag. Otherwise all
or none do. Thus a composite can give odd parity
only with two distinct prime factors, and both
must toggle by \(N=1\bmod8\). The two possible
residue patterns are disjoint.

At heights eight and nine the Gaussian tag alone
admitted 59 and 56 composites, and the second tag
48 and 40. The intersection retained 41 true primes
at each height and no composite in the 1,266 inputs.
For example \(4296081409=2213\cdot1941293\) leaks
in \(A\), while \(4296278017=107\cdot40152131\)
leaks in \(B\). The untagged primitive parity already
gives all primes using one form. Two restricted
counts need their own cost measurements and recover
only one class.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticrayspin.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticrayspin.py second
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticrayspin.py incidence
~~~

The three parent M4 runs used 1.83 CPU and 2.09 wall
seconds, peak 93,782,016 bytes. No GPU, cloud or
physical label. The first half of the
[joint walk](prime_norm_window_wheel_quarticjointbox.md)
alone still requires \(2^{110730937}\) prefixes at
the first physical exponent. The measured recovery
would lose 53.67% of primes in the second small
range if used for rejection. Retain the
[269,031.04-year projection](prime_norm_window_wheel_quarticturn.md)
at .500091001 with proof and independent replay.
Next test whether the two restricted parities can
be combined algebraically **before** recovering any
individual representation. Include the ordinary
counts as controls and track the cost of imposing
primitivity.


