# Semiprime interference in a single modular coefficient

## Protocol · December 20, 2026

The [two restricted primitive tags](prime_norm_window_wheel_quarticrayspin.md)
coincide at primes and have disjoint composite errors.
Removing the coprimality condition gives two ordinary
coefficients of powers of the mod-two discriminant
\(\Delta=\sum_{j>0,\ j\ {\rm odd}} q^{j^2}\).
Can we replace the intersection of the two bits by one
coefficient of a polynomial in \(\Delta\) on a fixed
rational progression, even after finite screening?

1. Give the exact joint error set of the two ordinary
   tags on odd nonsquares \(N=1\bmod16\), including
   powers and nonsquarefree cofactors. Check every such
   \(N\le2^{18}\), direct positive representations
   versus coefficients and independent factor labels.
   Include both directions of the tag change caused by
   square cofactors. Check the 633 signed rows at heights
   8 and 9 separately, restoring primitivity as a control.
2. Use a common-weight lift and the mod-two Hecke trace
   relation. Require an obstruction for any fixed degree
   at **every** \(1\bmod8\) rational class modulo \(2^K\),
   even with a fixed odd congruence on the product and
   removal of any finite set of primes. Try to show
   vanishing on every remaining distinct prime product
   forces the entire \(1\bmod8\) component to be just a
   multiple of \(\Delta\). An argument using only
   equidistribution of single primes would miss the
   multiplicative constraint.
3. Test degrees \(9,17,\ldots,129\) simultaneously
   by binary ranks of coefficient rows up to \(2^{18}\)
   on distinct prime products above TF5, in each of
   the eight \(1\bmod8\) classes modulo 64. Report
   unresolved dependencies in this finite control.
   Compare the first two individual columns, their
   sum and intersection on primes and semiprimes.
4. Quantify interference at positive prime coverage
   using a random walk on a fixed determinant fiber.
   Predict that the mismatch probability at independently
   sampled prime factors conditioned on the product
   residue is at least half the variance on primes.
   Check small nonabelian groups for the spectral
   estimate and give a failure without the required
   abelianization. Retain the exact qualitative result
   if the quantitative argument fails. The prime and
   two-prime sampling limits have to be explicit.

One M4 thread, low priority. No GPU, cloud, target labels
or production search. Evaluate which finite or nonlinear
readers remain open and price only realized improvements.

### Refine the cofactor prediction and the quantitative test

Before running the control, conjugate just one
even-multiplicity prime-power factor. Its imaginary
part has the higher divisibility needed to preserve the
tag. Thus noncentral allocations should cancel in pairs.
Test for **zero** tag changes due to coprime square
cofactors, and both tags disappearing if an odd
multiplicity becomes 3 modulo four. A new joint mark
may also come from changing the input from primitive
to ordinary counting.

For the specific target tag, replace a uniformly
sampled second Frobenius \(h\) by \(ch\) for complex
conjugation \(c\). The determinant squares agree, and
the quartic-residue field predicts opposite prime tags
in half the cases. Require the sharp inequality
\(\epsilon+\beta/2\ge1/4\) with \(\epsilon\) the
conditional two-prime error and \(\beta\) the conditional
prime error. Check it in explicit dihedral extensions
at all eight classes, preserving the full modulus.
The generic variance bound is a separate claim.

## Result for the two tags

One coefficient cannot reproduce their intersection
on any full screened progression of the stated type.
In fact, among products of two different primes in
that progression, any single polynomial agreeing on
the intended prime tag admits at least **one quarter**
in the limit. Either individual tag attains that bound
when the progression is one modulo 16. The argument
concerns the entire progression. It imposes no such
frequency law on the sparse quartic values.

In characteristic two the two ordinary counts are
\[
 A_N=[q^N]\Delta^{17},\qquad B_N=[q^N]\Delta^9.
\]
Indeed \(y=4j,\ b=2j\) with \(j\) odd in
\(x^2+y^2,\ u^2+2b^2\) respectively. Frobenius
gives each second factor. On a nonsquare
\(N=1\bmod16\), **both bits are one** precisely for
\[
 N=p m^2,\quad p\ \text{prime},\quad p=1\bmod16,
 \quad \nu_p(m)\ \text{even},\quad
 (-2)^{(p-1)/4}=-1\bmod p .
\]
Thus common factors can introduce false marks at
\(17\cdot7^2=833\), for instance.

To prove this, use the two Euclidean rings from the
[primitive calculation](prime_norm_window_wheel_quarticrayspin.md#what-partial-parity-detects-on-actual-integers).
An inert prime must occur to even exponent and then
contributes a rational factor. A split prime to
exponent \(e\) now permits all \(e+1\) allocations
between conjugates. Choose the orientation by the
first prime of odd exponent. For each even exponent
conjugating that local allocation preserves the tag:
its imaginary coordinate is divisible by four in the
first ring and even in the second. Thus the noncentral
allocations cancel in pairs. This leaves a rational
factor, and multiplying by an odd integer preserves
both tags.

At an odd exponent \(e\), moving one factor to its
conjugate toggles the tag precisely for residue 5
in \(A\) or 3 in \(B\) modulo eight. Indeed replacing
one prime element by its conjugate changes the second
coordinate by twice its second coordinate times an odd
real part. If any such toggle occurs, the count before
reducing modulo two is half the number of representations,
namely \(\prod_{e\ {\rm odd}}(e+1)/4\) after discarding
the paired even allocations. There must be an even
number of toggling odd powers by the norm modulo eight.
Odd parity therefore requires exactly two, both
\(e=1\bmod4\), with the corresponding residue. The
two forms cannot both have this exception. Without a
toggle, the tag is constant across allocations, and
odd count requires just one odd exponent \(e=1\bmod4\).
Its prime must be one modulo eight. For this prime
power choose the central pair of conjugate allocations
to read the same tag as for the prime itself. The two
tags agree at \(p=1\bmod16\) and are opposite at
\(p=9\bmod16\) by the reciprocity calculation in the
primitive study. This proves the classification,
including all square cofactors.

## A single coefficient must admit semiprimes

Fix \(K\ge3\), \(\lambda=1\bmod8\) modulo \(2^K\).
An arbitrary finite list of primes may be discarded,
and a fixed odd modulus may prescribe any invertible
residue on the input. Take \(P\in\mathbb F_2[X]\)
of **any fixed finite degree**. Suppose
\([q^{p\ell}]P(\Delta)=0\) on all products of distinct
remaining primes in the specified progression, with
finite exceptions allowed. Then its part supported on
\(1\bmod8\) is at most a multiple of \(\Delta\).
In particular every prime coefficient in that part
vanishes. The converse for that component is immediate
from the odd-square series.

### A scalar trace identity

Only odd powers have odd addresses. Lift their
polynomial to the integral cusp form of weight \(12d\)
obtained by replacing each \(\Delta^j\) by
\(\Delta^j E_4^{3(d-j)}\) over the integers, where
\(d\) bounds the degree. This has the required reduction
since \(E_4=1\bmod2\) and the discriminant reduces
to the odd-square series by Jacobi's identity.
A zero odd part is trivial. Write the lift as
\(\sum b_i f_i\) in normalized simultaneous eigenforms,
over a common finite extension of \(\mathbb Q_2\).

Let \(G\) be the Galois group over the rationals
unramified at all odd finite primes. Use the
[Deligne representations](https://www.numdam.org/item/SB_1968-1969__11__139_0/)
\(\rho_i\) for these level-one eigenforms. The
determinant is the two-adic cyclotomic character
\(\chi\) to the power \(12d-1\). Define
\[
 T(g)=\sum b_i\operatorname{tr}\rho_i(g),\qquad
 F(g)=T(g)\bmod2 .
\]
Even if the \(b_i\) have denominators, \(T\) takes
values in \(\mathbb Z_2\) by continuity and density
of Frobenius representatives at odd primes, where
its values are the integer Fourier coefficients.
Thus \(F\) is continuous, factors through a finite
quotient and \(F(1)=0\). At distinct odd primes
\(p,\ell\) with respective Frobenius representatives
\(g,h\), the matrix trace identity gives
\[
 [q^{p\ell}]P(\Delta)=F(gh)+F(gh^{-1}).
\]
Indeed before reduction the second term carries the
common factor \(\chi(h)^{12d-1}\), and the scalar
sum is the coefficient by coprime Hecke multiplicativity.
The identity holds for independently conjugated
representatives. An odd cyclotomic congruence can
be imposed independently, as that cyclotomic field
and the fields unramified outside two are disjoint
by Kronecker–Weber. Chebotarev allows distinct primes
arbitrarily far out in each required class.

### Moving within a fixed determinant class

Write \(\delta=\chi\bmod2^K\), \(D=(\mathbb Z/2^K)^\times\).
Putting \(z=gh\) gives
\[
 F(z)=F(zh^{-2})\quad\text{for every }h\in G
                        \text{ whenever }\delta(z)=\lambda.
\]
For \(\delta(a)^2=\delta(b)^2\), both \(z\) and
\(za^{-2}b^2\) have that determinant. Comparing
each to \(za^{-2}\) gives invariance on the fiber
under the closed normal subgroup \(J\) generated by
all \(a^{-2}b^2\) of this kind. The generators are
closed under conjugation.

Let \(A=\ker(\delta^2)\), \(B=\ker\delta\).
In \(G/J\), every \(a\in A\) satisfies \(a^2=1\)
and \((ab)^2=b^2\) for all \(b\). Thus its image
is central. Since \(G/A\) is cyclic, \(G/J\) is
abelian. By Kronecker–Weber the full abelianization
is \(\mathbb Z_2^\times\) via \(\chi\). Every unit
one modulo \(2^K\) is a two-adic square, with both
square roots mapping into \(A\) on lifting. Thus
\(B\subseteq J\) and \(J=B\). Two prime-researcher
reviews independently verified this quotient step.

The function is therefore constant on the \(\lambda\)
fiber. Taking \(z=h^2\) there yields \(F(z)=F(1)=0\).
Every \(u\) with \(\delta(u)=1\bmod8\) can be written
as \(zh^{-2}\) with \(\delta(z)=\lambda\), because
the required residue \(\lambda/\delta(u)\) is a square.
Thus all those traces vanish, even outside the
original fiber.

### From primes to every odd address

For an eigenform at an odd prime \(p\), put
\(D_p=p^{12d-1}\). Its prime-power coefficient at
\(p^e\) is the sum over \(0\le j<e/2\) of
\(D_p^j\operatorname{tr}\rho_i(g_p^{e-2j})\),
plus \(D_p^{e/2}\) if \(e\) is even. This follows by
pairing the two Satake roots in the Hecke recurrence.
Multiply these identities over the primes of an odd
\(n\), repeatedly combining pairs of traces by the
same matrix identity **before** summing over the
\(b_i\). All scalar multipliers are common odd
two-adic units. Every resulting trace argument has
cyclotomic character \(n\bmod8\), since inversion
preserves odd residues modulo eight. At \(n=1\bmod8\)
all such terms vanish. The scalar survives precisely
on squares and equals the first coefficient modulo two.
Each \(\Delta^j\) lies entirely at \(j\bmod8\), with
distinct initial exponent \(j\). This proves the
claimed polynomial statement.

## Quantitative cost of using one coefficient

Let \(\alpha\) be the asymptotic share of prime
coefficients equal to one in the progression.
Let \(\epsilon\) be the asymptotic share of marked
products, drawing two independent distinct primes
up to a common increasing bound and conditioning on
their product being in the progression. Fixed prime
exclusions do not affect either limit. Work in a
finite quotient of \(G\) retaining the trace bit,
\(\delta\) and the splitting field of \(X^4+2\).
By Chebotarev the experiment is exactly the uniform
group calculation with \(z\) in the \(\lambda\) fiber,
\(h\) independently uniform in the group, and
\[
       \epsilon=\Pr(F(z)\ne F(zh^{-2})).
\]
The determinant condition for the product leaves
\(h\) uniform. The same limits apply if one instead
orders the distinct semiprimes by product up to \(X\).
Indeed, for the smaller prime up to \(X^{1/3}\),
Chebotarev for the other prime is uniform as its
upper bound is at least \(X^{2/3}\). The condition
that the latter be larger costs at most
\(\pi(X^{1/3})^2\). Partial summation for each fixed
Frobenius class gives its proportion of
\(\log\log X\) in the reciprocal sum. Replacing
\(1/\log(X/p)\) by \(1/\log X\) costs a bounded
term in that sum after scaling by \(\log X\).
Smaller primes between \(X^{1/3}\) and \(\sqrt X\)
contribute just \(O(X/\log X)\), below the main
\(X\log\log X/\log X\) scale. This limit concerns
products sampled over the whole progression.

### Sharp bound for the Gaussian prime bit

Let \(\beta\) be the share of prime errors relative
to the tag \(y=4\bmod8\). For any \(K\ge3\),
\[
                     \epsilon+\beta/2\ \ge\ 1/4 .
\]
To see this, replace \(h\) by \(ch\) for complex
conjugation \(c\) and \(z\) by \(z'=zh^{-2}(ch)^2\).
This preserves the joint distribution and gives
the same second argument \(zh^{-2}\). In the quartic
field with \(\rho^4=-2\) and \(i\) adjoined, write
\(h(\rho)=i^j\rho\) and \(h(i)=i^d\),
\(d=\delta(h)\bmod8\). The parity of \(j\) is one
precisely at \(d=5,7\), from the action on
\(\rho^2=\sqrt{-2}\). Choose \(c(\rho)=i^{-1}\rho\).
The two square translations are
\[
                (1+d)j,\qquad (1-d)(-1-j)\pmod4 .
\]
They differ by two precisely at \(d=3,5\).
By the [quartic-residue correspondence](prime_norm_window_wheel_quarticrayspin.md#exactly-two-low-bits-interact-with-the-index)
the intended prime tags of \(z,z'\) are then opposite.
On that half of the \(h\)'s each \(z,z'\) is still
uniform, so the chance their actual bits differ is
at least \(1-2\beta\). A difference forces one
mismatch against the common second argument.
This event is preserved by \(h\mapsto ch\) in
the sense that \(d=3,5\) are exchanged. Averaging
the two errors proves the inequality.

In particular no single bit recovering the prime tag
exactly can improve on the individual Gaussian tag's
quarter of semiprimes. The equality example is
\(\Delta^{17}\): the product is marked precisely
when both primes are 5 modulo eight, and conditioning
on the product leaves each first prime class equally
likely. At \(\lambda=1\bmod16\) the second tag
\(\Delta^9\) gives the same prime bit and also attains
the bound with both primes 3 modulo eight. Their
coefficientwise intersection avoids these errors.

### Bound without a specified target tag

For prime coverage \(\alpha\) one also has
\[
 \epsilon\ \ge
 \frac{1-\sqrt{1-2\alpha(1-\alpha)}}2
 \ \ge\ \frac{\alpha(1-\alpha)}2 .
\]
It gives .1464466 at half coverage without requiring
the prime bit to have any particular interpretation.

Use \(A,B\) for the images of the preceding subgroups
in the finite quotient. Conditional on \(Y=zh^{-2}\),
the possible \(h\)'s are uniform in a single coset of
\(A\). Resample \(h'\) independently there. The two
points \(z,z'=Yh'^2\) are conditionally independent
copies. Their transition on a translate of \(B\)
is right multiplication by \(h^{-2}h'^2\). The norm
of this transition on mean-zero functions is at most
\(1/2\), as follows.

Write \(h=ab\) with \(a\) uniform on \(A\) and \(b\)
a representative of the uniform coset. For a unitary
irreducible representation \(\pi\) of \(A\) of degree
\(d\) put
\[
 M_b=\mathbb E_{a\in A}\pi(a)\pi(bab^{-1}).
\]
The Fourier transform of the transition at this coset
is \(M_b^*M_b\) conjugated by the automorphism from
\(b^{-2}\), meaning that \(\pi\) is first composed
with that automorphism. Indeed \((ab)^2=a(bab^{-1})b^2\).
By matrix coefficient orthogonality the displayed
average is zero unless \(\pi\circ\mathrm{Ad}_b\)
is dual to \(\pi\); when equivalent it is \(1/d\)
times a unitary matrix. Explicitly, writing the second
factor as \(U\overline{\pi(a)}U^*\) yields \(U^tU^*/d\).
Thus all \(d\ge2\) contribute norm at most \(1/4\).

For a character nontrivial on \(B\), conjugation
can carry it to its inverse on at most half the cosets.
Otherwise the stabilizer is the whole cyclic quotient
and it is an invariant quadratic character. Such a
character extends to the whole group by choosing a
root of its value at the appropriate power of a
generator lift. Pull this extension back to the
original \(G\). It factors through \(\chi\) by
Kronecker–Weber. Every element of \(B\) has the
same cyclotomic image as the square of some element
of \(A\), contradicting nontriviality on \(B\).
The automorphism from \(b^{-2}\) does not change
the inverse-character test. The regular representation
of \(A\) restricted to \(B\) is a sum of copies of
the regular representation of \(B\); modes trivial
on \(B\) are constant on each copy. This proves the
norm claim. An extra independent quadratic coordinate
invisible to the determinant would invalidate it,
since every square would fix that coordinate.

Finally let \(f=2F-1\) as a real sign, of mean
\(m=2\alpha-1\) on the fiber. The norm bound yields
\[
 \mathbb E(\mathbb E(f(z)\mid Y)^2)=\mathbb E(f(z)f(z'))
 \le m^2+(1-m^2)/2 .
\]
Cauchy–Schwarz bounds \(1-2\epsilon=\mathbb E(f(z)f(Y))\)
by the square root of this quantity.

## Checks and decision

The [independent coefficient and group controls](prime_norm_window_wheel_quarticsemiprime.py)
checked all 16,256 positive nonsquares equal to one
modulo 16 through 262,144. There were 1,573 joint
ordinary marks, 138 composite. In each form two tags
were lost to odd exponents equal to three modulo four.
At heights eight and nine all 633 rows per height
obeyed both classifications. The 43 and 42 ordinary
joint marks included two and one composites, respectively.
Examples are \(7^4\cdot1792673\) and
\(47^2\cdot31185761\). The corresponding primitive
intersection had 41 true hits at each height.

For primes and distinct products above TF5 the
16 columns \(\Delta^9,\Delta^{17},\ldots,\Delta^{129}\)
attained binary rank 16 on the product rows separately
in **each** of the eight classes modulo 64. Among
2,851 primes one modulo 16 the two tags agreed on
1,434 positives. Among 2,058 products they admitted
580 and 571 with zero overlap. At residue nine they
were opposite on 2,867 primes and had 569 and 555
hits on 2,044 products. These finite counts use a
product cutoff and are not asymptotic error estimates.

All 10,640 conjugation exchanges in the small
cyclotomic and radical groups agreed with the sign
criterion. In 18 groups at \(4\le K\le7\), with
root degrees \(2^j,\ 2\le j\le K\), the largest
nonconstant transition eigenvalue was .5 to the
checked \(10^{-12}\) tolerance. The extra quadratic
coordinate gave eigenvalue one every time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticsemiprime.py
~~~

One low-priority M4 run used .67 CPU and .77 wall
seconds, peak 91,717,632 bytes. No cloud, GPU or
target verdict. The theorem permits nonlinear
combinations, a reader specific to a finite interval,
or data beyond the fixed congruences. There is no
priced method to evaluate the two tags at the
physical addresses. Keep the
[269,031.04-year projection](prime_norm_window_wheel_quarticturn.md)
at .500091001 including proof and independent replay.
Next test if the remaining square-cofactor errors
can be eliminated by a fixed number of ordinary
modular bits and arbitrary Boolean postprocessing.

