# Recovering digit vectors from two carries

## Protocol · 2026-12-16

Use the [radix representation](root_radix.md) at
\(N=k2^n-1,\ C=N+1,\ d=(\ell/N)\ell\) with
\(s_j=\lfloor jn/m\rfloor,\ T_j=2^{s_j}\),
even \(m\) and \(K=\mathbb Q(\alpha)\),
\(\alpha^m=C\). The two specified incoming carries
are \(H_i=\pm2\) at odd \(i\), \(H_j=\pm1\)
at even \(j\). Include \(j=0\), charging the last
outgoing carry as \(kH_0\). For \(j>i\), the
rational norm imposes a smaller auxiliary
\(S=k^h2^e-1\). Try to turn a short root there into
a witness for the target. Test necessity and
sufficiency of the ordinary rational tests, the
root of \(d\bmod S\) and the short orientation
in the radical algebra at \(\ell\). Include the
cases in which \(S\) has repeated factors or
shares a divisor with \(N\). Use actual verified
fractions and account for every attempt.

1. At a prime \(N\) determine whether reduction at
   \(\alpha=1\) still forces a split prime and the
   missing orientation modulo \(N\), even given all
   roots at the auxiliary. Seek explicit examples
   where \(S\) has a unit root and \(N\) has its
   expected sign but the higher norm equation is
   locally impossible. Test split and nonsplit
   factors in \(\mathbb F_\ell[X]/(X^m-C)\). Try
   an independent derivation from the relative
   norms, especially the odd common divisor of the
   index difference and grid size.
2. For \(m\) a power of two, choose
   \(\ell=1\bmod4,\ (C/\ell)=-1\). This makes
   \(X^m-C\) irreducible. Given a carry vector,
   recover the entire numerator polynomial by
   taking a square root modulo \(\ell\). If
   \(2^{b+1}<\ell\), every lifted digit of
   magnitude at most \(2^b\) is determined up to
   a global sign. Divide the remaining exact
   convolution by \(d\) and repeat at the same
   prime for the denominator. Test whether this
   is a complete bounded solver and what limits
   the use of many signs. Include zeros, short
   boundary values and verification by literal
   modular substitution. This route receives only
   the carries and public quantities. Factorization
   of \(N\) is permitted only for the oracle audit.
3. Use all 25 TF64 inputs from exponents 7, 9 and 11.
   Compare the original bank 17, 19, 23, 29 and 31
   with the first five primes starting at 17 passing
   the irreducibility conditions, omitting nonunits.
   Count all first-bank auxiliary tests with \(m=4,8\)
   and the first five filtered at each position.
   Check all opposite-parity index pairs and signs
   at \(m=2,4,8\) with digit magnitudes through two.
   For independent completeness checks enumerate
   ternary digits at \(m=2,4\) and compare the
   exact sets indexed by actual nonzero carries
   including supports outside the mixed protocol.
   Probe for width sensitivity at \((\ell-1)/2\)
   and a counterexample to uniqueness at the next
   digit. Include planted or additional small witnesses
   if the initial grid gives none. Measure proof,
   replay, selection and fallback against uniform,
   TF997 and literal powers. A miss of the restricted
   solver provides no exclusion.
4. Price the finite-field square roots at the first
   nonexcluded power of two \(m=2^{20}\) and \(b=128\),
   with the prior 192-bit argument law. Compare a
   literal power with recursive norms and explicit
   Frobenius actions. Test arithmetic identities on
   small extension fields by independent enumeration
   where possible. Look for a count of distinct work
   under rotating both carries together. Price the
   filter on the same 32 seeded primes and 16 raw
   multipliers at the target exponent as before.
   Check whether the odd-sign and irreducibility
   conditions preserve the necessary hidden bit in
   the [shared stream](root_real.md). The original
   targets were 2.15798 seconds per reached square,
   or 2.125438 seconds including the filtered solver
   after the public checks. Require at least 50%
   through proof and independent replay. Use only
   small arithmetic on the Mac and leave all holdouts
   untouched.

### Reconstruction and audit plan before measurements

Use \(z^m=C^{-1}\) and ordinary basis \(z^i\),
rescaling each digit by \(T_i\). For a requested
square \(R\) compute \(\nu_1=R^{(\ell-1)/2}\)
and \(\nu_{2h}=\nu_h F^h(\nu_h)\) for Frobenius \(F\).
Use the involutions \(V\mapsto\nu_h F^h(V)\)
in descending dyadic order. Average when the sum
is nonzero, otherwise multiply by \(z^{m/(2h)}\)
to flip the sign. Verify that \(V^2R\) is a scalar
square. Compare to literal powers, recursive norms
and all field elements at \(\ell=5,m=2,4\), and
sampled planted values at \(13,17,29\) to degree 16.
Count every product, permutation and sign flip.
For the border-size control \(\ell=5,m=2\), exhibit
two different integer lifts just outside the box.

For the auxiliary audit use all positive differences
and both signs of the carry ratio. Count unit roots
at \(S\) by prime-power solvability, with a separate
count of squares passing the rational norm tests and
the tests at the linear factors at \(\ell\). Record
the agent's \(N=127,d=-89\) counterexample plus a
search for one at a prime with \(C\) free of proper
powers. The grid \(m=8,n=7\) has one zero-width
gap. Include it only as a formal small arithmetic
control without applying the positive-gap bound.
Use the first five eligible probes from primes
17 through 509. Supply full replay in the fallback
run and count how many powers remain necessary.
Run the larger-width control separately on a limited
toy grid if the two-bit search yields no solution.

### Refinements after the first reconstruction run

The first 10,500 patterns gave zero unit witnesses.
Repeat at the largest unambiguous digit bound on
the 125 filtered requests at \(m=2,4\), recording
which stage fails. Include a small positive control
search at \(n=3,5,7,9,11,13,\ k=1,4,\ldots,31\),
\(m=2,4\), \(m\le n,\ 5\le\ell\le97\).
Test the rotation saving independently. At fixed
signed difference \(r=j-i\), write \(i=2l+1\) and
\(u_i=T_i\alpha^{-i}\). The agent obtains
\(u_i=2^\delta u_l^2 u_1,\ \delta\in\{0,1,2\}\).
Group the first roots by the two possible values
of \(s_j-s_i\) and the relative sign. Test whether
one outlying coefficient can exclude each such group
under every possible rotation and scalar. Verify
the exact transformation for all positions and signs
on small grids, comparing to separately recovered
roots. Estimate the number of products for a single
group and the cost of materializing each group if
all differences are scanned.

The independent tower proposal returns a square
root, its inverse and a one-bit twist at each level.
Check it against every nonzero field element at
\(\ell=5,m=2,4\) and the agent's fixed sequence
\((5547j+835)\bmod(\ell^m-1)+1,\ j=1,\ldots,1000\)
in little-endian base \(\ell\) at \(\ell=5,13,17\)
and \(m=2,4,8\), taking all nonzero elements if
the field has at most 1,001 elements. Compare the
five-product bound per recursive node and include
scalar powers and coefficient width. Verify guarded
packing by literal long squaring on short random
signed vectors, with and without an extra guard.
For the dyadic census use \(m=4\) modulo eight
and \(m=6\) modulo four, odd exponents from \(4m+1\)
to \(5m-1\) and every odd residue for \(k,d\).

For the dyadic test compare the agent's valuation
argument to an elementary reduction of the ordered
convolution modulo four. A diagonal at an index
with \(2(na\bmod m)\ge m\) will be called high.
Check whether a lone odd incoming carry at even
\(j\) forces exactly one high diagonal with different
digit parities. For a requested carry two at odd
\(i\), every contributing pair modulo four must
have residues summing to \(m+(ni\bmod m)\).
Look for a forced pair of odd denominator and
numerator digits when the obstruction does not
apply. Check actual data at \(N=127,d=-5\)
using \(\theta^4=2,\alpha=2\theta^3\).
For signed packing use seed 20261216 at lengths
2, 4, 8 and 16 with 3, 8 and 16 bits and
vary the exponent to include zero guard cases.

Include even multiplier residues as a separate
test of the wrapped-quadrant version. When \(k\)
is even and \(i,ni\bmod m\ge m/2-1\), require
\(2i-j<m,\ 2(ni\bmod m)-(nj\bmod m)<m\)
as well as even \(s_j\). Record both the single
parity and the joint test against the exact census.

For a second local audit the agent supplied
\(N=5119,\ d=-29,\ S=79,\ m=6\). Test this
and the coupled geometric-sum condition for
\(m=6,10,14\) on the reused prime positions using
all five original arguments. Include every
positive difference, skip ramified arguments where
needed, and check by explicit reduction to
small fields. This audit uses no independent label
for modeling a prediction.

### New checks after the counterexamples

All eight additional hits have exponent five. Check
the proposed \(d=2k+3\) or \(2k+5\) law, including
the alternative sign when \(k=1\). Check the exact
products of the agent's two full field witnesses at
\(N=127,d=-5\) and the dyadic obstruction
\(2\{ni/m\}-\{nj/m\}\ge1\) for odd \(k\).
Test the dyadic exclusion by an independent census
of small residue vectors modulo four or eight. Count
the excluded positions at \(m=2^{20}\) analytically.
Verify the rotation of both lifted digit vectors in
integer arithmetic when they exist, including the
effect of dividing by \(u_l\).

Price a shared stream of 1,024 weighted draws,
requiring 128 eligible per candidate. Count 60 s
for short preparations and 32 raw tests per position
at 0.1 ms each, including permutation. Charge every
draw through \(2^{159}\) to setup failure to allow
rotation of the exact lifts. Use the previous 61%
prefix, 2.009 reached roots and both proof paths.
Price one field square root per failed pattern and
two per completely reconstructed pattern. Compare
with literal powering, and with the optimistic cost
of a single packed write per materialized vector at
320 GB/s. Compute this separately for all differences
and for one fixed difference with its rotations.

## What the auxiliary can certify

Use \(r=j-i>0,\ g=\gcd(m,r),\ M=m/g,\ h=r/g\),
\(w=s_j-s_i-1,\ \rho=(H_j/H_i)2^{s_j-s_i}=\pm2^w\).
Here \(M\) is even, \(g,h\) are odd. Put
\[
 e=nh-Mw,\quad S=k^h2^e-1,\quad
 \gamma=\alpha^g,\quad x=-\gamma^h/\rho .
\]
Then \(0<e<2M,\ x^M=S+1\) and \(\gamma^M=C\).
The fields generated by \(x,\gamma\) agree by Bézout.
The [folded equation](root_radix.md) is
\[
 (A^*)^2-d(B^*)^2=V,\qquad
 V=(\alpha-1)J/(2k),\quad
 J=H_i T_i\alpha^{-i}(1+\rho\alpha^{-r}).
\]
The norm to \(\mathbb Q(\gamma)\) has square class
\[
     \frac{H_i T_i}{2k}(1-\gamma^{-1})(1-x^{-1}).
\]
Indeed the degree is odd, the norm of \(\alpha-1\)
is \(\gamma-1\), and \(i\) is odd. The absolute norm
then has class \(NS\), yielding the earlier rational
necessity. At the factor \(x=1\) over \(S\), one
can compute \(\gamma\) from \(\gamma^h=-\rho\) and
\(\gamma^M=C\) by Bézout when the quantities are
units. A root of \(d\bmod S\) orients this factor.
The independent factor \(\gamma=1\) over \(N\)
still requires the target orientation for an explicit
witness. In particular the final digit solution must
return \(A/B\bmod N\) with \(B\) a unit. Overlapping
factors and zero denominators require direct checks.

For a fixed residue \(n_0\bmod m\), let
\(n=n_0+mL,\ X=2^L,\ \alpha=X\alpha_0\).
Every \(u_t=T_t\alpha^{-t}\), \(J\), \(e\) and
\(S\) stays constant. Any common rational formula
for the starred coordinates over \(\mathbb Q(\alpha_0)\)
would have to represent \((X\alpha_0-1)J/(2k)\).
At \(X=1/\alpha_0\) the latter has odd valuation,
whereas a difference of squares with nonsquare
multiplier \(d\) has even valuation, including at
poles. Fresh \(\ell\) excludes \(\sqrt d\) from the
radical field by [the radical classification](quotient_lift.md).
This also applies to arbitrary fixed seed values in
that field. With common denominator and numerator
degrees at most \(D\), the cleared polynomial is
nonzero of degree at most \(2D+1\), giving at most
that many specializations. This argument leaves
digit searches and input-dependent formulas open.

### Two separate obstructions

At \(N=127,\ m=4,\ i=1,\ j=2,\ k=1,\ n=7\) we
have \(S=7\). For \(d=-89\) there is a simultaneous
rational witness \(76^2+89\cdot5^2=127\cdot7\cdot3^2\).
But \(17^4=128\bmod89\). At this place \(V\) has
square class \(2(17-1)(17\pm2)\), a nonsquare for
both relative signs. The field equation fails.

For \(d=-5\) the same pair has
\(22^2+5\cdot9^2=127\cdot7\). This time there are
**full field witnesses** for both signs. Write
\(\theta^4=2,\ \alpha=2\theta^3\). In the basis
\(1,\theta,\theta^2,\theta^3\) take
\[
 (X,Y)=
 \begin{cases}
 ((2,3,2,1),(2,3,2,-2)) & \rho=2,\\
 ((6,-2,4,-1),(0,4,-2,-1)) & \rho=-2 .
 \end{cases}
\]
They satisfy \(X^2+5Y^2=18(\alpha-1)(\alpha+\rho)\).
Thus \((X,Y)/(3\alpha)\) solves the field equation.
The [integral-digit test](root_mixed_dyadic.md)
excludes both signs since \(2(7\bmod4)-(14\bmod4)=4\).
Both examples came from the prime-researcher agent
and were checked by separate direct arithmetic.

For any odd \(a\mid M\), take
\(u=\gamma^{M/a},\ v=x^{M/a}\). The relative norm
to degree \(a\) has class
\((1-u^{-1})(1-v^{-1})\). Dividing by its absolute
norm and removing squares as in [the single-carry
calculation](root_radix.md) forces
\(\Phi_a(u)\Phi_a(v)\) to be a quadratic norm, where
\(\Phi_a(t)=1+t+\cdots+t^{a-1}\). Here the ratio
\(C/u\) is a square, as is \((S+1)/v\). When
\(\gcd(a,\ell-1)=1\), compute the unique roots
of \(C,S+1\bmod\ell\) with a short power. Away
from ramification and zeros the two geometric sums
must have the same Legendre symbol. At \(N=5119\),
\(n=9,\ k=10,\ m=6,\ i=3,\ j=4\), the auxiliary
is 79. We have \(430^2+29\cdot87^2=5119\cdot79\).
The cube roots 23 and 13 modulo 29 give sums 2
and 9, with opposite symbols. The coupled test
therefore excludes the pair at both signs.

The [local audit](root_mixed_local.py) used the
25 TF64 inputs and 875 positive-difference pairs
per bank for degrees four and eight. The fixed
bank had 65 ramified cases. After skipping these,
25 auxiliaries had repeated factors and 316 shared
a divisor with \(N\). There were 437 unit-root
passes at \(S\) and 454 rational norm passes at
\(NS\), accounting for even multiplicities and
the test at \(\ell\). Among 363 prime-input unit
passes, 162 of 726 orientations failed at a linear
place. A coprime example with \(C\) free of proper
powers has \(N=12799,\ m=8,\ i=1,\ j=4,\ S=31999999\),
\(d=17,\ H_i=2,\ H_j=1\). The filtered bank had
434 unit passes and 454 rational passes, with 25
repeated and 330 overlapping auxiliaries. At 361
prime-input unit passes all 722 orientations had
no linear places by irreducibility. On degrees
6, 10 and 14 the coupled audit started with 3,230
pairs. Of 1,315 eligible rational **sign** passes,
237 failed the coupled condition. Direct quadratic
multiplication agreed in all 2,630 checks. The
formal controls with \(m>n\) allow zero gaps.
No positive-gap inference is used on those rows.

## A complete reconstruction at specified carries

For \(m\) a power of two take \(\ell=1\bmod4\)
with \((C/\ell)=-1\). Use the field
\(\mathbb F_\ell[z]/(z^m-C^{-1})\). Irreducibility
follows by successive quadratic extensions. The
base constant is a nonsquare and the norm of each
new generator is the preceding generator times
minus one. Minus one is a square. Hence the next
generator remains nonsquare. The argument needs
only \(C\bmod\ell\).

For a prescribed word use \(H_m=kH_0\) and
\(D_i=T_{i+1}H_{i+1}-T_i H_i\). The coordinates
in the ordinary \(z\)-basis must satisfy
\[
 2k\left[(\textstyle\sum a_iT_i z^i)^2
       -d(\textstyle\sum b_iT_i z^i)^2\right]
     =\sum D_i z^i,\qquad C z^m=1 .
\]
All coefficients after folding are integral since
\(2^{n-1}\mid T_iT_j\) whenever \(i+j\ge m\).
Modulo \(\ell\), take a square root of the right
side divided by \(2k\). Every nonzero square has
exactly two roots related by a single global sign.
Undo \(T_i\) and center the residues. When
\(2L<\ell\) this determines all digits of magnitude
at most \(L\) up to that sign. A zero square forces
the zero vector. At \(\ell=5,L=3\) even \((-2,1)\)
and \((3,1)\) coincide as residues without a global
sign. The strict size condition matters.

Compute the first square exactly, subtract the
target and divide by \(d\). All divisions are exact
by the first root test. The same field and centering
recover the only possible denominator up to sign.
Check its exact square, the gcd with \(N\) and the
modular answer. This is **complete for the given
carry word and digit bound**, with no assumed
primality of \(N\). The specified carries may fail
even on a prime.

### Computing a square root with short exponents

The [reconstruction](root_mixed.py) uses Frobenius
\(F\), which permutes and rescales the monomials.
For a nonzero radicand \(R\) compute
\(\nu_1=R^{(\ell-1)/2}\) and double via
\(\nu_{2h}=\nu_h F^h(\nu_h)\). Then
\(\nu_h=R^{(\ell^h-1)/2}\), so \(\nu_m=-1\)
rejects a nonsquare. For a square, set \(U=1\)
and descend from \(h=m/2\) to one. The current
vector is fixed by \(L_{2h}=\nu_{2h} F^{2h}\).
Since \(L_h^2=L_{2h}\), replace it by \(U+L_h(U)\)
if nonzero. If zero, multiply \(U\) by
\(z^{m/(2h)}\), whose \(h\)-fold Frobenius is its
negative. Either rule gives a nonzero fixed vector
of \(L_h\). At the end \(U^2 R\) is a scalar
square. Return \(UR/\sqrt{U^2 R}\) and verify.
For the scalar Tonelli–Shanks step the defining
constant supplies a nonresidue.

An independent [quadratic tower](root_mixed_tower.py)
reduces the product dimensions. Return
\((\delta,u,u^{-1})\) with \(u^2=z^\delta f\),
\(\delta=0,1\). Split \(f=E+zO,\ y=z^2\).
Recursively root \(E^2-yO^2\), obtaining
\(s^2=y^\delta(E^2-yO^2)\). If \(\delta=1\)
replace \(f\) by \(zf\), so \(E,O\) become
\(yO,E\), and replace \(s\) by \(\sqrt{-1}\,s\).
Then \(s\) is a square root of the new norm.
For mixed terms recursively root \((E+s)/2\),
obtaining \(h^2=y^\epsilon(E+s)/2\).
If \(\epsilon=0\), take \(a=h,\ b=O/(2a)\).
Otherwise take \(b=h/y,\ a=O/(2b)\).
Then \(u=a+zb\), with inverse
\((a-zb)/((-1)^\epsilon s)\). Child inverse
roots supply the divisions. Pure subfield values
use one recursion, removing its \(y\) twist by
division by \(z\). Pure \(zO\) needs the top
twist, returning \(z\sqrt O\). This costs at most
five half-size products per internal node and at
most \(m\) scalar roots and inverses.

Direct polynomial division and recursive norms
checked 818 inputs, including all 650 elements of
degrees two and four over five, and 1,719 Frobenius
actions. The tower and the independent agent check
each verified 6,104 nonzero cases. The Python run
used 31,600 scalar roots, 127,480 half-size products,
25,496 mixed nodes and 3,558 pure nodes. These
arithmetic tests make no prediction about the
frequency of usable carries.

## What can be shared across carry positions

Write \(i=2l+1,\ \delta=s_i-2s_l-s_1\in\{0,1,2\}\).
For fixed signed difference \(r=j-i\), there are
at most two possible \(s_j-s_i\) and two relative
signs. Put \(z=\alpha^{-1}\). For each such choice
the common first radicand is
\[
 R_0=\frac{T_1}{k}(1-z)(1+\rho z^r),\qquad
 V=\operatorname{sign}(H_i)2^\delta u_l^2 R_0 .
\]
Every nonzero scalar has a monomial square root
in the even-degree field. Use a scalar root if
available, otherwise use \(z^{m/2}\) times a scalar
root of \(C\) times the requested scalar. Thus at
most four first field roots per signed difference
supply all starts. Each rotation after that uses
a permutation and rescaling.

For an **exact** shared lift put \(\epsilon=\delta\bmod2\),
\(f=2^{(\epsilon+2-\delta)/2}\in\{1,2\}\).
Replace both coordinates by \(f/u_l\) times the
originals. The new right side is
\(\operatorname{sign}(H_i)2^{\epsilon+2}R_0\).
For each digit, dividing by \(u_l\) rotates by
\(-l\) with multiplier \(2^\eta k^\lambda\) from
the one-bit rounding and possible wrap. The new
digit bound is \(4kL\). When \(\ell>8kL\), both
global lifts are again unique up to signs. At most
16 groups per signed difference suffice for this
second stage. Test divisibility and bounds on
rotating back to require the original alphabet.
At \(N\), \(f/u_l\) is a unit and the shared fraction
already returns the same root. One normalized
coefficient outside the enlarged range rejects all
the corresponding starts.

The [small comparison](root_mixed_check.py) used
1,344 patterns, 266 first-root groups and 680
successfully rotated roots. The larger-\(\ell\)
test checked 144 starts in 40 normalized groups.
The first coefficient alone rejected 31 groups
covering 102 starts. The digit-box comparisons
checked 830,250 literal pairs against 2,663 carry
patterns, including 163 classes with verified unit
fractions. Every valid pair agreed up to independent
global signs. This tests reconstruction when the
carry word is known.

### Exact convolution and a denominator bound

For digit bits \(b\), pack the signed digits in
\(L_g=\sum a_i 2^{s_i+gi}\), where the nonnegative
guard \(g\) satisfies
\(\lfloor n/m\rfloor+g>2b+\log_2 m+2\).
Read balanced digits from \(2L_g^2\) at the same
extended positions through \(2m-2\). Each coefficient
has magnitude at most \(2m\,2^{2b}\) by the offset
rule. The strict gap makes signed extraction unique.
Fold \(U_i\) and \(U_{i+m}\) to \(kU_i+U_{i+m}\).
This uses one large ordinary integer square per
coordinate and linear unpacking. At \(m=2^{20}\)
the 128-bit case needs no guard and the normalized
158-bit case uses 23 extra bits per cell, giving
an input below 356,310,215 bits. The [packing
check](root_mixed_bits.py) used 144 guarded and
144 unguarded products plus 1,080 exact rotations.

For \(\alpha=C^{1/m}>1\), \(1/(2k)\le|u_j|\le1\).
At every embedding the two-carry equation has
\(|V|\le3(\alpha+1)/(2k)\). Average
\(\ell|B^*|^2\le|A^*|^2+|V|\) over the conjugates.
Parseval gives
\[
 \sum |u_j|^2 b_j^2
 \le [m2^{2b}+3(\alpha+1)/(2k)]/\ell .
\]
At \(m=2^{20},\ b=128,\ \ell>2^{159}\), we have
\(\alpha<2^{317}\). Thus \(|b_j|<2^{95}\)
for every original denominator digit, even on
positive requests. The independent agent supplied
both this estimate and the packed-square scheme.

## Dyadic checks

Write \(R_a=na\bmod m\). Modulo two, the only
diagonals contributing to a folded square at an
even position have \(R_a\ge m/2\). For odd \(k\)
one of the two diagonal preimages has this property.
The numerator and denominator parities there must
agree except at the unique \(p\) over \(j\), where
\(R_p=(m+R_j)/2\). At odd \(i\), the coefficient
divided by two modulo two sees only unordered pairs
with \(R_a+R_b=m+R_i\). When \(R_i\ge m/2-1\)
both are high. To return an odd value one member
must be \(p\), and the other must have both digits
odd. This requires \(R_i<R_p\). In particular
\[
                        2R_i-R_j<m .
\]
This argument uses gaps at least two. If \(n\ge m\)
and the outgoing term at \(i\) survives modulo four,
the next index must be \(j\) with a gap of one.
Then \(R_j\ge R_i\) and the same inequality follows
without the conclusion about individual digits.

For even \(k\) only wrapped pairs survive, requiring
\(s_j\) even. When \(i,R_i\ge m/2-1\), the same
argument using both the ordinary and residue indices
requires \(2i-j<m\) and \(2R_i-R_j<m\).
The census below uses all positive and negative
differences and both signs. A local pass means
the complete pair of square vectors exists at the
indicated finite precision.

| Degree and modulus | Multiplier | Patterns | Excluded by rule | Local passes | Forced odd pair checked |
| --- | --- | ---: | ---: | ---: | ---: |
| 4, 8 | Odd | 512 | 256 | 256 | 256 |
| 4, 8 | Even | 512 | 384 | 72 | 72 |
| 6, 4 | Odd | 432 | 272 | 160 | 64 |
| 6, 4 | Even | 432 | 288 | 52 | 20 |

At \(m=2^{20}\) multiplication by odd \(n\) permutes
each parity of index. The odd-\(k\) test excludes
\((m/4)(m/4+1)=68{,}719{,}738{,}880\) out of
274,877,906,944 index pairs. The [full local
classification](root_mixed_dyadic.md) extends this
to every carry pattern at odd multipliers for
power-of-two grids. The mixed inequality is also
sufficient at two in that setting with unrestricted
2-adic digits. Neither the raw fraction of index
pairs nor the number of local classes is a prime
enrichment estimate.

## Measured search

The 25 TF64 survivors previously tested have
exponents 7, 9 and 11, \(k\le64,\ k=1\bmod3\).
Use the first five admissible primes starting at
17 with the public irreducibility condition.
The two-carry search uses every index pair at
\(m=2,4,8\), both signs and digits of magnitude
through two. The literal power tests the same
arguments. Each survivor pays for a Lucas proof
and every proved prime an independent replay.

| Stopping rule | Kept | Primes out of 19 | Time including setup, ms |
| --- | ---: | ---: | ---: |
| Uniform | 25 | 19 | 0.124 |
| TF997 | 19 | 19 | 0.329 |
| Filtered literal | 19 | 19 | 0.469 |
| Mixed | 0 | 0 | 83.746 |
| Mixed then literal | 19 | 19 | 417.164 |

The fallback used a full power on every one of
101 reached requests, after 8,484 pattern attempts.
TF997, literal and fallback have descriptive
enrichment \(25/19\). The restricted method lost
all 19 primes. A miss cannot certify exclusion.
No holdout or new ranking was used.

On the complete 125-request grid, 10,500 patterns
used 125,023 field products. There were 4,654
nonsquare failures, 5,689 out-of-box failures,
155 nonunit denominators and nine second-stage
failures. Some second-stage failures are also
counted among field or width failures. The number
of unit witnesses was zero. Increasing the digit
bound to \((\ell-1)/2\) on degrees two and four
gave zero unit solutions in 2,500 patterns.

The additional small search found eight solutions
in 6,968 attempts. All occur at exponent five,
\(m=4,\ i=1,\ j=2\), on seven distinct pairs of
candidate and argument. For \(k=1,4,7,13,16,19,25\)
these have \(d=2k+3\) or \(2k+5\), with
\[
              16d=(32k-1)+(8\pm1)^2 .
\]
Thus the roots are \((8\pm1)/4\) up to sign.
The second solution at 31 gives the same root up
to sign. At the target exponent the same integer
identity would require a large argument. More
generally a two-shift answer with fresh \(d\)
is already covered by the [sparse exclusion](quotient_lift.md).
These hits supply no evidence for selection at
large size.

## Target budget and decision

For the power-of-two solver select
\(\ell=1\bmod4,\ (C/\ell)=-1\). Since \(C\) is
positive and nonsquare the two public characters
are independent, and neither has support on a
prime factor of a TF28 position. The necessary
hidden even signs remain independent of both public
masks for any pair of positions. Use the [same
pair coupling](root_real.md) with the [odd and
even character bound](root_radix.md), under Dirichlet
GRH. For two candidates the conductor logarithm
is at most \((2(n+28)+64)\log 2\), within the
\(10^{-19}\) bias allowance. Atoms below \(2^{159}\)
are charged separately using \(w(t)\le t\). The
raw prime weight there is bounded by
\(134(2^{159}/X)^2/0.123\) after normalization.

Use a shared stream of 1,024 primes and independent
lazy orders. At rank two, require 128 accepts per
position. With mean at least \(1024(1/4-10^{-19})\)
the Chernoff exponent exceeds \(46\log2\).
Expected raw location per reached probe is at most
eight on the accepted-count event. Reusing the
2.009 cap and a raw cap of 32 per visited position,
the conditional Bernstein exponent exceeds 27,447.
The [price check](root_mixed_price.py) gives
supply 0.50894845 at 4,737,467 positions,
overrun 0.00519279, false pass 0.00110305,
shortage below \(6.74\cdot10^{-8}\), and setup
risk below \(1.52\cdot10^{-14}\). The conditional
chance floor is **0.50265255**, requiring an
always prime-correct solver at **2.156382 seconds
per reached root** through checking and fallback.
This retains the original 20 supply moments,
76 reserved days, all lookups, candidate generation,
two full proof paths and historical throughput.
The stream gets 60 seconds plus 0.1 ms per raw
check. The result is a price for a missing solver.

The diagnostic at seed 20261216 used 17,772
proposals and 2,513 strong tests for 32 short
probable primes in 0.13368 s. Short preparation
took 0.000153 s and 512 raw checks took 0.00661 s.
The filter accepted 80 positive and 58 negative
requests. No primality labels were used at these
16 target-exponent arithmetic positions.

For \(m=2^{20}\) one field element at full
precision occupies 25,165,824 bytes. Direct powering
to \((\ell^m-1)/2\) has roughly 201 million bits
of exponent at 192 bits. With Frobenius doubling,
a successful root takes the binary chain length for
\((\ell-1)/2\), plus 40 products and three final
products including verification. The diagnostic
range is 315 to 336, mean 325.109, plus scalar
work, data motion and 40 Frobenius actions. At
the optimistic proxy of 6.6899224 ms per product
one and two successful roots would cost 2.175 and
4.350 seconds. A packed convolution has 423,624,704
input bits, so this proxy needs independent measurement.
Two roots would need an average below 3.317 ms per
product before other work. Failure before the second
root can save that call.

For the tower, at most five half-products per
internal node with unsigned coefficient width
\(384+j\) at length \(2^j\) give a total input-length
proxy of \((5m/2)\sum_{j=0}^{19}(384+j)=20{,}630{,}732{,}800\)
bits per root, about 62.105 target lengths. This
omits up to 1,048,576 scalar root and inverse calls
per root, coefficient reductions, transfers,
verification and transform overhead. There is
no calibrated time credit for that proxy.

Even **one** separate packed vector write for
every positive difference costs 41.23 seconds
at an ideal 320 GB/s. All \(m-1\) signed differences
cost 82.46 seconds. A fixed difference with 16
groups has only 1.26 ms of such writes but 134.77 ms
available per group if all are tried. These lower
costs apply to literal materialization. They leave
open a way to predict the useful difference or
screen it without writing a full vector.

~~~sh
/usr/bin/time -l nice -n 15 python3 -B root_mixed.py
/usr/bin/time -l nice -n 15 python3 -B root_mixed_check.py
/usr/bin/time -l nice -n 15 python3 -B root_mixed_local.py
/usr/bin/time -l nice -n 15 python3 -B root_mixed_bits.py
/usr/bin/time -l nice -n 15 python3 -B root_mixed_tower.py
/usr/bin/time -l nice -n 15 python3 -B root_mixed_price.py
/usr/bin/time -l nice -n 15 python3 -B root_mixed_dyadic.py
~~~

Apple M4, Python 3.14.6 and NumPy. Final runs used
1.23, 0.79, 0.47, 0.29, 0.62, 0.28 and 0.18 CPU
seconds, respectively, with under 58 MiB peak RSS.
The initial local check had assumed all formal
gaps positive. It was corrected to allow \(w=-1\)
in the small grids with more slots than exponent.
Earlier runs added 1.69 CPU seconds plus scratch
tests and agent work. No GPU or Colab use, target
modular powers or ranking holdouts.

Keep the uniform estimate of 4,617,173 paths plus
an independent replay, **325,150 T4-years** for
50% before overhead. The open issue is choosing
a usable word while preserving the hidden test.
The next experiment should force the first field
root to be a known short monomial or binomial
times a common factor. Require an actual construction
of the other digits, and check whether forcing the
first root makes every composite pass automatically.
