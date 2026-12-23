# One scalar at the dyadic index

## Protocol · 2026-12-16

The [sign experiment](cubic_sign.md) needs a scalar
period from a minority sign. The prime-researcher
agent suggested using the trace equation for square
classes as an independent scalar target. Write
\(\alpha_i=U_i-a,\ \beta_i=\alpha_j\alpha_k\),
\(D=-g(a), A=3(a^2-m), B=-3aD\), and
\[
 h(z)=z^4-2Az^2-8Dz+A^2-4B,\qquad
 T_j=\sum_{h(z)=0}z^j .
\]
For a prime \(p\) where \(g\) splits, test whether
\(T_{p+1}\) is \(4A\) at equal signs and
\(8\beta_i-4A\) at a minority \(i\). Recover \(U_i\)
and verify it directly. Include any coincidences
between the equal and mixed outputs. If they occur
at good primes, bound their frequency or provide
a deterministic correction. Check the projective
quartic discriminant and exceptional moduli.

* At every shift on the previous 114 good split
  controls compare independent powers in the cubic
  with power sums of the quartic. Verify the scalar
  conversion by direct root enumeration. Test also
  the regular nonsplit primes, including possible
  accidental successes. Use all 16 fields over
  the 25 TF64 inputs and all adjusted queries on
  the fixed 20-challenge bank. Compare scalar and
  vector forms with the same fixed shifts 0 through
  7, TF997, uniform and the earlier torus timings.
  Record failures on composites separately and verify
  every claimed root. Reuse the two-attempt schedules
  in the previous price analysis as applicable.
* Compute \(T_{k2^n}\) by Graeffe squaring of the four
  roots and a small-index recurrence, comparing with
  a second implementation from the quotient by \(h\).
  Track the exact multiplication count and whether
  any invariant removes the \(n\) iterations. Test
  the zero-shift specialization
  \(h(z)=(z^2+3m)^2-8mxz\). Try transforming the
  rational generating function into a single
  hypergeometric sum or another trace with a closed
  evaluation at the dyadic index. Charge all costs
  and any extraction of a scalar.
* Investigate a shortcut combining the sign detector
  with checks using only fixed arithmetic and the
  known \(k2^n=1\bmod N\). A rational result equal
  to \(T\) must provide the scalar at mixed primes.
  Determine which height or branch obstructions
  survive. Examine the product of the quartic roots
  and any recurrence structural degeneracy before
  further computation. No target powers or new
  holdout work.

### Formulas to test before measurement

Let \(s,b,c,d\) be the elementary symmetric
functions of the four current roots. Update all
four under squaring and compute the trace at the
remaining small index by the Newton identities.
At \(a=0\) normalize \(W=z^2/A\). Then
\[
 (W-1)^4=CW,\qquad C=64D^2/A^3=-64x^2/(27m).
\]
The product of the four \(W\)'s is one. For a
prime \(p\) and \(L=(p+1)/2\), compare the normalized
sum with
\[
 4+\sum_{r=1}^{\lfloor L/3\rfloor}
 \frac Lr\binom{L+r-1}{4r-1}C^r.
\]
Allow \(A^L=A(\frac Ap)\) on a prime. At a mixed
zero shift test whether the desired depressed cubic
root is \(Y=(T_{p+1}-4m)/(8m)\). Try identifying
the resulting polynomial or a lower-degree version
restricted to the admissible parameters. Establish
a support or degree obstruction if possible.
Use all \(C\bmod p\) at every earlier prime for
the normalized recurrence, separately from the
16-field comparisons. Compare ordinary and normalized
doubling at the zero shift.

For general shifts test whether \(T=4A\) also occurs
at mixed signs exactly when the minority root is
\(-2a\). Try that scalar by direct substitution
before counting a miss. Use \(g(a)=0\) as a direct
hit, and guard denominators by gcd. Compare with
actual powering modulo the quartic for all small
prime shifts, and with the previous sign method on
the fixed bank. Report both the unguarded ambiguity
count and the corrected root results.

### Before the finite parameter test

At a prime \(p=7\bmod24\), consider every
\(C\bmod p\) for which \(V^3-V^2=C/64\) splits with
distinct roots. The agent predicts precisely
\((p-7)/6\) such values, \((p-7)/24\) equal-sign
and \((p-7)/8\) mixed-sign cases. Check the parameter
\(r\) giving the roots
\((r(r+1),r+1,-r)/(r^2+r+1)\) and the pair of
Legendre signs of \(r,-1-r\). Compare the normalized
trace to each root and to the branch of the formal
power series with constant term one. Verify the
infinite coefficient identity through 32 terms by
exact fractions. Use every such prime up through
511. Test a rational-circuit degree bound with
arbitrary preparation independent of the input.

For a challenge with label zero write \(D\) for the
adjusted Eisenstein numerator. Multiply by \(B^3\)
with \(B=1+t\sqrt{-3}\) to preserve every local
label while randomizing the zero-shift parameter.
At a split prime test uniformity of the admissible
\(C\)'s, accounting for the omitted projective point
and singularities. Try eight cheap rotations using
\(B_i=1+i\sqrt{-3}\) after a single common random
twist, removing ratios which are sixth roots of unity.
Keep the first eight nonnegative parameters meeting
the disjointness condition. Check the joint character
estimate and earlier retry price. On the same primes
use the first split field in the 16-field list when
available and all affine \(t\). Include one direct
check that the rotated solution maps back to a
root for the original challenge or prove that its
verification alone implies the same exclusion.
Distinguish the cost of computing a scalar at a large
random parameter from short fixed parameters.

## Exact scalar extraction

Use \(m=D_0\bar D_0\) for the conductor, reserving
\(D=-g(a)\) for the shifted norm. In the regular case
choose square roots \(b_i=\sqrt{\beta_i}\) with
\(b_0b_1b_2=D\). The four sums \(\sum\epsilon_i b_i\)
with \(\prod\epsilon_i=1\) give precisely the roots
of \(h\) by expansion. Pairing their differences gives
\[
 \operatorname{disc}h=2^{12}\prod_{i<j}(\beta_i-\beta_j)^2
   =2^{12}D^2\operatorname{disc}g
   =2^{12}D^2\cdot81m^2y^2.
\]
At a good split prime Frobenius acts on \(b_i\)
by the sign of \(\beta_i\), positive at all three
coordinates for equal signs and positive only at
the minority index \(i\) otherwise. The four sign
rows have orthogonal columns, so summing each root
times its Frobenius image gives
\[
 T_{p+1}=4A\quad\text{or}\quad8\beta_i-4A,\qquad
 U_i=a+\frac{8D}{T_{p+1}+4A}\quad\text{in the mixed case}.
\]
This is the scalar proposed by the prime-researcher
agent. The two outputs can coincide at a mixed
shift exactly when
\(\beta_j+\beta_k=(U_i-a)(-U_i-2a)=0\).
Check \(-2a\) directly when the scalar is \(4A\),
and \(a\) first if \(D=0\bmod N\). Check the final
root in every case. A proper denominator gcd is
itself a composite certificate.

Run [python3 -B cubic_quartic.py](cubic_quartic.py).
Independent powers in the quartic and Graeffe updates
agreed in 26,720 shifts. Of 5,656 mixed cases, 67
needed the equality correction and 5,589 used the
fraction. The correction also gave 83 of the 1,772
equal cases a valid root; there were 342 direct
hits. No scalar passed on any of 18,950 nonsplit
shifts. On the reused 16 fields over the TF64 pool
there were 111/111 verified prime results in 162
traces and 28 failed composite substitutions.

For the seeded bank, eight attempts gave 380/380
prime roots in 522 traces and rejected the six
composites at their first trace. Through proof and
independent replay the run took 19.89 ms before
85.86 ms of common bank setup, versus 23.54 ms
for sign vectors and 24.14 ms for torus correction.
TF997 took 0.184 ms and uniform 0.119 ms. The three
root methods and TF997 all retained the 19 primes
alone. These short controls do not establish a
speed ratio at the target.

## Doubling and a single normalized parameter

The elementary symmetric functions \(s,b,c,d\) of
the current four roots update to
\[
 (s^2-2b,\ b^2-2sc+2d,\ c^2-2bd,\ d^2).
\]
This takes six products. At \(a=0\) the quartic is
\((z^2+3m)^2-8mxz\). The four \(W=z^2/A\) satisfy
\[
 (W-1)^4=CW,\qquad C=-64x^2/(27m).
\]
For regular \(C\), the product of the roots is one.
Start the update at \((4,6,4+C,1)\) and use four
products per step. With \(L=(p+1)/2\), define
\(H_p(C)=\frac14\sum W^L\). At primes
\(A^L=A(\frac Ap)\), and
\((\frac Ap)=(\frac Cp)\) since \(C=64D^2/A^3\).
Consequently \(w=(\frac Cp)H_p(C)=T_{p+1}/(4A)\).
In the mixed case
\[
 Y=(T_{p+1}-4m)/(8m)=-(1+3w)/2,\qquad
                C=8(w-1)(w+1)^2.
\]
The two signs for \(w=\pm H_p(C)\) can both be
tested with the same two products \(H_p^2,H_p^3\).
This avoids computing the large Jacobi symbol.
At a regular zero shift there is no coincidence
since \(U_i=0\) would imply \(x=0\bmod p\).

The cost before the final index \(k\) is still
1,328,771,224 products versus 1,993,156,842 for
ordinary doubling. At the historical price these
are about 103 and 154 T4-days per trace respectively,
before verification, setup and the final small-index
power. The [increasing retry schedule](cubic_sign.md)
allows only 1.25933 seconds **including** those costs.

### Why a rational jump over the integers is restrictive

For a zero-shift field with the projective \(A_4\)
group, the four \(W_i\) have no multiplicative
relation modulo torsion other than their product.
The resolvent action on the four sign sums is the
usual transitive \(A_4\) action. Squaring is injective
on them since the linear term of \(h\) is nonzero
and no root vanishes. The rational span of all
exponent relations is stable. The degree-four
permutation representation is doubly transitive,
so the sum-zero complement is irreducible. Any
further relation would make every root torsion.
Four complex unit numbers summing to 4 would all
be 1, excluded by \(C\ne0\).

It follows by the nondegenerate Skolem–Mahler–Lech
theorem that every nonzero Laurent polynomial in
the first three roots raised to \(t\) vanishes for
only finitely many positive integers \(t\). Indeed
the distinct monomials give exponentials with
nontorsion ratios. The remaining root is determined
by the product. This holds also along \(t=k2^j\),
so this orbit and every infinite subsequence are
Zariski dense in the three-dimensional torus. Its
elementary symmetric map is finite and dominant
onto the three free coordinates.

For a fixed \(J\)-step jump the new trace is monic
of degree \(2^J\) in \(s\) by the Newton recurrence.
A rational formula correct on infinitely many
positions in this orbit must agree identically.
After \(M\) variable multiplications or divisions
the common-denominator degree is at most \(2^M\),
even allowing linear combinations. Thus \(M\ge J\),
also for any fixed finite set of branches. This
agent-derived obstruction concerns characteristic
zero jumps; it does not rule out a calculation
specific to the final modulus.

## The hypergeometric expression and the split grid

Taking the logarithm of
\(\prod(1-W_i z)=(1-z)^4-Cz^3\) gives
\[
 H_p(C)=1+\sum_{r=1}^{\lfloor L/3\rfloor}
 \frac{L}{4r}\binom{L+r-1}{4r-1}C^r.
\]
The finite formula matched 1,715 parameter/prime
cases through 127, with all 315 coefficients
nonzero. In this range of indices \(L\) can be
replaced by \(1/2\bmod p\) in the coefficients.
Over the rationals the resulting infinite series
\(H\), with constant term one, satisfies
\[
 [C^r]H=\frac1{2r+1}\binom{r+1/2}{4r}
 =\frac{1}{2r\,64^r}\binom{-2r-1/2}{r-1},\qquad
 64H^4(H^2-1)=C.
\]
For \(r\ge1\) the second expression follows by
cancelling the factorial products; the equation
follows by Lagrange inversion on \(H^2-1\).
In particular the algebraic expression itself
requires a cubic branch. Direct substitution of the
truncation into the infinite equation worked only
twice on the 476 good split parameters below.

For \(p=7\bmod24\) and \(q=(p-1)/6\), a good
split parameter means \(V^3-V^2=C/64\) has three
distinct roots. In the period setting they are
\(V_i=1-U_i^2/(3m)=-\beta_i/(3m)\); their signs
differ from the \(U_i\) signs by one common sign.
At a mixed parameter \(w=2V_i-1\) for the minority
coordinate. At equal signs \(w=1\).
For a direct parametrization take \(r=V_0/V_1\),
\(d=r^2+r+1\), and
\[
 (V_0,V_1,V_2)=\frac{(r(r+1),\,r+1,\,-r)}d,\qquad
 C=-64r^2(r+1)^2/d^3 .
\]
The formula follows from the elementary symmetric
functions \(1,0,C/64\) and also constructs a split
period form by taking \(x=1,\ m=-64/(27C)\) and
\(U_i=-1/(3V_i)\). Each parameter occurs six times.
Exclude \(0,-1,1,-2,-1/2\) and the two roots of
\(d\). The equal case requires both \(r\) and
\(-1-r\) to be squares. The two-shift correlation
gives \((p+1)/4\) such pairs before excluding
\(1,-2,-1/2\) and the two \(d\)-roots. The first
three fail the condition because 2 is a square
and \(-1\) is not, and both \(d\)-roots pass since
cube roots of unity are squares. Thus exactly
\((p-7)/24\) parameters are equal and
\((p-7)/8\) mixed.

**Exact interpolation degree.** The agent derived
a sharper statement for \(p\ge31\). Set \(X=27C/64\)
and let \(\omega\) be a primitive cube root. The
fraction \(z=(r-\omega)/(r-\omega^2)\) gives
\(X=z^3+z^{-3}-2\) by substitution. The good
values are therefore the roots of
\[
 P(X)=U_{q-1}(1+X/2)
     =\sum_{i=0}^{q-1}\binom{q+i}{2i+1}X^i,
\]
where \(U_j\) here denotes the Chebyshev polynomial
of the second kind. Indeed \(z^3\) runs through
the group of order \(2q\) excluding \(1,-1\),
with inversion giving the same \(X\).
The top coefficient of \(H_p(64X/27)\) is
\(a_q=L(64/27)^q\). Substituting \(q=-1/6\bmod p\)
in the next two coefficients gives ratios
\(-55/192,4301/9216\) to \(a_q\). The two coefficients
below the monic leading one of \(P\) are
\(-7/3,65/9\). Polynomial division leaves leading
coefficient \(-2027a_q/1024\) in degree \(q-2\).
It cannot vanish since 2027 is prime and
\(11\bmod24\). Thus even on the split grid the
minimum polynomial degree of the normalized finite
trace is **exactly \((p-1)/6-2\)**.

### Randomizing the zero shift

Multiply the adjusted numerator \(D_0\) by \(B^3\)
where \(B=1+t\sqrt{-3}\). Check that the norm of
\(B\) is a unit. Every local cubic label is preserved.
Accordingly any verified root for the rotated cubic
implies the same necessary local label constraint
used for the [pivot cost tail](cubic_moment.md).
There is no need to recover the original scalar to
use the screen.

At a target prime write \(z=D_0/\bar D_0=v^3\)
in a chosen split coordinate. Let \(b=B/\bar B\).
The projective \(t\)'s excluding the two singular
points run bijectively through the units \(b\);
affine \(t\) omits \(-1\). Now
\[
 C=-64(2+zb^3+(zb^3)^{-1})/27.
\]
The two exceptional values \(zb^3=\pm1\) have
three preimages each and direct depressed roots
\(2\) or \(-2\). Every good split \(C\) has six
preimages, since inversion is the only remaining
ambiguity after cubing. Hence the preceding finite
counts apply directly to a random twist.

One starting word suffices for eight rotations per
challenge. After \(B\) multiply by \(B_i=1+i\sqrt{-3}\)
for \(i=0,2,3,4,5,6,7,8\), with \(b_i=B_i/\bar B_i\).
No pair of the quotients \(b_i/b_j\) is a sixth
root of unity. This is checked by the real and
imaginary coordinates of \((B_i\bar B_j)^3\);
their small nonzero norms exclude collisions at a
target prime. Write \(u=\omega^j vbb_i\) at a
given rotation. For the new numerator \(D'\),
\(U_j=\bar D' u(u+1)\). The signs therefore differ
from the three signs of \(1+\omega^j vbb_i\) by
one common sign, as \(\omega\) is square.
All translated linear factors for different rotations
are disjoint. The same Weil majorant gives at most
\(4^{-b_*}+(2b_*-1)/\sqrt p+O(1/p)\) for \(b_*\)
attempts. Explicitly, adding two nonunits and up
to \(6b_*\) exceptional preimages costs at most
\((2+6b_*)/p\) on affine \(t\). Together the errors
are below \(2^{-128}\) at the target. This realizes
the previous retry bound using only the normalized
zero-shift trace.

Forming \(B^3\) requires \(t^2,t^3\) and linear
operations. The short rotations can be precomputed.
One full modular inverse of a common unit norm and
the needed products, reduction of the shared random
word, gcds, scalar calculation and verification must
all fit the quoted time. Even two products for the
two sign checks consume 0.01338 modeled seconds.
No estimate treats the inversion as free.

### Limits of uniform rational and quadratic-sign computations

For a rational output \(V(C)\) of degree \(d\),
clearing \(V^3-V^2=C/64\) gives a nonzero polynomial
of degree at most \(3d+1\). The rational-function
identity is impossible because the pole order at
infinity of \(V^3-V^2\), if positive, is a multiple
of three. Thus a circuit covering the mixed grid
with \(b\) binary decisions including the sign
choice and \(M\) products or divisions must have
\(2^b(3\cdot2^M+1)\ge(p-7)/8\).

There is also a bound for predicting only whether
the signs are equal. Grant arbitrary preparation
independent of a fresh uniform good split \(C\).
Query \(b\) adaptive binary Legendre signs of
rational functions of \(C\) computed with a total
of \(M\) multiplications or divisions along a path.
Count zeros and poles as exceptional guesses for
free; a formally zero query is constant. At each
leaf write the generic indicator as a product of
\(b\) half-sums. Its expansion in sign products
has coefficient one-norm one. Multiply by the
centered equal indicator
\[
 I-\tfrac14=\tfrac14\left(\chi(r)+\chi(-1-r)
                          +\chi(-r(r+1))\right).
\]
Every resulting character is nontrivial as a
function of \(r\). At 0 and \(-1\), \(C(r)\)
has zeros of order two, so its rational pullbacks
have even valuations there. At least one twist
valuation is odd. Clearing denominators gives a
polynomial of degree at most \(12b2^M+2\), and
the Weil error is at most \((12b2^M+1)\sqrt p\).
Charge another \(7+12(b+M)2^M\) sites for exclusions,
zeros, poles and intermediate divisions per leaf.
Predicting equal on a leaf improves on always saying
mixed by at most twice the absolute centered
correlation plus the exceptional mass. For
\(p>2^{n-1}\), \(M\le10^6\) and
\(b\le166096203-M\), summing the leaf bounds gives
advantage below \(2^{-128}\) over **75% accuracy**.
For instance the combined bound is below
\(2^{b+M+34-(n-1)/2}\). Arbitrary bit operations
on the raw twist, a fixed small bank or numerical
advice depending on \(C\) are outside this result.

### Reproduction and impact

[python3 -B cubic_quartic_twist.py](cubic_quartic_twist.py)
checked the formal equation through degree 32 and
all 476 good split parameters on 13 primes through
511. There were 119 equal and 357 mixed cases.
All 12 nonempty grids matched the vanishing polynomial
and the leading interpolation coefficient by independent
Lagrange summation. All 2,142 mixed twists recovered
a root, with 72 degenerate twists. Four small primes
had rotation collisions. At the other eight usable
primes, all 64 joint bounds held and no run of
eight missed among 2,544 starts.

Apple M4, Python 3.14.6, NumPy. Two final runs used
1.10 CPU seconds, 1.20 summed wall seconds and peak
RSS below 35 MiB. An initial run before adding
interpolation checks used 0.24 CPU seconds. No GPU,
Colab, new holdout or target powering. The actual
uniform median remains 325,150 T4-years.

### The oriented binomial section

In the Chebyshev parametrization the oriented
coordinate \(t=z^3\) is available as
\(-D_0/\bar D_0\) or its inverse in the quadratic
algebra. The reviewer's signed
trace \(G=(\frac Cp)H_p(C)\) equals the residue-one
section of \((1+Z+Z^2)^L\) at \(Z^3=t\), and hence
\[
 G=-(t-1)\left(\frac{t-1}p\right)
   \sum_{j=0}^{q-1}\binom{3q-1}{3j+1}(-t)^j.
\]
Indeed let \(u=\chi(r),v=\chi(-1-r)\). Pair-product
signs give \(G=uvV_0+vV_1+uV_2\), or
\[
 G=-[r^L+(-1-r)^L+(-r(r+1))^L]/d.
\]
With \(a=z-1,\ b=z\omega^2-\omega,\ c=z\omega-\omega^2\),
we have \(r=b/a,\ -1-r=c/a,\ d=-3z/a^2\).
Since \(a^{2L}=a^2\), the expression becomes
\(((ab)^L+(ac)^L+(bc)^L)/(3z)\).
Now \(bc=z^2+z+1\), and rotation by \(\omega\)
gives the other products with phases cancelling
the denominator rotation since \(L=1\bmod3\).
Thus \(G=\frac13\sum_{Z^3=t}(1+Z+Z^2)^L/Z\).
Replace the trinomial by \((t-1)/(Z-1)\) and use
\((Z-1)^{-L}=(Z-1)^{L-2}\). Filtering gives the
displayed binomial section since \(q\) is odd.
Both formulas agreed on all 952 orientations.
The updated twist run took 0.39 CPU seconds and
0.95 seconds wall at under 35 MiB peak RSS.

All remaining coefficients are nonzero. Even granting
the prefactor for free, a rational function with both
degrees at most \(q-2\) cannot give the residual sum
on all \(2q-2\) good \(t\)'s. Clearing the denominator
would force a nonzero polynomial of degree at most
\(2q-3\) to vanish there. The sign-comparison bound
also survives granting this orientation. Each
\(f(t)\) pulls back with the same valuation at
\(r=0,-1,\infty\), the three unramified preimages
of \(t=1\). Each nontrivial twist has odd valuation
at exactly two of these points, so the character
cannot become trivial. The pullback degree is now
three instead of six, with the same numerical bound.

## A folded scalar giving two certificates

Put \(h=(q-1)/2=(p-7)/12\), \(\ell=3h+1=(p-3)/4\),
and \(B_j=\binom{3q-1}{3j+1}\). The oriented binomial
sum \(S(t)\) has \(B_{q-1-j}=B_j\), hence
\[
 S(t)=t^h R(X),\qquad
 R(X)=(-1)^h\left[B_h+\sum_{j=1}^h(-1)^jB_{h+j}
                 (t^j+t^{-j})\right].
\]
The parenthesized powers are polynomials in \(X+2\)
by the quadratic recurrence. Thus the degree is
\(h\), and no rational function with both degrees
less than \(h\) agrees on all \(2h\) split \(X\)'s
by clearing its denominator. Since \(X=(t-1)^2/t\)
and \(\chi(t)=-\chi(C)\), the **square** of the
signed trace needs only base-field arithmetic:
\[
 Q=G^2=-X\chi(C)R(X)^2 .
\]
Here \(t^q=\chi(t)\) since \(t\) is a cube. This
removes the need for the sign of \(t-1\) or a
computed quadratic orientation.

The agent also obtained a shorter formula. For
\(Z^3=t\), put \(J=(Z-1)^2/Z\), so
\(J(J+3)^2=X\). Filtering the three values of
\(Z^{-\ell}(Z-1)^{2\ell}\) on exponents divisible
by three gives \(R=-\sum J^\ell/3\). Extracting
the \(\ell\)-th power sum from
\(-\log((1+3u)^2-Xu^3)\) now gives
\[
 F(C)=\sum_{j=0}^{h}
       \frac{\ell}{\ell-j}\binom{\ell-j}{2j}
       (-C/64)^j,\quad
 R=-\tfrac23(-3)^\ell F(C),\quad
 Q=\frac{C\chi(C)F(C)^2}{16}.
\]
The last step uses \((-3)^{2\ell}=-1/3\bmod p\).
In the mixed case
\(G=C/[8(Q-1)]-1\), since \(C=8(G-1)(G+1)^2\).
For equal signs \(G=1\).

**A second certificate survives even equal signs.**
On this grid \(G\) cannot vanish. A zero would
force the minority \(V_i=1/2\), giving \(C=-8\).
But \(1/2\) is a square at \(p=7\bmod24\), while
the minority sign must be \(\chi(C)=\chi(-8)=-1\),
a contradiction. Thus \(F\ne0\) and
\[
                     (4G/F)^2=\chi(C)\,C .
\]
This gives a signed square-root certificate even
when the cubic selector fails to split the signs.
Conversely when checking a proposed scalar on an
unknown modulus, one can verify \(G^2=Q\) directly
and require \(F\) to be a unit. A mixed claim also
needs the checked cubic relation, with the same
choice of sign everywhere. The existence of a signed
square root can then be charged on every attempt.

The final [finite check](cubic_quartic_twist.py)
verified the folded polynomial, shorter sum,
squared trace and all 952 signed roots. The agent
independently verified the trace reductions on
the same 714 mixed and 238 equal orientations.
The final script used 0.54 CPU seconds and 1.99
seconds wall, under 35 MiB peak RSS. A previous
folding check added 0.49 CPU seconds. The remaining
degree is still \((p-7)/12\); no fast scalar
evaluation has been demonstrated.

For another representation bound write \(f_j=[C^j]F\).
Its consecutive ratio is
\[
 \frac{f_{j+1}}{f_j}=
 -\frac{(\ell-3j)(\ell-3j-1)(\ell-3j-2)}
 {64(\ell-j-1)(2j+1)(2j+2)}.
\]
If \(F=A/B\) as a polynomial identity with
\(\deg B=d\le h\), the coefficient of degree \(j+d\)
in \(BF\), divided by \(f_j\), is a sum of initial
products of this ratio. Clearing the \(d\) denominators
gives degree at most \(3d\) in \(j\). It is nonzero
at \(j=h\) since the first ratio vanishes there,
all denominators through \(h+d-1\) are units, and
the constant term of the sum is the leading coefficient
of \(B\). Thus at most \(3d\) of the \(h-d+1\)
tested coefficients can vanish. This gives the
agent's bound \(4d+\#\mathrm{supp}(A)\ge h+1\).
In particular a sum of \(d\) shifted finite geometric
series of unit stride gives denominator degree at
most \(d\) and numerator support at most \(2d^2\).
This excludes short representations of that kind.

On the specified primes \(\chi(C)=\chi(m)\) since
\(-3\) is square. Using \(U_i=-x/(3V_i)\) gives
a final mixed-root formula without any long division,
\[
            12xU_i=-4x^2\chi(m)F(C)^2-27m .
\]
For a fixed short argument this uses only the small
denominator \(12x\). The same expression gives zero
on equal signs, so verification in \(g\) is necessary.
The coefficient ratio above also identifies \(F\)
with the truncation of
\({}_3F_2(1/4,7/12,11/12;1/2,7/4;-27C/256)\)
through \(h\), since \(h+7/12=p/12\).
The next test is the [joint signed-root price](signed_root.md).
