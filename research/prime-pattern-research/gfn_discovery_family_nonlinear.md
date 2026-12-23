# Nonlinear maps with a free linear parameter

## Protocol · December 21, 2026

The [affine comparison](gfn_discovery_family_gap.md) leaves
nonlinear choices of the cyclotomic numerator and denominator
open. Vary an integer parameter t on a family of lines
\(U(z)+tV(z)\), allowing arbitrary polynomial dependence on
the other inputs z. Also examine projective inputs
\(sU(z)+tV(z)\), and multilinear maps of several independent
projective inputs. A singular fiber might avoid all the
cyclotomic roots. A regular affine fiber can still omit a
root direction.

Freeze the same positive target height at \(2^{340000000}\),
maximum coordinate at least two, and index \(m>2\) within each
comparison. For polynomial families require two primitive
points of distinct target values on one fiber. For projective
multilinear maps allow those points anywhere. Give the
restriction, coordinate primitivity and common sieve through
\(Q=2^b\) for free. Measure the product of local survival
ratios on complete periods beyond Q against
\(\Phi_m(t,1)\), as in the affine comparison.

Test whether the product can exceed 1.01 for \(b\ge32\),
up to total degree \(r=2^{17}\) in z or \(r+1\) projective
slots. Reject a 1% gain by this mechanism only if the
simultaneous upper bound is below 1.01. Report the caps
at 32, 46, 81 and 83 bits, including the ordinary bilinear
case. Derive a separate exact count for projective bilinear
maps and compare the single base strip and five-factor
octet constraints with those of the general model.

Before using any estimate, compare order-based counts with
direct homogeneous polynomial evaluations at all primes
through 43 prime to m, first for \(m=2^{i+1},3\cdot2^i\)
at \(i=1,2\), then at \(i=3,4,5\). Include singular fibers,
fixed omitted roots, collapsed output, all possible sizes
of the singular matrix pencil and projective base points.
Check a third projective slot through prime 13. Require
exact agreement on the counts and no failed inequalities.
At \(m=4,q=5\), require the diagonal product map to achieve
the bilinear lower hit bound, and check for positive lift
when zeros of an input are allowed. These are deterministic
identity checks. No historical ranks, fitted parameters,
candidate labels or GPU runs enter this comparison.

### Refinement after the first replay

An independent review suggested using the exact progression
spacing and bounding the primitive height-two case by Möbius
inversion. Also tighten the two-point determinant bound.
Keep all endpoints, degree cutoffs and the original gate.
Before reporting the revised bounds, test both signed
height-two evaluations by recursive division at every index
from 3 through 256 and compare the first 32 admissible
progression positions past 1,024 with the telescoping estimate
using exact rational sums. These checks need no prime labels.

## Result

Past a common 32-bit sieve the maximum residual multiplier
is **1.00817777** for the affine chart and **1.00528111**
for the projective case. This includes projective multilinear
maps on as many as 131,073 inputs. The uniform bounds reject
a 1% gain through these complete-period corrections.

For each prime use independent uniform input residues and
condition on the raw output pair being nonzero modulo that
prime. Require integer outputs to be primitive. Homogeneous
input pairs may equivalently be drawn from the projective
line whenever setting a pair to zero forces zero output.
Every nonzero direction then has the same number of
representatives. This deals with input and output primitivity
together. A common factor discarded by dividing the output
pair can change the local measure. Apply the argument to
the resulting map only if it still meets the hypotheses.

Compare finite products of the fractions escaping divisibility
by each prime beyond the common cutoff. All bounds hold for
every upper endpoint. Complete periods separate by the
Chinese remainder theorem. Interpreting the ratio as a prime
density ratio would require a further heuristic.

## Two small integers control the exceptional primes

Write \(F=\Phi_m(X,Y)\), \(d=\varphi(m)\), \(h=340000000\).
Let A and C be the two primitive output pairs, K their maximum
absolute coordinate, \(D=\det(A,C)\) and \(S=C-A\). Then
\(D\ne0\) since proportional primitive pairs agree up to
overall sign and d is even. Use the [height inequalities](gfn_discovery_family_gap.md#degree-and-height)
\[
 (\sqrt3 K/2)^d\le 2^h,\qquad
 |D|\le 2K^2,\qquad 0<F(S)\le(2\sqrt3 K)^d\le 2^{h+2d}.
\]
In fact \(d\le h\). At \(K\ge3\) this follows from
\(\sqrt3K/2>2\). At \(K=2\) the primitive point attaining
the maximum has coordinates 2 and \(\pm1\) up to exchange
and overall sign. In the Möbius product for \(F(2,\pm1)/2^d\),
each divisor k contributes \((1-(\pm1/2)^k)^{\mu(m/k)}\),
at least \(1-2^{-k}\) even for inverse factors. Consequently
\[
 \frac{F(2,\pm1)}{2^d}\ge
 \frac12\frac34\left(1-\sum_{k\ge3}2^{-k}\right)
 =\frac9{32}>\frac14 .
\]
This forces \(d<h+2\), and both h and d are even. No prime
\(q>Q\) divides m since this would force \(d\ge q-1\).
If any such q divides D then \(K>2^{15.5}\) forces
\(d<h/15\). Moreover \(|D|\le(8/3)2^{2h/d}\), giving
\(d\log_2|D|\le2h+3d/2\). These bounds use only the
two raw outputs, regardless of parameter or coefficient size.

Only \(q\equiv1\bmod m\) have roots. They have exactly d
projective root directions, the elements of order m in the
field, all finite. At such q the reference \(\Phi_m(t,1)\)
has hit probability \(d/q\). Even perfect avoidance at the
prime divisors of D contributes at most
\[
 L_D=\frac{2h+3d/2}{b(Q-d)}
\]
to the natural log of the survival ratio. Indeed each
contribution is at most \(d/(q-d)\) and there are at most
\(\log_2|D|/b\) such primes. Set \(L_D=0\) whenever D has
no prime divisor above Q.

## Polynomial dependence on the other inputs

Let U and V be pairs of integer polynomials of total degree
at most r in any number of variables z. Suppose A and C
arise at a common \(z_0\), either in the affine chart
\(U(z)+tV(z)\) or in the projective family \(sU(z)+tV(z)\).
Then \(\Delta(z_0)=\det(U(z_0),V(z_0))\) divides D.
At \(q\nmid D\) the polynomial \(\Delta\) stays nonzero
modulo q. Its zero set has fraction at most \(2r/q\)
by the polynomial zero bound. For clarity, a nonzero
polynomial of total degree j over the field vanishes on
at most \(j/q\) of uniform tuples. Induct on the number
of variables using the degree k in the last variable.
The leading coefficient vanishes on at most \((j-k)/q\)
of the other tuples and otherwise there are at most k roots.

At regular z the affine chart meets every direction once
except \([V(z)]\), and never produces the origin. The
only omitted hit can occur where \(F(V(z))=0\bmod q\).
Since \(S=(t_2-t_1)V(z_0)\), at \(q\nmid F(S)\) this
polynomial is nonzero and the fraction of offending z is
at most \(rd/q\). On the support of \(F(S)\) grant the
omission at every regular z. Counting only regular hits
and dividing by the whole input population gives a lower
bound for the probability after conditioning on nonzero
output. Therefore the affine hit probability H satisfies
\[
 H\ \ge\ \frac{d}{q}-\frac{3rd}{q^2}
                -\frac{\mathbf 1_{q\mid F(S)}}q .
\]
For the projective chart, a regular z sends all \(q+1\)
directions bijectively to the output line. The analogous
bound is
\[
 H\ \ge\ (1-2r/q)\frac{d}{q+1}
      \ \ge\ \frac{d}{q}-\frac{(2r+1)d}{q^2}.
\]
In both displays q is a contributing prime outside D.

### Projective multilinear maps need no shared fiber

Take any pair B of integer multilinear forms on \(r+1\)
two-coordinate blocks, each homogeneous of degree one in
every block. Choose the two target points anywhere. For
each \(q\nmid D\) there is some input slot where the two
coefficient vectors U,V have determinant that is a nonzero
polynomial in the other slots. The slot may depend on q.

To see this, take two tuples of independent formal variables
over the field. Replace the first tuple by the second one
slot at a time. Every intermediate B is a nonzero vector
over the rational function field because it is a renaming
of the variables of a nonzero polynomial pair. If all slot
determinants vanished identically, consecutive vectors
would be proportional. The determinant of the first and
last vector would vanish identically, contradicting the
two chosen outputs modulo q. With the resulting slot,
the projective estimate applies since U and V have total
degree r. One may sample all other blocks as uniform raw
vectors and the distinguished slot on the projective line.
Conditioning on nonzero output eliminates all zero blocks.

### Exact bilinear count

For two projective inputs u,v, write
\(B(u,v)=(u^\top Mv,u^\top Nv)\). Each output direction
\([x:y]\) corresponds to the matrix \(yM-xN\).
For rank two, one v for every u solves its bilinear equation,
giving \(q+1\) pairs. For rank one there is one u with
all v available, giving \(2q+1\). A zero matrix gives all
\((q+1)^2\) pairs and means that the two output forms are
dependent. This last case requires \(q\mid D\).

For independent forms let R be the number of rank-one
members of the pencil. The determinant is a homogeneous
quadratic, so \(R\in\{0,1,2,q+1\}\). Summing the preceding
counts over directions counts every nonzero output once
and each zero output \(q+1\) times. Hence there are exactly
R zero outputs. If J of the d root directions have rank
one, the conditional hit probability is
\[
 H=\frac{d(q+1-R)+qJ}{(q+1)^2-R}
    \ \ge\ \frac{d(q-1)}{(q+1)^2-2}.
\]
For \(R=q+1\) the probability is \(d/(q+1)\) since J=d.
For \(R\le2\) the minimum occurs at \(R=2,J=0\).
The diagonal product \((u_0v_0,u_1v_1)\) realizes it,
since neither coordinate axis is a root. The missing
fraction compared with \(d/q\) is less than \(3d/q^2\).
The diagonal example also shows why conditioning on
nonzero output matters even for primitive input pairs.

## Uniform tail and height dependence

Use \(\log((1-H)/(1-d/q))\le(d/q-H)/(1-d/q)\).
The contributing primes have spacing at least \(2d\). For
even m use \(d\le m/2\). For odd m the odd primes must
be 1 modulo \(2m\). Thus a telescoping bound applies
\[
 \frac{d}{q(q-d)}
 \le \frac1{2q-3d}-\frac1{2q+d},\qquad
 \sum_{q>Q,\ q\equiv1\bmod m}\frac{d}{q(q-d)}
 \le T(d,Q)=\frac1{2Q-3d}.
\]
Indeed the difference is \(d/(q(q-d)-3d^2/4)\), and
the next positive term is at most the preceding subtracted
term in magnitude. Adding the possible
omission at divisors of \(F(S)\) gives the log bounds
\[
 L_{\rm aff}=L_D+3rT(d,Q)+\frac{h+2d}{b(Q-d)},\qquad
 L_{\rm proj}=L_D+(2r+1)T(d,Q).
\]
Maximize each over the two cases for D, taking \(d=h\)
when \(L_D=0\) and \(d=\lfloor h/15\rfloor\) otherwise. The expressions
increase with d and r and decrease with b. The [replay](gfn_discovery_family_nonlinear.py)
uses exact fractions and \(e^L-1\le L/(1-L)\).

| b | Affine r=1 | Projective r=1 | Affine r=131,072 | Projective r=131,072 |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 8.12497e−3 | 5.25002e−3 | 8.17777e−3 | 5.28111e−3 |
| 46 | 3.39620e−7 | 2.20578e−7 | 3.42414e−7 | 2.22440e−7 |
| 81 | 5.61326e−18 | 3.64573e−18 | 5.69457e−18 | 3.69994e−18 |
| 83 | 1.36950e−18 | 8.89469e−19 | 1.38983e−18 | 9.03021e−19 |

Entries are upper bounds on the **fractional excess** over
unit multiplier, rounded upward. They are uniform bounds
on a model quantity, with no statistical interval.

## Two physical specializations

For the [single base strip](gfn_phi6.md#supply-and-cost)
take \(N=B^{2^{23}}+1\), so \(m=2^{24}\). Write
\(B=a(z)+t\,b(z)\) with b of degree at most one. If
one fiber contains 18 distinct bases in the strip, the
absolute nonzero step there is at most
\(71803474176/17<2^{32}\). For a cutoff of 46 bits,
two distinct bases suffice. Thus \(b(z)\) cannot vanish
identically modulo any prime above the respective cutoff.
At most \(1/q\) of the z are exceptional, and at every
other z the base runs uniformly through the field. The
omitted direction is infinity, never a root. The log
gain is at most \(T(2^{23},Q)\). This is a conditional
claim about such base generators, with no assumption
that all implementations have a long fiber.

The [octet construction](gfn_aligned_octet_supply.md#protocol-before-the-first-candidate-screen--december-21-2026)
uses \(B=512x_1x_2x_3x_4x_5\), exponent \(2^{21}\) and
\(m=2^{22}\). Independent uniform field inputs give the
exact hit probability \((1-1/q)^4d/q\) at a contributing
prime. This follows by conditioning on the first four
factors being nonzero. Thus the log gain is at most
\(4T(2^{21},Q)\). With uniform units instead the product
is uniform among units, giving \(d/(q-1)\), the same
rate as a uniform unit base.

The [actual axes](gfn_aligned_octet_axes.md#screening-cost-and-census)
use factors at most 1,205,862,401. None vanish at primes
above \(2^{32}\), so the gain coming from zero factors is
exactly unavailable. The 5,312,089 distinct initial cells
and 4,301,440 shallow survivors use clipped, overlapping
factor lists. Their residues need not be uniform units.
The general bounds therefore leave the separate finite-grid
and higher-lift models open.

| b | Single strip, given the fiber | Five unrestricted factors |
| ---: | ---: | ---: |
| 32 | 1.16758e−10 | 4.66003e−10 |
| 46 | 7.10543e−15 | 2.84218e−14 |
| 81 | 2.06796e−25 | 8.27181e−25 |
| 83 | 5.16988e−26 | 2.06796e−25 |

## Replay and campaign sensitivity

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_family_nonlinear.py
~~~

The first two and next three exponent levels supplied
50 and 75 index and prime pairs respectively. Direct
evaluation matched the order calculation on 7,770 and
11,655 fibers in both charts. Among 875 affine families
there were 15 determinant exceptions and 10 additional
slope exceptions. The 875 projective bilinear pencils
included 130, 135, 465 and 125 independent pencils with
R equal to zero, one, two and \(q+1\), plus ten collapsed
and ten identically zero images. All 90 three-slot counts
agreed with the sums over bilinear sections.

At \(m=4,q=5\), \((1,zt)\) had 8 hits among 25 pairs,
giving a survival ratio of \(17/15\). The diagonal
projective product had 8 hits among 34 nonzero outputs,
giving \(65/51\), attaining the local extremum. These
live small-prime effects are included in a common sieve.
The refined replay also checked 508 signed primitive heights
and 254 exact progression sums. The single-thread M4 runs
used 1.17 CPU / 3.22 elapsed seconds initially and .65 / .67
after refinement, at peak RSS 19,939,328 bytes.

A separate implementation checked the original endpoints
at 85 digits and exhaustively covered 3,786 matrix pencils,
28,156 directions and 213,496 pairs over 3, 5 and 7 via
reduced row echelon forms. It also checked 106 two-variable
maps at degrees 1, 2, 3 and 5 over nine prime and index
pairs, with 58,810 fibers, 5,484 singular, 1,975,332
projective inputs and 42 slope exceptions. Two everywhere
singular cases at \(q=r=5\) fell outside the regular-fiber
test. This audit used 1.39 CPU / 2.15 elapsed M4 seconds,
peak RSS 20,545,536 bytes. The tighter degree and spacing
arguments came from this review. The original 32-bit bounds
for the largest r were 9.91175e−3 and 5.61866e−3.

As a sensitivity, multiply the provisional independent
probability \(1/2231746\) by the largest allowed multiplier.
The [rational trial brackets](gfn_discovery_family_gap.py)
give at least 1,534,381, 1,546,928, 1,546,929 and 1,546,929
tests at the four cutoffs for 50% odds. At 32 bits this
would remove at most 12,548 of 1,546,929 tests, 0.811156%
or 1.008178×, even with a free map and sufficient supply.
Different candidate constructions have different costs and
odds. No new ranking, training, generation or inference
charge is proposed. Retain the [conditional full campaign](gfn_wave_grant_limit.md#result)
at 112,535.807783 / 113,653.136004 T4-years with screening,
retries, proof, independent replay and audit. Credited
saving is 0%, speedup 1×. No target candidate was tested.

## Where the local argument fails

Squaring the sole parameter already breaks the small
regular-fiber error estimate. For even m, an element
whose square has order m has order \(2m\). Thus
\(\Phi_m(t^2)=\Phi_{2m}(t)\). At \(q=1+km\) coprime
to \(2m\), an odd k gives zero hits and an even k gives
\(2d\) hits. For \(m=4\) these two cases occur at 5
and 17. Any gain at the first class must be assessed
alongside the extra hits in the second. The natural
next question is whether a map quadratic in every
parameter can give a sustained gain after controlling
for this change of index, reducible compositions and
the changed physical base interval. A finite nonuniform
factor grid requires a separate matched test.
