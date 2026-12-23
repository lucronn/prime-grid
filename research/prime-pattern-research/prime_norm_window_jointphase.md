# A unit-height rational filter on the lifted middle word

## Protocol · 2026-12-20

Use the [two-end experiment](prime_norm_window_progressions.md)
on the signed box, keeping the actual linear rank stride, four
translate weights, wheel through \(2^{25}\), guard squares and
zero prior exclusions. Fix 2,400,000 additional low bits and
1,500,000 leading bits. The question is whether a few joint
characters of the remaining integer difference can supply the
first decision and the later address bits.

1. At each surviving site use \(u=(F-t)/(s^2M_0)\). Test
   \((1+u^2)^{-144}\) as a replacement for the exact gate.
   Seek a bound below \(2^{-59}\) for the chance of at
   least \(1/4\) total excess on all 7,340,032 positions.
   Use the actual wheel law and keep both signs. Contrast
   a first-order filter and omission of either translate bit.
2. Predict that 144 Taylor coefficients of a single logarithmic
   derivative at unit imaginary height recover the weighted
   sum. Require absolute coefficient norm one after real
   projection. Test by finite polynomial multiplication and
   division, independently of evaluating powers at the sites.
   Check poles, repeated ordinates, the translation carry,
   both edges of the leading bin and a deliberately wrong sign.
   This changes the [earlier narrow-pole calculation](prime_norm_window_shell.md)
   by working on the integer middle difference and fixing
   the pole height as the order increases.
3. Price constructing this polynomial and obtaining its
   logarithmic derivative by arbitrary shared separable
   character nodes. Require an actual common set of lifted
   sites and legally sampled targets. Test for a large
   identity submatrix, including the option to fail on
   .002002 of draws. Compare a short periodic quadrature,
   full orthogonality and the exact rational trace.
   Limit the obstruction to the stated accuracy certificate.

Compare against direct signed enumeration on small dyadic
systems with odd factors including a square. Use an integer
congruence partition followed by signed quotient extraction,
all four translates and every rank bit. Require exact tag
agreement, absolute error below \(10^{-10}\) in the floating
Taylor control and counterexamples for the shortcuts above.
Use one low-priority offline CPU thread, no production inputs,
learning, predictive holdout, GPU or Colab.

### Extension before replay

Repeat the filter on **all** signed sites at \(u=F-t\).
Only split primes of \(\mathbb Z[\sqrt{-2}]\) can increase
the norm multiplicity. Since each guard is inert and the norm
is two modulo three, the hyperbola divisors should still be
coprime to the raw sampler step at arbitrary shifts. If so
one universal polynomial suffices. Compare this full-box
version with the lifted version on the same slots. Use the
geometric bound on the second and later distances to avoid
unnecessary high powers in the control. In the character
price allow arbitrary weights depending on the queried
target, keeping the source functions fixed on each class.

## Result

One weighted sum of **144 Taylor coefficients at unit height**
per decision is sufficient, with absolute error \(1/8\) in
each complex coefficient. One polynomial works for every
rank and translate in every quartet of the campaign. The
error debit for replacing equality is below \(2^{-59}\).
An explicit polynomial or list of shared character nodes
is too large. The reduction leaves open how to obtain these
coefficients directly.

### Exact and filtered queries

Use \(T=2^r,\ r=166096404,\ R=T/8,\ A=2^{110730963}\),
\(F(x,v)=2x^2+x+9v^2-2v\) and the box \([-R,R)^2\).
The [draw](prime_norm_window_strips.md) uses \(M_0=WJ\),
\(C=W/J,\ P=T^2/2^{18}\) and
\[
 t=t_*+AJ^2 y+iAM_0+dP,\quad y=y_0+Cz,\quad
 0\le z<Y=2^{221229713-\operatorname{bits}(C)}.
\]
Here \(t_*\) uses \(y=0\), \(0\le i<32768,\ 0\le d<4\),
and \(y_0\) ranges over passing residues modulo \(C\).
For a fixed slot this is the uniform progression of
length \(L=CY\ge2^{221229712}\), conditioned on a subset
of density \(P_4>2^{-28}\). The conditional law couples
the slots within one quartet. At a true site,
\[
        9(4x+1)^2+8(9v-1)^2=72t+17<2T^2
\]
puts both coordinates strictly inside the box.

Take \(\Delta=s^2M_0,\ s=A2^{1200000}\) and
\(U=T^2/2^{1500000}\). The lifted version keeps
\(F=t\bmod\Delta\) and \(\lfloor F/U\rfloor=\lfloor t/U\rfloor\),
with \(u=(F-t)/\Delta\). The full version keeps all sites
and uses \(u=F-t\). Both count the same hits at zero. For
order \(l=144\), replace each hit indicator by
\[
                       K_l(u)=(1+u^2)^{-l}.
\]
The replacement is exact at zero. The first decision
uses weight one on the first 24 quartets. The two translate
bits use \(d\bmod2,\lfloor d/2\rfloor\), respectively.
Use the analogous rank masks and any adaptively chosen
subset of slots. On a singleton the 17 returned bits
identify its position, including the zero address.

### Uniform error on every subset

Let \(r_t(u)\) count locations at a given integer offset
for one slot. For the full version set \(N=72(t+u)+17\),
and for the lifted version replace \(u\) here by \(\Delta u\).
Values outside \(1\le N<(4T)^2\) have no such site, by the
box bound. Let \(N_+\) be the part supported on split
primes in \(\mathbb Z[\sqrt{-2}]\). The injection into
norm representations and [unique factorization](prime_norm_window_tent_phases.md)
give
\[
 r_t(u)\le2\tau(N_+)
   \le4\sum_{\substack{a\mid N_+\\a\le4T}}1.
\]
Inert primes admit at most one exponent allocation, and
the ramified two contributes no choice. Every divisor
in this sum is coprime to \(72AJ^2\). The guards in \(J\)
are inert, and \(3\nmid N\) even after the shift. Thus
for every fixed \(u,a\) that can occur, the raw \(y\)'s
satisfying \(a\mid N\) occupy one residue modulo \(a\).
Counting before wheel conditioning gives
\[
 \mathbb E r_t(u)\le \frac4{P_4}
 \left(1+\log(4T)+\frac{4T}{L}\right)<2^{58}.              \tag{1}
\]
No prime distribution assumption enters (1). In particular
the full version can discard the entire modular filtering
step while retaining this average bound.

For \(u\ne0\), \(1+u^2\ge2|u|\), so
\(\sum_{u\ne0}K_l(u)<4\cdot2^{-l}\). With fewer than
\(2^{23}\) slots the expected aggregate excess is below
\(2^{58+2+23-144}=2^{-61}\). By Markov the chance of
excess at least \(1/4\) is below \(2^{-59}\). Use either
version throughout. Nonnegativity makes this one bound
simultaneous over all masks and all adaptive paths. An
additional absolute error at most \(1/8\) still allows
rounding to the exact integer followed by reduction modulo
two. The sum can also be supplied to that accuracy on
the circle of circumference two.

### One polynomial and a stable linear combination

For the full version take
\[
 P_0(z)=\prod_{x,v\in[-R,R)}(z-F(x,v)),\qquad
 H_j(t)=[w^{j-1}]\frac{P_0'(t-\mathrm i+w)}{P_0(t-\mathrm i+w)} .
\]
Here \(\mathrm i^2=-1\). The lifted version uses the
polynomial of the surviving quotients in one fixed
low/leading class, evaluated at the corresponding target
quotient. Every occurrence enters with its multiplicity.
For \(1\le j\le l\) put
\[
 c_j=(-1)^{l-j}{2l-j-1\choose l-j}(2\mathrm i)^{-(2l-j)}.
\]
Expansion at the pole \(v=\mathrm i\) gives the principal
part \(\sum c_j(v-\mathrm i)^{-j}\) of \(K_l(v)\). Its
conjugate supplies the other pole. Both sides vanish at
infinity so their difference is zero. With \(v=t-F\),
the weighted answer for binary slot weights \(b_t\) is
\[
  2\operatorname{Re}\sum_{j=1}^{l}c_j(-1)^{j-1}
                        \left(\sum_t b_t H_j(t)\right).    \tag{2}
\]
The signs come from the Taylor series of a reciprocal.
The coefficients satisfy \(2\sum |c_j|=1\). Indeed
\({l+k-1\choose k}2^{-l-k}\) is the probability that
the \(l\)-th head arrives just after \(k\) tails in total.
Summing \(0\le k<l\) gives one half by symmetry. Thus
errors of at most \(1/8\) in each **summed** complex
coefficient incur at most \(1/8\) error in (2).

For all \(j\) a common majorant for these sums is the
full sum of \((1+u^2)^{-1/2}\). By (1) the expectation
is below \(2^{58+23}(1+2(1+\log T^2))<2^{111}\).
A cap \(2^{175}\) fails with probability below \(2^{-64}\).
This bounds only the output magnitudes. It gives no
precision guarantee for intermediate products in \(P_0\).

## Cost of obtaining the joint character

Let \(\Theta\) be the sum of 144 independent variables
with density \(e^{-|x|}/2\). Its characteristic function
is \(K_l\). For the full box one sample of the answer is
the real part of
\[
 \Phi(\theta)=\left(\sum_x e^{\mathrm i\theta(2x^2+x)}\right)
              \left(\sum_v e^{\mathrm i\theta(9v^2-2v)}\right)
              \left(\sum_t b_t e^{-\mathrm i\theta t}\right).
\]
The first decision uses all four translates and all ranks
of the selected quartets in the third factor. In the lifted
version use the sum of \(e^{\mathrm i\theta u}\) over the
actual surviving rows instead.

**Independent sampling.** For either version, with \(B\)
terms including repetitions, expand the squared real part
by the cosine product identity. Both \(K_l(u-u')\) and
\(K_l(u+u')\) are nonnegative. The diagonal in the first
term gives \(\mathbb E_\Theta(\operatorname{Re}\Phi)^2\ge B/2\).
On the output cap event the mean has magnitude below
\(2^{175}\). In the full box
\(B=4R^2\cdot24\cdot4\cdot32768>2^{332192825}\).
The [two-end bound](prime_norm_window_progressions.md)
gives \(B>2^{57714832}\) in the lifted version except
on less than \(2^{-52}\) of draws. The plain independent
average therefore needs more than \(2^{332192829}\) or
\(2^{57714836}\) samples, respectively, for root mean
square error \(1/8\). These are variance costs for that
estimator. A tail guarantee would require separate analysis.

**Shared character nodes.** Consider a quadrature using
\(k\) fixed functions of the site, with arbitrary coefficients
depending on the target. The functions may be chosen anew
for each slot, passing wheel word, low target residue and
leading bin, with the other quartets and randomness fixed.
This includes arbitrary real or complex exponential nodes,
decaying exponentials and separable sign characters.
Require total absolute error below \(1/2\) over the sites
of the decision against the exact indicators. It suffices
to require this on any successful draw. For a nonnegative
kernel exactly one at hits this is already the absolute
aggregate error. An absolute quadrature error certificate
of \(1/8\) summed over sites against \(K_l\) also qualifies
on the \(1/4\) excess event's complement.

Under the [Dirichlet GRH singleton bound](prime_norm_window_strips.md)
the first quartet has exactly one prime with probability at
least
\[
 (1-10^{-6})\mu-12.052\mu^2>.01384,\qquad
 \mu=.01756899585806903 .
\]
Allow failure probability .002002 and the above error
and cap debits, even adding \(10^{-10}\) for the original
unsafe-word omission. More than .01 of draws still have
both a prime in this quartet and the certificate. By
averaging, fix the other quartets and any random coins
with this fraction over the first quartet. The allowed
first starts number \(LP_4>2^{221229684}\).

Group these successful prime-backed starts by the prime
slot (17 bits), \(y_0\) (at most \(49116055-2\cdot116054
=48883947\) bits), \(z\bmod s^2/A\) (113,130,963 bits)
and \(\lfloor t/U\rfloor\) (at most 1,500,000 bits).
The same low residue modulo \(\Delta\) and leading bin
then hold throughout a group. Since \(.01>2^{-7}\),
one group contains more than
\[
    2^{221229684-7-17-48883947-113130963-1500000}
     =2^{57714750}
\]
distinct **legal** targets. Pick one actual representing
site for each prime. They all belong to the common lifted
set, and their ordinary levels are distinct. Restricting
the exact gate to these rows and columns yields the
identity. The certified approximation is strictly column
diagonally dominant, hence nonsingular. Its rank is at
most \(k\), forcing \(k>2^{57714750}\). The full-box
version has the same restriction.

This price applies when the nodes are shared within the
specified class and errors are charged absolutely. A
quadrature exploiting signed cancellation between sites,
target-dependent source functions or a nonlinear implicit
calculation of (2) is outside the bound.

## Replay and calendar

~~~sh
/usr/bin/time -l nice -n 19 python3 -B prime_norm_window_jointphase.py
~~~

The [standard-library replay](prime_norm_window_jointphase.py)
matched 35 Taylor cases, 192 slots, 2,149 lifted occurrences,
113 exact sites, 60 weighted bits and 36 boundary checks at
odd factors 5, 25 and 35. The wrong Taylor sign changed
22 answers, the four-node period aliased 41 columns, a
translate carry changed 61 counts and the first-order
power incurred excess at least one half in 123 slots.
Omitting the low or high translate bit changed four or nine
replies. For the full-box check the distances at least two
contribute less than \(2^{14}5^{-144}<2^{-192}\) in each
miniature slot. One low-priority M4 run took .04 CPU and
.06 wall seconds, peak RSS 20,791,296 bytes.

The [calendar](prime_norm_window_progressions.md) has
19,018,314.47 seconds after the reserves, sampled starts,
position and proof charges. An equal allocation to
\(23\cdot144\) sums permits 5,742.24 seconds each,
including acquisition. The universal polynomial has degree
\(4R^2=2^{332192804}\). Even one transferred bit per
explicit coefficient or per required shared character
exceeds the annual \(320\) GB/s allowance of fewer than
\(2^{67}\) bits. Exact acquisition remains unpriced for
an implicit method. With timely answers the two probability
debits would leave the nominal .500027405556 unchanged
at the displayed precision. The direct calendar remains
near 138,222 years for .50 on one T4 with a concurrent M4
thread. No fitted model or tested physical prime enters
the reduction.

The next test is to evaluate the weighted logarithmic
derivative at all translates simultaneously while allowing
signed cancellation before any approximation. Require
the preparation of the implicit polynomial from the
quadratic axes and an error certificate on the final sum.
