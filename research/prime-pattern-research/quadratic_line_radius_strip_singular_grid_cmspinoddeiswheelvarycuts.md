# Middle cuts of the two actual twisted sums

## Statement and model · 2026-12-19

Use the [two-center sampler and tagged
coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist.md), at any of its six
tabulated wheel cutoffs. Condition on successful uniform
sampling. Fix all the **shared** data \(v=(A_*,w,\kappa)\),
including the wheel and dyadic lift, and leave the two
independent high indices free. Write
\[
 \begin{gathered}
 n=2^{22},\quad U=G/8=2^g,\quad V=6DF^2,\quad L=VM,\\
 A(u)=A_*+L\kappa+8Lu,\qquad N_i(u)=A(u)-Vw^2(4i+1)^2,\\
 f_v(u)=\sum_{-n/2\le i<n/2}z^{51(4i+1)^2}\,
                     [q^{N_i(u)}]\mathcal X(q)^7,\quad 0\le u<U.
 \end{gathered}
\]
The requested field word is \(f_v(u_0)+z f_v(u_1)\).
All its signs, repeated visits, triangular exponents and
ordinary marks are included. In particular this is the result
**after** evaluating each inner coefficient on its actual label.

Under Dirichlet GRH, with probability greater than **.60**
over \(v\), simultaneously for all \(16384\le b\le g-16384\),
the matrix
\[
      \big(f_v(x+2^b y)\big)_
       {0\le x<2^b,\ 0\le y<2^{g-b}}
          \quad\text{has rank at least }2^{114}               \tag{1}
\]
over the field of order \(2^{56}\). The same lower bound
holds for the two-row word at any cut that splits the low
and high bits of one index this way, with the other index's
bits on either side. For any prescribed value of the other
index the lower is at least \(2^{114}-1\).

This bounds an exact separated sum of functions of the two
sides, or a linear state passed across such a bit cut, for
**all** high inputs to that fixed representation. It also
applies when those functions are arbitrary and the shared
data are free. An individual already fixed scalar has no such
rank requirement. The witnesses below use square content.
At the end we quantify why a very low failure allowance can
remove these witnesses altogether.

## A diagonal from a divisor of the common multiplier

Take a prime \(2^{128}<p<2^{8192}\) dividing \(w\).
It is coprime to \(8L\). Put
\[
    \mathcal D_p=\{0\le u<U:p^2\mid A(u)\}.
\]
Suppose at least \(2^{-10}\lfloor U/p^2\rfloor\) indices
in this set have \(f_v(u)\ne0\). We first prove (1) for
every such \(v\) without a prime-distribution assumption.

If \(p\mid A(u)\) and \(p^2\nmid A(u)\), **every** label
has valuation one at \(p\). An ordinary mark requires
\(N_i=p a^2\) by the [half-divisor
rule](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md).
There is at most one such \(u\) per slot. Indeed \(a\)
is positive odd and below \(2^K,\ K=166490646\).
Its square is fixed modulo \(2^{d+2e}\), since
\(2^{d+2e}\mid8L\). For odd \(a,a'\) with equal squares
modulo that power, one of \(a-a',a+a'\) is divisible
by \(2^{d+2e-1}\), since the other has valuation one.
Here \(d+2e>K+2\), forcing equality. The label increases
strictly with \(u\). Thus at most \(n\) indices on this
off-diagonal progression can have a nonzero word.

At the cut in (1), both side lengths exceed \(p^2\).
For any fixed \(x\bmod p^2\), membership in \(\mathcal D_p\)
determines \(y\bmod p^2\). The number of cells with these
two residues is at most \(4U/p^4\). Therefore the successful
diagonal indices use at least \(p^2/2^{13}\) distinct low
residues. Erase the low residues of all the exceptional
off-diagonal indices just counted. At least \(p^2/2^{14}\)
remain. By pigeonhole, some one class modulo \(p\) contains
at least \(p/2^{14}>2^{114}\) of these different residues
modulo \(p^2\). Keep a single successful cell per residue.
Their high residues are distinct as well.

In a mixed cell using the low part of one and the high
part of another, \(A(u)\) differs from a diagonal value
by \(8L\) times a difference divisible by \(p\) exactly
once. Its word is zero by the erasure. We have an actual
diagonal minor with all entries nonzero. There is a zero
word elsewhere since \(U/p-U/p^2-2>n\). Hence fixing
the other center there preserves the minor. An arbitrary
fixed value adds only a constant matrix of rank at most one.
The construction uses the same \(p,v\) at all cuts.

## Supply on the square-content progression

We verify the preceding hypothesis with a fixed positive
conditional probability for **each** prime in the band.
The following subsampling avoids all bias from incomplete
periods. Put
\[
    Y_p=\lfloor Y/p\rfloor,\quad U_p=\lfloor U/p^2\rfloor,
    \quad G_p=8U_p,\quad X_p=X/p^2,\quad R_p=R/p,\quad T_p=T/p^2,
\]
where \(R=\sqrt{X/D}/F,\ T=R^2/M\).

For each \(w_*\) let \(0\le t_0<p\) be the unique solution
of \(p\mid w_*+2Mt_0\). Retain exactly
\(t=t_0+pt'\) with \(0\le t'<Y_p\). This shared-data
event has probability \(Y_p/Y\). In its conditional law
\[
    w/p=w_*'+2Mt',\qquad w_*'=(w_*+2Mt_0)/p.
\]
The initial value \(w_*'\) is uniform on the units modulo
\(2M\) in \((w_0/p,w_0/p+2M]\), since it belongs to this
interval and division by \(p\) permutes the units.
The new \(t'\) is independent uniform on its range.

Take \(0\le k_0<p^2\) with \(p^2\mid A_*+Lk_0\).
Then \(A_*'=(A_*+Lk_0)/p^2\) is the first lift at least
\(A_{\rm ref}/p^2\) of \(p^{-2}A_*\bmod L\).
The wheel's nonsquare conditions are preserved. The low
class modulo \(6D\) is multiplied by \(p^{-2}\), a fixed
unit square, and the \(F^2\) dyadic lifts remain uniform.
In particular the new class is still seven modulo 24.
Take \(0\le\kappa'<8\) satisfying
\(k_0+p^2\kappa'=\kappa\bmod8\). It is again independent
uniform. For the first \(U_p\) members of \(\mathcal D_p\),
in increasing order,
\[
     \kappa+8u=k_0+p^2(\kappa'+8u'),\quad 0\le u'<U_p,
 \qquad
     \frac{N_i(u)}{p^2}
       =A_*'+L(\kappa'+8u')-V(w/p)^2(4i+1)^2.                 \tag{2}
\]
All these \(u\) are in the original input range. In fact
\(0\le(k_0+p^2\kappa'-\kappa)/8<p^2\).

Write \(W\) for the number of prime **reduced** labels in
(2), for uniform \(u'\), and \(\lambda,\beta\) for its
conditional mean and conditional expected \(\binom W2\)
given the shared variables of (2). Let \(f_{\rm bad}\)
be the conditional probability that some reduced label
is \(q a^2\) with \(q\) prime and \(a>1\). With \(a_0,b_0\)
the original directed probability endpoints at the given
wheel, put \(\mu=na_0,\ x=\binom n2 b_0^2\).
The bounds needed here are
\[
 \Pr(\lambda<\mu-2^{-1000})<2^{-1000},\qquad
 \mathbb E\beta<(1+2^{-12})^2 x<.281\mu,\qquad
 \mathbb E f_{\rm bad}<.000002 .                             \tag{3}
\]
Expectations are in the retained shared-data law, separately
for each \(p\). The following details check the rescaling.

* In the [simultaneous character estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md)
  use \(X_p\) throughout. Its proof works with
  \(K_p=\log_2\sqrt{X_p}\in[K-8192,K]\), taking an integer
  ceiling for the geometric tail if needed. The bounds
  \(U(t)<2^{30}(1+j/K_p)\), the sum below \(2^{84}\)
  including the kernel constants, and the terminal
  \(2^{105}\sqrt{X_p}\) still hold. The actual endpoints
  after scaling exceed \(X_p/2^{27}\). The comparison
  endpoints in the [averaged proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md)
  exceed \(X_p/2^{35}\), and all moduli \(Lq\) used below
  are smaller than \(X_p\).
* The maximum residue mass and common-endpoint argument
  are identical with \(R_p\) and \(X_p\). The fixed unit
  class at \(6D\) is sufficient, since only unit status,
  independent wheel variables and the uniform lift enter.
  At fixed \(t'\) the endpoint displacement is at most
  \(2^{51}LR_p\). Also \(G_p/R_p>2^{48000000}\) and
  \[
      F^2 M G_p^2/X_p>2^{39910-2\cdot8192-2}=2^{23524}.
  \]
  The single-position root mean square bound from the
  shared-section proof is therefore
  \((8/G_p)(2^{125}\sqrt{X_p/(8F^2M)}+2^{84}R_p)
  <2^{-11000}\).
  Markov at \(2^{-1500}\), union over the \(n\) slots,
  then division by \(\log X_p\le\log X\) prove the
  first assertion in (3).
* For the [small-denominator split](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryweyl.md)
  take \(P_0=2^{5000}\) and \(P=2^{5508}\).
  The new \(Y_p\) need not be dyadic. Use the integer
  \(\lfloor Y_p^2/P_0\rfloor\) in Dirichlet approximation.
  This costs at most a factor two in approximation error,
  retaining the \(1/q^2\) bound. We have
  \(Y_p>2^{43000000}\) and \(T_p/Y_p^2<2^{506}M\).
  Thus the nonzero rational mean at a small denominator
  still lies inside the stated major arcs, by
  \(2\cdot2^{506}P_0<P\). For the zero-mean case
  the bound \(2^{516}MP_0\) suffices. The large-denominator
  estimate and the bound \(2^{-2470}Y_p\) on the
  complement persist. At \(J_p=\lfloor T_p/2^{200}\rfloor\)
  the enlargement costs \(J_p/G_p<2^{-154}\), and the
  phase variation is bounded as before because
  \(2MY_p\le R_p/2^{250}\).
* Averaging \(\kappa'\) and \(u'\) gives every index
  below \(G_p\) once. In (4) of the averaged proof the
  integrated squared error is now at most
  \(2^{270}X_p P^3/(F^2 M T_p)<2^{-6700}G_p\).
  Indeed \(23524-270-3\cdot5508=6730\).
  The same Cauchy estimate and local Ramanujan factors
  apply. Thus the pair upper has the original \(1+2^{-150}\)
  inflation, with \(\log(X_p/2^{27})\) replacing
  \(\log(X/2^{27})\). The ratio of these log endpoints
  is below \(1+2^{-12}\). This proves the middle bound
  of (3), using \(x<.28\mu\) from the
  [directed checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist.py).
* Averaging all the dyadic lifts and the consecutive
  center indices gives \(F^2G_p>2^{208000000}\) terms of
  step \(6DM\) at fixed wheel class and multiplier.
  The [ordinary cofactor count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md)
  therefore applies to the reduced labels with the same
  main bound \(1.3\cdot10^{-7}n/B\) and tails below
  \(2^{-900000}\). This gives the last bound of (3).

An actual mark on \(p^2 N'\) requires \(N'=q a^2\)
for some prime \(q\), by parity of the prime exponents.
Every prime reduced label \(q\) gives an actual mark,
since \(q>X_p/2^{26}>p\). Outside the event charged by
\(f_{\rm bad}\) the actual marks are exactly these prime
visits. Distinct tags have no zero sum on any set of
one through four slots, since equality of two disjoint
pair sums or of a singleton and pair contradicts the
short-support decoder.

Let \(\delta_v\) be the fraction of the \(U_p\) indices
in (2) with a nonzero **actual** field word. The integer
inequality
\[
     W\le \tfrac12\binom W2+\tfrac32[1\le W\le4]
\]
gives \(\lambda\le\beta/2+3(\delta_v+f_{\rm bad})/2\).
By (3) and \(\mu>.42\), the probability that
\(\delta_v<2^{-10}\) is at most
\[
 2^{-1000}+
 \frac{.281\mu/2+ .000003}{\mu-2^{-1000}-3\cdot 2^{-11}}
                 <.15 .
\]
Thus the diagonal hypothesis holds on more than .85 of
the retained shared draws for each \(p\). The argument
uses no independence of different reduced labels.

## How often a shared multiplier works

Let \(Z_w\) count prime divisors of \(w\) in the band,
\(S=\sum_{2^{128}<p<2^{8192}}1/p\). Here \(4<S<5\).
For example the [cyclotomic estimate at modulus
one](quadratic_line_radius_strip_grh.md) gives
\(|\pi(y)-\operatorname{Li}(y)|\le\sqrt y\log y\)
throughout this interval. Partial summation against
\(1/y\) gives \(S=\log(8192/128)\) within \(2^{-50}\)
by integrating \((\log y)y^{-3/2}\) from \(2^{128}\)
to infinity and adding the two endpoints.

Fix \(w_*\). Each congruence \(p\mid w\), or \(pq\mid w\)
for distinct band primes, picks one class of \(t\)
modulo that product. Thus \(|\mathbb E Z_w-S|<\epsilon\)
and \(\operatorname{Var}(Z_w)<S+\epsilon\) with
\(\epsilon=2^{-1000}\), since even \(2^{16384}/Y\)
is negligible. Let \(\mathcal H\) mean at least one
successful retained prime as above, \(h=\Pr(\mathcal H)\).
The sum of the retention probabilities \(Y_p/Y\)
exceeds \(S-2^{8192}/Y\). Count successful primes
and then apply Cauchy to the centered divisor count:
\[
 .85S-\epsilon
 \le\mathbb E[Z_w\,1_{\mathcal H}]
 \le (S+\epsilon)h+\sqrt{(S+\epsilon)h(1-h)} .
\]
If \(h\le.60\), dividing by \(S\) bounds the right side
by \(.60+\sqrt{.24}/2+2\epsilon<.85-2\epsilon\).
Here \(t+\sqrt{t(1-t)}/2\) is increasing through .60.
This proves the stated probability and simultaneous cuts.

## Scope of the obstruction

All witness cells above have \(\gcd(A(u),w)\ge2^{128}\).
For either center this is cheaply recognizable by a gcd
in the sense of operation count, with the actual cost of
that large operation still to be charged. In fact for
both centers together the probability of this event is
below \(2^{-125}\). Any such common divisor \(d\)
is coprime to \(2M\), hence also to \(8L\).
Conditional on \(w_*\) and the center class, the separate
uniform \(t,u\) give the union bound
\[
   2\sum_{2^{128}\le d\le2^{62000000}}
       (1/d+1/Y)(1/d+1/U)<2^{-125}.
\]
The upper endpoint exceeds every possible \(w\). Use
the reciprocal-square tail, the harmonic sum and
\(\log_2 Y>43000000,\ \log_2 U>111530590\).
When \(d\) is common all shifted labels in that row
are composite since \(d\mid N_i\) and \(d<N_i\).

Consequently the exact cut bound is compatible with
rejecting these rare inputs in a discovery procedure.
It gives no comparable lower bound after that rejection,
on an approximate evaluator, or on a program doing
general arithmetic with both sides of a cut. The
derivation used no additional arithmetic jobs or
production labels.
