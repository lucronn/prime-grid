# Counting primitive long palindromes from three short trace labels

## Protocol · 2026-12-19

Use the [signed spin join](quadratic_line_radius_strip_singular_grid_cmspinjoin.md)
with the same \(p,q,t,s,z,m,c,D_1,D_2,N,G\). Predict that the multiplicity of
**primitive** long words with a prescribed triple of labels is given by a
second content test and a smaller divisor product. At a positive cross
coordinate put \(L=\gcd(N,c)\). Predict that its parity is one precisely if
\(L\mid D_1\) and every prime of \(L\) still divides \(N/L\). Check separately
whether \(L^2\mid N\) is required. For exact counts, including \(c=0\),
predict zero unless \(J=\gcd(c,2^{q+1}t-zs,2^{p+1}s-zt)=G\). In the equality
case predict one factor \(1+\chi(\ell)\) for each distinct prime of \(G\)
absent from \(N/G\), dividing the product by two at \(c=0\). Test whether one
triple can have both primitive and imprimitive lifts.

Use all even \(p=2,4,6,8\) crossed with \(q=1,3,5,7\), then fresh
\((8,9),(10,9),(10,11),(12,9),(12,11),(12,13),(14,7),(14,11)\).
Enumerate all raw trace pairs and all possible cross coordinates on
the first grid. On both grids compare with every word pair, including
shared periods, by folding the rotated palindrome from the center.
Independently count primitive positive norm pairs via trial division
of the short test values of \(N\). Check every long label against the
prime-power indicator with the selection at five, including boundary
failures for genuine powers. Compare with ordinary weights, omitting
the second content check, and requiring coprimality with the cross.
Reject each exact formula on one mismatch. Extend arithmetic spot checks
if the controls have too few repeated factors.

Reprice the [alternate-height schedule](quadratic_line_radius_strip_singular_grid_cmlength.md)
with a primitive parity query, retaining its adverse genuine-prime moments,
omission bounds, answer-error allowance, verification and reserve. Compare
26 questions with the suffixes of 25 and 24. Require a floor above one half
before pricing a shorter schedule. Count the work to actually obtain a bit.
Use no production powers, fitting, large sieve or accelerator.

### Extension before replay

For every \(d\) dividing the long content one needs \(d\mid J\)
and \(d^2\mid N\). Predict the number of such lifts is the ordinary
multiplicity with \(G\) replaced by \(\gcd(G,J/d,N/d^2)\), zero
when either requirement fails. Check all divisors of \(J\) and each
observed content on both grids. A second implementation should compare
primitive weights by inclusion-exclusion.

## Content on a fixed triple

Use the ordinary [signed generators](quadratic_line_radius_strip_singular_grid_cmspinjoin.md)
\(A=a_1+b_1\theta,\ B=a_2+b_2\theta,\ \theta^2=-5\). Up to simultaneous
conjugation \(\bar A B=2(m+4c\theta)\). Write
\[
 T=tB+sA,\qquad X=2^{q+1}t-zs,\qquad Y=2^{p+1}s-zt,\qquad
 H_0=N-20c^2.
\]
Direct multiplication gives
\[
 \bar A T=4(Y+2tc\theta),\quad
 \bar B T=4(X-2sc\theta),\quad
 T\bar T=8H_0,\quad tX+sY=2H_0 .
\]
The content of the long palindrome is the gcd of the two pure
coordinates in its signed triple. Equivalently it is
\[
     \gcd(\operatorname{Re}T/2,\ [\theta]T/2,\ c).
\]
Indeed these are the three pure coordinates of the product, up
to the sign of the cross and overall normalization. The
[rotation](quadratic_line_radius_strip_singular_grid_cmspinmove.md)
to a long palindrome and its inverse have dyadic denominators,
hence preserve every odd valuation. The half-coordinates are odd.
Thus content divisible by \(d\) requires \(d\mid J=\gcd(c,X,Y)\)
and \(d^2\mid N\). Also \(J\mid N\) and \(G\mid J\) by the formulas
above and the congruences \(t^2=2^{p+2},s^2=2^{q+2},ts=2z\bmod G\).
The quantities \(N\) in this problem are prime to ten, since \(p+q\)
is odd and two is a nonsquare at five.

For every positive \(d\) passing both requirements the number of
lifts with content divisible by \(d\) is exactly
\[
 \boxed{\displaystyle
 \frac{1}{1+[c=0]}\sum_{r\mid \gcd(G,J/d,N/d^2)}\chi(r),\qquad
                 \chi(r)=\left(\frac{-20}{r}\right).}                 \tag{1}
\]
The two orientations have the same content. This allows the original
division by two at zero cross after imposing all local conditions.

### Split primes

Write \(v=v_\ell\) for an odd prime away from five and use
\(g=v(G),\ j=v(J),\ h=v(N),\ k=v(d),\ b=v(c)\), taking \(b=\infty\)
at zero. At a split prime, write \(\mu,\nu\) for the two valuations
of \(m+4c\theta\) and \(e_i=v(D_i)\). If \(a\) is the first valuation
of \(A\), the two valuations of \(A\) are \(a,e_1-a\), and those
of \(B\) are \(\mu-e_1+a,\nu-a\). Thus \(a\) ranges over the interval
\[
       a_0=\max(0,e_1-\mu)\ \le a\le\ \min(e_1,\nu)=a_1,
       \qquad a_1-a_0=g.
\]
This is exactly the local allocation in the ideal count. The two
valuations of \(T\) have the form
\[
                   L_0+a-a_0,\qquad R_0+a_1-a .
\]
This follows by subtracting the valuations of \(\bar A\) from
those of \(\bar A T\), or of \(\bar B\) from those of \(\bar B T\).
Here \(L_0,R_0\ge0\), since each endpoint gives integral local
components, and \(L_0+R_0+g=v(H_0)\). More explicitly one can pick
any local \(A\) of the indicated valuations and norm \(2D_1\),
then set \(B=2(m+4c\theta)/\bar A\). This also proves the local
identities when another prime prevents any global lift.

The minimum of the first component valuations of \(\bar A,\bar B\)
at a given \(a\) is \(a_1-a\), and the other minimum is \(a-a_0\).
The identities for their products with \(T\) therefore give
\[
       j=\min\{b,\ g+L_0,\ g+R_0\}.
\]
Requiring both valuations of \(T\) at least \(k\) clips the interval.
Its new width is the minimum of
\(g,\ g+\min(L_0,R_0)-k,\ v(H_0)-2k\).
This equals \(\min(g,j-k,h-2k)\). For the middle entry, when
\(g>0\), both \(t,s\) are units so the displayed product identities
already include the cap \(b\). When \(g=0\) the width is zero since
\(j\ge k\). For the last entry \(v(H_0)=h\) unless \(h\ge 2b\),
in which case both possible entries are at least \(2(b-k)\ge j-k\).
The resulting local count is one plus the new width, as in (1).

### Inert primes and the primitive count

At an inert prime there is one allocation if \(e_1,e_2\) are both
even, zero otherwise. They have common parity, and \(g=\min(e_1,e_2)\).
When allocated, \(T\) has valuation \(v(H_0)/2\ge k\), so every such
allocation passes. To check (1) even for unavailable allocations,
the norms of \(\bar A T,\bar B T\) given by the polynomial identities
are \(16D_i H_0\). An inert norm has even valuation, hence
\[
 j=\min\{b,(g+v(H_0))/2\},\qquad g\equiv v(H_0)\pmod2.
\]
If \(g>0\) the first cap is redundant as before. Taking the
minimum of \(g,j-k,v(H_0)-2k\) then takes the minimum of the
two outer terms, of the same parity as \(g\). The replacement
by \(h-2k\) works as above. This gives exactly the inert factor of
(1). The ramified primes introduce no new conditions.

To require content one, take the Möbius sum over \(d\).
Locally subtract the count for \(k=1\) whenever \(j\ge1,h\ge2\).
If \(j>g\), then \(h\ge g+2\). Indeed \(v(c)>g\), and
\(\min(e_1,e_2)=g\) since \(D_1D_2=m^2+80c^2\).
Use \(X^2+20\cdot2^{q+2}c^2=ND_2\) or the other completed
square with \(Y,D_1\) to see the asserted lower bound.
The two local counts cancel. If \(j=g>0,\ h>g\), the new
width is \(g-1\) and the local difference is \(\chi(\ell)^g\).
Here \(\ell\) must split. In the inert formula, \(v(H_0)>g\)
and \(g>0\) would force \(j>g\). If \(h=j=g>0\), the width
drops by two when \(g\ge2\). At \(g=1\) there is no subtraction.
Either way the local primitive factor is \(1+\chi(\ell)\).
The remaining case \(j=g=0\) contributes one. Consequently
\[
 \boxed{\displaystyle
 \#\text{ primitive lifts}=
 \frac{[J=G]}{1+[c=0]}
 \prod_{\substack{\ell\mid G\\\ell\nmid N/G}}(1+\chi(\ell)).}          \tag{2}
\]

### The positive-cross bit

Let \(L=\gcd(N,c)\). The [one-label gcd](quadratic_line_radius_strip_singular_grid_cmspintheta.md)
is \(G=\gcd(L,D_1)=\gcd(L,D_2)\). For \(c>0\) equation (2)
is odd if and only if
\[
               L\mid D_1,\qquad \operatorname{rad}(L)\mid N/L .         \tag{3}
\]
Indeed \(G\mid J\mid L\). If (2) is odd, at every prime of \(L\)
one has \(h>g\), since the product is empty. If \(b>g\),
the completed squares give \(v(X),v(Y)>g\) as both \(D_i\)
are divisible by \(\ell^g\). This contradicts \(j=g\).
Thus \(b=g\) at every such prime, which gives (3).
Conversely (3) forces \(G=J=L\) with an empty product.

No prime list is needed for (3). Start with \(L,N/L\).
Repeatedly divide the first by their gcd and multiply the
second by that gcd. Every shared prime doubles its exponent
in the second integer until exhausted in the first. Accept
if the first reaches one, reject if a nonunit first integer
has gcd one with the second. This takes \(O(\log n)\) gcds
of \(O(n)\)-bit integers, hence \(O(M(n)\log^2 n)\) bit
operations with fast gcd. The zero cross uses (2), or the
single all-minus word when \(p,q\) are coprime.

## What the sum buys

For a fixed long trace, rotation gives the positive primitive
representations of \(a^2+5b^2=2N\). The [ideal argument](quadratic_line_radius_strip_singular_grid_cmappell.md)
gives zero if any inert prime divides \(N\), since it would divide
both coordinates. At each split prime all its exponent must lie
on one side to avoid a common factor, giving two choices.
After conjugation the count is \(2^{\omega(N)-1}\) when all
primes split. For \(N=7\bmod8\), a prime power has odd exponent
and its prime splits precisely when \(N\) is a nonsquare at five.
Thus this parity automatically selects the indicated prime powers.
At the [target depth](quadratic_line_radius_strip_singular_grid_cmlength.md)
\(N=-1\bmod2^{165309974}\). An odd power with this residue has
base minus one at the same depth by invertibility of odd powering.
Three times \(165309974-1\) exceeds the entire bit length, which
excludes proper powers. This is another realization of the
[primitive class parity](quadratic_line_radius_strip_singular_grid_blocktheta.md),
now resolved at every short trace triple.

Dropping the first group of the 26-question plan makes the first
reached group a lag-22 TF36 group. The remaining four have the
old TF39 charges. Drop the false-mark debit throughout, retain
the same genuine-prime moment assumptions and subtract .002 once.
With \(p_i\) the lower bound for \(\mathbb E[Z_i(2-Z_i)]\) and
\(\eta_i\) the prior omission bound, iterate
\(V\gets V+(1-V)p_i-\eta_i\) backwards from zero.
Conservative floors for 26, 25 and 24 questions by dropping
successive initial groups are **.65503472, .56178420 and .44317944**.
The independent size-adjusted calculation gives .65653809,
.56312119 and .44414747. At 25 the same .789130 serialized
M4 days, one second of address preparation, 75 reserve days and
52.97055–61.21726 T4-days for proof with independent replay
leave **9.11974–9.44961 T4-days per answer**. These floors
presuppose an evaluator at that price. At a single exact trace
the raw rectangle still exceeds \(2^{166490646}\) label pairs.
The ordinary low-key join cannot simply merge equal keys and
then apply a content check to the merged count.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinprimitive.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinprimitive.py)
checked 630 raw pairs and 16,303 cross positions on the first grid,
including five unrepresented triples. The two grids together gave
14,530 word pairs, 765 imprimitive words, 13,301 triple checks,
15,131 content checks and 20,550 long label checks across cuts.
They included 2,820 selected prime slots and three proper-power
slots, all three at 343. These checks count repeated labels across
splits and measure exact identities only. The first run compared
the unhalved coordinates of \(T\) and failed at the extra two.
After using the actual shell coordinates all comparisons passed.

At 235 triples different lifts have different primitive status.
For \(p=8,q=3,t=-11,s=5,z=-3,c=7\) the two contents are one
and seven. Omitting \(J\) changed 483 counts. Ordinary parity
changed 648 positive-cross bits, and requiring \(L=1\) lost 213.
Requiring \(L^2\mid N\) in (3) lost five more. For example
\(p=12,q=11,t=-79,s=-3,z=-2503,c=833\) gives \(L=49\),
\(N=27289423\), with only three powers of seven.

An independent researcher checked the local valuations and replayed
(1) by Möbius inversion at
\((2,9),(4,11),(6,13),(8,11),(10,13),(12,7),(14,5),(16,3),(18,1),(16,11)\).
All 13,472 word pairs, 12,324 triples and 13,008 Möbius terms agreed,
including 695 imprimitive words, 245 mixed triples and ten zero
crosses. Independent decimal arithmetic reproduced the schedule.
Timed cost including the first failure and the independent runs
was **.64 M4 CPU seconds**, .69 wall, peak RSS 23,838,720 bytes.
No production candidate powers, GPU, cloud or training.
