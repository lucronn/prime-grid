# A ray condition for the remaining difference

The [auxiliary row](proth_diffusion_auxiliary.md) removes all 15,720
eligible noncentral arguments for \(n=1+29\cdot 2^{332192807}\).
Writing its remaining difference condition in \(\mathbb Q(\sqrt{-7})\)
gives one prescribed ray for each value of a free coordinate \(w\).
An explicit lookup already has \(2^{166096385}\) distinct rows for
odd \(w\). A rational linear symmetry mixing the auxiliary variable
and preserving its congruence on the full local slice requires a
denominator of at least \(2^{332192774}+7\). Neither calculation
evaluates the central parity. [Replay](proth_diffusion_ray.py)

## Passing from three squares to a binary norm

Set \(M=2^j\) with \(j\ge5\). Assume
\[
 n\equiv1\bmod 2M,\qquad n\equiv2\bmod3,\qquad
 3\mid a,\qquad a\equiv1\bmod4,\qquad 16\mid1+7a^2 .
\]
In particular \(a\equiv5\bmod8\). The certified row has
\(j=166096390\) and a 546,170-bit \(a\). Count the points
\[
 X^2+Y^2+7A^2=n+7a^2,\qquad A\equiv a\bmod M,\qquad
 X\equiv a\bmod4,\qquad Y=4w,\quad w>0,\quad 3\nmid Xw .
\]
For \(A=a+M\ell\), the odd square and even square represent
\(N_\ell=n+7a^2-7A^2\). This index is \(1\bmod16\), so the even
coordinate must be divisible by four. The two sign choices above
count each positive pair once. Reduction modulo three requires
\(3\mid\ell\). For the certified row the inert prime witnesses
then force \(A=a\) at every integer point.

Put \(v=(X-A)/4,\ u=v+2A\). Since \(X^2\equiv1\bmod16\) and
\(X\equiv1\bmod4\), we have \(X\equiv1\bmod8\), so \(u,v\) are odd.
The equivalent equation and inverse map are
\[
 u^2+7v^2+8w^2=(n+7a^2)/2,\qquad u-v\equiv2a\bmod 2M,
 \qquad A=(u-v)/2,\qquad X=A+4v=(u+7v)/2 .
\]
Keep the restrictions \(w>0,\ 3\nmid Xw\) throughout. Write
\(\pi=(1+\sqrt{-7})/2\), so \(\pi^2-\pi+2=0\). Then
\[
 \beta=A+v\pi=(u+v\sqrt{-7})/2,\qquad
 \operatorname{Nm}(\beta)=A^2+Av+2v^2
 =B_w=(n+7a^2)/8-2w^2 .
\]
This norm is even. With \(A\) odd it forces \(v\) odd.

## One unit specifies the difference

Let \(c\) be the even root of \(c^2-c+2=0\bmod M\). The odd
derivative gives a unique lift with \(c\equiv2\bmod4\).
The map \(\pi\mapsto c\) gives
\(\mathbb Z[\pi]/(\pi^j)\cong\mathbb Z/M\). It is onto, kills
\(\pi^j\) and both rings have size \(M\). Conjugation substitutes
\(1-c\). The ring is norm Euclidean since rounding the coefficient
of \(\pi\) and then the real part leaves squared distance at most
\(7/16+1/4\). Its only units are \(\pm1\), hence the ray classes
modulo \(\pi^j\) correspond to odd residues modulo \(M\) up to sign.

For each \(w\) there is a unique odd \(v_w\bmod M\) with
\[
 a^2+av_w+2v_w^2\equiv B_w\bmod M,\qquad
 r(w)=a+cv_w\bmod M .
\]
Indeed the solution is unique modulo two and \(a+4v_w\) is odd.
For any \(\beta\) of exact norm \(B_w\) with \(A\) odd,
\[
 A\equiv a\bmod M \quad\Longleftrightarrow\quad
 \beta\equiv r(w)\bmod\pi^j .
\]
For the reverse implication the conjugate residue must be
\(B_w/r(w)\bmod M\). The two residues determine \(A,v\bmod M\)
because \(1-2c\) is odd. Thus testing the ray up to sign and
choosing the sign giving \(r(w)\) recovers each oriented point once.

## Exact rank of a separated lookup

Subtract the two lifting equations to get
\[
 (v_w-v_s)(a+2v_w+2v_s)\equiv-2(w^2-s^2)\bmod M .
\]
The second factor is odd and \(c\) has valuation one. Consequently
\(r(w)=r(s)\) precisely when \(w^2\equiv s^2\bmod M/4\).
All \(r(w)\) are \(3\bmod4\), so quotienting by sign identifies
no further values. The prize range \(0<w<\sqrt{n+7a^2}/4\)
spans over 15,000 periods of length \(M\), so every residue occurs
even with \(3\nmid w\).

Consider the matrix with rows indexed by \(w\), columns by ray
classes \(R\), and entries \(\mathbf 1_{R=[r(w)]}\), before enforcing
the exact norm. Distinct rows are distinct standard basis vectors.
For \(S(e)\) the number of squares modulo \(2^e\), we have
\(S(1)=S(2)=2\) and \(S(e)=S(e-2)+2^{e-3}\) for \(e\ge3\).
Even squares give the first term. Odd squares fill exactly the
residues \(1\bmod8\), since changing an odd root by \(2^{e-1}\)
toggles bit \(e\) of its square for \(e\ge3\). Thus over any field
\[
 \operatorname{rank}=S(j-2)=\lfloor M/24\rfloor+2 .
\]
Odd \(w\) alone give \(M/32\) distinct classes, all identical
modulo 32 with the chosen sign. This bounds the number of summands
in a decomposition \(\sum_i f_i(w)g_i(R)\) of this independent
lookup. An algorithm exploiting the exact norm or summing the
parity directly lies outside the bound.

## Sharp local denominator for a mixing isometry

Assume \(j\ge9\). Consider a rational linear isometry of
\(X^2+Y^2+7A^2\) sending \(A\) to \((bX+dY+fA)/t\), with
\(t>0\) and \(\gcd(b,d,f,t)=1\). Require \(A'\equiv a\bmod M\)
at every 2-adic point of the displayed ternary equation with
\(A\equiv a\bmod M,\ X\equiv1\bmod4,\ Y\equiv0\bmod4\).
Only these local conditions enter the denominator bound.

There exists a 2-adic \(s\equiv1\bmod M\) with \(s^2=n\), by
lifting \(x+(M/2)x^2=(n-1)/(2M)\) and taking \(s=1+Mx\).
Use \(A=a\) and the three pairs \(s(1,0),s(-3/5,\pm4/5)\).
After clearing the denominator and subtracting, these imply
\[
 b+(f-t)a\equiv0,\qquad -8b\pm4d\equiv0\bmod M .
\]
Hence \(M/16\mid b,\ M/8\mid d,\ M/16\mid f-t\), so \(t,f\)
are odd by primitivity. The isometry condition on the last row is
\[
 (t-f)(t+f)=7(b^2+d^2).
\]
If \(b=d=0\) the congruence forces \(f=t\), fixing \(A\).
Otherwise \(t+f\) has valuation one, giving \(2^{2j-9}\mid t-f\).
Since \(j\ge9\), substitution into the original congruences now
gives \(M\mid b,\ M/4\mid d\), then \(M^2/32\mid t-f\).
At the smallest positive difference \(t-f=M^2/32\), write
\(b=Mp,\ d=Mq/4\). This yields
\[
 t=M^2/64+7(16p^2+q^2)\ \ge\ M^2/64+7 .
\]
Larger multiples give a stronger bound by \(t>(t-f)/2\).

Equality holds on the local slice. Take \(z=M/8\),
\(t=7+z^2\), \(f=7-z^2\) and
\[
 X'=X,\qquad Y'=(fY-14zA)/t,\qquad A'=(2zY+fA)/t .
\]
Here \(f^2+28z^2=t^2\), the last row is primitive, \(4\mid Y'\)
locally, and \(A'-A=2z(Y-zA)/t\) is divisible by \(M\).
At odd primes integrality may fail.

For the certified row, any mixing map between valid integer points
must take \(A=a\) to \(A'=a\). The line \(bX+dY=(t-f)a\)
intersects \(X^2+Y^2=n\) at most twice. In particular
\[
 (dX-bY)^2=(b^2+d^2)n-(t-f)^2a^2\ge0 .
\]
For a map also satisfying the local hypothesis, this sharpens the
lower bound to \(t\ge(M^2/64)(1+7a^2/n)\). The equality example
for the local problem would need \(Y=za\), well above \(\sqrt n\)
for this \(a\). The argument concerns rational linear maps. A large
denominator alone gives no running-time lower bound for other methods.

## Reproduction

Run `python3 -B proth_diffusion_ray.py` with the standard library.
One low-priority run used 0.080 CPU seconds inside Python and
0.13 seconds elapsed including startup.

* All 32,736 entries for \(5\le j\le14\) gave the predicted collisions,
  with rank 684 and odd rank 512 at \(j=14\).
* Independent circle and ray scans agreed on all 32 small cases,
  containing 29 points including five away from the center.
* For \(n=1+29\cdot2^{93},\ j=44,\ a=13725\) a base-11 Proth
  certificate and Gaussian gcd recover
  \((X,Y)=(525975762176665,102720916647412)\).
  Its ray is \(17367402995063\). Uniqueness of the two-square
  representation of a split prime gives one oriented central point.
  Trial division independently found inert primes \(67,491,1283,71,11,227\)
  to exponent one at \(\ell=-9,-6,-3,3,6,9\), covering every eligible
  noncentral argument.
* Enumerating primitive mixing rows up to the bound at \(j=9\)
  gave exactly \((0,\pm128,-4089,4103)\). The equality construction
  passed all \(Y\bmod M\) divisible by four at \(9\le j\le14\).
