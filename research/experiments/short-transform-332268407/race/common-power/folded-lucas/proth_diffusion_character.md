# One source for the binary theta tower and a fast orbit sum

The 56-bit example has **27,322,992** nonzero source coefficients.
A calculation in a cyclic ring sums them into 2,047 coefficients in
0.0540 CPU seconds. An independent calculation from elliptic curve
point counts reproduces all 2,047 values at full precision in
0.0569 CPU seconds. These are sums of coefficients of an auxiliary
series, with exact collisions at the positions inspected below.
[Replay](proth_diffusion_character.py) ·
[Independent point-count identity](proth_diffusion_orbit_trace.md)

The source generates the normalized sections of the **complete**
[inverse theta product](proth_diffusion_ghost.md) at every depth.
This handles all multiplicities symbolically. Recovering one raw
circle parity at a prize-size index remains open.

## A logarithm with exact binary valuations

Use the integral nome \(Q(x)\) of the linked derivation, with
\(Q(\Delta(q))=q\) after reduction modulo two and
\(\Delta(q)=\sum_{n>0,\ n\ {\rm odd}}q^{n^2}\). Put
\[
 A(x)=(x/Q(x))^{1/8},\quad B(x)=xQ'(x)/Q(x),\quad
 f(x)=\frac18\log B(x)=\sum_{n>0}c_n x^n,\quad \ell_n=n c_n.
\]
Let \(w\) count binary ones, \(\nu=\nu_2\), and
\(D(n)=\lfloor\log_2 n\rfloor+3(w(n)-1)\) for \(n>0\).
For \(x=z/(1+4z)^2\) the duplication identity gives
\[
 f(x)=L(z)+f(z^2),\qquad L(z)=\frac18\log\frac{1+4z}{1-4z}
          =\sum_{i\ge0}\frac{16^i z^{2i+1}}{2i+1}.
\]
Taking the residue of \(x^{-n}df\) and using
\(zL'(z)=z/(1-16z^2)\) gives
\[
 \ell_n=16^{n-1}
   +2\sum_{1\le k\le n/2}4^{n-2k}\binom{2n}{n-2k}\ell_k.       \tag{1}
\]
Indeed the first term is \(4^{n-1}\) times the sum of
\(\binom{2n}{i}\) for \(i<n\) of parity opposite to \(n\).
Symmetry gives \(2^{2n-2}\) for that sum.

**Valuation.** The result is \(\nu(\ell_n)=D(n)\).
The first values are \(1,18,304\). Write \(n=2m+\epsilon\)
with \(\epsilon=0,1\). At \(k=m\) the multiplier in (1) is
\(2\) or \(16n\), giving the required shift of 1 or 4.
For \(k=m-j>0,\ j>0\), the multiplier gains at least \(4j\)
bits over that shift, using evenness of \(\binom{2n}{2j+1}\).
Each increment in \(D\) is at most three, including a transition
to a power of two. Thus the gain after normalization is at least
\(j\). Also \(4(n-1)>D(n)\) for \(n>1\), proving the claim.
This justifies cutting off \(j\ge p\) to compute
\(\alpha_n=\ell_n/2^{D(n)}\bmod 2^p\).

**Convergence along doublings.** For odd \(d\) put
\(\gamma_d=\lim_{s\to\infty}c_{2^s d}\).
The exact error and valuation are
\[
 \boxed{\nu(\gamma_d)=D(d),\qquad
 \nu(c_{2^s d}-\gamma_d)=D(d)+
  \begin{cases}
  5s+2 &d>1,\\
  3 &d=1,\ s=0,\\
  5 &d=1,\ s=1,\\
  5s+1 &d=1,\ s\ge2.
  \end{cases}}                                               \tag{2}
\]
Here is a proof. First compute successive differences with \(m=2^s d\).
By (1)
\[
 m(c_{2m}-c_m)=2^{8m-5}+
             \sum_{j=1}^{m-1}16^j\binom{4m}{2j}\ell_{m-j}.
\]
For \(m=1,2\) the difference valuations are 3 and 5 directly.
For odd \(m>1\), \(j=1\) gives \(5+D(m-1)\). At \(j=2\)
use \(D(m-1)-D(m-2)\le1\), and at \(j\ge3\) use
\(D(m-1)-D(m-j)\le3(j-1)\). Both bounds give a strict increase.

For even \(m\ge4\), use
\(B(-x/(1-16x))=(1-16x)B(x)\) from the inverse nome.
Logarithmic differentiation and coefficient extraction yield
\[
       \sum_{j=1}^{m-1}(-16)^j\binom mj\ell_{m-j}=-16^m/8.
\]
Subtract twice the left side from the sum and add twice its
value to the constant for equality. The new constant is
\(2^{8m-5}-2^{4m-2}\). The binomials become
\(D_j^*=\binom{4m}{2j}-2(-1)^j\binom mj\), with
\(D_1^*=8m^2,\ D_2^*=m^2(32m^2-48m+19)/3\).
The minimum occurs uniquely at \(j=2\), with valuation
\(8+2s+D(m-2)\) before division by \(m\).

* For \(j=1\) use \(D(m-1)=D(m-2)+3\). For the constant
  compare \(4m-2\) directly at \(m=4\). For \(m\ge6\) use
  \(D(m-2)\le3(m-3)\) and \(2s<m-1\).
* For \(j\ge3\) the [binomial product bound](proth_diffusion_ghost.md)
  gives \(\nu D_j^*\ge1+2s-\nu(j)-\lfloor\log_2 j\rfloor\).
  With \(D(m-2)-D(m-j)\le3(j-2)\) the excess is at least
  \(j-1-\nu(j)-\lfloor\log_2 j\rfloor>0\) except at \(j=4\).
  There the difference in \(D\) is at most three by halving both
  arguments, which suffices.

Dividing by \(m\) gives \(8+s+D(m-2)\) in the even case.
Here \(D(m-2)=D(d)+4s-6\) for \(d>1\), and \(4s-7\)
for \(d=1\). For odd \(m>1\), \(D(m-1)=D(m)-3\).
The successive valuations strictly increase. Summation therefore
gives (2), since \(\nu c_{2^s d}=D(d)\).

## A sparse source and its actual field

Define
\[
 P(x)=\sum_{d>0,\ d\ {\rm odd}}\gamma_d x^d,\qquad
 J(x)=f(x)-\sum_{s\ge0}P(x^{2^s}).
\]
Both \(P,J\) are restricted series, meaning they are polynomials
modulo every fixed power of two. For \(P\) this follows from
\(D(d)\to\infty\), and for \(J\) from the error in (2).
The support of \(P\bmod2^b\) consists exactly of the odd \(d\)
with \(d\,8^{w(d)-1}<2^b\). Its size is the number of compositions
of \(b-1\) with parts 1 and 4 by the
[bit count](proth_diffusion_ghost.md). For \(b\ge5\) its largest
index is \(1+2^{b-4}\). Every odd \(d>1\) spends at least three
extra bits, and equality requires weight two.

Use \(K=\overline{\mathbf F}_2(x)^{\rm perf}\) and 2-typical
Witt vectors, writing \(T=[x]\) for the Teichmüller lift and
\(F\) for Witt Frobenius. In the perfect closure of the formal
series field, with its completion if needed, define
\[
 Z=f(T)-J(T)=\sum_{s\ge0}F^s P(T),\qquad
                  \boxed{(1-F)Z=P(T).}                         \tag{3}
\]
The sums converge \(x\)-adically at each Witt length. Equation
(3) is triangular and separable one coordinate at a time. The
first equation has right side \(x\), which has a pole of odd
order one over the original rational field. Its quadratic
extension stays nontrivial after perfection. Galois therefore
acts by translations of \(Z\bmod2^b\) by a subgroup of
\(\mathbb Z/2^b\) containing an odd element. The degree is
exactly \(2^b\).

The subfield generated by this vector coincides with the
[theta field](proth_eta_field.md) of level \(b+2\). To see
which character occurs, take the integral Hasse series
\[
 U(v)=Q(T(1+v))/Q(T),\qquad
 H(v)=A(T(1+v))/A(T),\qquad H(v)^8=(1+v)/U(v).
\]
For each \(j>0\), the coefficient of \(v^j\) in \(f(T(1+v))\)
belongs to the base Witt ring. In fact
\(\nu(c_n\binom nj)\ge D(n)-\nu(j)\to\infty\).
The constant term \(f(T)=Z+J(T)\) is translated by a 2-adic
integer \(c\) under a Galois element \(\sigma\). Hence
\(B(T(1+v))=\exp(8f(T(1+v)))\) is multiplied by
\(\lambda=\exp(8c)\). From
\[
 U'(v)/U(v)=B(T(1+v))/(1+v),\qquad U(0)=1
\]
we obtain \(\sigma U=U^\lambda\) by integrating in characteristic
zero. This argument also places the coefficients in the fraction
field of Witt vectors over the algebraic closure of \(K\), by
successively solving for the coefficients of \(U\). They are
integral by the original expansion. The same reasoning or the
eighth power gives \(\sigma H=H U^{(1-\lambda)/8}\).

Reduce modulo two and put \(M=2^{b+3}\). Under composition
the inverse of \(U(v)-1\) is
\(\Delta(q(1+w))/\Delta(q)-1\) at \(x=\Delta(q)\).
Modulo \(w^M\), its coefficients group the odd squares into
the theta classes \(Z_{b+2,a}\) by \(a^2\bmod M\).
The automorphism multiplying indices by \(a\) substitutes
\((1+w)^{a^{-2}}\) for \(1+w\), hence sends \(U\) to
\(U^{a^2}\) by inversion. This action is faithful in the
exponent modulo \(M\) since \(U=1+v+O(v^2)\) after reduction.
Thus \(\lambda\equiv a^2\bmod M\), or
\(c\equiv\log(a^2)/8\bmod 2^b\). The kernels, hence the
two fields, coincide.

For \(D_0=2^b\) and \(S(x)=\sum_{i\ge0}x^{2\cdot4^i}\), let
\(\pi_0\) extract the coefficient of the basis element 1 in
\(\{(1+v)^i:0\le i<D_0\}\) modulo \(v^{D_0}\). Reduction gives
\[
 \left(\frac{C_0^b(SA)}{C_0^b A}\right)^{D_0}
       =\frac{\pi_0(S(x(1+v))H(v))}{\pi_0 H(v)},              \tag{4}
\]
where \(C_0\) takes even terms and halves their indices. This
follows by grouping the powers of \(1+v\) modulo \(D_0\).
The conjugates of \(H\) are \(HU^i\) for every \(i\bmod D_0\),
a basis over the enlarged coefficient field since \(U-1\) has
order one. The additional \(S(x)\) lies in a separate quartic
field intersecting the theta field in degree two. See the
[conjugate rank proof](proth_diffusion_trace_ratio.md).

There is a precise loss from keeping only the source
\(\gamma_1 T\). The two cyclic extensions at length \(b\)
intersect in degree \(2^{\min(b,4)}\). They agree through
four bits. At bit five the new term is \(16 T^3\) modulo
32. Equal cyclic extensions would give characters differing
by an odd unit, necessarily 1 modulo 16. Their remaining
quadratic discrepancy would have Artin–Schreier class \(x^3\)
or \(x^3+x\), both nonzero by the odd pole test. This argument
uses the identification of the top Witt layer \(2^4[T]\)
with its first-coordinate class, up to Frobenius. Larger
intersections would contain the same impossible fifth layer.

## All short orbits at once

For \(t\in\mathbf F_{2^r}^\times\), put \(T_i=[t^{2^i}]\),
with indices modulo \(r\). There is a unique periodic lift
\(z_i\equiv T_i\bmod2\) satisfying
\[
 z_i=z_{i-1}^2(1+4z_i)^2,\qquad
 \boxed{\sum_i P(T_i)=\sum_i L(z_i).}                         \tag{5}
\]
The simultaneous update squares a quantity with known residue,
so each iteration gains at least one bit.

To prove the trace identity, let \(z(a)\) be the restricted
solution of \(z=a(1+4z)^2\) by iteration, and
\(\phi(a)=z(a)^2\). For \(a\equiv b\bmod2\) use
\[
 \delta(a,b)=\sum_{n\ge1}c_n(a^n-b^n).
\]
Its terms have valuation at least \(D(n)+1\) by the binomial
theorem. This permits evaluation on units even though \(f(a)\)
alone need not converge. The formal duplication identity gives
\[
 f(X)-f(X^2)=L(z(X))+\delta(\phi(X),X^2).
\]
Both sides are restricted by (2) or the difference bound. The
left side equals \(P(X)+J(X)-J(X^2)\). Similarly, subtracting
the duplication identity at two congruent arguments gives
\[
 \delta(a,b)=L(z(a))-L(z(b))+\delta(\phi(a),\phi(b)).
\]
One may first substitute formal variables \(a=b+2u\) and \(b\)
and then evaluate the restricted differences. Put \(X_i=z_{i-1}^2\),
so \(z(X_i)=z_i,\ \phi(X_i)=X_{i+1}\).
The right side of the first difference at \(T_i\) becomes
\(L(z_i)+\delta(T_i,X_i)-\delta(T_{i+1},X_{i+1})\).
Summing gives (5) by cancellation of both telescoping sums.

In the group algebra modulo \(X^{2^r-1}-1\), start with
\(z(X)=X\) and iterate
\[
 z(X)\ \leftarrow\ \bigl(z(X^{2^{r-1}})(1+4z(X))\bigr)^2 .
\]
This \(z(X)\) denotes the simultaneous periodic lift here. Take
the sum of \(L(z(X^{2^i}))\) over \(0\le i<r\).
Equation (5) holds in this ring by evaluation at all roots
of unity, whose differences are units. At \(b\) bits this uses
\(O(b)\) cyclic polynomial multiplications and \(O(r2^r)\)
coefficient additions for the final sum. The result is
\[
 B_{r,j}=\sum_{i=0}^{r-1}\sum_{\substack{d\ {\rm odd}\\
              2^i d\equiv j\bmod(2^r-1)}}\gamma_d .
\]
The independent [elliptic curve interpretation](proth_diffusion_orbit_trace.md)
gives the same total as \(-\log\alpha/4\) at each field point,
where \(\alpha\) is the odd Frobenius root of
\(y^2+xy=x^3+t\).

For \(r=11\) the second calculation uses the additive binary
Fourier transform of the sign \((-1)^{\operatorname{Tr}(1/x)}\),
assigning zero at zero. This gives every Kloosterman sum after
the change to the dual basis. Compute the odd root and logarithm
for each distinct count. A multiplicative inverse Fourier transform
on the Teichmüller lifts then returns all \(B_{11,j}\). It suffices
to take the constant coordinate for one \(j\) per doubling orbit
since the outputs are scalars invariant under doubling.

| Index | Orbit sum mod \(2^{56}\) | Individual \(\gamma_d\bmod 2^{56}\) | Low bits in common |
|---:|---:|---:|---:|
| 1 | 36,992,731,949,931,753 | 23,378,768,698,694,889 | 14 |
| 29 | 13,441,267,567,763,456 | 38,771,984,749,371,392 | 18 |

**The first collision persists at every degree \(r\ge2\).**
For \(j=1\) the odd number \(d=1+2^r\) wraps to 2 and
contributes exactly once at valuation \(r+3\).
Every other contributing odd \(d>1\) has at least that valuation
since below \(2^r\) only 1 qualifies. Equality would require
weight two and leading bit \(r\), forcing that same \(d\).
Consequently \(\nu(B_{r,1}-\gamma_1)=r+3\).
In particular a direct reading of that entry to \(b\) bits
needs \(r\ge b-3\). Correcting collisions or using a different
observable could change this cost.

### Can we evaluate the whole Witt vector over a small field?

At \(t\ne0\) the degree needed to realize any solution to (3)
of length \(b\) over \(\mathbf F_{2^r}\) is exactly
\[
                2^{\max(0,b+2-\nu(\#E_t))}.
\]
Indeed \(F^r Z=Z-\mathcal L(t)\) by (5), so that degree is the
additive order of the orbit sum modulo \(2^b\).
The point-count formula gives \(\mathcal L(t)=-\log(\alpha)/4\)
and \(\#E_t=(1-\alpha)(1-2^r/\alpha)\). The second factor is
odd, and \(\alpha\equiv1\bmod4\). Hence
\(\nu(\mathcal L(t))=\nu(\#E_t)-2\).
For \(r\ge3\) the Hasse bound puts the positive count strictly
below \(2^{r+1}\), giving degree at least
\(2^{\max(0,b+2-r)}\). Repeating a point from a smaller field of
degree \(k\mid r\) just multiplies its orbit sum by \(r/k\).

Among the 2,047 nonzero degree-eleven field inputs, the frequencies
at sum valuations \(0,1,2,3,4,9\) were \(1024,528,242,121,77,55\)
respectively. All other valuations were absent. Thus at
\(b=332192804\) even the smallest extension over that field has
degree \(2^{332192795}\). This bound applies to explicit pointwise
solution of (3). The trace itself is available in the base ring,
and extracting a single coefficient by other means remains open.

## Splitting a long index without writing it down

Write \(a_u=[x^u]B(x)/8^{w(u)}\) as in the
[earlier digit recurrence](proth_diffusion_ghost.md), and
\(V=2^r y\) for odd \(y>0\). For \(0<u<2^r\) the two
different unit sequences satisfy
\[
 \nu(\alpha_{u+V}-a_u\alpha_V)
   =r-\lfloor\log_2 u\rfloor=g .                               \tag{6}
\]
Use induction on \(n=u+V\). In (1) set \(i=n-2k\).
For \(i\le u\) the normalized shift equals the shift in the
recurrence for \(a_u\), since the high part \(V/2\) supplies
the entire bit length of \(k\). Vandermonde bounds the difference
of the binomials at \(2n\) and \(2u\) by valuation
\(r+1-\lfloor\log_2 i\rfloor\) for \(i>0\). At positive
nonleading \(i\) the shift is nonnegative, the normalized
multiplier is even, and a positive low child has gap at least
\(g\). Replacing \(\alpha_{V/2}\) by \(\alpha_V\) costs
valuation strictly above \(g\) by (2). The leading term
\(i=n\bmod2\) retains gap exactly \(g\) by induction for \(u>1\),
with odd multiplier 1 or \(n\). For \(u=1\) the multiplier
difference \(V\) itself supplies the exact valuation.

For clarity, consider the unmatched \(i>u\). Write
\(m=\lfloor n/2\rfloor,\ k=m-j>0,\ R=r-1,\ h=\lfloor\log_2 j\rfloor\).
Here \(j>\lfloor u/2\rfloor\). Borrowing from bit \(R\) or above
gives \(\nu\binom mj\ge\max(0,R-h)\). After normalization the
valuation is at least
\[
       4j-3w(j)+3\max(0,R-h)-(h+1).
\]
The last deduction bounds the loss of bit length from \(m\) to
\(m-j\) by \(h+1\), using \(m/(m-j)\le1+j\).
For \(j\ge3\) the bound is at least \(R+2\), using
\(w(j)\le h+1\) and \(4j-5h-6\ge0\). It is also at least
\(R+2\) for \(j=2\) and for \(j=1,\ R\ge1\). If \(j=1,\ R=0\)
then \(u=1,\ m=y\ge3\) is odd, the length loss vanishes,
and \(\nu\binom{2n}3=2\), supplying the required extra bit.
Finally \(4(n-1)-D(n)>g\) for the constant of (1), by
\(D(n)\le3(n-1)\) and \(n\ge3\). This proves (6).

Apply (6) after multiplying the whole index by \(2^s\), then
pass to the limit for \(u=1\). With
\(a_\infty(1)=\lim_s a_{2^s}\) and
\(\alpha_\infty(y)=\lim_s\alpha_{2^s y}\), one gets
\[
 \gamma_{1+2^r y}/2^{D(1+2^r y)}
       \equiv a_\infty(1)\alpha_\infty(y)\pmod{2^r}.
\]
Division by the odd index leaves this congruence intact.
At \(y=29,\ r=332192807\), the low 48 bits of the unit are
**262,880,467,768,705**. This is an auxiliary example at the
prime candidate's index. Its valuation \(r+16\) puts the
coefficient itself above the precision \(b=r-3\) in (3).

## Experimental checks and interpretation

* The independent hypergeometric expansion
  \(B=1/((1-16x)(\sum_j\binom{2j}j^2x^j)^2)\) gives
  \(xB'/B\) modulo \(2^{63}\) by polynomial arithmetic.
  It agrees with 8,191 normalized recurrence values and all
  4,085 doubling differences resolved within this precision.
  There were 45,057 checks of (6).
* For the Hasse coefficients, integrate
  \(H'/H=(1-B(x(1+v)))/(8(1+v))\) in increasing \(v\)-degree.
  At \(j\le63\) the cumulative precision loss after dividing by
  eight is at most \(\nu(63!)=57\) of the available 60 bits.
  All 32,768 binary entries agree with expansion by the
  [inverse paths](proth_eta_paths.py). Equation (4) passed
  504 ratio checks and restoring the denominator gave the
  right parity for 165 direct circle counts.
* Direct enumeration of 476 source terms at 22 bits gave 4,083
  matching entries over degrees 1 through 11. The 56-bit check
  used the two independent transforms above. At the four
  [known controls](proth_diffusion_three.md) the depth-three
  ratio alone gives 000 at the requested positions, as it does
  at the prize index. That shortcut would miss all three primes.
  The [denominator](proth_diffusion_ratio.md) still matters.
* One low-priority local thread took 0.5792 CPU seconds inside
  the final replay, 0.96 seconds elapsed and 40,763,392 bytes
  peak resident memory. An earlier exploratory run with extra
  high-precision limits was stopped after 23.07 user CPU seconds
  at about 158 MB peak. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_character.py
~~~
