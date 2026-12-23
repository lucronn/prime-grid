# What a Shimura lift knows about a complete square coset

## Test · 2026-12-19

Use the [complete signed rows](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycomplete.md)
and the [level-36 coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhurwitz.md).
Try to obtain an entire reply by moving to integral weight,
starting from a small squarefree index or from the known CM
eigenvalues. Charge the multiplicative character expansion of
the coset if it is used. Also test the pure dilation
\(t_i=b(4i+1)\), which has a much smaller character expansion.
Reject a recurrence if its starting scalar is the required
answer or if it predicts zero whenever the reply is nonzero.

Write \(Q_0=6D,\ D=2^{111490646},\ X=2^{332981292}\),
\(R_0=\sqrt{X/D}=2^{110745323},\ B=2^{23}\),
\(M=\prod_{5\le p\le B}p,\ H=3R_0/16\), and \(A_0=Q_0H^2\).
The center is \(A=5D-1\bmod6D\) in
\([A_0,A_0+X/2^{40})\) with \((Q_0A\mid p)=-1\) at
each wheel prime. Put
\[
 f(q)=\eta(6z)^4=\sum c_Nq^N,\quad q=e^{2\pi iz},\qquad
 F_{r,s}=f(q)\sum_{k\in\mathbb Z}q^{Q_0(r+sk)^2}.
\]
At \(N=7\bmod24\) let \(C_N=\sum_{d^2\mid N}\mu(d)c_{N/d^2}\).
The Hurwitz calculation gives \(4\mid C_N\) and
\(C_N/4=2^{\omega(N)-1}\bmod2\). Since every \(d\) here
has \(d^2=1\bmod24\), inversion gives
\[
     c_N/4=\sum_{d^2\mid N} C_{N/d^2}/4=\tau(N)/2\bmod2 .
\]
For the second equality one can sum the primitive kernel
parities by the common divisor of the two coordinates of
the positive \(4u^2+3v^2\) representation. Equivalently a
contribution requires \(N=p^{2e+1}w^2,\ p\nmid w\), in which
case exactly \(e+1\) choices leave a prime power.
Thus the exact required bit is \([q^A]F_{r,s}/4\bmod2\),
with integer division following extraction. Every positive
residual exponent belongs to the same class seven modulo 24.

## Almost all centers are already squarefree

Write \(A=t v^2\) with \(t\) squarefree. Condition on any
admissible wheel residue. The remaining index runs over
\(G>2^{209000000}\) consecutive integers with step \(Q_0M\)
in \(A\). For \(v>1\) some prime \(p>B\) has \(p^2\mid A\).
At most \(G/p^2+1\) indices give this for a fixed \(p\),
since the step is a unit there. Consequently
\[
 \Pr(v>1)\le\sum_{p>B}p^{-2}+\sqrt X/G
             <8.1\cdot10^{-9}+2^{-42509354}.
\]
This uses the previous [reciprocal-square bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryone.md).
Even the integral over all integers gives \(1/B\) for the
first term. This charge is for the **one shared center**.
For any \(V>1\) the same argument over possible \(v\ge V\)
gives \(1/(V-1)+\sqrt X/G\) for integral \(V\), restricting
to integers coprime to the step. For example, forcing
\(t\le2^{330000000}\) restricts the draw to a set of
probability below \(2^{-1490000}\), since \(A>X/8\).
The good-center estimate for the full draw supplies no
prime-density guarantee after this restriction.

## Even a prescribed squarefree part faces the wheel

As \(D\) is a square, \(t=7\bmod24\) and
\[
                   (6t\mid p)=-1\quad (5\le p\le B).
\]
Choose \(u\) nearest \(\sqrt{6t}\) among integers coprime
to six, so the distance is at most two. Then
\(u^2-6t=7\bmod24\), which excludes \(0,\pm1\) and
divisibility by two or three. Each prime divisor exceeds
\(B\), by the wheel. Hence
\[
       B<|u^2-6t|\le4\sqrt{6t}+4,\qquad t>(B-4)^2/96.
\]

Under the same Dirichlet GRH as the plan there is a stronger
bound, **\(t>2^{768}\)**. Apply the explicit
[Chebotarev estimate](quadratic_line_radius_strip_grh.md)
to the identity class in \(\mathbb Q(\sqrt{6t})\), whose
degree is two and discriminant \(24t\). The Dedekind zeta
hypothesis follows from the quadratic Dirichlet factorization.
Two and three ramify and every other prime through \(B\)
is inert. Thus the split-prime count is zero. With
\(L=\log B\), equation (39) would imply
\[
 \frac{\operatorname{Li}(B)}{2\sqrt B}
 \le \frac L{8\pi}+\frac1{4\pi}+\frac6L+
       \left(\frac1{2\pi}+\frac3L\right)\frac{\log(24t)}2 .
\]
The left side exceeds 96 by integrating twice by parts
from two, using
\(\operatorname{Li}(B)\ge B/L+B/L^2-10\),
\(15.94<L<15.95\) and \(\sqrt B>2896\).
For \(t\le2^{768}\) the right side is below
\(1.1+.174\cdot773\cdot.694<95\).
This rules out a small-index table even for a redesigned
center. The size bound alone does not price a method
polynomial in the bit length.

## Price of the multiplicative-character route

Put \(g=(r,s),\ m=s/g,\ R=r/g\). For \(m>2\), orthogonality
over the units gives the exact characteristic-zero expansion
\[
 F_{r,s}=\frac1{\varphi(m)}
   \sum_{\substack{\chi\bmod m\\\chi(-1)=1}}\bar\chi(R)
     f(q)\sum_{u\in\mathbb Z}\chi(u)q^{Q_0g^2u^2}.             \tag{1}
\]
Each even character occurs with nonzero coefficient. Indeed
the \(\varphi(m)/2\) signed cosets, identifying only opposite
unit residues, have disjoint square supports. Multiplication
by \(f\) is injective. Their multiplicative translates are
the regular representation of the unit group modulo sign.
Thus a full diagonal expansion needs every one of those
characters. The coset series remain linearly independent
modulo two by the same support argument, also after
multiplication by \(\mathcal X^7\). Division by \(\varphi(m)\)
in (1) is over characteristic zero. Reducing the character
sums separately modulo eight before dividing can lose bits.
This rank calculation concerns the full mask and its
translates. One scalar coefficient could have cancellations.

For \(n=2^j,\ 18\le j\le22,\ B_n=H/n,\ U=R_0/2^{250}\)
the complete rows take \(b_0=B_n/2+v_0,\ b_1=B_n+v_1\)
with independent uniform \(0\le v_i<U\). At depth \(h\)
use \(r=2b_0+1+2b_1c,\ s=2^{h+1}b_1,\ 0\le h\le j\).
As \(r\) is odd,
\[
             g=(b_1,\,2v_0+1-v_1)
\]
is common to every descendant. Equality \(2v_0+1=v_1\)
has probability at most \(1/U\). Otherwise \(g\le2U\)
and \(m\ge B_n/U\ge3\cdot2^{224}\).
For any odd \(a>1\), the chance that it divides both
\(b_1\) and \(2b_0+1\) is at most \((1/a+1/U)^2\) by
independence. A union bound over \(2^{130}<a\le2U\)
plus the equality case gives
\[
       \Pr(g>2^{130})\le 2^{-130}
              +(5+2\log(2U))/U <2^{-129}.
\]
Also \(m<2^{110745324}\). The primes at most \(B\)
contribute less than 29 to \(m/\varphi(m)\), and the
larger primes contribute at most
\(\exp(110745324/(23 B))<2\) using
\(-\log(1-1/p)\le1/(p-1)\). Thus
\[
  \frac{\varphi(m)}2>\frac m{116}>
  \begin{cases}
    2^{218}&\text{outside the equality case},\\
    2^{110745162}&\text{when }g\le2^{130}.
  \end{cases}
\]
The second bound uses \(B_n\ge3\cdot2^{110745297}\)
and \(m\ge2B_n/g\). A union over all five rows costs
less than \(2^{-126}\) in probability, including every
adaptive descendant. This rules out visiting the whole
character expansion within the proposed acquisition budget.

## The missing Shimura scalar

Each summand in (1) before its scalar is a cusp form of
weight \(5/2\), a weight-two cusp form times a holomorphic
unary theta of weight \(1/2\). One can take a common level
divisible by \(36\) and \(4Q_0g^2m^2\), with the natural
theta character. For any such scalar component
\(J=\sum a_J(l)q^l\) with nebentypus \(\varepsilon\),
the classical squarefree-index Shimura lift to weight four
has coefficients
\[
 [q^w]\operatorname{Sh}_t J
     =\sum_{d\mid w}\varepsilon(d)(t\mid d)d\,
                        a_J\big(t(w/d)^2\big).              \tag{2}
\]
Use the Kronecker symbol and extend characters by zero on
nonunits. Here the half-integral weight is \(k+1/2\)
with \(k=2\), so the sign in the twist is positive.
In particular
\[
                   [q]\operatorname{Sh}_A J=a_J(A)
                     \quad\text{if }v=1.
\]
Even when \(J\) is a simultaneous eigenform, identifying
its normalized integral-weight eigenform only determines
the ratios to that first scalar when it is nonzero.
If it vanishes, normalization cannot recover a missing
nonzero contribution. For the sampled center (2) almost
always begins with the requested scalar itself. Every
good-prime \(T(p^2)\) preserves the rational square class
of the Fourier index. Starting from another squarefree
class cannot reach it via these operators. The known CM
eigenvalues of \(f\) do not supply those of the product.
For example a Hecke operation on the CM factor addresses
\(p(A-Q_0u^2)\), which even at the scaled center \(pA\)
requires replacing \(u^2\) by \(p u^2\). A nonzero square
cannot be transformed this way within the same unary scale.

## Pure dilation and the other side of the dichotomy

Take odd \(b\) with \(t_i=b(4i+1)\), keeping the same
signed block of \(n\) indices. At depth \(h\) one has
\(g=b,\ R=4c+1,\ m=2^{h+2}\), so (1) now has just
\(2^h\) terms. Suppose
\[
                    b\ge(1-2^{-30})H/(2n).                \tag{3}
\]
This includes rounding \(H/(2n)\) to a neighboring odd
integer and perturbations of size \(U\). Each character
component has order exactly \(1+Q_0b^2\) at infinity,
from \(u=\pm1\) and \(c_1=1\). Their coefficients at
this order are two. If \(v>1\), every prime divisor
\(p\mid v\) satisfies \(p\ge2^{23}+1\ge2n+1\). Hence
\[
     \frac{\sqrt{A/Q_0}}p
       <\frac{H(1+2^{-37})}{2n+1}
       <(1-2^{-30})\frac H{2n}\le b .
\]
Thus **all** lower terms in (2) at \(w=v\) vanish
separately for every character. The first coefficient
of each lift is zero. More generally every positive
\(w\le v(1-2^{-29})/(2n)\) has zero coefficient there,
since \(tw^2<Q_0b^2\). The coefficient at \(v\)
is exactly \(a_J(A)\). Consequently a proposal taking
each lift to be a scalar multiple of one normalized
eigenform predicts a zero reply on the entire \(v>1\)
branch. A nonzero reply needs additional information,
for example cancellation among different eigenforms at
the first coefficient. Putting a common prime divisor of
\(b\) and \(v\) into the dilation to scale both sides
down makes every candidate divisible by its square.

The large order at infinity also prices an attempt to
replace the entire series by a small scalar modular form
of the same weight. In the affine case every root has
absolute value at least \(B_n-2U\), by checking the two
nearest indices \(0,-1\). In the pure dilation case it
is at least \(b\). Both give order greater than
\(2^{332981243}\) by (3) and \(A_0=27X/128\).
For a nonzero holomorphic scalar form of weight \(5/2\)
on a subgroup containing translation by one and \(-I\),
the index in \(\mathrm{SL}_2(\mathbb Z)\) is at least
\(24/5\) times that order by the valence formula, or by
raising to a power that clears the multiplier. This
concerns exact full-series replacements and explicit
bases. A specially computed single coefficient might
avoid such a basis.

At \(h=0\) pure dilation does admit a separate binary
simplification. The signed progression \(4i+1\) visits
each positive odd absolute value exactly once. By
Jacobi's identity the unary factor in characteristic two
is \(\mathcal X(q^{2Db^2})^3\). Even roots would still
give the same proof and wheel residues since \(2D\mid Q_0\).
If \(b=3\cdot2^e\) exactly, the product is
\(\mathcal X^7\mathcal X(q^9)^{6D\,2^{2e}}\). If a new
radius made \(b=2^e\) possible it would become
\(\mathcal X^{7+6D\,2^{2e}}\). Fixed dilations require
a fresh supply and pair bound, and this simplification
does not evaluate the indicated high coefficient.

This is a paper test with no arithmetic jobs. The failures
above concern a full multiplicative expansion, a lift
normalized from the first scalar, and a direct use of
CM Hecke scaling. They leave open an implicit computation
of the actual scalar. No acquisition timing or improvement
to the probability or proof budget follows.
