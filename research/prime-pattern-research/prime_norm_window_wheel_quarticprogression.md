# Exact signed powers in quartic prime-modulus alternatives

## Protocol · December 20, 2026

The [finite-sign test](prime_norm_window_wheel_quarticray.md)
left a possible early rejection. A prime modulus can match the
Jacobi signs and cubic splitting of a composite, yet the matching
power root might fail to equal a signed power of two on the
original exponent progression. If enough composites failed this
stronger condition it could avoid most full tests. The
prime-researcher agent proposed a conditional obstruction using
the [large-index estimate](prime_norm_window_wheel_quarticindex.md)
and supplied five toy witnesses. Treat these as seen data.

* Try to prove positive density of matching prime moduli at
  fixed exponent modulus and fixed admissible finite observations.
  Check every intersection of the ray, cubic and power fields.
  Determine exactly which population gets a quantitative fraction.
  Reject an implication about actual prime values unless the
  equality of the prime modulus and the entire integer follows.
* Independently replay the five agent witnesses with \(m=6\),
  \(c=1\), exponent step 12 and modulus 24. Use FLINT for
  primality and polynomial factor degrees, ordinary Jacobi
  symbols and direct modular powers. Require the stated exponent,
  sign vector, index, root type, congruences and a proper divisor
  of the corresponding larger signed-power integer in each case.
  Check simultaneous floor powers at divisors of six. Include
  a bad parity and a modulus exceeding the two-adic threshold.
* Reuse all 113 composite demands of the earlier study. Replace
  the parity-only constraint by steps 12 and 60 in the quotient
  exponent. Stop at 65,536, including misses. Compute membership
  by an order test and check every accepted witness with literal
  powers in the progression. Require the expected cubic type,
  three signs, both congruences and the signed-power identity.
  Count a mismatch as a failed check. A finite miss does not
  refute a density theorem. Also exhaust small cyclic groups
  through order 48 for the membership and lift-count identities.

Use one low-priority M4 thread, aiming below two CPU seconds.
No new ranking labels, full-size powers, cloud or GPU. Give no
credit toward the current [calendar](prime_norm_window_wheel_quarticsteps.md)
from prime-modulus compatibility alone.

## Conditional result

Requiring an exact signed power in any fixed exponent
progression still allows a positive density of matching
prime moduli. Assume GRH for the Dedekind zeta functions of
\(E_j=\mathbb Q(\zeta_j,(-2)^{1/j})\), for all \(j\ge1\).
The argument uses this assumption only to control large
multiplicative indices. Every finite truncation uses ordinary
Chebotarev. The prime-researcher agent proposed the argument,
and a second agent checked the field intersections and the
order of the limits.

Let \(g=-2,\ f(Y)=Y^4+sY^3+vY^2+1\) be one of the
[633 signed rows](prime_norm_window_wheel_quarticdual.md).
Fix \(m,H\ge1,\ 0\le r<m,\ c=g^r,\ t=g^e\) with \(e\ge0\)
and \(N=F(t)>1\) odd where \(F(T)=f(cT^m)\).
Fix a modulus \(M\), a finite set of integral polynomial
signs at \(t\), and a remaining cubic cycle type compatible
with the discriminant sign. Assume the original ideal below
is coprime to the chosen ray modulus and the relevant bad
primes, including divisors of \(2mM\Delta_v\) and the sign
conductors and norms. In particular only nonzero signs are
treated. Then a positive natural density of rational primes
\(p\) admits some \(e'=e+Hj,\ j>0\) with

\[
 p\mid F(g^{e'}),\quad p\equiv N\pmod M,\quad
 (P(g^{e'})/p)=(P(t)/N)
\]

for every tested polynomial \(P\), with the prescribed
remaining cubic type at the root \(cg^{me'}\). For fixed
\(p\) there are arbitrarily large such exponents. One may
also impose \(g^{e'}\equiv t\bmod M\) provided
\(e\ge\nu_2(M)\), by enlarging \(H\) by the order of \(g\)
on the odd part of \(M\) using a least common multiple.
If \(e<\nu_2(M)\), every larger exponent has a different
residue modulo \(2^{e+1}\). The extra condition is then
impossible.

The conclusion supplies divisors of larger values. It gives
neither \(p=F(g^{e'})\) over the integers nor a distribution
of primes among candidate values. In particular a rejection
based on the impossibility of *any* prime modulus carrying
these observations fails under the assumption. A test using
the exact integer height remains outside the argument.

### Encoding the observations

Use the [principal ideal calculation](prime_norm_window_wheel_quarticray.md)
with \(f(\alpha)=0,\ \beta^m=\alpha/c,\ L=\mathbb Q(\beta)\),
\(\xi=1/\beta\) integral. Then
\(J=(1-t\xi)\) has absolute norm \(N\). Set
\(\gamma=\beta/t\). At every prime dividing \(J\), both
\(t\) and \(\beta\) are units and \(\gamma\equiv1\bmod J\)
in the localized ring. The quadratic symbol of \(\gamma\)
at \(J\) is therefore positive. Choose a narrow ray field
\(B/L\) containing \(L(\sqrt\gamma,\sqrt{\Delta_v},\zeta_M)\)
and all sign extensions. In particular the Artin element
of \(J\) fixes \(\sqrt\gamma\). Its action on the remaining
quadratic fields and roots of unity imposes the given signs
and \(p\bmod M\).

Let \(A\) be the splitting field of \(f\) and \(T=BA\).
The [field checks](prime_norm_window_wheel_quarticforced.md)
give \(S_4\) and \(\Delta_v>0\) on the whole panel. The
[power exclusions](prime_norm_window_wheel_quarticdual.md)
and [rational descent](prime_norm_window_wheel_quarticorbit.md)
give irreducibility of \(f(b Z^n)\) over metabelian Galois
extensions of the rationals for \(b\in\mathbb Q^\times\)
and \(n\ge1\). The cubic argument in the ray study gives
\(\operatorname{Gal}(AL/L)=S_3\). Its only nontrivial abelian
quotient is the discriminant sign. Thus the ray element and
each permitted cubic conjugacy class are jointly possible
on \(T\), with positive density among prime ideals of \(L\).
Higher residue degrees contribute density zero by norm.

### The exact fraction given the index

At an odd rational prime \(p\), write
\[
 I_p=[\mathbb F_p^\times:\langle g\rangle],\qquad
 D_p=[\mathbb F_p^\times:\langle g^H\rangle]
     =I_p\gcd(H,\operatorname{ord}_p(g)).
\]
Condition on a degree-one prime ideal of \(L\) realizing
the above Artin conditions with \(D_p=d\). For any fixed
\(d\) of positive such density, the relative density where
the distinguished root \(\beta\) belongs to \(t\langle
g^H\rangle\) is exactly
\[
                         \frac{\gcd(2,d)}{d}.
\]
This is a fraction of **prime ideals**, before any rational
prime with several possible roots is counted only once.

First impose just finite splitting tests, including
\(d\mid D_p\). This condition is equivalent to splitting
completely in \(\mathbb Q(\zeta_d,(g^H)^{1/d})\), away
from ramification. Choose a finite Galois extension \(R\)
generated by the required rational radicals over a cyclotomic
field containing all their roots of unity, \(\mu_d\) and
\(\sqrt{\Delta_v}\). Put
\[
 \theta^d=\gamma,\qquad U=LR(\theta),\qquad V=U\cap T.
\]
Irreducibility of \(f(ct^m Z^{md})\) over \(R\) gives
\([R(\theta):R]=4md\), since \(t\theta^d=\beta\).
Thus \(L,R\) are linearly disjoint, the group over \(LR\)
consists of all \(d\) translations of \(\theta\) by \(\mu_d\),
and every automorphism of \(R\) lifts fixing \(\theta\)
and \(L\).

The commutator of \(\operatorname{Gal}(U/L)\) lies among
the translations on the rational radicals and \(\theta\),
since the cyclotomic quotient is abelian. A lift fixing
\(\theta\) of complex conjugation on \(R\) inverts these
translations. Its restriction to \(V\) also extends to
\(T\), fixing \(\sqrt{\Delta_v}\) because the discriminant
is positive. On the \(T\) side the commutator lies inside
\(1\times A_3\) in the ray and cubic actions. The extension
centralizes it, since its cubic action is even. The derived
group on the common quotient is therefore both inverted
and centralized, with order dividing three. It is trivial.

Thus \(V/L\) is abelian. The squares of the independent
translations over \(LR\) fix \(V\) by inversion, giving
\(V\subseteq LR\) for odd \(d\), and
\(V\subseteq LR(\sqrt\gamma)\) for even \(d\). In the
even case \(V\) contains \(\sqrt\gamma\), so
\(V=(LR\cap T)(\sqrt\gamma)\). Indeed an element
\(a+b\sqrt\gamma\) with \(a,b\in LR\) can be split into
its two terms by an automorphism over \(LR\) negating
\(\sqrt\gamma\) and preserving \(T\) by normality.

For each compatible pair of actions on \(T\) and \(LR\),
the lift fixing \(\theta\) agrees on \(V\). At odd \(d\)
all \(d\) translations are compatible. At even \(d\) exactly
the \(d/2\) even translations agree with the required action
on \(\sqrt\gamma\). Since \(p\equiv1\bmod d\), Frobenius
fixes one \(d\)-th root precisely when it fixes all. Exactly
the zero translation works. These conditions are invariant
under conjugation. Chebotarev gives the displayed fraction
for \(\gamma\) to be a \(d\)-th power with these finite tests.

### Passing to the true subgroup

Impose \(d\mid D_p\) and \(d\ell\nmid D_p\) for every
prime \(\ell\le z\). A false positive has \(D_p>dz\),
hence \(I_p>dz/H\). Equations (2) and (4) of the
[index estimate](prime_norm_window_wheel_quarticindex.md),
using any fixed \(y\ge1\) in the divisor argument and then
letting the dyadic block grow, give upper prime density
\(O(1/y)\) for \(I_p>y\). There are at most \(4m\)
degree-one ideals per rational prime. Consequently the
finite-test densities tend to the exact-index densities
as \(z\) tends to infinity at fixed \(d,H,m\). At least
one finite \(d\) has positive mass since the original
signature has positive density and the tail tends to zero.

Cyclicity gives \((\mathbb F_p^\times)^d=\langle g^H\rangle\)
at index \(d\). Therefore \(\gamma=\beta/t\) being a
\(d\)-th power is exactly the desired exponent condition.
Each matching prime admits infinitely many larger exponents
by adding whole periods. Projecting to rational primes preserves
positive lower density by the \(4m\) bound. Natural density
also exists. For finitely many \(d\) and finite \(z\), the
existence of a suitable degree-one ideal is a union of Frobenius
classes in the normal closure over the rationals. First pass
to the limit in \(z\) with the finite set fixed, then increase
the index cutoff, using the same tail estimate each time.

Several powers \(g^{\lfloor a/m_i\rfloor}\) fit together
by taking \(m=\operatorname{lcm}(m_i)\), \(a=me+r\).
The individual powers become
\(g^{\lfloor r/m_i\rfloor}t^{m/m_i}\).
Fixed eventual congruences and the previously derived sign
periods can be included in the exponent step once each
relevant exponent has reached the corresponding tail.
The argument gives no uniform estimate for growing signatures
or bounds for the first matching modulus.

## Finite checks

The [replay](prime_norm_window_wheel_quarticprogression.py)
matched all five prior witnesses and the three allowed cubic
types. Each row also verifies the simultaneous powers at
divisors of six and the deliberate parity and even-modulus
failures. The sign column lists the three symbols at
\(t+1,t-1,t^2+t+1\) followed by the discriminant sign.

| \(v,s,e\) | Signs | Prime modulus | \(e'\) | Quartic factor degrees | \(D_p\) |
|---|---|---:|---:|---|---:|
| −5, −1, 5 | −+++ | 23,417 | 14,741 | 1, 3 | 8 |
| −5, −1, 5 | −+++ | 103,457 | 23,237 | 1, 1, 1, 1 | 8 |
| 1, 1, 4 | ++++ | 4,201 | 1,576 | 1, 1, 1, 1 | 24 |
| 1, 1, 4 | ++++ | 71,257 | 15,916 | 1, 3 | 24 |
| 5, 1, 4 | +++− | 3,761 | 76 | 1, 1, 2 | 80 |

The cyclic replay passed 38,024 membership tests and 876
compatible translations. The earlier 36 toy labels had two
primes and 34 composites. Of 108 representations, 32 failed
the unit gate and six came from prime labels. The 70 admissible
composite representations gave 113 demands. Testing 20,485
prime and polynomial pairs through 65,536 gave the following
finite coverage. Every accepted root was reached by the literal
signed-power recurrence.

| Exponent step | Three-cycle | Transposition | Identity | Matched | Missing |
|---|---:|---:|---:|---:|---:|
| 12 | 41 | 27 | 36 | 104 | 9 |
| 60 | 41 | 27 | 32 | 100 | 13 |

The largest first matching prime in both scans was 59,513.
The largest accepted lifted exponents were 78,764 and 382,503.
Every step-60 hit admitted a step-12 match at or before the
same modulus. Limited coverage here gives no rejection rule.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticprogression.py
~~~

The M4 replay used .94 CPU and 1.03 wall seconds with peak
37,486,592 bytes. The agent's independent arithmetic was
unmetered. No new GPU, cloud or target labels. All candidates,
2,179,159 slots, proof and replay costs and the **278,386.15
projected years** at conditional score .500090630 carry over.
The next decisive test must use information absent from a
matching prime modulus, such as the exact height of the integer.
