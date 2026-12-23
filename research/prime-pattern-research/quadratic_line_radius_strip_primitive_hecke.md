# Keeping the nonzero classes modulo three

## Protocol · 2026-12-19

For \(A=p^4(p+3v^2)\) with \(p=13\bmod24,\ p=5\bmod16\)
and \(v\) odd prime to \(3p\), study the mark sum at
\(N=A-3u^2>0\) over positive odd \(u\) with \((u,3p)=1\).
Require a formula for
the raw parity difference before and after the \(p^2\)
scaling. Test whether it is zero, or is predicted by the
cubic character of two. Reject an identity on a single
failed coefficient. Use the exact Sturm bound at level
27, weight 7 and a tiny set of direct norm checks. This is
an algebraic identity test, with no prime-density fitting.

The initial Hecke vectors suggest rank two, a nilpotent
second generator and an exact cubic coefficient. Verify
all vectors through the Sturm bound with the independent
odd ternary count. Test every split prime through 1,024,
including every prime in the stricter class \(37\bmod144\).
For a direct end-to-end check use \(v=1\), the first
few \(13\bmod24\) primes through 181 at exponent \(2\),
then \(p=13\) at exponents \(4,6\). The proposed extension
to exponent six predicts primitive parity one without
the cubic condition.

## The two Euler projections

Use the [positive norm marker](quadratic_line_radius_strip_other_forms.md)
\(f(N)=\tau(N)/2\bmod2\) for \(N\equiv13\bmod24\).
Take any \(A>0,\ A=0\bmod8,\ A=1\bmod3\) and define
\[
 R(A)=\bigoplus_{\substack{u>0\text{ odd}\\3\nmid u\\3u^2<A}}
 f(A-3u^2).
\]
Let \(\Delta_j=\sum_{x>0,\ x\ {\rm odd}}q^{jx^2}\) and
\(E(q)=\prod_{n\ge1}(1-q^n)\). Euler's pentagonal formula
gives \(\Delta_1+\Delta_9=qE(q^{24})\) modulo two, since
the positive odd integers prime to three are \(|6k-1|\).
By Jacobi's identity \(\Delta_{12}=q^{12}E(q^{24})^{12}\)
modulo two. The marker \(x^2+12y^2\) forces \(3\nmid x\).
Consequently
\[
 R(A)=[q^A](\Delta_1+\Delta_9)\Delta_{12}(\Delta_3+\Delta_{27})
     =[q^A]q^{16}E(q^{24})^{13}E(q^{72})=a(A/8),
\]
where
\[
 F(z)=\eta(3z)^{13}\eta(9z)=q^2 E(q^3)^{13}E(q^9)
       =\sum_{n>0}a(n)q^n,\qquad q=e^{2\pi iz}.
\]
All coefficient equalities below are modulo two.

## A two-dimensional Hecke calculation

The eta quotient criterion puts \(F\) in
\(S_7(\Gamma_0(27),\chi_{-3})\). The two weighted sums of
the eta exponents are \(48,120\), the character comes from
\(-3^{15}\), and all cusp orders are positive. The index
is 36, giving Sturm bound \(7\cdot36/12=21\). For a
character-free check, square any putative difference.
Its square has trivial character and weight 14, and the
vanishing required through 42 follows from vanishing
through 21 before squaring.

For \(3\nmid n\) the coefficient formula is
\[
 [q^r]T_n F=\sum_{\substack{d\mid(n,r)\\d\ {\rm odd}}}
 a(nr/d^2).
\]
The omitted terms vanish because their integer factor
\(\chi_{-3}(d)d^6\) is even. Thus even indices in the
Sturm calculation are essential, with \(T_4^2=T_{16}\)
modulo two. For \(n=1\bmod3\), \(T_nF\) is supported only
at \(r=2\bmod3\). Encode its seven Sturm bits at
\(r=2,5,8,11,14,17,20\) with the earliest as the low bit.
The [finite check](quadratic_line_radius_strip_primitive_hecke.py)
using Euler products and independently using odd ternary
representations gives
\[
\begin{array}{c|rrrrrrr}
 n&1&4&7&10&13&16&19\\ \hline
 T_n F&47&17&62&0&47&0&62 .
\end{array}
\]
In particular \(G=T_4F\) and \(F\) are independent,
\(T_7F=F+G\) and \(T_4^2F=0\).

For any prime \(p=1\bmod3\), this table suffices to prove
\(T_pF=\alpha_p F+\beta_p G\) with binary coefficients.
Indeed, on the span of \(T_rF\) for \(r=2\bmod3,\ r\le21\),
all coefficients are supported on \(1\bmod3\). By Sturm
the seven coefficient functionals at the displayed \(n\)
span the dual. Express the \(p\)-th coefficient functional
as their linear combination on this span. Symmetry of the
coefficient formula in \(n,r\) then expresses the first 21
coefficients of \(T_pF\) by the same combination of \(T_nF\).
Sturm gives equality everywhere. This argument needs neither
an eigenbasis nor a semisimplicity assumption.

Write \(g=\eta(3z)^2\eta(9z)^2\), of weight two, level 27
and trivial character by the eta criterion (sums 24,24).
The hexagonal theta series
\(\Theta=\sum_{a,b\in\mathbb Z}q^{a^2+ab+b^2}\)
has weight one, level three and character \(\chi_{-3}\)
by the binary theta transformation law. Since \(\Theta=1\)
modulo two by simultaneous negation, \(g^2\Theta^3\) gives
the required weight-seven lift of \(g^2\). Its Sturm vector
is 17. Hence \(G=g^2\bmod2\). Commuting \(T_p\) with
\(T_4\) gives \(T_pG=\alpha_p G\), so comparison at \(q^2\)
gives
\[
 \alpha_p=[q^{2p}]G=[q^p]g .
\]

For the unique positive pair \(p=c_p^2+3b_p^2\),
\[
 \alpha_p=[3\nmid b_p].
\]
In fact \(g=qE(q^6)E(q^{18})\bmod2\), so its coefficient
counts positive odd \(x,y\) prime to three with
\(x^2+3y^2=4p\). The [binary substitution](quadratic_line_radius_strip_primitive_orbits.md)
gives exactly two choices \(x=|c_p\pm3b_p|,\ y=|c_p\mp b_p|\).
Both \(y\)'s are units at three if \(3\mid b_p\), and just
one otherwise.

Equivalently \(\alpha_p=0\) iff two is a cube modulo \(p\).
To see this by cubic reciprocity, let
\(\omega=(-1+\sqrt{-3})/2\) and
\(\pi=c_p+b_p\sqrt{-3}\in\mathbb Z[\omega]\).
Modulo two, \(\pi=1\) since \(c_p,b_p\) have opposite parity.
Take its primary associate \(\pi'\equiv-1\bmod3\).
This requires only a sign exactly when \(3\mid b_p\), since
the coefficient of \(\omega\) in \(\pi\) is \(2b_p\).
Otherwise a nontrivial cube root of unity is also required.
The primary prime 2 has residue field \(\mathbb F_4\), so
\((2/\pi')_3=(\pi'/2)_3=\pi'\bmod2\). The norm-pair criterion
alone suffices for all the following conclusions.

## The primitive correction

Let \(p=13\bmod24\) be prime, \(v>0\) odd with \(3\nmid v\)
and \(3v^2<p\). Write
\[
 m=(p+3v^2)/8,\qquad A_e=8mp^{2e},\qquad
 B_e=\bigoplus_{\substack{u>0\ {\rm odd},\ (u,3p)=1\\3u^2<A_e}}
             f(A_e-3u^2).
\]
Here \(p\nmid m\). In particular the additional choices
\(p=1\bmod9,\ p=5\bmod16,\ v=1\bmod24\) give
\(A_e=4\bmod9,\ A_e=8\bmod16\). On these centers
\(3\nmid u\) is equivalent to \(N=1\bmod9\).

For \(e\ge1\), inclusion-exclusion gives
\[
 B_e=1\oplus R(A_e)\oplus R(A_{e-1}).
\]
Indeed removing \(p\mid u\) compares \(f(p^2M)\) with \(f(M)\)
for \(M=A_{e-1}-3w^2,\ u=pw\). Their difference is
\([M=pz^2]\) by the divisor-count parity, including the
case \(p\mid z\). Each solution of
\[
 3w^2+p z^2=p^{2(e-1)}(p+3v^2)
\]
can be divided by \(p^2\) on both sides \(e-1\) times,
as first \(p\mid w\) and then \(p\mid z\). At the bottom
\(p+3v^2<2p\) forces \(z_0=1,\ w_0=v\). This is exactly one
correction at \(u=p^e v\), and \(3\nmid u\). The correction
comes from the change under scaling, so it persists even
when \(p^{2e+1}\) itself is unmarked.

Put \(t=T_p\). Modulo two the Hecke recurrence is
\(T_{p^j}=tT_{p^{j-1}}+T_{p^{j-2}}\). On \(F\), commutation
with \(T_4\) and \(T_4^2F=0\) imply
\(t^2F=t^4F=t^6F=\alpha_p F\). Explicitly,
\[
 \begin{aligned}
 T_{p^2}F&=(t^2+1)F=(1+\alpha_p)F,\\
 T_{p^4}F&=(t^4+t^2+1)F=F,\\
 T_{p^6}F&=(t^6+t^4+1)F=F.
 \end{aligned}
\]
Since \(p\nmid m\), the \(m\)-th coefficient of each is
\(a(p^{2e}m)=R(A_e)\) for its corresponding exponent.
Therefore
\[
 \boxed{B_1=B_2=1\oplus\alpha_p a(m),\qquad B_3=1.}
\]
This makes the sixth power uniform in all allowed \(p,v\).
For the lower powers a scalar-zero prime is sufficient.
The next constructions avoid any extra condition on its
cubic character.

## Enforcing the answer at a small screened prime

For \(r=7\) or \(31\) require \(p=1\bmod r\), as in the
wheel construction. Impose one of
\[
 v_7(p+3v^2)=3,\qquad v_{31}(p+3v^2)=2.
\]
Each condition is available locally. At 7 take \(v=\pm3\bmod7\)
and at 31 take \(v=\pm14\bmod31\). The derivative \(6v\)
is a unit. Lift the root to the indicated power and choose
any of the \(r-1\) nonlifting next digits. These congruences
are compatible with \(v=1\bmod24\) by CRT.

Screen out \(r\mid u\) as well. Since \(r\ne13\bmod24\),
\(f(r^2M)=f(M)\). Thus for each raw term the screened
parity is \(R(A_j)\oplus R(A_j/r^2)\). The correction at
\(p^e v\) survives because \(r\nmid v\).
For \(r=7\), \(T_{7^3}F=T_7^3F=T_7F\) since \(T_7^2F=F\).
The first two terms agree at every index with exact valuation
three and its quotient by 49. For \(r=31\),
\(31=2^2+3\cdot3^2\), so \(T_{31^2}F=F\). This gives the
corresponding equality at exact valuation two. Both raw
terms cancel after the extra screening, giving **odd parity
for every \(e\ge1\)** on \((u,3pr)=1\). The alternative
\(v_7(p+3v^2)=6\) also works by the fourth and sixth powers.

For the [TF24 target residue](quadratic_line_radius_strip_other_forms.md),
\(C=2\bmod49\) and \(C=1\bmod31^2\). Since \(r^2\mid A_e\),
the local requirement on a target is \(3u^2=-C\bmod r^2\),
or \((3u)^2=-3C\bmod r^2\). It has the explicit unit roots
\(u=\pm9\bmod49\) at seven and \(u=\pm293\bmod961\) at 31.
This establishes local compatibility. The total parity on
all screened \(u\) still includes other residue classes.

### Alternative above the sieve cutoff

One can instead use the prime
\[
 Q=16\,777\,291=4096^2+3\cdot5^2>2^{24}.
\]
Trial division by the primes through 4096 certifies this
small auxiliary prime. Here \(\alpha_Q=1,\ T_{Q^2}F=0\).
Choose \(p=1\bmod Q\) and impose \(v_Q(p+3v^2)=2\).
The initial root \(v=5/4096=1\,118\,213\bmod Q\) lifts
to \(Q^2\), then one avoids its unique lift to \(Q^3\).
The fixed modulus \(Q^3\) takes 73 bits. Now \(a(m)=0\)
by the exact valuation and the Hecke formula, giving
\(B_1=B_2=1\) with the original screen. In this variant
the sum includes \(Q\mid u\).

## Audit and remaining costs

Run `/usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_primitive_hecke.py`.
The Euler and direct ternary implementations agree through
399, covering every Sturm product \(nr\). The coefficient
test checked all 82 split primes through 1,024, with 25
zero and 57 unit scalars. All four primes \(37,181,613,757\)
in the stricter class \(37\bmod144\) have scalar one. As
separate controls, the exact Hecke vectors at \(7^3,31^2\)
and the direct norm sums at base indices \(2,5,11\) agree
with their predicted scaled rows.

For \(v=1\), direct enumeration of \(x^2+12y^2=A-3u^2\)
at \(e=1\) gave primitive parities \(0,0,0,1,1,0\) for
\(p=13,37,61,109,157,181\), respectively. At \(p=13\)
the fourth power gave zero and the sixth power gave one
at \(A=77\,228\,944\), with both raw sums one. At \(p=37\)
the failed unconditioned square-power claim already occurs
with \(p=37\bmod144\). The exact Sturm proof covers all
higher indices. The controls use overlapping small inputs,
so these checks supply no out-of-sample estimate of prime
enrichment.

The final replay on one low-priority Apple M4 thread,
Python 3.14.6, used 0.12 CPU seconds, 0.13 wall seconds,
18,120,704 bytes peak RSS. Including the initial vector,
direct and auxiliary checks used 0.53 CPU seconds in total,
peak 18,202,624 bytes. No training, GPU or cloud work.
The local sufficient conditions are explicit and the
parities exact. Existence of large centers in prescribed
size windows, restriction to the full target progression,
finding a marked position, excluding square-multiple marks,
primality proof and independent replay need separate
arguments before any end-to-end speedup can be credited.
