# Hecke operators before the grid shifts

On the [first weighted query](grid_joint_diagonals.md), applying an
ordinary Hecke operator \(T_s\) to the two-square series before the
shifts gives the original bit for square \(s\), and zero for nonsquare
\(s\), for every \(s\) prime to six.

More generally, knowing every unshifted prime Hecke equation through
\(2^{34}\), the original support class, all coefficients below
\(1+20535568\cdot 2^{332192806}\), and the other 296 scheduled answers
still leaves both possibilities for the first answer. The
[replay](grid_translate_hecke.py) constructs a formal perturbation
changing exactly that answer. It also exhibits 297 independent
response columns on the actual unresolved labels.

This concerns deductions from the stated equations. Other identities
specific to the original theta product, including its fixed level,
can supply additional data. The exact first bit remains open.

## The two-dimensional action

Over the binary field let \(W=\sum_{a>0,3\nmid a}q^{a^2}\),
\(D=W+W^4=\sum_{(a,6)=1,\ a>0}q^{a^2}\), and
\(P=W^{17}(1+W^3)\). By the [two-square identity](grid_run_theta.md),
\(P(n)=[q^n]P\) is \(\tau(n)/2\bmod2\) for \(n=17\bmod24\)
and zero otherwise. For \(s\) prime to six put
\[
       (T_s F)(n)=\sum_{d\mid(s,n)}F(sn/d^2).
\]
One has
\[
       T_sP=[s\text{ square}]P+P(s)D,\qquad
       T_sD=[s\text{ square}]D.
\]

For a prime \(p>3\) write \(n=p^e m,\ p\nmid m\). The two terms
\(P(pn)\) and \(P(n/p)\), taking the second as zero for \(e=0\),
can contribute only if \(pn=17\bmod24\). Their sum is then
\((e+1)\tau(m)\bmod2\), so it detects a square \(n\) and requires
\(p=17\bmod24\). The two square indicators for \(D\) cancel.
Hence \(T_pP=[p=17\bmod24]D\) and \(T_pD=0\).
For coprime indices the operators multiply, and
\(T_{p^{a+1}}=T_pT_{p^a}+T_{p^{a-1}}\) for \(a\ge1\), directly
from the divisor sum. On this two-dimensional span the coefficient
of the identity is therefore one exactly at squares. Reading the
coefficient of \(q\) gives the remaining entry \(P(s)\).

Every [scheduled scalar](grid_scalar_double.md) pairs its weights
with indices \(N_u=1+B(3u+1),\ B=2^{332192806}\).
All are \(17\bmod24\), so \(D(N_u)=0\). The same zero or original
answer rule holds for the scalar with any choice of shifted weights.

## Separate multiplications and square dilations

Write \(U_pF(n)=F(pn),\ V_pF(n)=F(n/p)\), with value zero at
noninteger arguments. Then \(T_p=U_p+V_p\), and
\[
       U_{p^2}P=P+[p=17\bmod24]V_pD.
\]
The [two-screen archive](grid_joint_diagonals.md) supplies
254,672 remaining labels. At all of them write \(N_u=a_u^2R_u\),
where \(a_u^2\) is the entire part supported on primes up to \(Z=2^{34}\).
The [valuation pass](grid_scalar_double.md) leaves only even exponents
through \(2^{28}\), and the joint pass excludes any divisor in the
remaining band. At 232,138 labels \(a_u=1\), and 22,534 have \(a_u>1\).
Each \(R_u\) is \(17\bmod24\), hence a nonsquare.

Apply any word of \(U_p,V_p\) with \(p\le Z\) before the shifts.
At \(N_u\), a failed division gives zero. Otherwise the new argument
is \(cR_u\) for a smooth \(c\). It contributes \(P(R_u)=P(N_u)\)
if \(c\) is square and zero otherwise. Indeed for nonsquare \(c\),
\(\tau(c)\tau(R_u)\) is divisible by four. Thus such words only
mask labels by the small-prime valuation profiles. All 232,138
ordinary labels get the same multiplier.

## What the unshifted equations can determine

For any \(R=17\bmod24\) define
\[
                  D_R(q)=D(q^R).
\]
If \(p\nmid R\), then \(T_pD_R=0\) by the square indicator identity.
In particular \(P+D_{R_u}\) has the same prime Hecke equations for
every \(p\le Z,\ p>3\), and the same support restriction as \(P\).
It also satisfies the displayed general \(T_s\) equations with its
own coefficients for all \(s\) coprime to \(6R_u\).

The perturbation toggles \(N_u\) and no other label of the full
\(2^{27}\)-label grid. A prime factor of \(R_u\) exceeds \(Z\).
If it also divided \(N_v\), it would divide \(3B(u-v)\), impossible
for distinct labels. This gives independent perturbations on all
254,672 inputs, including the ones with known square parts.
It also proves that a deduction from unshifted prime Hecke equations
and coefficients strictly below the smallest \(R_u\) must include
at least one prime divisor of each \(R_u\). These require 254,672
distinct primes above \(Z\). The argument allows arbitrary algebraic
combinations of the stated information.

The last unresolved label \(u=6989113\) is ordinary.
Thus \(D_{N_u}\) alone preserves every coefficient below
\(1+20967340B\) while toggling the first scalar. This proves the
exact prefix requirement for that scalar using the known exclusions
and the prime Hecke equations through \(Z\).

## All 297 answers together

Write \(W(z)=zS(z)=zR(z^3)\), \(H_v=R S^v\) and let
\[
 n_{ij}=6989131+3\cdot 2^{22}i+2^{15}j,\qquad
              0\le i\le10,\quad0\le j\le26.
\]
For an ordinary unresolved label \(u\), adding \(D_{N_u}\) changes
the answer at \(n=n_{ij}\) by
\[
       [z^{n-u}] H_{1375}(z) S(z)^{-n-2/3-1375}.
\]
Take the last 298 ordinary labels with \(6989131-u=6\bmod16\),
in decreasing order, and omit zero-based index 295. These 297
labels range from 6,842,917 to 6,988,709. In particular their
perturbations preserve the coefficient prefix below \(1+20528752B\).

The [short section identity](grid_scalar_double.md) gives
\([z^{16k+6}]H_{1375}=[z^k]H_{86}\).
The remaining exponent on \(S\) is divisible by \(2^{15}\).
The replay expands \(H_{86}\) through \(2^{23}-1\), then uses
4,096 terms for each high power to cover the whole schedule.
The resulting \(297\times297\) binary matrix has **rank 297**.
Hence every possible combination of the 297 answers occurs among
formal solutions to the same unshifted equations with this prefix.

The first column of its inverse selects **153** perturbations, all
at labels at least 6,845,189. They preserve every coefficient below
\(1+20535568B\) and toggle only \((i,j)=(0,0)\). The replay also
checks this by summing the selected short sections first, then using
independent binary shifts for the high powers. Thus even knowing all
the other answers leaves the first one free under these equations.

## Checks

The single-thread replay verified 164,366 coefficient pairs for
the two Hecke identities. On a 100-label grid at spacing 64 it built
the full theta product and shift factor. Each of 19 eligible
perturbations flipped the weighted answer independently and obeyed
the homogeneous prime equations through 101. Two of those inputs
had a nonunit smooth square part. The complete replay including the
actual schedule took 3.13 seconds elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_translate_hecke.py
~~~
