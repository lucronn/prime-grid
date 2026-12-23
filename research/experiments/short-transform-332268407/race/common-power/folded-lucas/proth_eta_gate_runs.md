# What a reusable program must do between cutoffs

Use the [502 checkpoint schedule](proth_eta_gates.md) with \(b_1+8\)
gates initially and \(b_j-b_{j-1}+1\) thereafter. Start from 0 and 1
with binary addition, subtraction and multiplication, retaining all
registers. At each deadline require one nonzero register divisible
by every prime in \((2^{31},2^{b_j}]\). Earlier delivery is allowed
since all registers are retained.

Such a program needs **at least 69 multiplications of unequal
magnitudes** immediately following an addition or subtraction, of
the form \(M(M\pm Y)\) up to sign. Here \(M\) was the largest
magnitude just before that addition. This rules out schedules using
only squares for multiplications. The mixed product can preserve
earlier factors while the new sum introduces more. Whether a program
using those products can meet all the divisibility conditions remains
open. [Control calculations](proth_eta_gate_runs.py)

The height estimates and the bound of 21 exceptional stages below
also hold when each output covers only its new prime interval.
The 69-product conclusion uses **cumulative** coverage.

## Losses in height

Let \(\Delta_j=b_j-b_{j-1}\), \(X_j=2^{b_j}\). Use the maximum log
height \(H\) and distinct prime mass \(R\) from the
[gate bound](proth_eta_gate_bound.md). By the preceding deadline
at \(b_{j-1}+j+6\) gates, \(R\le 2^{b_{j-1}+j+4}+3\). For every
\(j\ge2\) the schedule has \(\Delta_j\ge j+19\). Thus the primes
in \((X_j/16,X_j]\) absent from all preceding nonzero registers
have total base-two log mass above \(1.29X_j\). Call them the fresh
primes at \(j\). Each stage needs at least one additive gate.

Write \(K_j=H/X_j\) at the deadline. We have \(K_1\le128\).
In stage \(j\ge2\) let \(r_j\) count additive gates, and let \(l_j\)
count multiplications increasing \(H\) by a factor at most 1.62.
Each addition increases \(H\) by at most one and each multiplication
at most doubles it. Allowing every additive increment the full
remaining growth gives
\[
 K_j\le K_{j-1}2^{1-r_j}(0.81)^{l_j}+r_j/2^{b_{j-1}} .
\]
The sum of the error terms is below \((2^{26}+509)/2^{48}<10^{-6}\).
Hence \(K_j<129\) throughout. Call a stage good if it uses just one
additive gate and every multiplication increases \(H\) by a factor
strictly above 1.62. There are at most 21 exceptions after stage one,
since \(128(0.81)^{22}+10^{-6}<1.30\) and the final output requires
\(K_{502}>1.30\).

## Restrictions on good stages

Use five consecutive good stages from stage 51 onward. Every gap
there is at least 200. Write \(S_j\) for the result of the unique
additive gate in a stage. All its fresh primes divide \(S_j\).
Thus an operand has log height above \(X_j\), so at least
\(\Delta_j-8\) multiplications precede the addition in that stage,
using \(K_{j-1}<129\). At most eight follow it.

Two consecutive good multiplications force the second to square
the latest result up to sign. Every earlier register has log height
at most \(1/1.62\) of the latest, and \(1+1/1.62<1.62\).
The first multiplication after the additive gate can use only the
previous maximum \(M_j\) and the sum \(S_j\) in absolute value.
Indeed all earlier registers have log height at most
\((\log_2 M_j)/1.62\). Mixing with \(S_j\) requires that \(S_j\)
itself uses \(M_j\), since otherwise
\(1+1/1.62+1/\log_2 M_j<1.62\). The multiplication is consequently
one of
\[
 M_j^2,\qquad S_j^2,\qquad |M_j S_j|.
\]
Call the first a continuation, the second a reset and the third
a mixed product. These choices concern the next multiplication even
when it falls just beyond the deadline. The mixed case has unequal
magnitudes because \(S_j\) supplies fresh primes.

We use a restriction on powers. For a late stage of depth \(B=b_j\),
gap \(\Delta=\Delta_j\), let \(X=2^B\). All its fresh primes cannot
divide \(a^D-b^D\) or \(a^D+b^D\) with
\[
 0<D\le 2^{\Delta+19},\qquad
 1+\log_2\max(|a|,|b|)\le 2^{B-\Delta+10},
\]
where \(a,b\) are nonzero, have different magnitudes and no fresh
prime divides either. Cancel the common gcd and use the order of
\(a/b\) with exponent \(2D\). By the
[order bound](proth_eta_gate_bound.md) the prime count is at most
\[
 9\cdot2^{(\Delta+20)/4}\cdot2^{(2B-\Delta+10)/2}<X/B,
\]
since \(B\le2^{26}\) and \(\Delta\ge200\). There are more fresh
primes than this.

In particular an addition cannot use two powers from the same
squaring sequence beginning just after the preceding addition.
The first multiplication there has log height at most
\(2\cdot129\cdot2^{b_{j-1}}\), and there are at most
\(\Delta_j+8\) multiplications from one addition to the next.
The base has no fresh prime, being a product of prior registers.
After removing the smaller power one applies the restriction with
the other base 1. In the reset case one may start the sequence at
the preceding additive result itself.

## Every good five-stage block forces a mixed product

Renumber the five stages locally from 1 to 5. Suppose that the
multiplications immediately after additions 2, 3 and 4 all avoid
mixing. Then \(S_2,S_3,S_4\) themselves must each cover the
cumulative target. If the addition ends its stage, only its new
register can cover the fresh primes. Otherwise all products afterward
are squares, so a register covering the fresh primes must be a power
of that sum.

A reset after addition 2 or 3 is impossible. At the next addition
the high operand is a power of the reset sum. Each preceding fresh
prime must therefore divide the other operand too. Only the reset
sum and its successive squares have such a prime, contradicting the
restriction on two powers. Hence both 2 and 3 are continuations.

The high operands \(U_3,U_4\) of the last two sums consequently lie
on the same squaring sequence starting at the first multiplication
after addition 1. Take magnitudes, writing \(S_i=\pm U_i\pm Y_i\)
with \(U_i,Y_i>0\). Neither smaller operand can be a prior sum
\(S_2\) or \(S_3\) skipped by the sequence. Such a sum carries
its own fresh primes while the high operand lacks them, contradicting
cumulative coverage. A smaller operand on the sequence after the
preceding addition is excluded by the local power restriction.

For a smaller operand on the sequence before the preceding addition,
let \(w\) count the intervening squarings up to the high operand.
The larger operand has log height at most
\(129X_i\), so the smaller has log height at most
\(129X_i/2^w\). Here \(w\ge\Delta_i-9\). Apply the same order estimate to the smaller
operand and 1 with \(D=2^w-1\). Since its log height is at least
one, the count is at most
\[
 9\cdot 2^{(w+1)/4}\cdot 2^{B+(9-w)/2}<2^B/B
 \qquad (w\ge191).
\]
Thus \(Y_3,Y_4\) both predate the first multiplication after
addition 1, giving log heights at most \(129X_1\).

There is an integer \(d\) with \(U_4=U_3^{2^d}\) and
\(\Delta_4-9\le d\le\Delta_4+9\). Indeed each high operand was
made between multiplication numbers \(\Delta_i-8\) and \(\Delta_i\)
within its stage, counting from its start. For every fresh prime
at stage 3, cumulative divisibility gives
\[
 Y_4\equiv \pm Y_3^{2^d}\pmod p
\]
with the same sign for every such prime. The schedule satisfies
\(b_3-b_1\ge\Delta_4+50\). Thus even the sum of these two positive
integers has log height at most \(1+129X_1\,2^{\Delta_4+9}<X_3\).
The congruences force equality \(Y_4=Y_3^{2^d}\). Then \(S_4\)
is a signed combination of the same high powers of \(U_3,Y_3\),
forbidden by the stage-4 power restriction. Their magnitudes differ
since otherwise \(S_3\) could introduce no fresh prime.

The 90 disjoint five-stage blocks starting at stage 51 lose at most
21 blocks to exceptions. The three multiplications considered in
each remaining block occur inside that block. This proves the
69-product requirement.

~~~sh
rtk proxy nice -n 19 python3 -B proth_eta_gate_runs.py
~~~
