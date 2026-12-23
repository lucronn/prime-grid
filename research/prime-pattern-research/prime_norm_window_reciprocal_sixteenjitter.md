# Four random bits per position for the 16M reciprocal square

For the [40-bit fold](prime_norm_window_reciprocal_sixteenfold.md),
a shared 24-bit random displacement per 256 positions allows
four independent high bits per ordinary position. Use the
three wide [scalar fields](prime_norm_window_reciprocal_sixteenpass.py)
and centered reconstruction. With the independence conditions below,
the probability of even one inadequate reconstruction interval in
2,200,000 paths of 332,192,807 squares is below **1.25 × 10⁻³³**.
This covers the random representation choice only. Charge this
probability against the modeled discovery odds. Retain independent
deterministic verification of a success. A negative result on this
path has a bounded risk of missing a prime.

The [proof replay](prime_norm_window_reciprocal_sixteenjitter.py)
checks the inequalities with rational arithmetic. The [separate
midpoint analysis](prime_norm_window_reciprocal_sixteenrisk.md)
covers a table with no shared displacement and a later recoding
point, requiring eight bits for the comparable centered bound.

## Choose the rounding inside the existing carry

Let \(B=2^{40}, m=4152410, n=2m\), with \(n\) ordinary digits
and one top digit. Cut each half independently into groups of 256,
allowing the final partial group. Draw all \(t_i\) uniformly
from \([0,T)\) and all group values \(s_j\) uniformly from
\([0,S)\), independently, with \(T=16, S=2^{24}\).
All draws are integers. Fix this table for the entire queue. Define
\[
 \theta_i={t_i+1/2+(2s_j+1-S)/(128 S)\over T}.
\]
The number \(B\theta_i\) is an integer. For the four-bit plan it is
\((128 S t_i+63S+2s_j+1)2^5\). Every repeated access, including
the middle and end corrections, uses the same global position's value.

Let \(T_i\) denote the diagonal in the local fold, \(v_i\) its
ordinary outgoing carry, and \(d_n\) the corrected top.
Use zero incoming shifts at the start. Compute
\[
 v_i=\lfloor(T_i+B/2)/B\rfloor,\qquad
 \alpha_i=\lfloor(T_i+B\theta_i)/B\rfloor,\qquad
 x_i=T_i-B\alpha_i+\alpha_{i-1},\quad
 x_n=d_n+\alpha_{n-1}-v_{n-1}.
\]
Only the last \(v_i\) is needed in actual emission. It is already
available in the outgoing correction. With \(q_i=\alpha_i-v_i\)
and \(d_i=T_i-Bv_i+v_{i-1}\), this is \(x_i=d_i-Bq_i+q_{i-1}\).
The shift telescopes exactly, \(|q_i|\le1\), and \(|x_n|\le129\).
Either rounding rule works on the last step. Indeed the threshold
stays at least \(63/(128T)\) from both endpoints. Then
\(|x_i|\le B-63 B/(128T)+2 < B-2^{28}\) at all three
tested precisions. The [fold's terminal argument](prime_norm_window_reciprocal_sixteenfold.md#representation)
applies unchanged since even the alternate digit for \(\pm 2^{28}\)
is outside this interval. The sparse initial positive base digits
are so small that both rounding rules give them exactly.

## Control all redundant carries using the same table

Fix an intended residue and one of its integer representatives
\(X=\sum d_i B^i\). The ordinary ranges \([-B/2-1,B/2]\)
and top range \([-128,127]\) span less than \(257 B^n\).
The positive modulus exceeds \(256 B^n\), so there are at most
two such integers per residue. Write the canonical unsigned low
digits of this fixed integer as \(a_i\), with a signed top.
Carrying the ordinary row from the bottom gives
\(d_i=a_i+B c_i-c_{i-1}\) with \(c_i\in\{-1,0\}\).
The two allowed carries follow by induction from the digit range.

For any history producing this representative, put \(h_i=q_i-c_i\).
Then
\[
 h_i=\left\lfloor{a_i-c_{i-1}-v_{i-1}\over B}+\theta_i\right\rfloor,
 \qquad x_i=a_i-Bh_i+h_{i-1}.
\]
The perturbation \(-c_{i-1}-v_{i-1}\) lies in \([-1,2]\).
Every allowed threshold stays sufficiently far from 0 and 1 that
\(h_i\in\{0,1\}\). Relative to the ideal
\(h_i^*=\lfloor a_i/B+\theta_i\rfloor\), the only possible
disagreements occur for \(a_i+B\theta_i\in\{B-2,B-1,B\}\).
Adjacent displacements at fixed \(t_i\) are 64 units apart,
and different high bits have still wider gaps. Thus for each fixed
\(a_i\) at most one pair \((s_j,t_i)\) can allow a difference.

1. For each group divide the number of potentially disagreeing
   positions, allowing **any** high bit choice at the chosen
   displacement, by 256. These independent fractions lie in
   \([0,1]\) with total expectation at most \(n/(256 S)\).
   The exponential moment at tilt \(\log 8192\) gives probability
   at most
   \(\exp(-16\log8192+8191n/(256 S))<e^{-128}\)
   that their sum reaches 16. This uses convexity on the unit
   interval even for a partial group.
2. For every displacement draw below that cutoff, fewer than
   4,096 positions can disagree. Condition on just the displacement
   draw. Each such position can do so at one of 16 independent
   high choices. The count of eligible hits has mean at most 256.
   The Chernoff exponent at 552 is
   \(552\log(552/256)-552+256>128\).
   The hit set covers every history, including adversarial
   choices of permissible preceding carries.

## One linear square coefficient

Still conditioning only on the displacements, the ideal digits
\(z_i=a_i/B-h_i^*\) are independent. Rounding the fraction of
uniform grid points above a threshold gives
\(|E z_i|\le e=65/(128T)\). The half-step accounts for \(1/(2T)\)
and the displacement contributes at most \(1/(128T)\). Each
variance is at most \(1/4\), since the two values differ by one.

In a fixed coefficient, off-diagonal unordered pairs have no
common index. Each contributes \(2z_i z_j\), with variance at most
\(1/4+2e^2\) by expanding the product of second moments.
The sum has absolute mean at most \(ne^2\), variance at most
\(V=n(1/8+e^2)\), and centered increments at most \(b=2(1+e^2)\).
Bernstein bounds the two tails by
\(2\exp(-t^2/(2(V+bt/3)))\), below \(2e^{-128}\) for
\(t=16454\). Add the ambiguity probability separately, since
conditioning on the counted hits could change these distributions.

Charge one unit for the diagonal. Changing a single \(h_i^*\)
to \(h_i\) changes the coefficient by at most two units using
the ordered pair expansion and the bound one on both old and
new magnitudes. This holds even at the diagonal by telescoping.
All predecessor units and both appearances of the signed top
together cost at most
\[
 n(2/B+1/B^2)+2(129/B)(1+1/B)+(129/B)^2<1 .
\]
Consequently, outside the counted events,
\[
 |C_\ell|/B^2 < 25926
 < {3942645761\cdot4076863489\cdot4194304001\over 2 B^2}
 =27883.3008\ldots .
\]
The centered result fits signed 96 bits and requires no diagonal
parity reads. Even the high Garner digit suffices for the sign
because \(25926 B^2 < pq\lfloor r/2\rfloor\) for ascending fields.

## Reuse and replay

Fix the queue on its all-failure schedule, intended true trajectories,
and all other randomness independently of the recoding table.
The first possible range error must occur at a representative of
one of those true residues. Earlier uses may have chosen arbitrary
redundant representations of that integer. The bounds cover every
one simultaneously. Sum over the two possible integers, all
steps, all potential launches, two ambiguity events per integer,
and both tails at each of \(2n+1\) coefficients. This gives
\[
 2(2200000)(332192807)(2+2(2n+1))e^{-128}
 <1.25\cdot10^{-33}.
\]
This argument assumes independent uniform table entries and correct
arithmetic elsewhere. The deterministic test seeds in the replay
serve only to reproduce fixtures. If a recoding table informs queue
selection or an adaptive rerun, a new probability argument is needed.
The [base-six replay](prime_norm_window_reciprocal.md#sparse-deterministic-certificates)
proves a claimed result independently of the table.

The same rational calculation at three high bits gives 51,944
units and needs parity to use the three wide fields. At six bits
with exponent 90 it gives 14,657 units against 15,068.85 available
with two wide fields and one narrow. Its queue risk is below
\(4\cdot10^{-17}\). These are separate options.

The CPU checks covered 1,680 directed histories with 240 actual
floor changes, including negative shifts. The first fixture used
the opposite sign on the outgoing balanced carry in its independent
expected integer. Subtracting that carry corrected the fixture.
The chain replay then matched all 12,416 digits over 64 steps
at four sizes including \(m=257\), with a single table per size,
63 nonzero tops and both small and maximal multipliers. It used
.43 CPU seconds, .44 wall and 17,694,720 bytes peak RSS. An
independent arithmetic review reproduced the two ambiguity bounds
and verified the variance and margin. The original 365 fold cases
and 216 chained steps also passed after extracting the shared
corrected rows.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_sixteenjitter.py
~~~
