# A high dyadic residue isolates one divisor bit

## Protocol · 2026-12-18

Take \(X=2^{166096417}, B=2^{136000000}\) and
\(p=p_1p_2\) for distinct primes \(p_i=3\bmod8\).
For positive \(f=f_0\bmod8B\) require
\(pf_0^2=1+2B\bmod8B\). With a fixed odd \(U=Lu\)
set
\[
          m_s=pf^2-XU^2(s^2-9)
\]
on the 8,192 positive odd slopes \(s<16384\).
Require \(1<m_s<X^2\) for all \(s\) and \((f,p)=1\).

* Predict that each slope has at most one exceptional
  \(f\) in the whole progression for which a nontrivial
  complementary pair has \(d=e=\pm1\bmod B\). Include
  both signs, all squares, and the trivial pair separately.
  Outside these exceptions compare the actual
  [selector](quadratic_line_radius_orientation.md) on
  \(d=e=\pm1\bmod8\) with half the number of split
  divisors. Require odd parity at three and even parity
  under either two split or three arbitrary distinct
  primes of exponent one on every inactive slope.
* Exhaust \(1<m<X^2,\ m=1+2B\bmod8B\) for
  \(B=8,16,32,\ X=16B\) by divisor pairs. Check both
  sufficient conditions, squares and the need for the
  exceptional set. Seek failures of one split prime,
  two arbitrary primes, ignoring the modulo-eight filter
  and omitting the trivial pair.
* At \(X=2^{14},2^{17}\), \(B=64,128\), use
  \(p_1,p_2\) equal to \(11,19\), \(11,59\), or \(19,43\).
  Take \(U=1,3,5,7\), every positive \(f\) in the
  central range satisfying the low residue and gcd tests,
  and \(s=1,3,5\). Check the three actual parities
  and both inactive sufficient conditions by prime powers
  and explicit divisors on the same labels.
* Test the spacing argument at \(X=2^{96}, B=2^{80}\)
  with the same three prime pairs, the four values of
  \(U\) and slopes \(1,3,5,7\). Check the necessary
  residue for every exceptional divisor sum, and plant
  a square and two different signed pairs using a fixed
  additive constant in each progression. Exhibit failure
  at smaller \(B\). Use only exponent inequalities at the
  target, one low-priority thread and no prediction data.

## A bound on all exceptional pairs at a slope

Fix one of the four odd roots \(f_0\bmod 8B\). These
exist because \((1+2B)/p=1\bmod8\) in the odd units.
Indeed the squaring map on units modulo \(8B\) has the
four roots of unity of order dividing two as kernel.
Its image therefore has the size of the entire class
one modulo eight. Work in just one root class throughout.
Any further restrictions on \(f\) preserve the bound.

Write \(m=m_s\). The slope displacement is divisible by
\(8B\), so \(m=1+2B\bmod8B\). Call \(f\) exceptional
at \(s\) if there is a factorization \(m=de\) with
\(d,e>1\) and \(d=\epsilon\bmod B\) for
\(\epsilon\in\{1,-1\}\). Then \(e=\epsilon\bmod B\)
as well. A square \(m=d^2>1\) is always exceptional:
\(2B\mid(d-1)(d+1)\) and one neighbor has valuation
one, so the other is divisible by \(B\).

Write \(d=\epsilon+Bi,\ e=\epsilon+Bj\) with
\(i,j\ge1\). The signed sum \(w=\epsilon(i+j)\)
satisfies
\[
 w=\frac{m-1}{B}\pmod B,\qquad
 |w|\le 2ij <\frac{2X^2}{(B-1)^2}\le\frac{8X^2}{B^2}.
\]
Here \(d\ge(B-1)i,\ e\ge(B-1)j\). Suppose that
another \(f'\) at the same slope has such a short
representative \(w'\), allowing the opposite sign.
Put \(y=(f-f')/B\). The fixed displacement cancels:
\[
 w-w'=p(f+f')y=2pf_0 y\pmod B,\qquad
 (w-w')^2=4py^2\pmod B .
\]
The second identity uses \(pf_0^2=1\bmod B\).
We have \(0<f,f'<X/\sqrt p\) from the central
label. Consequently
\[
 (w-w')^2<256X^4/B^4=2^{120385676}<B,\qquad
 4py^2<4X^2/B^2=2^{60192836}<B .
\]
Thus \((w-w')^2=4py^2\) over the integers. Since \(p\) is
nonsquare, \(y=0\). This proves **at most one**
exceptional \(f\) at each slope, even if every
short representative is charged without checking
its factorization. Across the full batch at most
8,192 values of \(f\) are charged. This count
applies separately for each fixed \(U,p,f_0\).

## The selected parity outside the exceptions

All factor pairs at \(1<m<X^2\) fit the
[product boxes](quadratic_line_radius_boxes.md),
with the first factor 1 assigned zero weight.
The trim omits only products at least
\((23/16)^2 X^2/2>X^2\). Since \(m=1\bmod8\),
the two factors in any pair are congruent modulo
eight. The permitted split classes are precisely
those with \(\chi_2(d)=(2/d)=1\).

The trivial pair contributes exactly one:
\(D(1)=0\) and \(D(m)=1\) since the odd part
of \(m-1\) is one modulo four. In any other pair
choose \(\epsilon=\pm1\) equal to \(d\bmod4\).
Write \(d=\epsilon+2^\lambda v\) with \(v\)
odd and positive. Outside the exceptional case
\(2\le\lambda<\log_2 B\). Thus
\(2^{\lambda+2}\mid 2B\mid m-1\), giving
\[
        e=\epsilon-2^\lambda v\pmod{2^{\lambda+2}}.
\]
The odd parts are negatives modulo four, so exactly
one factor is selected. There is no diagonal.
Hence the actual selected count is
\[
 \sum_{\substack{de=m\\d=e=\pm1\bmod8}}D(d)
             =\frac12\#\{d\mid m:\chi_2(d)=1\}.
\]
Here the left side ranges over ordered positive
pairs and equal signs. The counts below precede
reduction modulo two.

* **Center \(s=3\).** For each divisor of \(f^2\),
  choosing either or both of the primes \(p_1,p_2\),
  or neither, gives four distinct divisors. Exactly
  two split since \(\chi_2(p_i)=-1\). Coprimality
  with \(f\) makes this partition exhaustive.
  The selected count is \(\tau(f^2)\), odd.
* **Two split primes.** Two distinct primes with
  \(\chi_2=1\) and exact exponent one give four
  choices per remaining divisor, all with the same
  symbol. The split count is a multiple of four.
* **Three arbitrary odd primes.** Three distinct
  primes of exact exponent one give eight choices.
  If all split the number admitted is zero or eight.
  Otherwise toggling a nonsplit prime partitions
  the eight choices into four pairs of opposite
  signs. In each case the selected count is even.

When each inactive slope satisfies either condition,
the vector has its only one at \(s=3\). With unit
tests at three and any other primes, this assertion
applies directly if all \(m_s\) are units there.
A failed unit test on an inactive label also gives
zero when both factors are tested. The central
label must pass the tests. With the
[actual tags](quadratic_line_radius_code.md)
the resulting word is \(\alpha^9\).

This is a lemma about the divisor sum at the
specified products. Constructing a joint class of
multipliers, imposing the wheel signs and excluding
other lifts of the trace require separate arguments.

### Other centers

For any fixed positive odd center \(t<16384\), replace
\(s^2-9\) by \(s^2-t^2\) throughout. The displacement
is still a fixed multiple of \(8B\) at each \(s\),
and \(m_t=pf^2\) still bounds the range of \(f\).
The same exception budget and parity argument therefore
give the single tag \(\alpha^{t^2}\) under the same
hypotheses. In particular all 2,731 centers
\(t=3,9,\ldots,16383\) have \(N_t=1\bmod3\) and
share the center's unit class at three. The choices
of \(p,f_0\) and the auxiliary congruences may depend
on \(t\). This extension is analytical. The replay
uses center three.

## Replay and failure cases

Run [the independent program](quadratic_line_radius_wheel_isolate.py)
with the [single-thread command](quadratic_line_supply.md),
substituting this script. It compares trial divisor
pairs or a full prime-power enumeration against
\[
  \#\{d\mid m:\chi_2(d)=1\}
   =\tfrac12\left(\tau(m)+
       \prod_{\ell^e\parallel m}\sum_{i=0}^e\chi_2(\ell)^i\right).
\]
The 1,792 exhaustive labels gave 5,923 pairs.
Among 457 exceptional labels were 24 squares and
327 nonsquares with a wrong parity on ignoring the
exception. For example \(B=16,\ m=2465\) admits
the two split pairs \((1,2465),(17,145)\).
Both 17 and 145 are selected and the trivial pair
gives one more selection. At \(B=8\) a single
split factor is insufficient at \(m=17\), as
are two arbitrary factors at \(m=11\cdot19\).
In the nonexceptional set these weakened conditions
failed on 344 and 477 labels, respectively. Removing
the split restriction broke 552 parities, and dropping
the trivial pair broke all 1,335.

The three-slope replay checked 841 batches, 2,523
labels and 32,390 divisor pairs. All 404 regular
centers had odd parity. Among regular labels the
two-split and three-arbitrary conditions applied
404 and 544 times respectively, with overlap allowed.
All 60 batches meeting the joint hypotheses and
all unit tests at three gave \((0,1,0)\).

At \(X=2^{96}, B=2^{80}\) the 192 actual slope
progressions had no short-residue hit. For positive
controls, replace the fixed additive displacement by
one putting a chosen product at the first coprime
\(f\). Use \((B+1)^2,(B+1)(9B+1),(B-1)(5B-1)\).
Each of the 36 planted progressions had exactly
one hit. There were 79,078 residue checks overall.
The bound can fail at low precision: at \(B=8\)
and \(X=2^{14}\), both \(f=65,193\) in the same
class modulo 64 have the exceptional central pair
\((f,209f)\).

The M4 pass used .14 CPU seconds, .18 wall seconds
and 27,017,216 bytes peak RSS. These controls test
the parity and spacing identities. They do not time
evaluation at the target or measure prime enrichment.
