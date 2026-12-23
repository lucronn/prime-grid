# A one-sided binary weight for each slope

## Protocol · 2026-12-18

Use the full row ranks in the [wheel experiment](quadratic_line_radius_wheel_trace.md)
at drops three and seven. Predict that a second Jacobi symbol,
negative at the label, gives one binary factor weight for each
slope, including \(3\mid ut\). Require exact half-divisor
parity and agreement of the complete tagged word. Price the
different weights in the word separately.

* Check the factorization of \(2^{67}-1\), divisibility of
  \(A\) by its larger cofactor, its sign and coprimality with
  the wheel using only small residues. Use Jacobi symbols
  throughout. Test singular aliases and imprimitive inputs.
* On odd \(9\le a\le35\) try drops one and two on full
  boxes. Take independent zero-free columns greedily in
  increasing order of split primes through 127. Skip empty
  offset sets, incomplete bases and wheels too large for
  the first slope. Use \(B=A\) and also \(B=7\) if it
  divides \(A\). Take \(u=1,3,5,7\) and the first at most
  17 positive odd slopes in range. Give common-factor
  composites zero in the toy search words.
* Compare factor-by-factor pairing, signed alias coefficients,
  the sum regrouped by wheel column and direct divisor counts.
  Try reusing the first slope's solution, and test the signs
  of \(1-z^2\bmod7\) for \(z=1,2,3\) as a separate control
  for singular and varying right sides. Reject the proposed
  orientation at any mismatch. One low-priority local replay,
  no accelerator or new prime predictions.

## The extra sign

At the [complete radius](quadratic_line_radius.md) take
\[
 2^{67}-1=193707721B,\qquad B=761838257287\equiv7\bmod8.
\]
Since \(67\mid166096417\), \(B\mid A=X-1\).
The replay checks the integer identity, \(X\bmod B\) and
coprimality with all 41,003 wheel primes. Every target slope
is coprime to \(A\), by the small-prime exclusions. If
\(g=(A,u)>1\), charge the draw and return an empty search
word since \(g^2\) divides every label. On the remaining
draws \(Lut\) is a unit at \(B\), hence the Jacobi symbol
\[
 (N_t/B)=(-(Lut)^2/B)=-1 .
\]
This uses only the residue and coprimality properties of \(B\).

Write \(h=3^{209590342-j}\) at drop \(j\). Keep the
[symmetric boxes and split residues](quadratic_line_radius_ternary.md),
including \(d=1\) and \(e=1\), with \(3\nmid de\) and
\((de,B)=1\). After the relative trace the possible products
are \(m_k=N_t+8hk\). Use the \(s=27,1778\) independent
zero-free columns from the wheel calculation at \(j=3,7\)
respectively. Put \(a_b(v)=[(v/b)=-1]\). Solve over
\(\mathbb F_2\) for each slope
\[
 \sum_\ell a_\ell(A^2+8hk)x_{\ell,t}=a_B(m_k),
       \qquad k\ne0 .
\]
An alias singular at \(B\) has already been removed.
The right side there can be set to zero. At \(k=0\) all
wheel bits vanish and the anchor bit is one.

Weight only the first factor by
\(f_t(d)=a_B(d)+\sum_\ell x_{\ell,t}a_\ell(d)\).
Every surviving factor is a unit at every selected prime
since \(m_k=A^2+8hk\bmod\ell\). Multiplicativity on units
gives \(f_t(d)+f_t(e)=[k=0]\). There are no diagonal pairs.
The label has negative Jacobi symbol, and each nonzero
offset has a nonzero matrix row, so at least one wheel
prime sees a nonsquare there. Both orientations have the
same phase \(\omega^{8k}\), so the unwanted pairs cancel
before tagging. Every target factorization fits, giving
exactly \(\tau(N_t)/2\bmod2\).

## Cost of varying the weight

Let \(P_b(\zeta)=\sum_{d,e}a_b(d)\zeta^{de}\) on the
same filtered boxes. A word is the relative trace of
\[
 P_B(\zeta)\sum_t\beta_t\zeta^{-N_t}
 +\sum_\ell P_\ell(\zeta)
       \sum_t x_{\ell,t}\beta_t\zeta^{-N_t}.
\]
The \(s+1\) phase values can be shared across 1,024 draws.
Each slope has one separated weight per split sign.
The full expansion has up to 28 or 1,779 different masks.
It needs \(8192s\) small Jacobi evaluations per draw from
\(-(Lut)^2+8hk\bmod B\), after reducing \(u,L,h\).
The counts over all draws are 226,492,416 and 14,914,945,024.
After the common elimination, a packed inverse takes
\(\lceil s^2/8\rceil\) bytes and one output bit matrix
takes \(1024s\) bytes, at most 395,161 and 1,820,672
respectively. A direct solve uses at most
\(8192s\lceil s/64\rceil\) 64-bit dot-product pieces per
draw. After forming the tagged phases, allow \(8192(s+1)\)
extension additions for the masks, \(s+1\) multiplications
and \(s\) additions to combine them, then the trace.
The phases advance by a geometric sequence of ratios
starting at \(\zeta^{8X(Lu)^2}\), with setup by binary powering.

For the [rational tree](quadratic_line_radius_box_phase.md),
expand each unit test by
\(\sum_{c\mid\operatorname{rad}B}\mu(c)[c\mid d]\)
and likewise for \(e\). Trial division through \(2^{20}\)
suffices to obtain the factors of this 40-bit integer.
With \(D=2^{\omega(B)}\) squarefree divisors, allow
\(D^2\) progression pairs per original pair and per phase
value. The remaining single weight has period \(b=B\) or
\(\ell\) along its progression, possibly a divisor thereof.
For a weighted inner sum of length \(J\), let \(A_i(y)\)
list one period of coefficients starting at index \(i\).
Its numerator is \(A_0(y)-y^JA_J(y)\) on \(1-y^b\).
At \(y=1\) take the finite sum, equivalently the derivative
ratio since \(b\) is odd. For the target 3-power phase,
steps \(24c\) and outer units at three exclude this pole.

Keep the \(J\)-th power outside the two numerator trees.
With unweighted length \(K\), a baby block of length
\(\lceil\sqrt{K/b}\rceil\) has tree degrees at most
\(b\lceil\sqrt{K/b}\rceil\), costing
\(\widetilde O(\sqrt{Kb}+b)\) with the giant evaluations.
Exchanging the sides and rounding the baby length up to a
multiple of \(b\) repeats the outer weights, costing
\(\widetilde O(\sqrt J+b)\). Use the cheaper tree,
including the polynomial setup and finite tails. Since
\(JK<2X^2\), the minimum gives a bound per rectangle of
\(\widetilde O(b^{1/4}\sqrt X+b)\), before the divisor
and column counts above. Even a packed period for \(B\)
alone takes over 95 decimal GB if materialized.

At drop seven one dense extension element with \(h\)
32-bit entries exceeds \(2^{332192823}\) bytes. Streaming
one at 320 GB/s takes over \(2^{332192759}\) years.
This prices explicit extension arithmetic. The complete
search still needs the coefficient, decoding, candidate
tests, deterministic proof and independent replay within
the [original budget](quadratic_line_radius.md) of
17,950–20,120 seconds per coefficient after reserves.

## Replay

The [single run](quadratic_line_radius_wheel_anchor.py)
covered ten height and drop combinations, with one or
three independent columns. All 335 primitive label checks
agreed, including 179 with \(3\mid ut\), 1,370 unordered
pair checks and 76 positive-valued unwanted lifts, two
singular at the anchor. There were 73 imprimitive toy
slots. All 38 tagged words agreed. The mask changed
from the first usable slope at 156 slots, and fixing
the first mask broke four words. This replay uses the
wheel study's elimination routine and independently
checks its toy solutions by integer factor pairs.
The M4 used .62 user and .07 system seconds, .79 wall
seconds and 64,274,432 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_wheel_anchor.py
~~~
