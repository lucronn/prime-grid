# The square index and loss of the unit coefficient under lowering

## Protocol · 2026-12-18

Before expanding into divisors, write \(F=\Delta^9\),
\(H_U=F\Delta(q^{XU^2})\) over the binary field.
Test the [complete radius](quadratic_line_radius.md) at
\(A^2=(X-1)^2\). Predict that the correction terms of
\([q]T_A^2H_U\) all vanish at production size. Use only
the known symbolic decomposition of \(A\) and the verified
prime cutoff \(2^{25}\). Price an explicit modular-form
representation both before and after one Hecke action.

* At \(a=5,7,9\) use all positive odd multipliers \(U\)
  with \(XU^2+9\le A^2\). Compare a direct positive-point
  count, the binary theta product, the Hecke coefficient
  and coprime compositions. Check the gap, the bad-prime
  convention and common-factor batches separately. Force
  a nonzero correction at \(a=5,U=3\) by replacing the
  operator index by \(5\cdot31\).
* Test extraction by \(U_{p^2}\) at \(p=3,5,7,11\)
  through input degree 65,535 with \(X=32\). Compare
  the complete lowered prefix with multiplying after
  extraction, including the inert cases for minus two.
  Test loss of the requested coefficient under projection
  and under direct deletion of a level prime at
  \((a,U)=(5,3),(7,5)\). Require exact agreement
  wherever the identities apply. One low-priority
  local pass, no production powers or factor searches.

## One coefficient at a square index

Set \(a=166096417,\ X=2^a,\ A=X-1\). Use the
[complete radius](quadratic_line_radius.md) at \(n=8192\)
and write \(U=Lu\) for the odd multiplier including the
wheel of primes splitting two through \(2^{20}\).
The positive odd slopes in range are exactly \(t<16384\).
Jacobi's identity reduces the weight-twelve discriminant
modulo two to \(\Delta(q)=\sum_{w>0,\ w\ {\rm odd}}q^{w^2}\).
By Frobenius
\[
 F=\Delta^9=\Delta(q)\Delta(q^8),\qquad
 H_U=F\Delta(q^{XU^2})=F\Delta(q^{U^2})^X .
\]
The last expression lifts to an integral cusp form of
weight \(k=12(9+X)\), level \(U^2\) and trivial character.
Its exact first exponent is
\[
 R_U=9+XU^2>X^2/2^{28},\qquad R_U<A^2 ,
\]
since \(U>\sqrt X/(2n)\) and the entire radius fits.
The bit \(H_U[A^2]\), with brackets denoting a coefficient,
counts positive odd triples \(x^2+8y^2+XU^2t^2=A^2\)
modulo two.

The [verified divisor cutoff](quadratic_line_window.md)
gives \(p>2^{25}\) for every prime \(p\mid A\), as used
on the [Proth line](quadratic_line_proth_fold.md).
Thus \(g=(A,U)=(A,u)\) and every slope is coprime to \(A\).
If \(g>1\), every positive label \(A^2-XU^2t^2\) is a
multiple of \(g^2\). Charge that draw, return zero for
search, and keep its formal theta bit separate. The
primitive draws have \((A,U^2)=1\).

For odd \(m\), the integral-weight Hecke formula modulo two is
\[
 (T_m H)[j]=\sum_{\substack{d\mid(m,j)\\(d,U)=1}}
             H[mj/d^2].
\]
Indeed \(d^{k-1}\) reduces to one and the character
vanishes at nonunits, giving the usual coefficient
extraction at primes dividing the level. Consequently
\[
 (T_A^2H_U)[1]=(T_AH_U)[A]
   =\sum_{\substack{d\mid A\\(d,U)=1}} H_U[(A/d)^2]
   =H_U[A^2]=(T_{A^2}H_U)[1].
\]
Every \(d>1\) in this sum gives an index below
\(X^2/2^{50}<R_U\). This proves equality at the first
coefficient. The full Hecke operators have extra terms,
and direct use of the formula still reads \(H_U[A^2]\).

## Factoring the index and lowering the level

The known decomposition \(a=67\cdot751\cdot3301\) gives
seven symbolic blocks
\[
 A=\prod_{d\mid a,\ d>1}\Phi_d(2).
\]
For every prime \(p\mid A\), the cutoff gives \(p\nmid a\).
Thus \(2\) is a simple root of \(z^a-1\bmod p\), so
only one block can contain \(p\). By coprime Hecke
multiplicativity \(T_A=\prod_{d\mid a,\ d>1}T_{\Phi_d(2)}\).
Each acts at the same level \(U^2\). This identity uses
only symbolic blocks. A method using prime-index recurrences
would also need to obtain the prime decompositions and pay
for each recurrence. Those costs are unknown.

For an odd \(p\mid U\), write \(\mathcal U_m f[j]=f[mj]\)
and \(\mathcal V_m f=f(q^m)\). Put \(G=\Delta(q^{X(U/p)^2})\).
Direct convolution gives
\[
 H_U=F\mathcal V_{p^2}G,\qquad
 \mathcal U_{p^2}H_U=(\mathcal U_{p^2}F)G .
\]
In characteristic two the decomposition
\[
 H_U=(1+\mathcal V_{p^2}\mathcal U_{p^2})H_U
      +\mathcal V_{p^2}\big((\mathcal U_{p^2}F)G\big)
\]
places the entire primitive target coefficient in the
first summand, which extraction kills. The second has
support on multiples of \(p^2\) and \(p\nmid A\).
The same loss occurs for extraction at \(p\) alone.
Extraction at two kills all of \(H_U\) by odd support.

Even when \(p=5,7\bmod8\), where
\(\mathcal U_{p^2}F=F\), direct deletion of \(p\) from
\(U\) can change the answer. Indeed minus two is a
nonsquare modulo such a prime, so \(p\mid x^2+8y^2\)
forces \(p\mid x,y\). Dividing both coordinates by
\(p\) preserves positive odd points bijectively.
This proves the identity on the first factor. The
example at \(p=5\) below shows the loss at the unit
index of the product. These arguments concern the
displayed extraction and deletion operations only.

## Cost of explicit prefixes

By Sturm's congruence bound, an integral holomorphic form
of weight \(w\), odd level \(N\) and trivial character
whose reduction starts at \(R\) must have
\[
 \left\lfloor w[\mathrm{SL}_2(\mathbb Z):\Gamma_0(N)]/12
 \right\rfloor\ge R .
\]
This applies also to another such lift matching through
that first nonzero term. See J. Sturm, *On the congruence
of modular forms*, LNM 1240 (1987), 275–280.
For \(H_U\) this requires a dense Sturm prefix longer
than \(2^{332192806}\) entries. The Hecke formula gives
order at least \(\lceil R_U/C\rceil\) after applying
operators with product of indices \(C\). On any draw
with bit one, all intermediate series are nonzero.
In particular \(T_AH_U\) still has order above
\(X/2^{28}=2^{166096389}\).

For the largest block \(M=\Phi_a(2)\),
\[
 \log_2 M=\varphi(a)+\sum_{d\mid a}\mu(a/d)\log_2(1-2^{-d}),
 \qquad \varphi(a)=66\cdot750\cdot3300=163350000 .
\]
The term for \(d=1\) is \(+1\) and the other seven
together have magnitude below \(14\cdot2^{-67}/\log 2
<2^{-60}\), using natural log in the denominator.
Before applying the second copy of \(M\) in any ordering
of the fourteen blocks, \(C\le A^2/M\). Hence on a
nonzero answer even that intermediate order exceeds
\(M/2^{28}>2^{163349972}\). At 320 GB/s a year passes
fewer than \(2^{67}\) bits. A single dense bit per
entry at this stage would take over \(2^{163349905}\)
years to stream. This prices dense prefixes only.

## A common projected space across seeds

There is a further obstruction if one tries to reuse a
single linear basis for all draws. Project to exponents
\(j\equiv A^2\bmod Q,\ Q=8XL^2\), retaining terms only
through \(A^2\). Since \(u,t\) are odd, every shift
\(XU^2t^2\) is \(XL^2\bmod Q\). The resulting prefix
is therefore the truncation of
\[
 \left(\sum_{j\equiv A^2-XL^2\bmod Q}F[j]q^j\right)
 \Delta(q^{XU^2}) .
\]
If any answer is one, the first factor has a common
least exponent \(T\). Every nonzero projected prefix
starts at \(T+XU^2\), strictly increasing with \(u\).
Distinct leading positions give linear independence
over the binary field, also after packing the residue
class. In particular the dimension is at least the
number of distinct primitive seeds with answer one.

To quantify that number, assume the [radius mean](quadratic_line_radius_moments.md)
\(\mathbb E C\ge .87n/2^{23}\) for the count \(C\)
of actual primes on a uniform seed. The indicator of
exactly one prime dominates \(C-2\binom C2\).
Use the proven simultaneous-prime ceiling and charge
all false marks. A batch with a prime is automatically
primitive. Thus the fraction of seeds with primitive
bit one is at least
\[
 (.87-.0004)n/2^{23}
 -2\binom n2(1.5\cdot10^{-12})
 =.000748567742>2^{-11}.
\]
With \(J=2^{82292722}\) seeds this gives conditional
rank above \(2^{82292711}\). The triangular argument
is exact, while the production mean remains unverified.
The bound concerns a common space of full projected
prefixes. A single scalar, an implicit representation
or a basis specialized to a few sampled seeds could
avoid this cost.

## Controls and decision

The [standalone control](quadratic_line_radius_hecke.py)
ran once on the M4 with

    rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_hecke.py

It used 0.26 s user, 0.01 s system, 0.29 s elapsed and
16,564,224 bytes peak RSS. Direct enumeration and the
theta product agreed on all 20 words, eight nonzero.
The gap held in 18 cases. Both common-factor draws
\((a,U)=(9,7),(9,21)\) used the bad-prime convention.
All eleven \(T_7T_{73}=T_{511}\) prefix checks passed.
At \(a=5,U=3\) the synthetic index \(155\) gives
one surviving proper term \(H_3[31^2]=1\), reversing
the bit. The gap is essential to the square reduction.

All 11,784 extracted coefficients agreed with the
convolution identity. The first factor was unchanged
at 5 and 7 and changed at 3 and 11. At 3 even the
coefficient of \(q\) changes since \(F[9]=1,\ F[1]=0\).
The direct positive triples give two deletion failures.

* At \(a=5,U=3\) the sole triple \((5,9,1)\)
  gives way to \((27,5,1),(5,9,3)\) at \(U=1\).
* At \(a=7,U=5\) there are no triples. At \(U=1\)
  there are five, namely \((117,17,1),(107,21,3),
  (53,39,3),(75,23,7),(21,5,11)\).

These are exact finite identity checks with two counting
methods. No prediction, fitting or holdout selection
enters. The square identity gives no measured speedup.
The [conditional parity budget](quadratic_line_radius_moments.md)
still requires 927 draws and up to 13 restricted calls,
averaging 19,554–21,918 seconds per answer after allowances
for raw slots, setup, failed work, retries, deterministic
proof and independent replay. The modular lift here covers
the untwisted complete radius. A next test would require a
direct unit-coefficient formula that avoids both the dense
prefix and a common table, including a costed way to
recover the marked address.
