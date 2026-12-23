# Ordinary parity at the original parameter width

## Protocol · 2026-12-18

The [square-tail estimate](quadratic_line_square_tail.md)
works after retuning \(u\) and \(R\). Try to prove
the same .000387 error allowance per \(W=2^{23}\)
on the [original line](quadratic_line_cubes.md),
\(u=58048208,\ \log_2R=83388608\). Resolve the
missing range \(m\ge\lceil V/2^{300}\rceil\)
after reducing by \(g=\gcd(A,t)\le2^{256}\),
\(V=R/g+O(1)\). Preserve the small-square and
imprimitive costs. Count any composite with a
single odd exponent as a loss. Use no assumption
on the locations of the primes in these bounds.

* For dyadic boxes starting below \(2^{9000000}V\),
  cut each horizontal interval into at most
  \(2^{1000000}\) pieces. Use the narrow range of
  \(N/g^2\) to bound the corresponding cofactor
  intervals. Include length rounding, all 1,024
  auxiliary primes and all empty boxes. Check the
  zero frequency in full. Compare with allowing
  cofactors down to one on every piece.
* On a step-\(2Q\) horizontal progression bound
  each vertical frequency by van der Corput
  averaging over \(2^{30000000}\) shifts of the
  rank by \(8L^2\). The odd CRT part then gives
  a fixed bounded weight. Drop it by Cauchy before
  summing correlations. For \(s\) a shift, divide
  \((w+s)^{-2}-w^{-2}\) by \(2^{1+v_2(s)}\).
  Prove odd derivative, at most eight stationary
  roots after a linear twist, vanishing of the
  complete untwisted sum, and an incomplete sum
  bound uniform in every interval. Charge vertical
  frequencies divisible by \(2^{80000000}\)
  trivially, using their Fourier mass. Reject on
  any counterexample or an insufficient error margin.
* In higher boxes use the prime-researcher
  suggestion to drop four million powers of two
  from \(Z\). Check the old complete graph estimate
  with the smaller modulus and all three frequency
  regimes. Reprice the final complementary range.
* Compare the analytic shift, derivative and
  absolute sums with direct residues for exponents
  2 through 10, shifts 8, 16, 24, 40 and 48 and
  every linear twist. Check two odd multipliers,
  every odd starting point for the stationary roots,
  and a smaller-shift negative control. Require
  a failure when both shifts coincide. Compare
  Cauchy and translated sums on \(L=1,3,5\),
  \(Q=1,7\), both short and wrapping examples,
  including nonunits and zero weights. Verify
  the thin rectangles and final congruence on
  all [six positive lines](quadratic_line_fourth.md)
  at toy subdivision counts 1, 2, 8. Include
  both strict and rounded endpoints.
* Audit all exponent arithmetic with integers.
  If successful, reprice binary counts against
  the retuned line, signed counts, and the working
  direct projection. Keep the target query cost
  separate from a false-hit certificate.

Use exact integer checks except for finite Fourier
controls, with an absolute tolerance of \(10^{-7}\).
One low-priority thread, tiny inputs, no target
powers, accelerators or new predictive data.

### Endpoint control after first replay

At one, two and eight pieces no miniature
hit was lost on dropping the allowed numerator
width. Repeat at 512 and 8,192 pieces to expose
the boundary. Also check finite differences of
the root count by measuring the actual zero
frequency at coincident shifts. Compare the
small-box upper term with the loss of at least
\(2^{900000}\) in the coarse rectangle at
\(M=M_0\) before the auxiliary sieve.

## Result

On the original \(2^{83388608}\)-index line the
probability that **any** composite has odd ordinary
divisor-pair count in \(2^{23}\) uniformly sampled
slots is below **.000387**. Uniform marginals
suffice. The same upper bound holds for the
[positive odd-coordinate parity](quadratic_line_fourth.md).
Thus the original faster proof parameters can be
used with a single unweighted theta series. This
result bounds mistakes in its mathematical value.
It does not compute the value cheaply.

### Reduction to a narrow graph

Use \(X=2^{166096417},\ A=X-1,\ Z=2^uL\), and
\(R=2^{83388608}\) as in the [line construction](quadratic_line_cubes.md).
Set \(D=Z^2\). The [interval log sieve](quadratic_line_square_tail.md)
fixes
\[
 24199213<\log_2 L<24199214,\qquad
 82247421<\log_2 Z<82247422 .
\]
An odd composite pair count requires
\(N=pw^2\) with \(p\) prime and \(w>1\).
Use the same partition \(g=\gcd(A,t)\) as
in the [retuned proof](quadratic_line_square_tail.md).
We may discard the entire event \(g>2^{256}\)
at cost below \(6.47\cdot10^{-27}\) per \(W\).
Otherwise put \(A_g=A/g,\ X_g=X/g,\ t_g=t/g,\ m=w/g\).
The remaining labels with \(g\mid t\) are indexed by
a step-18 progression of \(V=R/g+O(1)\) integers
\(t_g\), with rounding error below one. In particular
\[
 2^{83388351}<V\le R,\qquad
 0<t_g<19V,\qquad
 X_g/(ZV)<2^{460389}.
\]
The exact-gcd hypothesis gives \((m,A_g Z)=1\).
We can count over the containing progression
while retaining this necessary condition.
The [small-square sieve](quadratic_line_square_tail.md)
on each class \(m\le2^{100}\) still applies
because \(V/2^{200}\) exceeds \(2^{73000000}\).
For \(2^{100}<m<M_0=\lceil V/2^{300}\rceil\)
charge \(2^{\omega(m)}\) roots modulo \(m^2\)
as there. The main fraction is at most
\((25/24)2^{-96}\), and the endpoint charge
is below \(2^{-272}\) by the divisor sum.

For \(m\ge M_0\) allow every positive cofactor \(r\),
replacing \(p\) in
\[
 r m^2=A_g^2-2Z^2t_g^2,\qquad
 r=A_g^2m^{-2}\pmod D .
\]
Every pair determines at most one positive \(t_g\).
At \(M_0\) the old rectangle of width \(M_0\)
and height \(X_g^2/M_0^2\), divided by \(D V\),
exceeds \(2^{921071}\). The earlier auxiliary
sieve saving of \(2^{-754}\) leaves this estimate
too large. Use the narrow range of \(N\) instead.

### First range and frequency zero

Take dyadic \(M=2^jM_0<2^{9000000}V\).
Divide \([M,2M)\) into \(C=2^{1000000}\)
equal real subintervals \([a,b)\). On one piece,
\[
 \frac{A_g^2-2^{10}DV^2}{b^2}<r\le\frac{A_g^2}{a^2}.
\]
Its width is bounded by
\[
 T=2^{11} D V^2/M^2 .
\]
Indeed \(2\cdot19^2<2^{10}\), and changing
\(m^{-2}\) across the piece costs at most
\(2X_g^2/(C M^2)<D V^2/M^2\).
Here \(T/D\le2^{611}\) and \(MT/D\le2^{311}V\).

Let \(Q\) be the product of the first 1,024 primes
at least 11 in classes 3 and 5 modulo eight,
so \(\log_2 Q<12759\). The condition that
\((A_g^2-rm^2)/(2Z^2)\) is a square modulo
these primes admits at most
\((3/5)^{1024}Q^2<2^{-754}Q^2\) pairs of
classes. This [local test](quadratic_fold_sieve.md)
even allows any residue at \(m=0\bmod q\).
For each class pair, complete the vertical
interval modulo \(D\), respecting the step \(Q\).
The zero Fourier coefficient is its length in
that progression divided by \(D\), with
multiplicities when it wraps. Bound the horizontal
class count by \(M/(C Q)+1\). Summed over all
pieces and class pairs the zero term is at most
\[
 \frac{2^{-754}}D
 (MT+QM+CQT+CQ^2)<2^{-442}V .
\]
All cross terms together cost less than \(2^{311}V\)
before multiplying by \(2^{-754}\), by the displayed
powers and \(V>2^{83388351}\).
There are fewer than \(2^{28}\) dyadic boxes.
The remaining task is to pay for every boundary
of all the pieces in the nonzero frequencies.

### Difference estimate for the inverse square

For a nonzero vertical frequency \(v\bmod D\)
the required horizontal sum, restricted to odd
\(m=m_*+2Qn\) in the piece and to \((m,L)=1\),
has phase \(v A_g^2 m^{-2}/D\) in turns.
By CRT write it as
\[
 S_v=\sum_{n\in I} b_n e_{2^{2u}}(c v m^{-2}),
 \quad e_d(t)=\exp(2\pi i t/d),
\]
where \(c\) is odd, \(b_n\) includes the odd
modulus phase and zeros on nonunits, \(|b_n|\le1\),
and \(b_n\) has period \(L^2\). Use the trivial
bound \(M\) for \(2^{80000000}\mid v\).

For the other frequencies zero-extend just the
dyadic phase on \(I\), calling this sequence \(F\).
Average its translates by \(jP\),
\(P=8L^2,\ 0\le j<H=2^{30000000}\). Because
\(b\) is periodic this preserves the weighted
sum exactly. Cauchy on the enlarged interval,
of length at most \(M+PH<2M\), gives
\[
 |S_v|^2\le 2M\left(M/H+
 \max_{1\le j<H}\left|\sum_n F(n+jP)\overline{F(n)}\right|\right).
\]
The bounded odd weight disappears. Each correlation
is now an unweighted dyadic sum on an interval.

Write \(s=2QjP,\ d=v_2(s)\ge4,\ a=s/2^d\).
For odd \(x\) define the rational function, integral
at two,
\[
 f_s(x)=\frac{(x+s)^{-2}-x^{-2}}{2^{d+1}}
 =-\frac{a(x+s/2)}{x^2(x+s)^2}.
\]
The coefficient left in the phase is odd, at modulus
\(2^e,\ e=2u-d-1-v_2(v)>6000000\).
Its derivative is
\[
 f_s'(x)=\frac{a(3x^2+3sx+s^2)}{x^3(x+s)^3}
          =3a x^{-4}+sG(x).
\]
Here \(G\) has integral coefficients after clearing
odd denominators, hence preserves congruences on
odd units. The derivative is odd. For distinct
\(x,y\) equal modulo four, factoring \(x^4-y^4\)
gives \(v_2(x^4-y^4)=v_2(x-y)+2\).
The remainder difference is divisible by the
strictly higher power \(2^{d+v_2(x-y)}\).
Thus \(f_s'(x)=t\bmod 2^b\) has at most four
roots in each of the two odd classes modulo four,
at most eight in total.

Over a period \(2^{e-1}\) of ranks, \(m_*+2Qn\)
runs through all odd \(x\bmod 2^e\). Any additive
linear twist in \(n\) becomes one in \(x\) up
to a constant phase. Split \(x=x_0+2^{\lceil e/2\rceil}j\).
The phase is affine in \(j\) modulo \(2^e\).
Summing over \(j\) forces a prescribed derivative
modulo \(2^{\lfloor e/2\rfloor}\), hence every
twisted complete sum has magnitude at most
\(8\cdot 2^{\lceil e/2\rceil}\). The untwisted
sum vanishes since the derivative is odd.
Discard any complete periods of the correlation
and use the geometric progression bound
\(1+\log(2^e)<2^{27}\) for the normalized Fourier
one-norm of the remaining interval. The resulting
correlation bound is below \(2^{58048238}\).

Since \(M<2^{92388608}\), this gives
\(|S_v|<2^{77388609}\). The vertical Fourier
weights at nonzero multiples of \(d'\mid D\)
have total absolute value at most
\((1+\log D)/d'\), by summing the geometric
bound at the permuted frequencies \(Qv\).
Using \(d'=1\) and \(d'=2^{80000000}\)
charges even the exceptional frequencies for
less than \(2^{77388609+28}\) per class pair
and piece. Multiplying by \(Q^2 C\) and
\(2^{28}\) boxes gives less than
\(2^{78414183}\), with more than four million
bits of margin against \(V\).

### Remaining ranges

For dyadic starts \(M\ge2^{9000000}V\), replace
\(Z\) in the congruence only by
\(Z'=Z/2^{4000000}\), \(D'=(Z')^2\).
Every original hit still satisfies this weaker
congruence. For \(M<D'\) truncate the horizontal
box at \(D'\) if needed and take \(r\le X_g^2/M^2\).
The zero term relative to \(V\) is at most
\[
 2^{2(460389)+8000000-9000000}=2^{-79222}.
\]
Both side lengths are at most \(D'\).
The [complete inverse-square graph estimate](quadratic_fold_sieve.md)
at the reduced modulus now costs at most
\(2Z'\,3^{1031727}\tau(Z')\,2^{55}\)
per box including the axes. Using
\(\tau(Z')<2^{26+1031727}\) and
\(3^{1031727}<2^{2\cdot1031727}\), the combined
error over all boxes is below \(2^{81342713}\).
The first range ends well below \(D'\).

For \(m\ge D'\), \(r<(X_g/D')^2\).
Each \(r\) fixes at most \(4\cdot2^{1031727}\)
square roots modulo \(D'\), and at most
\(1+X_g/D'\) lifts per root. The resulting
count is below \(2^{29836455}\). Thus all
\(m\ge M_0\) together cost less than \(2^{-400}V\).
Summing over \(g\), using \(\sum V/R<2\)
for the retained gcds as before, gives the
same certified loss per \(W\) as in the
retuned proof.

| Part | Probability upper bound |
| --- | ---: |
| Large input gcd | \(6.47\cdot10^{-27}\) |
| Small reduced square, including gcd alone | .0003866500 |
| All larger reduced squares | \(2.21\cdot10^{-22}\) |

### Checks and price

Run [the replay](quadratic_line_differences.py)
with the [one-core command](quadratic_line_supply.md).
The complete checks covered 15,330 derivative
differences, 5,110 linearizations, 20,440 twists
and 18,900 predicted vanishing sums. The
eight-root upper bound was attained in 35
profiles. Shift two broke the derivative estimate
1,022 times. Coincident shifts gave a nonzero
constant sum at all nine precisions. On 288
translated windows including 144 wraps, the
original sums, CRT decomposition and translated
energies agreed. Dropping the odd weight gave
192 errors. Among 345 thin-box checks, including
25 with nontrivial square divisor, dropping
the numerator width missed 115 hits at the
two finer subdivisions. The final M4 replay
took .61 CPU seconds, .63 wall seconds and
60,473,344 bytes peak RSS. The first took .70
CPU seconds. The prime-researcher separately
verified the stationary root count, completion
and range margins.

The [six-scan budget](quadratic_line_fourth.md)
on this original line leaves 8.914–10.369 days
per exact parity after all stated reserves and
two proof paths. It gives a conditional floor
above .50846 at 6,377,292 slots. The difference
proof supplies error control, with no need to
enumerate its boxes in a search. Computing the
requested parity in that time remains open.
