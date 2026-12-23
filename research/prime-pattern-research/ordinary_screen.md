# Testing one ordinary modular coefficient

## Protocol · 2026-12-17

Can we replace the [Dirichlet product](dirichlet_lift.md)
with an ordinary coefficient, handle repeated factors,
and share its computation across the [inert TF28
mask](inert_cube.md)? Keep all 5,179,132 positions and
the previous price for two independent Lucas paths.
Use three tests, in order of increasing modulus.

* At the fixed twist \(-3\), compare
  \(C(N)=\sum_{d\mid N}Q(d)(-3/d)\) with \(-Q(N)\)
  modulo three, \(Q(d)=(d^2-1)/3\bmod3\). Check
  every eligible input \(7\bmod8,\ 2,5\bmod9\)
  below 32768 against \(2E^{16}\) from the earlier
  dissection. Look for false passes including squarefree
  ones. Test whether \(D=1*\chi\) for a quadratic
  character with \(\chi(N)=1\) makes the corresponding
  \(C\) test redundant. Check the first globally positive
  negative prime twist coprime to each input, and the
  power-of-two adjustment for repeated prime factors.
* Try the prime equation \(\sigma_1(N)=N+1\) modulo
  **one uniform 64-bit prime shared across the mask**.
  Compare a four-square dissection, trial divisors and
  multiplicative factors. Check every \(N=7\bmod8\)
  through the largest TF64 control, plus collisions for
  moduli 3, 5, 17 and 257. Require zero prime losses
  and a simultaneous target false-pass charge below
  0.001 without squarefree assumptions. Price the
  random draw, all coefficient work, proof and replay.
  Use seed 20261217 only for a reproducible sampler
  diagnostic. Preserve the existing generation and
  sieve history and the eight TF64 controls. Compare
  uniform, TF997, fixed twist, divisor scan and a shared
  triangular-number expansion through both Lucas paths.
  Count all setup costs. These are arithmetic controls
  without fitted ranking or new holdouts.
* Try finite low-bit/high-bit matrix minors for the
  scalar coefficients themselves. Use CRT, primes
  \(p=17\bmod72\), diagonal numbers \(23w^6\) for
  \(C\) and \(407w^2\) for the four-square coefficient.
  Test every cross at width four, then check the
  integer size bounds for wider cuts by inequalities.
  For the latter coefficient transfer a parity witness
  to the distribution of the random prime via the
  determinant height. Distinguish a lower bound for
  general linear dissection from one for the actual
  masked output. Reject any speed claim requiring a
  full prefix, unknown factors or an unmeasured
  target evaluator.

## Two quadratic tests

The [earlier Euler section](dirichlet_lift.md) gives
\(C(3m+2)=2[z^m]E(z)^{16}\bmod3\) for the character
\((-3/\cdot)\). Its prime value is \(-Q(N)\). The
[direct check](ordinary_screen.py) uses the Frobenius
factorization \(E(z)E(z^3)^2E(z^9)\) and the pentagonal
theorem. All 910 coefficients agreed. The test kept
298/298 primes, 192/539 squarefree composites and 15/73
other composites. Examples of the two errors are
\(335=5\cdot67\) and \(6647=17^2\cdot23\).

For a quadratic twist \(\chi\) with \(\chi(N)=1\),
complementary divisors have the same sign. Additivity
of \(Q\) gives \(2C_\chi(N)=Q(N)D_\chi(N)\bmod3\).
Since \(Q(N)\ne0\), the two prime equations modulo
three are equivalent. Increasing the precision of
\(D_\chi\) can help. A prime-researcher agent gave
the following repeated-factor check.

At \(p^e\), the local divisor sum is \(e+1\) for a
positive sign and \(1\) or \(0\) for a negative sign
according as \(e\) is even or odd. Two or more odd
exponents therefore force \(D_\chi=0\bmod4\).
At least one exponent is odd by \(N=7\bmod8\).
For exactly one odd exponent \(e\) its sign is
forced positive. To pass \(D_\chi=2\bmod 2^{25}\)
we need \(e=1\bmod4\). A mixed input then has even
exponents \(f\). Write \(2^d\) for their smallest
two-part. The sieve gives \(f<332192835/28<2^{24}\).
After division by two, reduce modulo \(2^{d+1}\).
The necessary equation is
\[
 \frac{e+1}2(1+2^d J)=1\bmod 2^{d+1},
 \qquad J=\#\{p^f\parallel N:v_2(f)=d,\ \chi(p)=1\}.
\]
It forces one parity of \(J\), hence one sign of a
single nonempty product of even-exponent primes.
Independent fair local signs subject to the global
sign would give survival at most one half. All 1,864
eligible sign assignments on the grid agreed with
this bound on mixed inputs. This observation alone
does not establish a cheap character sampler or
coefficient extractor. The next test uses neither
sign independence nor a character hypothesis.

## A single fixed form with a random modulus

Write \(\sigma_1(N)=\sum_{d\mid N}d\). For \(N>1\),
\[
 A(N)=\sigma_1(N)-N-1=\sum_{1<d<N,\ d\mid N}d
\]
is zero exactly at primes. It is positive at every
composite, including all repeated-factor cases. At
odd indices the coefficient of the level-two weight-two
form \((2E_2(2\tau)-E_2(\tau))/24\) is \(\sigma_1(N)\).
Here \(E_2\) is normalized with constant term one.
The same coefficient is \(r_4(N)/8\) by Jacobi's
four-square formula.

A direct dissection needs just triangular numbers.
Put \(\psi(z)=\sum_{a\ge0}z^{a(a+1)/2}\).
For \(N=8j+7\), three squares are odd and one is
four modulo eight. Writing their absolute roots as
\(2a+1\) and \(4b+2\) gives four placements and
sixteen sign choices. Thus
\[
 [z^j]\left(\psi(z)^3\psi(z^4)-(1-z)^{-2}\right)
    =\frac{A(8j+7)}8,\qquad j=2^{332192804}k-1 .
\]
The coefficient can be reduced modulo any odd prime.
A nonzero residue proves compositeness. A zero
residue sends a candidate to deterministic proof.

### Error bound and price

Draw one prime \(\ell\) uniformly in
\([2^{63},2^{64})\), independently of the fixed mask.
Write \(L=332192835\), \(B=2^{28}\), \(h=5179132\).
Each prime divisor exceeds \(B\). There are at most
\(u=\lfloor L/28\rfloor\) prime factors with multiplicity.
Since \(17u<B\), Bernoulli's inequality gives
\[
 \sigma_1(N)/N\le(1-1/B)^{-u}
 \le(1-u/B)^{-1}<17/16.
\]
Consequently \(0<A(N)<2^{L-4}\) on composites. At
most \(\lfloor(L-5)/63\rfloor=5272902\) distinct
primes in the band divide any such gap. The same
[Rosser–Schoenfeld inequalities](dirichlet_lift.md)
give a lower bound on the number of choices,
\[
 M=\frac{2^{63}}{0.69315}
       \left(\frac2{64}-\frac{1.25506}{63}\right)
 >2^{63}/63.
\]
A union bound costs at most \(h\cdot5272902/M\),
below **0.000181166** over the entire mask. This
part is independent of the prime density model.

Draw up to 4,096 uniform odd words in that band.
The probability of never drawing a prime is at
most \(\exp(-8192/63)<2^{-128}\). With 64 fresh
independent strong-test bases per proposal the
probability of admitting any composite modulus is
at most \(4096/4^{64}\). Couple to exact rejection
sampling and charge both errors. A seeded diagnostic
with the [existing sampler](cubic_short.py) took
48 proposals and 71 strong tests. Its fixed seed
serves reproducibility only.

Under the [previous twenty moment assumptions](inert_cube.md),
subtracting both charges from 0.5404513848 gives
**54.02702%** if every coefficient fits the time
budget. The independent mixture sensitivities for
relative half-widths 0.25, 0.5 and 1 are 53.1561%,
50.5105% and 39.4226% after charges. A false pass
anywhere counts as failure even if an earlier
position would already yield a proven prime.

Reserve 76 days including mask and draw preparation,
plus 1 ms per position, and pay for one Lucas proof
and one independent replay of 332,192,983 modular
products each. At historical, doubled and tripled
product prices this leaves 3.96617, 3.10798 or
2.24979 seconds per position for extraction, or
592, 232 or 112 scalar product slots. Include all
shared preprocessing beyond the reserve in that
allowance. None of the tested evaluators fits it.

## Finite obstacles to general dyadic extraction

The [section checks](ordinary_sections.py) verify the
following two constructions. All large sizes below
come from integer inequalities. No giant powers or
large matrices are constructed.

### A cut between high and low bits

Use \((c,d)=(23,6)\) for \(C\) modulo three and
\((407,2)\) for \(A/8\) modulo two. Select \(s\)
distinct primes \(p=17\bmod72\) and let \(P\)
be their product. Fix \(l\ge4\) low ones. Choose
\(2^t>9\cdot 2^l P^2\). For each binary vector
\(\epsilon\) of length \(s\), construct
\(0<r_\epsilon<2^t\) by CRT, with
\[
 r_\epsilon=-1\bmod 2^l,\quad
 r_\epsilon=c\bmod9,\quad
 r_\epsilon=c\epsilon_p\bmod p^2 .
\]
Choose \(0<w<9cP^2 2^t\) with \(w=1\bmod 9c\),
\(cw^d=r_\epsilon\bmod 2^t\), and
\[
 cw^d=c(2\epsilon_p-1)+p\bmod p^2 .
\]
At two the required unit is one modulo eight, hence
a square and also a sixth power since cubing is an
automorphism of the odd units. At \(p\), both signs
of one are sixth powers since \(p=1\bmod4\) and
\(p=2\bmod3\). The derivative is invertible and
each root lifts. The moduli are coprime.

Set \(N_\epsilon=cw^d\). Cross its high bits with
the low bits of vector \(\delta\), obtaining
\(N_\epsilon-r_\epsilon+r_\delta\). Every differing
label forces this number to equal \(p\bmod p^2\).
Every cross has the prescribed low ones and residue
\(c\bmod9\). The split maps exactly to a binary cut
of \((N-2)/3\) for \(C\), since \(N-r\) is divisible
by three, and to the cut at \(t-3\) of \((N-7)/8\)
for \(A/8\).

* For \(C\), the diagonal has exponent one at 23
  and multiples of six elsewhere. Local factors
  \(D,C\) at the latter exponents are \(1,0\bmod3\).
  At 23 the second coefficient is nonzero. Off
  diagonal an exact first power of \(p=8\bmod9\)
  kills both \(D(p)\) and \(C(p)\), hence the full
  coefficient by the product rule. This gives rank
  \(2^s\). Subtracting the prime prediction changes
  rank by at most one since \(N\bmod9\) is fixed.
* For \(A/8\), \(407=11\cdot37\) has
  \(v_2(\sigma_1(407))=3\) and the coprime square
  contributes an odd factor. At a cross the exact
  first power \(p=1\bmod8\) contributes an even
  factor and the cofactor is seven modulo eight.
  Its divisor sum is divisible by eight by the
  four-square dissection. Throughout, \(16\mid N+1\).
  The integer minor is therefore odd.

For a nonzero integer determinant of an \(m\)-row
minor with all \(N<2^b\), \(b\le332192807\), the
bound \(\sigma_1(N)\le N(1+\log N)<2^{b+29}\)
and the determinant expansion give fewer than
\(m(b+29+\operatorname{bits}(m))\) bits as a real
logarithmic upper bound. Dividing this expression
by \(2^{63}\) bounds the probability of losing the
minor modulo the random prime. This is a bound on
the scope of a proposed algorithm, separate from
the screen's false-pass probability.

With \(l=55000000\), the \(C\) construction uses
4,096 primes through 1,284,209 and stays below
332,064,462 bits, giving rank at least \(2^{4096}\).
For \(A/8\) the same suffix and 26 primes give
rank at least \(2^{26}\) except with probability
below 0.000801. At \(l=8\), 36 primes give rank
at least \(2^{36}\) with exception below 0.000029.
The two explicit 16-by-16 grids checked 512
entries and 1,024 forced local valuations in all.

### Repeating only the odd section

The prime-researcher agents also supplied minors
for successive all-ones sections of the same
coefficients. Use rows indexed by \(a_i\), beginning
at \(i=1\), and columns
\(k_i=(23w_i^d+1)/2^{a_i}\). The represented
number in row \(j\) and column \(i\) is
\(2^{a_j}k_i-1\). For \(C\), use \(a_i=8i\),
\(d=6\), \(w_i=1\bmod3\) and require \(w_i\)
divisible by \(P=17\cdot953\cdot354689\).
For \(A/8\), use \(a_i=3i+1\), \(d=2\),
\(w_i=1\bmod207\) and
\(P=7\cdot127\cdot337\cdot2287\). In each case
the dyadic root exists as before. CRT gives
\(w_i<2^{a_i}3P\) or \(w_i<2^{a_i}207P\).
Every \(k_i=3,6\bmod9\) and the diagonal
coefficients are nonzero in their indicated
characteristics. For \(C\) an extra factor of 23
in \(w_i\) preserves exponent one modulo six.

At an off-diagonal entry, let \(u=a_j-a_i\).
For every \(p\mid P\) the number equals
\(2^u-1\bmod p^2\), using inverses for negative
\(u\). Start with the row stride dividing \(u\).
For each prime in the specified order the current
stride \(h\) satisfies \(v_p(2^h-1)=1\).
Unless the entry has an exact first power of that
prime, lifting the exponent forces \(hp\mid u\).
Replace \(h\) with \(hp\) and continue. The final
stride exceeds every nonzero difference in the
minor. In the ternary case every such prime is
eight modulo nine. In the binary case 127 and
2287 are fifteen modulo sixteen, and 337 is one
modulo eight. For the remaining prime 7 its
cofactor is two modulo three, hence a nonsquare
with even divisor sum. In all cases the crossed
coefficient vanishes in the required characteristic.

The verified sizes are 6,920,679 rows for \(C\)
and **55,365,000** for \(A/8\). The latter matrix
has entry at most \(2^{3i+3j+83+29}\). Factor the
row and column powers out before applying Hadamard.
For \(m=55365000\) the logarithm of the absolute
determinant in base two is at most
\(m(3(m+1)+83+29+13)\). The 64-bit prime loses this
minor with probability below 0.000998. The checks
also exercised 256 explicit entries for each stride.

These rank bounds concern linear representations
that support the displayed ranges of sections.
The minors use known composites outside the final
sieve. Only 28 free bits remain in the actual
multiplier, with balanced binary cut rank at most
\(2^{14}\). At fixed \(H=2^{332192807}\) each
nonunit divisor of a survivor is larger than the
multiplier range and \(k=H^{-1}\bmod d\), so each
such divisor contributes to at most one position.
A method sharing more than literal divisor hits
on just these selected indices remains open.

## Measurements and decision

~~~sh
nice -n 15 python3 -B ordinary_screen.py
nice -n 15 python3 -B ordinary_sections.py
~~~

On 15,360 integers seven modulo eight, trial divisors,
multiplicative factors and the triangular convolution
agreed, with 2,883 primes and 2,908 inputs carrying
a repeated factor. The numbers of composite collisions
at 3, 5, 17 and 257 were 4,492, 2,503, 722 and 44.
At 257 the first was 5,967. The eight TF64 cases
gave 8, 6, 7, 6 and 6 kept by uniform, TF997, fixed
\(C\), divisor scan and shared triangular series.
Each retained all six primes for descriptive lifts
of 1, 1.333, 1.143, 1.333 and 1.333. Timings through
proof and replay including setup were 0.137, 0.184,
0.140, 3.166 and 26.540 ms. The shared draw alone
cost 2.063 ms and the series 24.362 ms. Single-run
timings are noisy. The controls are reused and too
small to estimate discovery odds.

The scan costs order \(\sqrt N\) trial divisors.
The truncated series stores order \(N\) coefficients.
Even with the simpler fixed level, the screen has
no target-scale timing. The baseline at the same
low rate is 4,617,173 trials plus one replay at
25.72159 days per path, or **325,150 T4-years**
for 50% before overhead. Test next whether the
short multiplier window permits evaluating just a
weighted combination of the four-square coefficients,
including the cost of discarding all other indices.


