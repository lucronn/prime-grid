# A shared square filter for a cyclic theta sum

## Protocol · 2026-12-18

Keep the **original** \(k=83048208,\ u=58048208\),
\(R=2^{83388608},\ A=2^{2k+1}-1,\ Z=2^u L\) and
the [same wheel](quadratic_line_cubes.md). Use the ordinary
positive odd-coordinate bit on every sampled label. Test an
odd-period reduction shared by all draws.

* In the ring \(X^A=1\) over \(\mathbb F_2\), take the odd
  representatives \(1\le x<A\). Predict that their square sum
  \(D\) satisfies \(D^9=D\), and that the folded coefficient
  vanishes on every target prime. Compare to completing an
  ordinary full residue block. Test all odd Mersenne exponents
  3 through 11, all even exponents 2 through 10 and arbitrary
  odd periods through 127. Require an explicit failure when
  dropping the square-root-of-two hypothesis or ignoring lifts.
* Project first to the entire annulus
  \(N_0-144Z^2 j,\ 0\le j\le H=U(R-1)\), where
  \(U(i)=i(t_0+9i)/2\). Fold the projected coefficients modulo
  \(A\). Try an exact dyadic winding selector with fewer than
  \(2^{680803}\) Hasse coefficients. Test the loss from a
  shorter jet on arbitrary annulus data and actual toy labels.
* For a cheaper reduction use the shared mask that
  \(t_0^2+72j\) is a square, including zero, modulo each of
  the first 750,000 primes in \((2^{20},2^{24}]\).
  Predict probability below \(2^{-35000}\) of **any** surviving
  wrong lift for at most \(2^{23}\) uniform slots. Allow
  dependencies, repeated indices, arbitrary selection and all
  subsequent adaptive subqueries within those slots. Verify
  supply using the quotient census and test the local quadratic
  count directly, including exceptional shifts divisible by
  a chosen prime. Bound the size of an explicit mask table,
  its binary Fourier support and a pass over prefiltered rows.
* Use all six prior positive toy lines and extra short-wheel
  controls at \(A=31,127,511\), \(Z=1\), odd \(t_0<18\)
  with \(Zt_0=2\bmod9\), and the largest power-of-two length
  with \(Z(t_0+18i)<A/2\). Compare direct positive point
  enumeration to common-annulus coefficients. Test all shifts,
  binary matrix draws through three address bits on the
  shortest lines and fixed seed 20261218 for the larger ones.
  Try no mask, then primes 5, 7, 11, 13, 17, 19, 23 in that
  order. Require exact replay for the full jet and no lost
  correct lift for any mask. Count remaining aliases, odd
  errors and setup on every toy line. Independently test
  short CRT periods and Fourier supports.

Work on one low-priority CPU core, small integers and previous
arithmetic controls. No target powers, new prediction data,
GPU or cloud. Include the price of creating the shared
coefficients, candidate access, proof and independent replay.

### Width check before enumeration

For \(Z=1,\ A\le511\) the chosen powers of two can have
\(H<A\), when there is no wrong winding to reject. Add
\(A=2047,8191\) under the same rule. On lengths at most
four exhaust all three directions with every offset. At the
larger lengths use twelve seeded choices on each line.
Check all eight nonempty Gray prefixes. Compare the half
jet wherever there is a nonzero winding and include a planted
pair of annulus entries with indistinguishable lower jets.

### Correction after the first pass

The \(Z=1\) controls gave 1,063 wrong windings and zero
parity changes. Their entire projected annulus is zero since
\(A^2-2d^2=7\bmod8\) for odd \(d\). Keep these as negative
controls. Add \((A,Z)=(2047,2),(8191,2),(8191,4)\)
with \(Zt_0=2\bmod9\) and the largest power of two
giving positive \(N\) throughout. Require a nonzero
annulus, a wrong unfiltered fold and a short-jet error.

## The complete half period

Put \(n=2k+1\) and
\[
 D(X)=\sum_{\substack{1\le x<A\\x\ {\rm odd}}}X^{x^2}.
\]
The ordinary coefficient of \(D^9=D(X)D(X^8)\) at
\(N_i=A^2-2Z^2(t_0+18i)^2\) over \(\mathbb F_2\)
is the required bit. Every positive solution is in range.
All residues modulo an odd period summed without a sign
restriction give just 1 by pairing opposites. Here we
have one representative per nonzero opposite pair.

In the cyclic ring \(X^A=1\), the unit \(2^{(n+1)/2}\)
squares to 2 modulo \(A\). It permutes the opposite pairs,
so \(D^2=D\) and \(D^9=D\). This is the
[half-theta symmetry](half_theta.md) at the common period.
Since \(A=7\bmod8\) and 2 is a square, some prime
\(p\mid A\) is \(7\bmod8\). For every unit slope
\(d=Z(t_0+18i)\) modulo \(A\), the residue
\(N_i=-2d^2\bmod p\) is a nonsquare. Thus the cyclic
coefficient is zero. All primes on this line have unit
slope and [ordinary bit one](quadratic_line_fourth.md).
For each such prime the unwanted lifts therefore contribute
exactly one in parity.

## Projecting to one common annulus

In the original integer coordinates set
\[
 B=144Z^2,\quad U(i)=i(t_0+9i)/2,\quad H=U(R-1),\qquad
 h_j=[X^{N_0-Bj}]D(X)^9,\quad 0\le j\le H .
\]
The numerator of \(U\) is even and
\(t_0^2+72U(i)=(t_0+18i)^2\). Hence \(N_i=N_0-BU(i)\).
This filter keeps exactly the annulus \(N_{R-1}\le
x^2+8y^2\le N_0\) on the stated residue. The
[original wheel census](quadratic_line_cubes.md) and
\(n=1\bmod6\) give \(\gcd(B,A)=1\).
The common filtered fold at index \(U(i)\bmod A\) now
has only the lifts
\[
                    j=U(i)+k'A,\qquad 0\le j\le H .
\]
All filtering below precedes the cyclic addition. After
addition each residue contains only a single bit.

### Exact recovery by a dyadic jet

Since \(4R^2\le H<4.5R^2\) and
\(3\cdot2^{n-2}<A<2^n\),
\[
 2^{680801}<H/A<2^{680802}.
\]
For \(J=2^{680802}\) retain the truncated series
\[
   F_r(T)=\sum_{j\equiv r\bmod A}h_j(1+T)^{\lfloor j/A\rfloor}
                  \pmod {T^J}.
\]
For an arbitrary list of queried indices, write
\(U(i)=r_i+A w_i,\ 0\le r_i<A\). The group bit equals
\[
 [T^{J-1}]\sum_i(1+T)^{-1-w_i}F_{r_i}(T).
\]
Indeed \((1+T)^J=1\bmod T^J\), so the top coefficient
selects exactly the exponent \(-1\bmod J\). Every winding
lies in \([0,J)\). The final selection commutes with XOR,
including repeated addresses. This exact formula works
without testing the candidate labels or factoring them.

A short initial segment of these jets has a limitation
even for the joint scalar. Suppose any nonempty set of at
most \(W=2^{23}\) desired positions remains after removing
duplicates in pairs. Pick one of them, \(j\), and a direction
with at least \(H/2\) available room. With \(K=2^{680777}\)
there are \(W\) other positions \(j\pm aAK,\ 1\le a\le W\)
in that direction, since \(WAK<2^{166777217}\le H/2\).
At least one lies outside the desired set. Toggling the two
entries changes the answer and preserves every \(F_r\bmod T^K\).
This applies to arbitrary annulus data. A further identity
specific to theta coefficients could distinguish those inputs.

## Replacing the jet by a shared local square filter

Use the first \(s=750000\) primes \(\ell\) in
\((2^{20},2^{24}]\). The [quotient sieve](cf_sieve.py)
counts 995,846 primes there. None divides \(72A\) by the
[divisor census](quadratic_line_window.md). Set
\[
 V(j)=\prod_\ell [\,t_0^2+72j\text{ is a square modulo }\ell\,],
 \quad
 C_r=\bigoplus_{\substack{0\le j\le H\\j=r\bmod A}} V(j)h_j .
\]
Zero counts as a square. Every intended entry passes. On
the original line, for any collection of at most \(W\)
preplanned uniform slots, the probability that **any**
slot has even one wrong lift passing \(V\) is less than
**\(2^{-35131}\)**. Off this event every requested group
bit, including adaptive subqueries, is the XOR of \(C_{r_i}\).
This bound uses neither a model for the prime fraction nor
independence between slots.

For fixed nonzero \(k'\), the potential alias \(U(i)+k'A\)
faces the local test
\[
                 (t_0+18i)^2+72Ak'\ \text{square modulo }\ell .
\]
For nonzero shift \(b\bmod\ell\), the number of good
\(x\bmod\ell\) is \((\ell-1)/2+[-b\text{ square}]\).
Indeed \((y-x)(y+x)=b\) has \(\ell-1\) ordered solutions.
The zero values of \(y\) give one solution per \(x\)
and every other good \(x\) gives two. If \(\ell\mid k'\)
all \(x\) pass. Since \(|k'|<2^{680802}\), at most 34,040
chosen primes can be exceptional.

For \(P=\prod\ell\), a full period of \(i\) has passing
fraction at most
\[
   2^{-(750000-34040)}(1+2^{-20})^{750000}
          < 4\cdot2^{-715960}.
\]
The period is below \(2^{18000000}<R\), so the actual
interval increases this bound by less than two by counting
representatives in each residue. Take a union bound over
fewer than \(2^{680803}\) nonzero signed shifts and \(2^{23}\)
slots. The filter tests all possible wrong lifts, including
those with zero theta coefficient. A wrong lift can cancel
an intended one. The probability bound charges either sign
of error. The earlier [ordinary-mark debit](quadratic_line_differences.md)
of .000387 per \(W\) is separate.

### Cost of obtaining the filtered fold

The prime list fits in 3,000,000 bytes at four bytes per
prime. A separate bit table for each prime's square test
would need at most \(750000\cdot2^{21}\) bytes, before
accesses to compute the residues. There are at least
\(2^{14250000}\) passing residues in the common period
because each prime contributes \((\ell+1)/2\) choices by
CRT. Complete periods through \(H\) alone therefore give
more than \(2^{166027217}\) masked **indices**. Indeed
the surviving fraction per period exceeds \(2^{-750000}\)
and complete periods cover at least half of the interval.
This counts eligible indices before evaluating \(h_j\).

An explicit frequency list for \(V\) is also long.
At a nontrivial \(\ell\)-th root in characteristic two,
the local Fourier coefficient is a nonzero phase times
\(1+\sum_{a\ne0,\ a\ {\rm square}}\zeta^a\), after
rescaling the root. The values inside this phase for
\(\zeta\) and \(\zeta^u\), with \(u\) a nonsquare,
add to one. Thus at least \((\ell-1)/2\) frequencies
survive. CRT makes the support sizes multiply. The product
is greater than \(2^{14250000}\). This is the spectrum
of the mask itself, before combining with the theta series.

At 320 decimal GB/s reading one bit per frequency in that
list would take over \(2^{14249933}\) years. A consecutive
jet table through \(K-1\) for one residue would take over
\(2^{680710}\) years at the same rate. A dense full fold
has \(A\) bits. These prices concern separate explicit
implementations. The short formula for \(C_r\) still needs
a way to sum the weighted annulus on demand.

The [six-million-slot affine plan](quadratic_line_affine_moments.md)
has conditional floor .50760436962 before this negligible
alias debit. Its 1 ms allowance per slot includes address
generation. With 75 reserve days and two proof paths of
25.722–42.454 T4-days each, 8.914–10.369 days per answer
remain for all setup, acquisition and recovery. Direct
testing of this line stays at 364,394–601,461 T4-years
for half odds. A next test would apply the small-prime
square projectors directly to a compact theta recurrence
before expansion, charging its full intermediate support.

## Replay

Run [the program](quadratic_line_gauss.py) in the
[one-thread environment](quadratic_line_supply.md).
The complete cyclic controls covered 67 odd periods, 7,931
residues and 2,530 unit slopes at odd Mersenne exponents.
Dropping the square-root assumption broke \(D^9=D\)
on 49 periods. The local checks covered 1,715 shifts
with 29 exceptional zero shifts, 695 CRT shifts and
34 spectra. The Fourier check used the degree of the
polynomial gcd with \(X^m-1\).

On fourteen toy lines, 31,199,415 coordinate probes gave
37,262 positive annulus point occurrences. All 459 labels
agreed with direct enumeration. The complete half-period
fold before projection missed 26 labels. The exact jets
recovered 3,304 affine queries. Halving jet precision
where possible changed 21 labels. Four planted pairs
vanished at low precision and reappeared at full precision.

| Final prime in mask | None | 5 | 7 | 11 | 13 | 17 | 19 | 23 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Wrong lifts left | 2,207 | 1,225 | 657 | 328 | 164 | 81 | 49 | 25 |
| Wrong label parities | 92 | 79 | 69 | 28 | 17 | 7 | 5 | 1 |

The last error was on the enlarged \(A=8191,Z=2\)
line. On the \(A=8191,Z=4\) line the seven primes removed
all 90 wrong lifts and all 15 initial parity errors. The
toy error counts test the mechanism. The target bound
comes from the finite CRT argument. The M4 replay took
.64 CPU seconds, .66 wall seconds and 84,115,456 bytes peak
RSS. The initial pass with the degenerate odd slopes took
.50 CPU seconds. No training, GPU, cloud, target powers
or new predictive labels.
