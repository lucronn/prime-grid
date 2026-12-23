# Ordinary divisor-pair parity on the long quadratic line

## Protocol · 2026-12-18

Test whether counting ordinary pairs \(xy=N_i,\ x<y\)
modulo two already has a sufficiently small false-hit
probability for the [long quadratic line](quadratic_line_cubes.md).
Keep \(k=83048208,\ K=2^k,\ A=2K^2-1,\ B=2^{25}\)
and the product \(L\) of the split primes through \(B\).
Write \(Z=2^uL,\ t=t_0+18i\), with the same rule
\(Zt_0=2\bmod9\) and odd \(0<t_0<18\).
Test the original \(u=k-25000000,\ \log_2 R=k+340400\)
and one retuning
\[
 u=55365475,\quad h=\operatorname{bitlength}(L),
 \qquad \log_2 R=2k-u-h-6.
\]
Keep the cost of the new exponent, full draw, proof
and independent replay. Use \(W=2^{23}\) slots as
the common unit. Aim below .001 probability of any
false mark in those slots. Compare with a direct
square-divisor union bound and with 24 or 25 ordinary
parity responses at the previous conditional global
mean 1.10–1.30. Reprice any schedule on its actual
number of slots. The original distribution of prime
labels does not transfer automatically.

* Write the necessary condition as \(N_i=pw^2\).
  Partition by the full \(g=\gcd(A,t)\), using
  \(g\le2^{256}\) and a Rankin tail. Test the case
  \(w/g=1\) explicitly. Use the [prime upper sieve](quadratic_line_triple_sum.md)
  for the residual prime on each short square-root
  progression. Check the difference between roots
  of the complete and reduced polynomials.
* For primitive square parts above \(2^{100}\),
  adapt the [inverse-square estimate](quadratic_fold_sieve.md)
  with a cutoff of the reduced interval length
  divided by \(2^{300}\), 1,024 inert auxiliary
  primes and explicit dyadic box, frequency and
  endpoint costs. Identify any range for which
  the same argument fails at the original width.
* Use all original \(k=12,18,24\) miniature endpoints
  from the cube study, and the first and last
  32 slots at \(u=\lfloor2k/3\rfloor+1\), retaining
  the toy split wheel through 7 and the longest
  power-of-two period with \(Zt<K^2/2\). Compare
  local divisor multiplicities with exact pair
  allocations and verify the formula after separating
  the full gcd. Include synthetic \(g>1,\ w/g=1\)
  and \(p\mid g\) examples if needed. Enumerate
  roots on small prime powers and check reduced
  progressions against every direct hit. Check
  complete Fourier sums and rectangle counts on
  \(Z=4,8,12,20,28\) with the earlier independent
  evaluator. Check a missing-unit restriction as a
  negative control. No new prediction samples, large
  sieve, target powers, GPU or cloud work.

This estimates false positives of the ordinary parity.
Giving it to an algorithm for free is a separate
assumption. No search speedup is credited without
an affordable acquisition method.

### Refinement after the first replay

The first schedule minimized every block separately.
Use the one common density across all blocks and
check that the product of their failure bounds
is log-convex on the full interval. Compare the
joint endpoint minimum with the original three
floors. To fix the exact period without constructing
the wheel, adapt the split-prime quotient count
to interval logs of residue-class products. Check
the two signs on all small endpoints through
\(2^{12}\), then require an unambiguous integer
bit length at \(B\). Check positivity and the
coefficient conditions for every retained gcd.

## Result and choice of width

With the retuned \(u,R\), the probability of any
composite odd pair count in \(W\) uniformly sampled
slots is **less than .000387**. Only the individual
uniform marginals are required for this error bound.
There is no gcd test or square test on the path to
the parity oracle. The proof counts imprimitive
labels as well.

Put \(X=2K^2\), so \(A=X-1\). The
[split-prime moment bounds](quadratic_spectrum.md)
give \(24100000<\log_2 L<24228000\), with
\(s=1031727\) distinct odd factors. This coarse
certificate alone gives
\[
 86502935\le\log_2R\le86630934,\qquad
 79465475<\log_2 Z<79593475,\qquad
 2^7<X/(ZR)\le2^8 .
\]
The refined replay fixes **\(h=24199214\) and
\(\log_2 R=86531721\)**. To certify this, track
the count and the sum of natural logs for each
sign of the character of two on the floor
quotients of \(B\). Initialize each odd residue
\(r\bmod8\) with \(n\) terms up to the endpoint by
\[
 n\log8+\log\Gamma(n+r/8)-\log\Gamma(r/8).
\]
Remove 1 from the count. At prime \(p\) subtract
the surviving terms \(pj\) with \(p\le j\le x/p\)
in the appropriate sign, adding \(\log p\) to
the log for each \(j\). Process \(x\) in decreasing
order so the smaller tables precede the removal
of \(p\). This removes every composite at its least
prime. At 100-bit interval precision the result is
\(\log_2 L=24199213.1221635084013293055\) with
absolute error below \(9\cdot10^{-20}\). The independent
[segmented computation](quadratic_single.md) agrees
at its printed precision. The bounds below still
use the coarse certificate.

In particular \(0<d=Zt<18ZR<K^2/2\), so
\(2K^4<N_i<X^2\). As on the original line,
the labels decrease strictly and the split wheel
precludes every prime through \(B\). Their diameter
is \(2Z^2\cdot18(R-1)(2t_0+18(R-1))>0\). The
choice \(Zt_0=2\bmod9\) gives \(N_i=2\bmod9\),
excluding squares and cubes. We have
\(v_2(N_i-1)=2u+1\). An odd power with exponent
at least three requires a base \(1\bmod2^{2u+1}\)
which is already too large. A prime necessarily
satisfies \(2^{(N_i-1)/4}=-1\bmod N_i\) by
[the same reciprocity argument](quadratic_line_cubes.md).
A pass forces every prime divisor to be \(1\bmod F\)
for \(F=2^{2u}\). Since \(F^3>2N_i\), the
[factor-sum discriminant check](quadratic_single.md)
is sufficient on all inputs. Charge it on every
proof path.

The original line illustrates a limitation of
the estimate used below. There
\(X/(ZR)>2^{431601}\), and the crude power
used to bound \(2Z\,3^s\tau(Z)\), even before
auxiliary congruences, exceeds \(2^{85243416}\).
The original period is \(2^{83388608}\). The
middle-range proof below loses both the zero
frequency margin and the margin on the error.
That particular estimate leaves the ordinary
parity risk on the original line open. The later
[shifted-difference proof](quadratic_line_differences.md)
recovers the same allowance on that line.

## Divisor multiplicities and the imprimitive case

For a nonsquare the number of pairs \(x<y,\ xy=N\)
is \(\tau(N)/2\). It is odd precisely when there
is one odd exponent and this exponent is 1 modulo
four. A prime always passes. Charge every composite
of the form \(N=pw^2,\ p\) prime, \(w>1\),
even when the exponent test would give zero.

For any split prime \(q>B\), consider the roots
of \(N=0\bmod q^{2e}\). The coefficient \(18Z\)
is invertible there. When \(v_q(A)\ge e\), the
condition is \(q^e\mid t\), giving \(q^e\) roots.
Otherwise with \(v=v_q(A)<e\), divide by
\(q^{2v}\) and take the two simple roots, giving
\(2q^v\) lifts. Thus at modulus \(w^2\) the number
is at most \(2^{\omega(w)}\gcd(w,A)\). The loss
at \(q\mid A\) alone can cost the whole budget in
a direct union estimate. The bound
\(W(.00003714+1/B)\) on the reciprocal contributions
already exceeds 311 before endpoints. The prime
cofactor condition is useful here.

Partition the positions by \(g=\gcd(A,t)\).
Then \(g^2\mid N\) forces \(g\mid w\), including
when \(p\mid g\). Write
\[
  A_g=A/g,\quad t_g=t/g,\quad m=w/g,\quad X_g=X/g,
  \qquad A_g^2-2Z^2t_g^2=p m^2 .
\]
The full gcd gives \((A_g,t_g)=1\). Since \(A\)
is odd, \(1\bmod3\) and coprime to the wheel,
\((g,18Z)=(A_g,Z)=1\). Hence \((m,A_g Z)=1\).
A common prime with \(A_g\) would divide \(t_g\),
and a common prime with \(Z\) would divide \(A_g\).
No coprimality of \(A_g\) and \(g\) is needed.
The raw indices
with \(g\mid t\) give a progression of step 18
in \(t_g\), of length \(V_g=R/g+O(1)\) with
absolute error below one. Count over this entire
progression as an upper bound for the exact-gcd
part, retaining only necessary restrictions on
\(m\). The case \(m=1,g>1\) is essential. For
example \(35^2-2(2\cdot7)^2=7^2\cdot17\)
has three divisor pairs.

Use the [fixed-coordinate bounds](quadratic_dyadic_choice.md)
\(\omega(A)<3560040\), \(\sum_{q\mid A}1/q<E=.00003714\).
For \(g>2^{256}\), the fraction of raw slots is
bounded by
\[
 2^{-128}\prod_{q\mid A}(1-q^{-1/2})^{-1}
   +\tau(A)/R <2^{-110}+2^{-256}.
\]
Cauchy gives \(\sum_{q\mid A}q^{-1/2}<12\),
so the log of this product is below
\(12/(1-1/5000)<18\log2\).
Also \(\tau(A)\le2^{\Omega(A)}\le2^{\lfloor
 (2k+1)/25\rfloor}\). For all remaining \(g\),
\[
 V_g>2^{86502678},\qquad X_g/(ZV_g)<2^9 .
\]
Indeed \(V_g\ge\lfloor R/g\rfloor>1\), and
the reduced labels strictly decrease over positive
\(t_g\) from the same progression. Throughout it
\(X_g/2<A_g<X_g\) and
\(A_g^2-2Z^2t_g^2=N/g^2>X_g^2/2\).
Only the exact gcd classes use \((A_g,t_g)=1\).
The sum of \(V_g/R\) over these \(g\) is below
two by the same endpoint bound and
\(\sum_{g\mid A}1/g\le\exp(EB/(B-1))\).

### Reduced square part through \(2^{100}\)

There are at most \(2^{\omega(m)}\) simple roots
modulo \(m^2\) in the reduced progression. Each
gives \(R/(gm^2)\) raw indices to within one by
CRT, so its length exceeds \(2^{73000000}\) and
the relative endpoint charge is below \(2^{-100}\).
Apply the [Selberg prime numerator](quadratic_line_triple_sum.md)
on each root. Every possible cofactor
\((A_g^2-2Z^2t_g^2)/m^2=N/(gm)^2\)
is larger than \(2^{36000000}\). Away from the
already sieved primes and \(m\), this polynomial
has the same split-root sieve with exceptions at
divisors of \(A_g\), a subset of the original
exceptions. The progression step in \(t_g\) is
\(18m^2\). Discard the primes dividing \(m\)
entirely. There are at most four, each larger
than \(B\), so removing both split factors there
costs at most \(\exp(8/(B-1))\). The previous
\(1.239318653\cdot10^{-6}\) bound including
endpoints thus gives a prime fraction below
\(c=1.24\cdot10^{-6}\) in each progression.

For the reduced roots, sum over every odd
integer \(q>B\) in place of split primes:
\[
 \sum_{q>B,\ q\ {\rm odd}}\frac{2}{q^2-1}=\frac1B .
\]
This telescopes and bounds the log of the Euler
sum for \(2^{\omega(m)}/m^2\). Using the slightly
larger \(1/(B-1)\), put \(b=EB/(B-1)+1/(B-1)\).
The two Euler sums, minus the genuine prime case
\(g=m=1\), give at most \(\exp(b)-1\le b/(1-b)\).
Thus the contribution per \(W\) draws is below
\[
 W c(1+2^{-100})\,b/(1-b)<.0003866500 .
\]

### Reduced square part above \(2^{100}\)

This estimate allows every positive cofactor.
Fix \(g\), put \(V=V_g,\ D=Z^2\) and
\(M_0=\lceil V/2^{300}\rceil\).

1. For \(2^{100}<m<M_0\) count the same roots
   directly. Since \(2^{\omega(m)}\le m^{1/25}\),
   the main fraction is below \((25/24)2^{-96}\).
   The endpoint sum is at most
   \(M_0(1+\log M_0)/V<2^{-272}\), using
   \(\sum_{m\le y}\tau(m)\le y(1+\log y)\).
2. For \(M_0\le m<D\), use dyadic boxes
   \(M\le m<\min(2M,D)\), starting at \(M_0\).
   There are fewer than \(2^{28}\) boxes.
   A possible cofactor \(r\) obeys
   \[
   1\le r\le T=X_g^2/M^2,\qquad
   r=A_g^2m^{-2}\bmod D .
   \]
   Each pair determines at most one positive
   \(t_g\). We have \(T/D<2^{618}\) and
   \(MT/D<2^{318}V\) from the ratio above.
3. For \(m\ge D\), \(r<(X_g/D)^2\).
   Each \(r\) gives at most \(4\cdot2^s\)
   possible square roots for \(m\bmod D\)
   by CRT, and at most \(1+X_g/D\) lifts.
   Since \(X_g/D<2^{7165467}\), this costs
   less than \(2^{22528131}\) pairs.

For the middle boxes use the [inverse-square graph
estimate](quadratic_fold_sieve.md). Take \(Q\) the
product of the first 1,024 primes \(q\ge11\)
in classes 3 and 5 modulo eight, all below 25,000.
They are coprime to \(Z\). Require
\((A_g^2-m^2r)/(2Z^2)\) to be a square modulo
each. For \(m\ne0\bmod q\) the value runs over
all residues as \(r\) varies. Allow all \(r\)
at \(m=0\). At most \((q^2-1)/2+q<3q^2/5\)
pairs remain, so the fraction modulo \(Q\)
is at most \((3/5)^{1024}<2^{-754}\).
Here \(Q<2^{15360}\).

Within any one admitted class pair use the
two step-\(Q\) progression lengths
\(U_1\le M/Q+1,\ U_2\le T/Q+1\). The zero
frequency summed over all such pairs costs
at most
\[
 (3/5)^{1024}(M+Q)(T+Q)/D<2^{-435}V
\]
per box. The cross terms are bounded by
\(Q(1+2^{618})+Q^2\) and \(MT/D<2^{318}V\).

For the nonzero frequencies the complete
sum over units \(x\bmod D\) for the graph
\((x,A_g^2x^{-2})\) is bounded at \((a,b)\) by
\(2Z\,3^s\gcd(a,b,Z)\). Splitting \(x=y+Zj\)
forces \(ay^3=2bA_g^2\bmod Z\) by summing over
\(j\). Odd factors give at most three unit roots
unless both coefficients vanish. Cubing permutes
odd units at the dyadic factor, costing at most
twice the common power of two. For a step-\(Q\)
interval the sum of absolute normalized Fourier
coefficients at nonzero multiples of \(d\mid Z\)
is bounded by \(J/d\), \(J=1+\log D<2^{27}\),
by the geometric sum. Expand the gcd by divisors
and use \(U_i/D\) at zero on each axis. The error
per pair of classes is at most
\[
 2Z\,3^s\tau(Z)
 \left(J^2+(U_1+U_2)J/D\right).
\]
The bracket is below \(2^{648}\).
With \(\tau(Z)=(u+1)2^s,\ u+1<2^{26}\),
even summing over all \(Q^2\) classes and all
boxes gives a bound below \(2^{82720079}\).
This leaves over three million bits of margin
against \(V\).

The last two ranges together cost less than
\(2^{-400}V\). Summing all three ranges over
\(g\le2^{256}\) costs less than
\(2.21\cdot10^{-22}\) per \(W\) draws.
Large gcds cost below \(6.47\cdot10^{-27}\).
Together with the small-square calculation this
proves the stated .000387 allowance.

## Search and proof prices

Use independent uniform starts and odd strides
modulo the new \(R\). For 23 calls take lengths
\(2^{22},2^{21},2^{20},2^{20}\). For each extra
call prepend another length \(2^{22}\). Test the
block parity until an odd total, assuming the last
if needed, then bisect by parity. On the true prime
set an odd total always identifies a prime. Charge
every drawn slot for possible parity contamination
even if the algorithm stops early. The
[affine pair law](quadratic_line_stride.md) gives
the clean probability of an odd total at least
\(x-x^2\) for \(x=\mu\,\text{length}/W\). Put
\(f(x)=1-x+x^2\). Since
\[
 (\log f)''(x)=\frac{1+2x-2x^2}{f(x)^2}>0
 \qquad(0\le x\le .65),
\]
the sum of the log miss bounds is convex in the
one common \(\mu\). Its maximum on the band occurs
at 1.10 or 1.30. Take the larger complete product
of miss bounds, then subtract the contamination
debit from the success floor. Maximizing the miss
bound separately per block gave the conservative
first replay in the third column.

| Calls | Slots | Separate floors | Joint floor | Days per parity with free, 1 ms, full-square doubling |
| ---: | ---: | ---: | ---: | ---: |
| 23 | 8,388,608 | .51912794 | .53156768 | 10.3678, 10.1449, 8.8767 |
| 24 | 12,582,912 | .62824479 | .64721540 | 9.9338, 9.7201, 8.5048 |
| 25 | 16,777,216 | .71249353 | .73064755 | 9.5345, 9.3294, 8.1626 |

Changing \(u\) and using the actual bit length of
\(L\) preserves the local root counts. The same
model suggests a rate near \(1.34043\cdot10^{-7}\)
per raw slot. The 1.10–1.30 prime mean hypothesis
per \(W\) must be made on this new line. No
independence of individual prime locations enters
the schedule guarantee.

The proof uses \(4k-1\) squares and up to
\(4k-2u+1\) doublings, an increase of 5,365,466
in the maximum doubling count. With the same
6.6899224 ms per square, 75 reserve days,
1 ms per drawn slot including discards, and
two proof paths, the 23-call schedule leaves
204.164–238.460 days. Each path costs
25.722–42.869 days. The independent model
for direct testing costs 364,394–607,346
T4-years for half odds. The quoted budgets
must cover the split wheel, parameter generation,
exact parity sums, recovery, discriminants,
retries and verification overhead. The proof of
a small error probability does not supply an
affordable way to compute even one sum.

## Replay

Run [the arithmetic replay](quadratic_line_square_tail.py)
with the [one-core environment](quadratic_line_supply.md).
The two toy exponents coincide at \(k=12,18\).
The 256 distinct line endpoints included 38 primes
and four imprimitive labels. Divisor allocation
and direct pair counts agreed, with no false bits
there. Two of four synthetic gcd cases gave false
bits with \(m=1\), including a case with \(p\mid g\).
Among 15 local singular and regular tests, the
two-root shortcut failed nine times. All 11 reduced
progression checks agreed with direct counting.

The existing separate Fourier evaluator passed
2,816 complete sums and 120 rectangle counts.
For 1,408 inverse-graph residues, extending the
inverse power to nonunits gave 824 spurious
values. At all 254 small quotient and character
pairs the interval log sums overlapped the direct
logs of the corresponding prime products and
their counts matched. These are finite controls of the proof.
An independent target prime check and an acquisition
benchmark remain open. The final M4 replay took
.96 CPU seconds, .98 wall seconds and 76,005,376
bytes peak RSS. A pilot stopped after .73 CPU
seconds at a missing pricing import, corrected
before the first .71 CPU second replay. No target powers, GPU,
Colab or prediction holdout.
