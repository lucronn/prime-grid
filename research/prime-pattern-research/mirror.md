# Conditioning on every reflected pair

## Protocol · 2026-12-16

Use the exact [binary target interval](digit_sieve.md), both signs
and the same trial division through \(2^{84}\). Fix the XOR of each
pair of interior bits related by reflection. Pick the orientation of
each pair independently and uniformly. This includes exact palindromes
and any pattern of agreements and disagreements chosen in advance.
Each such mask has raw mass \(2^{-83048201}\), well outside the
earlier six-feature result.

Test whether the true prime fraction in **every** such class after
the common sieve is below 10,000 times the ordinary heuristic and
below 1%. First try \(D=2^{100000}\), using \(D'=2^{5292}\) for
survival. If the stronger target fails, also try \(D=2^{38000}\).
Condition first on survival at 3 and 5 and check the loss of Fourier
mass separately. A failure to cover any mask defeats the corresponding
uniform claim. Other predictors may choose orientations using
additional information.

Use the paired coefficients \(h_i=2^i+s_i2^{m-1-i}\),
\(s_i\in\{1,-1\}\). Two successive coefficients eliminate the
reflected power at cost \(\kappa_i=3\) or 5. Three successive ones
give an integral relation. Try to bound the total squared distance
of \(\alpha h_i\) from integers in each window via that relation.
For counting, flag \(\|\kappa_i2^i\alpha\|\ge 6/25\), skip the next
position after a flag and condition on seven trailing digits. Use
two disjoint subwindows of \(b+7\) relations of order one, plus
their endpoints, to control prefixes without flags, where \(D=2^b\).

Check all four neighbor-type combinations by exact arithmetic.
For reduced fractions of odd denominator at most 31 other than
1, 3 and 5, exhaust short sign patterns and verify spacing, decoding,
integrality and the squared-distance bound. For \(m=12,16,20\)
enumerate all masks and all orientations with fixed endpoints.
Compare conditional survival at 3 and 5 and Fourier inversion for
the next primes with direct counts. Require independent mathematical
review and a second check of the constants before relying on the
target result. No model fitting or reserved holdout labels.

## Result and construction

For each valid mask the prime fraction after the sieve is below
**0.355923%**. This covers any choice of the mask, including the
all-equal mask, with uniform orientations in the screened class.
The proof uses no prime-density hypothesis. The primary calculation
gives 0.375013% before the independent refinement.

Write \(m=166096404,\ N=2^m k\pm1,\ n=m/2-1=83048201\).
Fix both endpoints of \(k\) to 1. For \(1\le i\le n\) let \(s_i=1\)
for equal reflected bits and \(-1\) for different ones. The lower
bit of each pair is an independent fair coin \(u_i\). Then

\[
 k=c+\sum_{i=1}^n h_i u_i,\qquad h_i=2^i+s_i2^{m-1-i}.
\]

The constant includes both endpoints and all upper positions with
negative sign. The Fourier magnitude at \(\alpha\) is exactly
\(\prod_i|\cos(\pi h_i\alpha)|\).

## Every window has nonzero energy

Take a reduced \(\alpha=a/q\) of odd denominator \(q\le15\cdot2^b\)
other than 1, 3 or 5. Write \(r_i\) for the centered fractional part
of \(h_i\alpha\). With \(v_i=s_i s_{i+1},\ \kappa_i=4-v_i\),

\[
 w_i=2r_{i+1}-v_i r_i\equiv\kappa_i2^i\alpha\bmod1.
\]

The expression
\((2\kappa_{i+1}w_i-\kappa_i w_{i+1})/
\gcd(\kappa_i,\kappa_{i+1})\) is an integer by cancellation of the
terms in \(\alpha\). Its coefficients on consecutive \(r\)'s are

\[
 \frac{(-2\kappa_{i+1}v_i,\ 4\kappa_{i+1}+\kappa_i v_{i+1},\
 -2\kappa_i)}{\gcd(\kappa_i,\kappa_{i+1})}.
\]

Their squared norm is 17, 33 or 425. Among \(B=b+7\) consecutive
\(w\)'s, at least one of the \(B-1\) integers is nonzero.
Otherwise \(w_i/\kappa_i\) doubles exactly at each step. Its last
magnitude is at most \(1/2\), forcing the first
\(|w_i|\le5\cdot2^{-B}<1/q\). This is impossible since \(q\) is
odd and cannot divide \(\kappa_i\). By Cauchy–Schwarz each block
of \(B+1\) consecutive \(r\)'s has sum of squares at least \(1/425\).
Use windows of \(L=2(B+1)\) terms. Each has energy at least \(2/425\).
Apply \(|\cos(\pi r)|\le\exp(-\pi^2 r^2/2)\) on the centered interval.

## Counting low-energy prefixes

Process the \(L-1\) positions of \(w_i\) from the left. Flag a
distance \(\|\kappa_i2^i\alpha\|\ge a_0=6/25\) to the nearest
integer and skip the next position. Each flagged pair has energy
at least \(a_0^2/5\) by Cauchy–Schwarz. These pairs are disjoint.
For \(h\ge1\) flags we use this bound in place of the universal one.

For a window starting at \(i\), the first \(L-1+7\) bits of
\(\{2^i\alpha\}\) distinguish all fractions in the stated range by
spacing and the permutation of odd denominators. Store the seven
trailing bits, the flag positions, and the bits at flags and skipped
positions. Read backwards. At an unflagged, unskipped position with
the next seven digits known, the two potential leading bits differ
by \(1/2\) modulo one even after multiplication by odd \(\kappa_i\).
The uncertainty from the remaining tail is at most \(5/256\).
Since \(2a_0+5/256<1/2\), at most one choice is possible. There
are at most \(128\binom{L-1}h4^h\) distinct prefixes with \(h\) flags.

For \(K=\lfloor n/L\rfloor\) windows, apply Hölder over the eligible
fractions as in [the earlier proof](digit_sieve.md). The mask may
give different sign sequences in each window. The same upper bound
applies to each \(K\)-th power sum. The total raw Fourier mass is
therefore at most

\[
 128\left[\exp(-\pi^2 K/425)+
   \left(1+4\exp(-\pi^2 K a_0^2/10)\right)^{L-1}-1\right].
\]

## Small primes and normalization

All \(h_i\) are units modulo 5, since the reflected exponents
differ by an odd number. Fourier inversion even with just 14 bits
gives \(\Pr(5\mid N)\le(1+4\cos(\pi/5)^{14})/5<1/4\).
If all signs are positive then \(3\mid k\) and \(3\nmid N\).
Otherwise one negative sign gives a free bit with a unit coefficient
modulo 3, so \(\Pr(3\mid N)\le1/2\). Thus the probability
\(\eta\) of surviving both primes exceeds \(1/4\).

Let \(E_*(D)\) be the Fourier mass of \(N\) **conditioned** on
this event, summed over nonzero reduced frequencies of denominator
\(q\le D=2^b,\ (q,30)=1\). Expand the indicator of coprimality to
15 in frequencies \(j/15\). Each coefficient has magnitude at most
\(8/15\). All shifted frequencies are distinct, since a difference
of the original fractions has denominator coprime to 15. Every
shift retains the original factor \(q\ge7\) in its denominator,
and the new denominator is at most \(15D\). Multiplication by
\(2^m\) preserves the distinctions. The preceding mass bound thus
applies with a factor \((8/15)/\eta\le32/15\).

| \(b\) | Windows | Primary bound on \(E_*\) | Independent bound |
| ---: | ---: | ---: | ---: |
| 5,292 | 7,834 | \(5.599\cdot10^{-54}\) | \(2.673\cdot10^{-77}\) |
| 100,000 | 415 | 0.030691 | 0.030216 |

The [Bonferroni estimate](digit_sieve.md) now starts at 7. The
independent product for these primes is \(15/8\) times the odd
product. The actual conditional survivor fraction through \(2^{84}\)
exceeds 0.02974478 by the primary proof and 0.03131937 by the
independent calculation. In the Gram proof use squarefree
\(q\le z=2^{50000}\) coprime to 30. The radical argument gives at
least \((8/30)\log z\) for the sum of \(1/\varphi(q)\). Indeed
factoring off the 2, 3, 5 part in the full harmonic sum costs at
most \(30/8\). Dividing \(1+E_*\) by this gain and the conditional
survivor fraction gives the stated ceilings.

## Calibration and decision

Every mask has \(2^{83048201}\) inputs per sign and more than
\(2^{83048194}\) survivors, since \(0.03131937/4>1/128\).
The Riesel size argument in the previous experiment needs one
exception for \(k=2^m-1\), possible in the all-equal mask. The
only \(q\equiv\pm1\bmod 2^m\) then possibly below \(\sqrt N\)
is \(2^m-1\), which cannot divide \(k2^m-1\).

The refined cap is less than 7,903 times the ordinary 84-bit
probability scenario. Twelve tests give at most 4.272% by the
union bound. Even optimally disjoint successes need 141 full tests
for 50%, or over 10.15 T4-years at 26.11 days per complete test and
one replay. As before, setup, screening, witness search, ranking,
transfers and retries are granted free for this comparison. The
scenario of 1,539,058 independent ordinary tests receives no measured
discount. Separate hypotheses involving the orientation bits are open.

Run [python3 -B mirror.py](mirror.py) and
[python3 -B mirror_check.py](mirror_check.py). On the Apple M4 with
Python 3.14.6 and NumPy 2.5.1 the runs used 1.25 and 0.05 s wall,
1.20 and 0.03 s CPU, 29.6 and 15.9 MiB peak RSS. No GPU time.

All 210,944 short mask-frequency combinations passed, with minimum
energy 0.0541103. Independent symbolic checks covered all eight
sign triples and 256 multiplier-suffix cases, including closed
endpoints. Direct counts and the product Fourier transform agreed for
all 1,344 small mask-sign groups. The controls used 559,104 inputs,
with 851, 13,618 and 217,887 survivors through 11 at the three lengths.
