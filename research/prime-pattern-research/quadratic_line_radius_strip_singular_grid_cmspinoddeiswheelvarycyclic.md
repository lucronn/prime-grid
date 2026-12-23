# Testing the cyclic trace on the actual signed search

## Protocol · 2026-12-19

Use the [Laurent coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarylaurent.md) and
the [cyclic trace](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycartier.md). At level \(N\)
sum over \(ab=N,\ 0\le r<b\), first with all labels,
then with \((a,b,r)=1\), substituting a formal primitive
\(b\)-th root of unity to power \(r\) times \(q^{a/b}\)
in place of \(q^N\). The physical \(N\) is odd and prime
to three. For integer exponents take the complete
root sum by polynomial reduction over the binary field.
Use direct enumeration of the allowable \(r\), independent
of Möbius inversion. Compare against ordinary positive
pairs, primitive positive pairs by gcd and primality by
trial division. Include examples where an ordinary mark
lies on a composite and a true odd prime power away from
the physical gap. Compare the raw single branch, the
noncyclic correction and the predicted prime bit.

Take \(N=7+24i,\ 0\le i<96\), the base powers \(7,1\)
and \(J=1,2,4\), \(h=7+24J^2,\ m=17+8J^2\).
Require all subgroup answers to give the ordinary bit and
cyclic answers to give exactly the prime-power bit. Verify
all 312 retained slot occurrences in the old miniature
signed clips by a second sum using Möbius correction.
Separately check the low supersingular coefficient.
At \(m=1,\ N=7+24i,\ i<16\), recover the full polynomial
by its negative Laurent powers, then verify positive
coefficients through exponent 95 by the direct trace.
Check the predicted residue pattern and the \(j^2\)
coefficient. Drop the nontrivial square corrections to
look for errors. For one positive \(J\) test the section
of the full trace polynomial against its entire predicted
output and a direct positive-coefficient prefix.

Use the [172-start schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
and its exact widths at wheel exponent 23. Recalculate
the conditional lower success probability with the false
prime-power debit removed if the size proof holds. Keep
the reader and sampler loss, proof-distance failure,
pair bound, actual candidate supply, proof and independent
replay costs. Check the previous 171-start comparison.
Reject any speed claim without a complete cost for the
cyclic trace on the production input.

## Results

The [exact replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycyclic.py) compared 384
cyclotomic traces, with 176 prime occurrences and four
higher-power hits at 343. The unrestricted result
differed from the cyclic one 32 times. Keeping the
canonical branch alone changed 55 answers. In the 312
miniature signed slots, 115 primes occurred. There were
33 ordinary and two cyclic false marks. The latter
are outside the size gap proved below. All 136
principal-part coefficient checks, 16 complete base
polynomials and 1,854 Laurent coefficients on eight
section polynomials agreed. A fixed negative-power
term in the recovered polynomial has an infinite
positive series expansion. The positive test here
uses the prescribed finite prefix.

The [trace proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycartier.md) gives
\(\sum_{e^2\mid N}\mu(e)\tau(N/e^2)/2
 =2^{\omega(N)-1}\) before reduction. On the actual
congruence an odd prime power must have odd exponent
and \(2^d\mid p+1\). Then \(p\ge2^d-1\) and
\(3(d-1)>2K\) exclude exponents above one. Thus the
cyclic bit is exact there. Its value is also the
second Hasse coefficient of the base modular trace.
The [local replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarykernel.md) tests that
version by another method.

Removing the ordinary false debit adds
.00006955594531607392 to the directed price on
the original schedule, giving **.5002249944403191**.
The preceding 171-start bound is .4997211761560153.
An independent 65-digit decimal parity convolution
agreed to within \(10^{-22}\) rounding loss with
the revised schedule. These are lower bounds *if*
the required answer and proof paths meet the cost
and risk assumptions. The cyclic trace is still
unpriced. No credit applies to the ordinary reader.

Run the linked program with \(\texttt{python3 -B}\),
low priority and numerical thread counts one.
Apple M4, Python 3.14.6, .43 CPU and .48 wall seconds,
peak 58,130,432 bytes. No search-size coefficients.
