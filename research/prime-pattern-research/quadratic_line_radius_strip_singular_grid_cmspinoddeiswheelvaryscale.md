# Can rescaling a norm make a changing slope mask cheaper?

## Protocol · 2026-12-19

Try the [moment repair](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md)
for the [variable-period masks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment.md).
Given a binary mask whose last nonzero binomial coefficient
has index \(J\), sample the masked ordinary conic at \(LN\)
instead of \(N\). For every set bit \(b\) of \(J\), seek a
distinct prime \(p_b=a^2+6\cdot 2^{2b+2}\), with \(a>0\)
odd and prime to three. Use their product for \(L\). Search
the split wheel through \(2^{23}\) at \(0\le b\le9\).
Independently check the predicted leading moment using
oriented positive pairs. Include examples sharing a prime
with the multiplier. Check the two-call square-power
alternative at small orders and one composite multiplier.
Do not classify unresolved candidates by a failed heuristic.

Check all masks through period 32 on small positive
\(N=7\bmod24\) where their scaled inputs fit a direct check,
the one-child selections on the signed clip and multiple
set bits at once. Measure true pair counts, including zero
answers, and how many distinct **original** solutions remain
after pulling weights through the scaling. Reject a proposed
exact identity on any erroneous bit, and reject an enumeration
shortcut if all original solutions have to be recovered.
For \(J\) a power of two also test whether the leading
monomial \(Y^{J^2}\) alone repairs the bit at \(p_bN\).
Compute its coefficient by the shifted ordinary conic
without using the slope polynomials. Compare on the
prescribed dyadic low class as well as all small inputs.
Any claimed improvement requires a bound for evaluating
the full requested coefficient, including the lower block,
decoding and subsequent verification.

### Finite ranges before the scale run

Use \(N=7+24j,\ 0\le j<64\) for each single bit
\(b=0,1,2,3\). For all 255 nonzero masks at period 32,
use \(j<8\) at the same step, grouping equal multipliers
before reading any pair. The maximum scale at \(J=7\) is
the product \(73\cdot97\cdot409\). Reuse the 312 clipped
slots from the [row test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment.md) at the first
two single bits for a same-address comparison and restrict
to the stated clean case where required. Check the two-term
Hecke correction at \(73^2\) divisibility by including
\(73\cdot7,73^2\cdot7,97\cdot7\). For the fixed-base
alternative compare \(7^{2J}\) and \(7^{2J-2}\) at
\(J=1,2\) and \(j<8,\ 7\nmid N\).
For one-call repair with congruences use
\(1+c2^{b+1}\sqrt{-6}\) at every selected bit with
\(c=\prod_{k\in\mathcal D}(4^k-1)\), where
\(\mathcal D\) is the set of positive gaps between bits.
Check \(J=1,2,3,4,\ j<12\), including factors in common
with \(N\). Compare the direct and gated coefficients.
Find the first error for the ungated version if any.
No factorization of the original input enters a repair.

## Exact transport and what it costs

Write \(C=x+x^{-1}\) in the binary cyclic group ring of
the [angular calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md).
For a peak index \(J\) the functional looks through degree
\(2J+1\) in \(C\) and uses that last coefficient. On one
original positive pair, conjugation gives \(x^i+x^{-i}\)
of leading degree one since \(i\) is odd. For each set bit
\(b\), the two conjugate choices above \(p_b\) multiply
this word by a factor of leading degree \(2^{b+1}\). The
result starts at \(C^{2J+1}\) with coefficient one. Its
degree is below \(P/2\) at that leading term, so truncation
preserves it.

For \((L,N)=1\), unique ideal decomposition gives disjoint
sets of lifts for different original pairs. Thus **each**
original pair has an odd number of selected lifts. For
\(J=2^a\) the two lifts are siblings and exactly one is
selected. Enumerating just the selected pairs can never
reduce their number below the original count. At a shared
factor the extra term in (6) of the angular calculation
is needed. This argument concerns enumerating solutions.
It allows an implicit sum that never produces the list.

### The common square contribution survives pooling

For \(J=2^a\) and period \(8J\), choose one child at each
parent, possibly differently at each distinct input. The
[degree theorem](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydegree.md)
gives \(R_f(Y)=Y^{J^2}+L_f(Y)\) with \(\deg L_f<J^2\).
Put \(t=q^{24}\). In this variable \(Y=\sum_{s>0\ {\rm odd}}t^{s^2}\).
For \(e>0\) factor out its dyadic part by Frobenius.
The remaining odd power is supported at odd exponents,
so every exponent in \(Y^e\) has valuation exactly
\(\nu_2(e)\). In particular the high monomial is supported
on exactly \(J^2s^2\) for positive odd \(s\), with valuation
\(2a\). No smaller positive power has that valuation.

Take a common odd scale \(L\ge24J^2\) and combine distinct
retained norms at a common reference \(N_*=\max N\).
If there are duplicates, first XOR masks for identical
norms and restrict the assertion to odd surviving copies.
Even copies give only a lower block. All delays
\(L(N_*-N)/24\) are multiples of \(D/4\) by the common
classes modulo \(2D\) and three. When \(J^2<D/4\), adding
these delays preserves the valuation \(2a\) and separates
it from the shifted constants as well. This proves exact
isolation of the high square part of the **intermediate**
weighted series before multiplication by \(X^7\).

For the ten single-bit wheel scales below, take every odd
\(0<s<2^{K-70}\), \(K=166490646\). Each residual index
\(LN-24J^2s^2\) exceeds \(L(1-2^{-7})N\) since
\(N>2^{2K-133}\). It is positive and at least as large as a
qualifying input. A coincident high term from \(N'\ne N\)
would give
\[
             24J^2(s^2-u^2)=L(N-N').
\]
The absolute difference of squares, if integral, is below
\(2^{2K+23}\). The two positive factors \(|s-u|,s+u\)
give at most one such pair for each first divisor. The
[divisor estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalunit.md)
still gives fewer than \(2^{23000000}\) choices, since
\(29\cdot65536+(2K+23)/16<23000000\).
Even after charging \(2^{24}\) other inputs, more than
\(2^{K-72}\) of the original \(2^{K-71}\) addresses per
surviving norm are private. Explicit support generation
is therefore infeasible. The final dot product can cancel
these terms. No lower bound on its implicit evaluation,
or on a version with the separate linear selectors in (7),
follows.

## Finite replay

The [direct program](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryscale.py)
found the following triples \((p_b,r_b,z_b)\) in increasing
bit order by trial division.

~~~
(73,7,2)          (97,1,4)          (409,5,8)
(1657,11,16)      (6673,23,32)      (24697,11,64)
(98473,13,128)    (393241,5,256)    (1573153,17,512)
(6292081,25,1024)
~~~

* All 256 single-bit answers agreed, including two overlaps.
  There were 328 pairs of sibling lifts. Of the three
  dedicated overlap checks one failed without the correction.
  At \(J=1,2,4,8\) the high monomial alone disagreed on
  0 of 63, 37 of 63, 34 of 64 and 36 of 64 clean cases.
  The first failure was \(N=7\) at each of the last three.
* All 2,040 mask answers agreed. At 64 distinct scale and
  input combinations 88 original pairs became 297 scaled
  pairs. Counting visits across all masks, every one of
  2,805 original pair visits had odd selected multiplicity,
  with 8,173 selected lifts before summing modulo two.
* The 48 congruence tests included nine shared-factor inputs.
  Gating took 339 pairs to 138 and gave all the correct bits.
  Omitting it changed 17, first at \(J=1,N=31,L=25\).
  The repeated-seven formula passed 12 checks, eight of
  which needed its second term. The ten clean composite
  multiplier checks agreed.
* On the signed clip 309 clean positions at \(J=1\) took
  364 pairs to 728. At \(J=2\) the 306 clean positions
  took 350 to 700. Exactly one lift per original pair
  passed the slot-dependent mask. Each run had 88 empty
  conics and 148 odd ones. The other three and six slots
  respectively were outside the coprime test.

The [second replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycheck.py)
built the ideal products from trial division for
\(N=7\bmod24,\ 7\le N<8192\), at periods 8 through 64.
All 1,368 rows agreed with direct pairs and the translated
binomial weights. This includes 403 zero words, 732
nonprincipal-factor visits, 104 repeated split factors
and 20 inert squares. All 340 child differences agreed,
with 80 errors on omitting the translation. All 126
residual degrees through period 256 and all 65,808 nonzero
masks through period 64 starting at eight gave the predicted
lower degrees, including exactly four nonzero kernel masks.
For 12 pools with three translates through degree 4,095
the isolated part had 532 high terms before parity and
484 after, with 5,299 ones outside that part. These checks
share the earlier positive-pair and polynomial utilities.
The cyclic ideal products and valuation checks use their
own implementations.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryscale.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycheck.py
~~~

On Apple M4 with Python 3.14.6 the first program took .17 CPU
seconds and .21 wall seconds. The ideal and residual replay,
then the extended replay with the support check, took .19
and .48 CPU seconds, .21 and .55 wall seconds, with peak
RSS 37,388,288 bytes across these three runs. No change in
the modeled search or verification price follows.
