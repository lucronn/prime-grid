# Extracting the ordinary parity from an isolated square term

## Protocol · 2026-12-19

In the notation of the [scale tests](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryscale.md),
fix \(X=qE(q^{24}),\ Y=X^{24}\). Can the lower block be
eliminated exactly on applying an operator to the whole
series? Test \(H_J=X^7Y^{B(J)}\), where \(B\) spreads
the bits to even positions. For \(J\) a power of two
this leaves a single square shift on the ordinary conic.
Require \(T_7^{2J}H_J=X^7\) for all \(1\le J\le32\)
and at 64. For powers of two test the single multiplier
\(31\cdot7^{2J-1}\) too. Measure the polynomial just before
the last operator. Compare the supplied monomial recurrence
for \(T_7\) against direct coefficients on \(X^{1+6i}\)
for \(0\le i\le257\). Check \(T_{31}\) independently on
the final small powers. Verify the power and composite
multipliers on small input norms by direct coefficient
extraction, including an incorrect formula that drops
the lower prime-power dilation. Distinguish a Hecke
prime power from iterating the prime operator.

Try to reduce the dilation by replacing a repeated seven
by a small prime \(p=1\bmod24\). At \(J=1,2,4\) test
every such prime through 24,001. For each one test the
full image and the \(T_{13}\) diagnostic for membership
in the angular subspace. Compare to \(\nu_2(z)\) for
\(p=r^2+6z^2\). Check the four previous single-prime
choices \(73,97,409,1657\) through \(J=8\). A direct
failure of the desired polynomial is conclusive even
when the angular test passes.

Also allow sums of general Hecke indices \(L=1+24k\).
For \(J=1,2,4,8\), in ascending \(L\) through
\(1+96J^2\), record the first time \(X^7\) enters
the span of the images, the first single image if any,
and a witness with its number of dilations. Test that
a witness works on a longer coefficient prefix, with
and without the terms for common divisors. Compare
to the necessary \(7L\ge7+24J^2\) for even one
contribution at index seven. Reserve \(J=16\) for
testing a pattern only if the predicted replay fits a
tiny local run. Reject all exact predictions on their
first discrepancy. Fewer calls earn no speed credit
without the cost of reading the shifted square sum.

## Hypotheses fixed before extending to sixteen

The first complete scan found first span indices
\(25,49,73,265\) at \(J=1,2,4,8\). They are all at
most one step of 24 above the first possible index from
\(7L\ge7+24J^2\). Test this one-step rule at \(J=16\),
scanning as far as 2,113, with 80 extra output positions.
Also test whether every first witness uses at most \(J\)
indices. Count the image rank on this shorter prefix.
For each first span value build a dual certificate by
transposing the sampled Hecke columns and selecting
a combination with coefficient one on the target and
zero on all previous columns. Verify the dual coefficients
by applying the same Hecke formula with the two indices
interchanged. At \(J=2\) check the additional prediction
for primes \(p=1\bmod24\),
\[
 T_pX^{103}=uX^{31}+(u+v+w)X^7,
\]
with \(u,v,w\) the odd second-coordinate parities for
the forms with coefficients 24, 96 and 48 respectively.
For the finite-band comparison in the section note,
check primes between \(2^{23}\) and \(2^{23}+2^{19}\)
by segmented division. Count residues 7 and 13 and
the residue 1 subset with \(u=0,w=1\).

## Dual form of the scale problem

Take \(J=2^a,\ h=7+24J^2\), and put
\(O=X^7,\ H=H_J=X^h\). All coefficients are binary.
For any positive \(n,L\) prime to six the Hecke recurrence
at a prime, followed by multiplication at coprime indices,
gives
\[
 [q^n]T_L H=\sum_{d\mid(n,L)} [q^{Ln/d^2}]H=[q^L]T_n H.       \tag{1}
\]
In particular \(T_L\) at composite \(L\) uses every common
divisor. On the physical inputs it is just a dilation
whenever every prime factor of \(L\) is in the wheel.

For \(L=1\bmod24\) the images on the left are polynomials
in \(X\) supported in residue seven modulo 24, of degree
at most \(h\), by the [degree rule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarysection.md).
Their first \(J^2+1\) coefficients in the allowed class
determine them uniquely, by triangularity in the lowest
\(q\)-exponent. For \(n=7\bmod24\) the right-hand
polynomials have residue one and degree at most \(1+24J^2\).
Consider a binary sum
\[
                F=\sum_n c_n T_nH,\qquad
                \sum_n c_n[q^n]O=1,                          \tag{2}
\]
where \(n=7,31,\ldots,h\). It cannot vanish identically.
Indeed \(O=T_7^{2J}H\) by the [section proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarysection.md).
Commutativity and the coefficient at one give
\([q]T_7^{2J}F=1\).

The **least maximum scale** \(L_*\) in any expression
\(O=\sum_{L=1\bmod24}e_L T_L H\) is exactly the largest
first nonzero exponent among (2). For a proposed cutoff,
a separating linear functional exists precisely when the
target is outside the span. In the coefficient coordinates
that functional is the vector \(c\) in (2), and (1) says
it annihilates the available columns precisely when the
first exponent exceeds the cutoff. Thus
\[
      1+24\lceil J^2/7\rceil\le L_*\le1+24J^2.               \tag{3}
\]
The lower follows by reading the output at seven. The
upper uses the degree of \(F\). This reduces the worst
input length increase from order \(J\) bits in the two
power constructions to \(O(\log J)\) bits with more calls.
The [sharper dual construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydual.md) gives
an explicit formula without solving the linear system.

## Finite results

The [direct replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.py) checked
258 consecutive recurrence images through four extra
coefficient positions and the two final \(T_{31}\) images.
For every one of the 33 spread indices the penultimate
word was exactly \(X^{25}\). The last step gave \(X^7\).
The clean prime-power and composite formulas agreed
respectively on 26 and 24 directly extracted inputs.
Dropping the second power changed 15 responses.

In the first run the comparison truncated the reference
at one extra position for certain output residues. It
stopped at index four. The fix uses the last degree minus
the actual output residue before division by 24. In the
second run the odd-pair utility rejected the even second
coordinate required for the auxiliary primes. Replacing
that lookup by direct enumeration of even coordinates
preceded the first prime and span results.

| \(J\) | Single-prime cap | Primes | Exact ordinary | Zero | Other angular | Outside angular | First exact prime | First exact at requested angle |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 24,001 | 315 | 162 | 153 | 0 | 0 | 73 | 73 |
| 2 | 24,001 | 315 | 72 | 81 | 162 | 0 | 409 | 937 |
| 4 | 24,001 | 315 | 35 | 29 | 17 | 234 | 1,489 | 9,697 |
| 8 | 1,657 | 25 | 0 | 0 | 0 | 25 | none in range | none in range |

The four wheel choices \(73,97,409,1657\) gave respectively
the ordinary series, zero, and two nonangular images.
All 315 checks at \(J=2\) agreed with the three-form formula.
At \(J=4\) the first exact prime has \((r,z)=(25,12)\)
while the first with the prescribed angle has \((79,24)\).
The segmented auxiliary census found 4,142 primes in residue
seven, 4,135 in residue thirteen and 1,057 in residue one
with \(u=0,w=1\). These counts are actual supplies for the
finite-band proof in the section note.

| \(J\) | Scan cap | Rank at cap | Lower in (3) | First span | First single index in range | Terms in first witness | Errors omitting shared divisors |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 97 | 2 | 25 | 25 | 73 | 2 | 10 |
| 2 | 385 | 3 | 25 | 49 | 385 | 2 | 10 |
| 4 | 1,537 | 5 | 73 | 73 | 1,081 | 3 | 6 |
| 8 | 6,145 | 11 | 241 | 265 | none | 8 | 20 |
| 16 | 2,113 | 27 | 889 | 889 | none | 18 | 66 |

The first-span witnesses, in row order, are

~~~
1 25
25 49
1 49 73
1 25 97 121 145 169 241 265
1 25 49 73 97 121 145 169 193 265 313 337 433 457 505 529 697 889
~~~

Every multiplier in these five lists factors over the wheel.
Each witness passed 80 extra output positions with the full
Hecke formula. The errors in the table occur on toy inputs
outside the coprime case. Dual certificates \(n\) for
minimality of the maximum scale are respectively
\(\{7\},\{31\},\{7\},\{7,1375,1399,1471\},\{7\}\).
Each has unit pairing with \(O\) and first nonzero
coefficient exactly at the reported scale, by a separate
transposed summation. The one-step guess survived the
reserved test. The proposed bound on the size of the
computed witness failed at 16. This elimination optimizes
the maximum scale only. It does not minimize term count.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.py
~~~

On Apple M4, Python 3.14.6, the two interrupted runs and
the initial and extended complete runs used .17, .47,
.40 and .47 CPU seconds, .25, .54, .41 and .49 wall
seconds. Peak RSS 61,423,616 bytes. No large powers
of a candidate or target search. The [ordinary-address
analysis](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough.md) prices explicit expansion
even after allowing several different \(J\) together.
