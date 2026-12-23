# Finding a Proth multiplier from one weighted sum

The [27-comparison search](proth_cm58wraplogtrace.md) has a
one-measurement variant. If the first prime in the progression
is sufficiently isolated, an inverse power of the total weight
determines its multiplier. The [replay](proth_cm58wraplogroot.py)
tests the calculation by two independent formulas. A second
correction removes most levels of the product calculation. The
initial table still has \(2^{332192807}\) entries, far beyond
the available budget.

## Which numbers were actually checked?

Put \(M=332192807,\ Q=2^M,\ Z=2^{28},\ k_i=2+3i\) and
\(n_i=1+k_iQ\) for \(0\le i<Z\). The [native sieve](proth_eta.cpp)
now accepts the additional option `--wide`. It checked the root
modulo every prime from 5 through Z using two different powering
methods, then marked every corresponding index. It found
642,595,450 factor incidences.

| Indices | Survived trial division | Excluded by trial division |
|---|---:|---:|
| First \(2^{26}\) | 5,827,164 | 61,281,700 |
| Additional \(3\cdot2^{26}\) | 17,473,554 | 183,853,038 |
| Total | 23,300,718 | 245,134,738 |

The first quarter matched the [archived mask](proth_eta.bits)
byte for byte. Append the [new three quarters](proth_cm58wraplogroot.bits)
in that order. One means unresolved, low bit first. The combined
SHA-256 is
`35ee23aeb3d5382301a2ed97fd0a155a34e5ef2535c737a5ab0df3a2953537cd`.
An independent recount matched all four quarters. These totals
refer to the contiguous family at the stated cutoff. Deeper
checks of the [old prefix](proth_eta_band34.md) and the
[quadratic search](proth_cm58wrapkernel.md) have their own counts.

Of the survivors, 1,057 have \(n_i-1\) a proper power. The
probability calculation calls the others clean. To find these
exceptions, write \(k_i=2^a v^d\) for v odd and a prime d
dividing \(M+a\). For \(d>29\) necessarily \(v=1\), in which
case \(k_i=2\bmod3\) forces a odd and the square case covers it.

## One measurement

Use the root value of the earlier character calculation, for
one choice of s. Here p denotes a prime and e a positive integer.
\[
 X_s=\sum_{p^e=1+kQ,\ k=2\bmod 3,\ k>0}
            (k+1/Q)^{-s}/e,\qquad x=\widehat X_s^{-1/s}.
\]
Require relative error at most \(2^{-30}\) on the positive sum.
In the finite list every prime power is a prime. The candidates
are 2 modulo 3, and an odd proper power would have base 1 modulo
Q and exceed the list. The first two multipliers 2 and 5 already
have factors 97 and 7. For \(k\ge8\) each number has over
100 million digits. The odd part of k is less than Q and
\(1+kQ=17\bmod24\), so a base-three Proth test suffices for
certification.

Suppose the first prime has multiplier \(k<K\). Require every
other prime in the list to have multiplier at least \(gk\).
For s equal to 28 or 36 additionally require at most 12 primes
in the entire list. Then the following bounds hold.

| s | K | g | Max \(k-x\) | Max \(x-k\) | Full tests before independent repeat | Modeled lower estimate |
|---:|---:|---:|---:|---:|---:|---:|
| 28 | \(3\cdot45\cdot2^{21}\) | 1.68 | 74.167 | 0.0095 | 12 | 51.15% |
| 36 | \(3\cdot25\cdot2^{22}\) | 1.67 | 1.066 | 0.0082 | 1 | 52.90% |
| 56 | \(3\cdot2^{27}\) | 1.75 | 0.761 | 0.0067 | 1 | 53.74% |

For the last two cases round to the nearest integer 2 modulo
3. In the first case use the surviving multipliers in
\((x-0.01,x+75)\) below K. The interval covers at most 26
slots. An exhaustive check of the first 8,192,918 surviving
endpoints found at most twelve survivors in any such window.
One window attained twelve. An independent implementation found
the same maximum.

To see the errors, write the sum as \((k+1/Q)^{-s}(1+R)\).
For the first two cases,
\[
 0\le R\le (1+2^{-160})^s
 \left(11g^{-s}+(K/(3Z))^s(1+Z/(s-1))\right).
\]
The bound uses every integer in the progression past the
sieve horizon, including powers. For the last case take all
future positions starting at \(gk\). The corresponding bound is
\((1+2^{-160})^s g^{-s}(1+gK/(3(s-1)))\). Both follow from the
first term plus the integral of a decreasing function at step
three. Substitute these bounds and the two extreme measurement
errors into x. The replay evaluates the endpoints with ball
arithmetic.

### Assumptions behind the percentages

Extend the [prior density and dependence model](proth_eta.md)
to the full interval of indices below Z. Use marginal probability
at least \(l=149\cdot10^{-9}\) for clean positions and at most
\(h=151\cdot10^{-9}\) for any survivor. For m distinct positions
through order 13 use joint bounds between
\(1-\binom m2/(Z-m-1)\) times the product of marginals and the
product itself. For primes above Z two different positions still
give different multipliers modulo the prime, since 3 is invertible
and the index difference is below Z. A multiplier divisible
by that prime drops out of its local restrictions. All density
extrapolations to these fixed inputs remain heuristic.

For each eligible clean first position i, exclude other primes
at all multipliers below \(gk_i\). The resulting first-position
events are disjoint. With u other surviving positions to exclude,
Bonferroni through eleven exclusions gives a lower bound of
\[
 l\left[(1-h)^u-\frac{(uh)^{12}}{12!}
       -\sum_{j=2,4,\dots,10}
          \frac{(uh)^j\binom{j+1}{2}}{j!(Z-j-2)}\right].
\]
The last sum charges joint losses on positive terms. Round u
upward by taking the last position in each block of 32,768
and rounding its exclusion range to whole blocks. Sum over
clean first positions. Where needed subtract
\((23300718h)^{13}/13!<0.002034\) for overflow. A separate
calculation using finer survivor ranks gave floors 51.1814%,
52.9313% and 53.7707%. These probabilities require an accurate
measurement. They give no timing guarantee.

## Computing the sum while keeping the two residue classes separate

Use the products of the odd integers prime to 3, retaining
both the residue modulo Q and a tag for the residue modulo 3.
Represent the tags 1 and 2 by \(1,z\) with \(z^2=1\). The
starting weight at each combined residue a is
\((3Q)^{-s}\zeta(s,a/(3Q))\) using the positive representative.
Write \([*]\) for selecting residue 1 modulo Q and tag z.

For \(1\le t\le M\) let \(F_t\) be the product, over all
characters modulo \(2^t\), of the starting series twisted by that
character. Keep the integer product n as a formal Dirichlet
series index for the proof. With \(h_t=2^{t-1}\),
\[
 \log F_t =
 h_t\sum_{\substack{p^e=1\bmod 2^t\\p>3}}
                   [p^e](p^e)^{-s}/e .
\]
Here \([n]\) is the formal basis element with its two residues.
Thus \(Q^s[*]\log F_t/h_t=X_s\) at **every** level. The
coefficients of both \(F_t\) and its log are nonnegative.

The products update exactly. Split \(F_t=E+O\) according as
the product n is 1 or \(1+2^t\) modulo \(2^{t+1}\). The new
characters are the old ones multiplied by a character negative
on \(1+2^t\). Thus \(F_{t+1}=E^2-O^2\). First remove the
dyadic sign. In the remaining cyclic group generated by 5,
pair even and odd exponents and square each half with one
cyclic shift for the odd square. Each tag product uses
\((a+bz)^2=(a^2+b^2)+2abz\).

Independently let \(D_+,D_-\) be the determinants of the starting
convolution matrices on the odd residues modulo Q, with z
specialized to \(+1,-1\). Matrix entry \((a,b)\) uses the
weight at \(b/a\bmod Q\). Character diagonalization gives
\[
 X_s=Q^{s-1}\log(D_+/D_-), \qquad
 Q^s[*]F_M/h_M=Q^{s-1}(D_+-D_-).
\]
The two determinants are within \(O(Q^{1-s})\) of one. Direct
subtraction has about \((s-1)M\) leading cancellation bits.
The separate tags compute the tiny coefficient directly.

## Stopping the product early

Put \(r=1+1/512\), and use the absolute Dirichlet norm at r,
the sum of absolute coefficient weights with denominator \(n^r\).
Since the log at level t is supported on \(1+j2^t\),
\[
 \|F_t\|_r\le \exp(L_t),\qquad
 L_t=(513/2)\,2^{-t/512}.
\]
This follows from \(\zeta(r)\le513\). For t large enough here
\(\|F_t-1\|_r<1/2\).

Write \(V=2^t\) with \(2t\le M\). Any product
\((1+AV)(1+BV)=1\bmod Q\), with A,B positive, requires
\(A+B\ge V\) and \(AB\ge V-1\). Hence the product exceeds
\(V^3\). All contributions beyond the linear term of
\(F_t=\exp(\log F_t)\) at the selected coordinate have this
property, by grouping the factors in two. The error in using
\(Q^s[*]F_t/h_t\) is at most
\(2^{sM+372-t-3t(s-r)}\) by the norm bound.

A further correction takes a single dot product against
inverse residues. Put \(G=F_t-1\) and use
\(Q^s[*](G-G^2/2)/h_t\). Now only products of at least three
nonconstant terms remain in the log error. Their total absolute
norm is at most \(\sum_{j\ge3}\|G\|_r^j/j<1\).

For \(4t\le M\) any such contributing product exceeds
\(T=2^{4t+\lfloor t/2\rfloor-4}\). To prove it, group into
three factors \(1+AV,1+BV,1+CV\) with \(1\le A\le B\le C\).
If their product is at most T, then
\(A+B+C=DV,\ C\ge V/3,\ AB,D\le3T/V^4\le3\sqrt V/16\).
Reducing the product modulo \(V^3\) gives
\(D=A^2+AB+B^2\bmod V\). Both sides are below V, so equality
holds. Substituting \(C=DV-A-B\) and reducing modulo \(V^4\)
now forces \(V\mid(A+B)(A^2+B^2)\). But its largest power-of-two
divisor is at most \(4A^2B\le4(AB)^{3/2}<V\). For the sum of
squares use the smaller 2-adic valuation of A,B and at most one
extra factor of two. This proves the claim.

| Power s | Sufficient t with linear term | Sufficient t with one correction |
|---:|---:|---:|
| 28 | 113,439,826 | 75,935,256 |
| 36 | 112,826,458 | 75,454,934 |
| 56 | 112,069,014 | 74,863,010 |

The corrected absolute error is at most
\(Q^s T^{r-s}/h_t < 2^{-2000}\). At the stopping depths the
underlying arrays are still exponential. Removing later steps
saves little in a dense implementation where early levels
dominate.

## Precision for direct balanced convolution

Assume unbounded exponent range, correctly rounded initial
positive weights and relative error at most \(u=2^{-p}\) per
arithmetic operation. For this analysis, distribute each
rounding perturbation over the formal terms of its operands
in proportion to their contributions. A rounded sum multiplies
all contributing terms by the same \(1+\delta\), including
when some have opposite signs. All products and errors in a
given coefficient retain the correct residues.

Let \(\epsilon_t\) be the norm of the error at r divided by
\(h_t\). A direct convolution with balanced summation has
at most \(M+4<2^{29}\) rounding operations on any contribution
path in one level, so the relative error on an individual path
is bounded by \(2^{30}u\). For \(\epsilon_t\le2^{-M-60}\)
the existing error propagates through the square difference
with normalized bound
\((\exp L_t+2^{-60})\epsilon_t\). This follows by expanding
the two squares and using the triangle inequality on their
disjoint input halves. The new normalized rounding error is
at most \(2^{30}u(\exp L_t+2^{-60})^2/(2h_t)<2^{774}u\).

The log-base-two amplification through all the levels is bounded
by \(\sum_t (L_t+2^{-60})/\log2<274000\), using
\(\sum_t L_t\le (513/2)512/\log 2\). Thus
\(\epsilon_t<2^{275000}u\), which closes the induction at
**333,118,622 working bits**. Every term in the final selected
coordinate has \(n>Q\). Scaling to \(Q^s\) therefore costs at
most \(Q^r\) in this norm, leaving absolute error under
\(2^{-2000}\) before the last correction. The correction has
one more balanced product with \(\|G\|_r<1/2\). The same
estimates with a factor of eight cover subtraction, the dot
product and final addition. These errors and the truncation
error are below \(2^{-30}X_s\) on the recovery events because
the prime contributes at least \(2^{-56\cdot29}\). The bound
concerns working precision, with no claim that this many bits
are necessary. It assumes the initial special functions can be
evaluated accurately.

## Controls and cost

The tagged products and independent ball-matrix determinants
agreed on all nine combinations of reduced exponents 3, 5, 7 and
powers 28, 36, 56. They gave the correct first multipliers
2, 8, 2 at the three exponents. The recorded run used 98.869 ms
for the tagged calculations, 241.273 ms for direct determinants
and 0.184 ms for the Proth searches. The first tested precision
giving 31 relative bits was 64–160 working bits for separate
tags versus 160–640 for direct subtraction, lower in all six
comparisons at powers 28 and 56.

At reduced exponent 5, stopping at level 2 retained a composite
contribution from \(65=5\cdot13\). The correction brought the
relative error from \(1.04\cdot10^{17}\) to
\(6.03\cdot10^{-17}\). At exponent 7 and level 3 it brought
\(3.02\cdot10^{-17}\) down to \(2.21\cdot10^{-45}\).
Direct modular inversion checked 6,880 three-factor bounds at
depths 6 through 24, including 662 admissible lower congruences.

For the single-candidate cases, the earlier T4 model allows
26,935,000 seconds for this measurement after setup and two
full tests. Nothing in this calculation puts the dense initial
stage within that budget. Related tests limit [sampling after
small-factor subtraction](proth_cm58wraplogstrata.md) and
[linear compression of the full transform](proth_cm58wraplogdigit.md).
The [finite 2-adic calculation](proth_cm58wraplogadic.md)
has a different obstruction at the product cutoff.

The expanded sieve took 13.41 seconds elapsed including compilation.
A replay from the masks took 1.587 internal CPU seconds, 2.33 seconds
elapsed and 163,479,552 peak resident bytes. The independent checks
were additional. Add `--rebuild` to verify the saved sieve extension.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogroot.py
~~~
