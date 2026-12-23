# Changing the polynomial after a common prime screen

## Scope and planned checks · December 21, 2026

The [general polynomial estimate](polynomial_panel.md#general-univariate-polynomials)
charges the full degree for each exceptional prime. Test whether
a collision-by-collision count and control of the field discriminant
can reject even a 1% gain from changing a generating polynomial.
For an irreducible primitive integral polynomial f of degree d
with d+1 distinct integer arguments giving absolute values at most
\(2^{340000000}\), compare the surviving fractions over complete
periods of primes above the actual half-window cutoff
\(B=117429180625\cdot2^{44}\). Use the generalized Fermat
control \(X^{2^{21}}+1\). Scaling X by a power of two gives
the same odd local factors.

* Bound the absolute difference between affine roots and
  degree-one primes locally, allowing both a leading coefficient
  vanishing modulo p and repeated reductions. Check ramified and
  unramified variants. First compare polynomials generating the
  same field unconditionally. Then assume Dedekind GRH for the
  two fields and test the 1% upper threshold for all fields
  of root discriminant at most \(2^{1536}\). Include an explicit
  tighter test for every subfield of a power-of-two cyclotomic
  field. Apply the [translated height bound](polynomial_panel.md#small-values-bound-the-height-after-translation)
  and charge all coefficients including the leading one.
* Compare the three dyadic field generators by direct enumeration
  on primes through 257 and degrees 2, 4, 8, 16. Test nonlinear
  changes of generator, projective changes sending roots to infinity
  and intentional collapses modulo odd primes. Include totally
  ramified odd-prime examples. Require explicit failures of controls
  omitting the infinity charge and ignoring collisions. Cross-check
  the analytic bound with rational arithmetic and real balls.
* The standard and two trace recurrences with degrees at least
  \(2^{24}\) may have too few inputs for the job quota. Independently
  computed endpoints suggest 521,289 distinct odd values for
  all three combined. Verify this with outward logarithmic
  bounds and exact order relations. Check the 50% threshold
  under independent equal labels. A gain through sparse finite
  sampling, changes in arithmetic rates or raw screen costs lies
  outside the complete-period criterion.

The analysis uses no labels or holdout data. A surviving value
has unknown primality.

### Extension after confirming the three endpoints

At higher degrees the native generators have exactly the
prescribed splitting behaviour at every odd prime. Use zero
exceptional charge in this case and test the same 1% threshold
through degree \(2^{28}\). At the next degree even the smallest
growing negative-trace input \(x=1\) exceeds the height limit.
Also check how far a 1% cutoff can be moved down for an arbitrary
change of generator within one field using only the unconditional
discriminant comparison. Use the largest general degree bound
and the smaller dyadic degree bound. Report the first passing
integer bit for each of the two sufficient tests.

## The local defect for any primitive polynomial

Let a be the leading coefficient, \(\Delta\) the polynomial
discriminant and K the field of a root. Write \(r_p\) for the
number of affine roots in \(\mathbb F_p\) and \(m_p\) for
the number of degree-one primes of K above p. Then

\[
 |r_p-m_p|\ \le\ {\bf1}_{p\mid a}+
 \begin{cases}
 v_p(\Delta)/2 &\text{if p is unramified in K},\\
 v_p(\Delta) &\text{in general}.
 \end{cases}
\]

To prove it, homogenize f and split it over a finite Galois
extension of \(\mathbb Q_p\). Normalize each linear factor
so the larger p-adic absolute value of its two coefficients
is one. The remaining scalar is a unit by primitivity and
multiplicativity of the Gauss norm. The discriminant valuation
is twice the sum of the valuations of all pairwise determinants
of the factors. Use the valuation normalized by \(v_p(p)=1\).

Group the factors by their reduced projective root. Each
\(\mathbb Q_p\)-orbit corresponds to one prime above p,
with orbit size its ramification index times its residue
degree. A degree-one prime contributes to a rational residue
cluster, since the reduced projective coordinate belongs
to that residue field. A finite rational cluster of size s
gives one affine root, and between zero and s degree-one
primes. A singleton gives exactly one, being fixed by the
whole local Galois group.

Translate a rational finite cluster by an integer making its
residue zero. The product of the monic factors in this cluster
lies in \(\mathbb Z_p[X]\) by Galois stability and reduces
to \(X^s\). Each root has valuation at least \(1/s\), since
otherwise its leading power would have strictly smallest
valuation. Every pair in the cluster therefore contributes
at least \(2/s\) to the discriminant valuation. This pays
for the full possible discrepancy \(s-1\). In the unramified
case valuations are integral in the compositum of the local
fields, so each pair contributes at least two. A cluster at
infinity is treated by interchanging coordinates. It has no
affine root, costing up to one extra, and occurs precisely
when \(p\mid a\). This proves the claim including primes
dividing the index of a chosen generator.

For any interval of primes above \(B>d\), replacing the actual
root counts by the field counts changes the log survival
product by at most

\[
 E_f=\frac{\log|a|+\eta\log|\Delta|}{(B-d)\log B}.
\]

Here \(\eta=1/2\) if every prime in the interval is unramified
and 1 always works. This follows from the derivative bound
\(1/(p-d)\) for \(\log(1-u/p)\), \(0\le u\le d\), and
summing valuation charges. For two generators of the same
field their log survival ratio costs at most \(E_f+E_g\)
**unconditionally**, including over a finite band.

### Size of the unconditional effect

Using the [integer interpolation argument](polynomial_panel.md#small-values-bound-the-height-after-translation),
one integer translation makes the coefficient height at
most \(H=2^{340000000}(d+1)^3\). The leading coefficient
bound forces \(d!\le 2^{340000000+d}\). At \(d=2^{24}\),
\(d!/2^d\ge(d/(2e))^d>2^{21d}>2^{340000000}\), and
the left side increases thereafter. Thus \(d<2^{24}\).
The Sylvester determinant for f and its derivative has
\(2d-1\) rows of norm at most \(d(d+1)H\). Its absolute
value is \(|a\Delta|\), bounding the discriminant as well.

Two generators satisfying the height hypothesis in any
one field have survival ratio below **1.000000000139**
above the stated cutoff. The sufficient estimate first
falls below 1.01 at 56 bits for the general degree cap,
or 54 bits for the dyadic cap \(2^{23}\) with all odd primes
unramified. These are thresholds for the upper bounds.
No calibration of actual prime labels enters them.

## Changing fields

Let K have degree at most d and root discriminant at most
\(2^h\). For the control field \(K_0=\mathbb Q(\zeta_{2^{22}})\)
put \(n=2^{21}\). Use \(d\ge n\) in the bounds. Under GRH
for the two Dedekind zeta functions, apply
[Grenié and Molteni, Corollary 1.2](https://arxiv.org/pdf/1312.4463#page=3)
to each prime ideal sum. The two main terms cancel. At
\(p^j\) with \(j\ge2\), the absolute difference of the two
coefficients of \(\log p\) is at most d. All such powers
through x together cost at most \(d\sqrt x\log x\).
Writing \(L=\log B\), put

\[
 c=(1/(2\pi)+2/L)(dh+21n)\log2+d,\qquad
 e=(d+n)(1/(8\pi)+2/L^2).
\]

The absolute prime-only sum weighted by \(\log p\) is at
most \(\sqrt x\log x(c+e\log x)\) for \(x\ge B\). The
[partial summation formula](polynomial.md#conditional-bound)
gives the following bound for the absolute log ratio of
residual local factors, using exact field counts first.

\[
 E_f + \frac{c+eL+2(1+1/L)(c+e(L+2))}{\sqrt B}
          +\frac{d^2}{2(B-d)}.
\]

The last term bounds the larger of the two nonnegative
logarithm remainders. There is no control exception above
two. The same bound holds over finite bands, as the increasing
prime-sum envelope at the right endpoint is paid for by
the omitted integral beyond that endpoint.

| Maximum degree d | Maximum h | Upper ratio to the control |
| ---: | ---: | ---: |
| \(2^{24}-1\) | 1,536 | 1.007576241425 |
| \(2^{23}\), dyadic subfields | 24 | 1.000139571103 |
| \(2^{21}\), dyadic subfields | 22 | 1.000050883561 |
| \(2^{28}\), native dyadic generators only | 29 | 1.004156479552 |

The final row uses exact local splitting, hence \(E_f=0\)
even without the interpolation hypothesis. Rational upper
rounding and \(\exp(x)\le1/(1-x)\) give the displayed ceilings.
Real-ball evaluations at the full precision of B gave the
smaller bounds 1.007520633, 1.000139059, 1.000050690 and
1.004133277. An independent calculation reproduced the first
three rational ceilings.

## Three dyadic fields and the high-degree supply

Suppose a degree \(D\ge2\) field is a subfield of a
power-of-two cyclotomic field. Its degree is a power of
two. The ambient unit group at conductor \(2^m\), \(m\ge3\),
is generated by −1 and 5 with orders 2 and \(2^{m-2}\).
The quotient of order D kills the D-th power of 5, which
generates the subgroup trivial modulo \(4D\) when \(2^m\ge4D\).
One can always enlarge m. Thus the field lies in
\(\mathbb Q(\zeta_{4D})\). Discriminant transitivity bounds
its root discriminant by \(2D\), and only two ramifies.

In the group at modulus \(4D\) the fixing subgroup has order
two. Its nonidentity element is \(2D+1,-1\) or \(2D-1\).
Take \(\zeta\) of order \(4D\). The respective generators
are \(\zeta^2,\zeta+\zeta^{-1},\zeta-\zeta^{-1}\), with
minimal polynomials

\[
 G_D(x)=x^D+1,\qquad
 P_2(x)=x^2-2,\qquad M_2(x)=x^2+2,\qquad
 P_{2D}=P_D^2-2,\quad M_{2D}=M_D^2-2.
\]

For each trace, the two lifts of its value are the original
root and its image under the corresponding involution. This
also holds in every odd characteristic because primitive
\(4D\)-th roots remain distinct there. Each polynomial has D
distinct roots modulo an odd prime p exactly when p is 1 or
the corresponding nonidentity element modulo \(4D\), and
zero otherwise. Thus different progressions trade off against
the number of roots per prime.

For \(D_0=2^{24}\), use even \(x\ge2\) for G, odd \(x\ge3\)
for P and odd \(x\ge1\) for M. Symmetry and the small constant
or periodic inputs account for the omitted integers. Larger
degrees give subsets because \(G_{2D}(x)=G_D(x^2)\),
\(P_{2D}(x)=P_D(x^2-2)\), \(M_{2D}(x)=P_D(x^2+2)\).
At \(2^{29}\) even the smallest growing base, the golden
ratio for M at one, exceeds the bit ceiling after powering.

For P and M set \(y=(x+\sqrt{x^2\mp4})/2\) respectively.
The values equal \(y^D+y^{-D}\), increasing on the indicated
domains. For odd x in the target input range,
\(G_D(x-1)<P_D(x)<M_D(x)<G_D(x+1)\), by comparing the
first squares and then iterating the increasing maps.
The gaps exceed one before the final addition to G.
This proves disjointness. Checking both neighbors at each
endpoint gives the exact union in the interval
\([10^{99999999},2^{340000000}]\).

| Family | First x | Last x | Step | Count |
| --- | ---: | ---: | ---: | ---: |
| G | 912,988 | 1,260,512 | 2 | 173,763 |
| P | 912,987 | 1,260,511 | 2 | 173,763 |
| M | 912,987 | 1,260,511 | 2 | 173,763 |

An independent check used 160-bit outward-rounded integer
mantissas and iterated the recurrences directly. The union
has **521,289 values before screening**. Granting every raw
value the nominal deep-screened odds and independence gives
20.154513% gross success. Increasing those odds by 1% gives
20.334024%. Reaching half would require probability at least
\(1-2^{-1/521289}\), about 3.079601 times the nominal rate.
This arithmetic illustrates the supply hurdle. The Euler
factor bounds describe complete residue periods. Genuine
finite-window prime fractions, actual screening yield and
the price of arithmetic in a new family require separate
evidence.

## Checks and decision

The [replay](gfn_discovery_trace_density.py) used 24,640
local comparisons on the three dyadic generators and
\(X^D-3\), including 560 ramified cases. The extra polynomial
is Eisenstein at 3, and its translate by one is Eisenstein
at 2. The multiplication matrix gives a second generator
\(\alpha^2+3\alpha+1\), verified by substitution and distinct
characteristic roots. Affine and reciprocal changes included
residue collisions and roots sent to infinity. Root counts
changed in 965 comparisons, with 687 losses and 278 gains.
Omitting the infinity or collision terms broke 222 or 545
unramified checks respectively.

Run the script with assertions enabled in the same
[single-threaded environment](gfn_discovery_survival.md#reproduction-and-resources).
The first run used 1.07 CPU seconds and 46,612,480 bytes peak
RSS. The extended check used .61 CPU seconds, .67 elapsed
seconds and 45,105,152 bytes. There was no device work for
this branch. Retire these local corrections as a source
of 1% enrichment at this depth under the specified hypotheses.
There is no reduction to the funded test count.
