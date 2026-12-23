# The final-bit response from complete CM class polynomials

## Protocol · 2026-12-19

For each signed trace \(x=1\bmod4,\ |x|<2\sqrt{2^n}\)
put \(N=2^{n+2}-x^2\). Use FLINT to compute the integer
Hilbert class polynomials \(H_{-N/g^2}(T)\) for every
\(g^2\mid N\), including \(g=1\). Reduce their product
modulo two and predict that it has constant term one,
degree the full number of parameters in the trace class,
and roots precisely the reciprocal parameters. Extract
the [response powers](quadratic_line_radius_strip_singular_grid_traceresponse.md)
through index 31 using only the first 32 coefficients of
each factor. Compare with the full field count and with
a second binary polynomial computation. Reject any error.

* Use \(n=3,5,7\) then \(9,11\) for this new check.
  These fields were used in earlier studies. If the run
  costs under .5 M4 CPU seconds, extend once at 13 using
  \(X^{13}+X^4+X^3+X+1\), independently verifying it
  is irreducible. Keep all positive and negative traces,
  odd and even class counts, nonsquarefree discriminants,
  actual primes and marked composites. No prior sieve.
* Test every parent \(x\bmod2^{r+2}\) for
  \(0\le r\le n-2\), including the zero exponent of
  the multiplicative coordinate. Count only occupied
  parents, since empty products give zero identically.
  Compare the wrong end of the coefficient list, dropping
  all nonprimitive contents and dropping even class counts.
  Require failures in the combined windows. Also test
  the lowest power on classes \(x=1\bmod8\).
* Bound the price of explicit integer polynomials using
  the principal complex root. Distinguish this from a
  formula operating on low binary coefficients alone.
  No production powers, fitting, GPU or cloud.

## A class polynomial at the constant end

Take \(q=2^n\), odd \(n\ge3\). For each negative
order discriminant \(D\), \(H_D\) denotes the monic
integer polynomial of the complex \(j\)-invariants
of lattices with that endomorphism order. For
\(E_a:y^2+xy=x^3+a\), write \(C_x\) for the nonzero
parameters \(a\) in \(\mathbb F_q\) of integer
Frobenius trace \(x\). Then in \(\mathbb F_2[T]\)
\[
  \boxed{P_x(T)=\prod_{g^2\mid N}H_{-N/g^2}(T)
              =\prod_{a\in C_x}(1+aT).}
\]
In particular the product has constant term one.
All contents are odd, and all the order discriminants
are one modulo eight. None of the exceptional unit
groups at discriminants \(-3,-4\) occur.

For inclusion one can use the explicit [cycle of
isogenies](quadratic_line_radius_strip_singular_grid_tracelift.md). It gives a characteristic-zero
curve with good reduction isomorphic to \(E_{a^4}\)
on reduction, and an endomorphism satisfying
\(U^2-xU+q=0\). The trace is unchanged by the fourth
power. Since this polynomial has negative discriminant,
the endomorphism order is imaginary quadratic and
contains the order of discriminant \(-N\). At index
\(g\) its discriminant is \(-N/g^2\). These are exactly
the possible overorders, by the conductor formula for
quadratic orders. Thus the lifted \(j\) is a root
of one of the integer class polynomials. Its reduction
is \(1/a^4\), hence \(1/a\) is a root of the product
over the binary field as well.

The [ordinary class count](quadratic_line_radius_strip_singular_grid_blocktheta.md)
gives \(\#C_x=\sum_{g^2\mid N} h(-N/g^2)\), exactly
the degree on the left. In particular the distinct
reciprocals already supply all the roots. The
normalization \(x=1\bmod4\) chooses one of the two
twists, and negative \(x\) in this residue are included.
The product of the nonzero parameters is one since
Frobenius permutes them. Factoring the monic polynomial
by its roots now gives the stated constant normalization.
[Waterhouse, Abelian varieties over finite fields, §4](https://www.numdam.org/item/ASENS_1969_4_2_4_521_0/)

### A parent query and its response

Write the parent address in the multiplicative coordinate
as \(e\bmod2^r\). For \(r+2\le n\) take
\[
 P(T)=\prod_{\substack{x=1\bmod4,\ x^2<4q\\
                         x=5^e\bmod 2^{r+2}}}P_x(T).
\]
Indeed the odd root of \(U^2-xU+q\) equals \(x\) at
this precision. The field parameters in these classes
form a disjoint union \(C\). For \(i\ge1\) its response is
\[
     S_i=\sum_{a\in C} a^i
          =[T^i]\frac{TP'(T)}{P(T)}
          =\sum_{x,g}[T^i]\frac{TH'_{-N/g^2}(T)}{H_{-N/g^2}(T)} .
\]
The last sum is in the binary field on the same traces
and contents. This follows by logarithmic differentiation
of each factor \(1+aT\). An included formal zero parameter
has no effect on any positive power. By the [final-bit
formula](quadratic_line_radius_strip_singular_grid_traceresponse.md), adding the high bit to
the \(i\)-th character coefficient flips both children
exactly when \(S_i=1\), for odd \(n\). This is a
response to changing the character. The actual parity of
the parent before changing it is the degree of \(P\)
modulo two.

Only the coefficients through degree \(i\) at the
**constant** end of each polynomial enter \(S_i\).
Reversing each polynomial would give powers of the
\(j\)-invariants instead. Logarithmic derivatives add,
so short series division on each polynomial followed
by XOR avoids forming the combined product. For example,
for all powers through 31 the truncated input for each
content fits one 32-bit word. A second algorithm uses
\[
 P(T)^{-1}=\prod_{\ell=0}^4 P(T^{2^\ell})\bmod T^{32},
\]
since multiplication by \(P(T)\) telescopes to
\(P(T^{32})=1\bmod T^{32}\). For a single high index
one may repeatedly replace \(A/P\) by
\(\mathcal C_b(AP)/P\), starting at \(A=TP'\), where
\(\mathcal C_b(\sum_j u_jT^j)=\sum_j u_{2j+b}T^j\).
Read the index bits \(b\) from least to most significant.
Indeed \(P(T)^2=P(T^2)\), so this extracts the desired
binary section exactly. It still requires the coefficients
of \(P\) or a way to apply their sections economically.

The least positive \(i\) with \(S_i=1\) in any nonempty
parent is the least odd degree having nonzero coefficient
in \(P\). The denominator is a unit and \(TP'\) keeps
precisely those degrees. Since \(P\) is squarefree and
nonconstant, its derivative is nonzero. Thus this first
response occurs by \(\#C\), or by \(\#C-1\) when
\(\#C\) is even. The bound has no implication that such
an index is affordable or is a surviving character term.
For a single trace \(S_1=(\#C_x\bmod2)((x-1)/4\bmod2)\)
since \(\operatorname{Tr}(a)=(x+q-1)/4\bmod2\) and
the sum lies in \(\mathbb F_2\) with \(n\) odd. It
follows that the exponent-zero parent at \(r\ge1\)
always gives \(S_1=0\).

## Cost of the integer route

Even a single coefficient of the **full integer**
\(H_{-N}\) is beyond the budget in the following sense.
The principal lattice gives a root \(j(\tau)\) with
\(\tau=(-1+\sqrt{-N})/2\). Put
\(u=\exp(2\pi i\tau)\), \(v=|u|=\exp(-\pi\sqrt N)\).
For \(N\ge7\), \(v<1/4000\). In
\[
 j(\tau)=\frac{E_4(\tau)^3}{u\prod_{m\ge1}(1-u^m)^{24}},
 \qquad E_4=1+240\sum_{m\ge1}\frac{m^3u^m}{1-u^m},
\]
the bounds \(|E_4-1|\le240v(1+4v+v^2)/(1-v)^5<.062\)
and \(\prod_m(1+v^m)^{24}\le\exp(24v/(1-v))<1.007\)
give \(|j(\tau)|>1/(2v)\). The Cauchy root bound for a
monic polynomial therefore forces its largest absolute
coefficient to exceed \(1/(4v)\). Its bit length exceeds
\(\pi\sqrt N/\log 2-2\), hence **\(2^{166096405}\) bits**
for \(N\ge10^{99999999}>2^{332192806}\). At even
320 GB/s the [28-answer schedule](quadratic_line_radius_strip_singular_grid_allproof.md)
permits less than \(2^{61}\) bits of traffic per answer,
averaged over 8.24–8.52 T4-days. It already reserves
51.45–59.14 projected days for proof and independent
replay plus 75 days for overhead. Constructing the
integer polynomial and then reducing it cannot fit.
This bound on explicit output leaves open generation of
low binary coefficients directly, and does not assert a
size bound for any prescribed integer coefficient.

## Finite results

The [replay](quadratic_line_radius_strip_singular_grid_cmcheck.py) computes each
class polynomial by FLINT and uses the earlier [affine
point count](quadratic_line_radius_strip_singular_grid_alltheta.py) independently.
That implementation is indexed by \(b\), so it is
essential to use \(a=b^3\) before taking powers or
computing \(\prod(1+aT)\). Products were formed orbit
by orbit using polynomial-basis field arithmetic.
The complete CM products, their first 31 power sums
and every occupied parent matched. The test at 13
uses a new field for these replays.

| \(n\) | Signed traces | Primes | Composite marks | Contents | Even classes | Reversal failures | Primitive failures | Parents | CM CPU s |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 3 | 3 | 0 | 3 | 0 | 2 | 0 | 3 | .001216 |
| 5 | 6 | 5 | 0 | 6 | 1 | 5 | 0 | 13 | .000291 |
| 7 | 11 | 7 | 0 | 12 | 4 | 11 | 1 | 37 | .000862 |
| 9 | 23 | 13 | 2 | 25 | 8 | 23 | 2 | 100 | .006400 |
| 11 | 45 | 17 | 2 | 47 | 26 | 45 | 2 | 243 | .086381 |
| 13 | 91 | 39 | 4 | 95 | 48 | 90 | 4 | 582 | 1.228816 |

There were 10,914 nonzero parameters, 179 signed traces
including 87 negative ones, and 978 occupied parents.
All 87 even classes had some positive response through
index 31. The primitive-only control failed on every
one of the nine traces with extra contents. Reversing
the coefficient list failed on 176 traces. Of 42
exponent-zero parents, 30 had some nonzero response,
although all with \(r\ge1\) passed the \(S_1=0\)
check. These are exact finite censuses. They provide
no estimated prime enrichment or production speedup.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmcheck.py
~~~

The first attempt used an unavailable FLINT predicate
for irreducibility. Checking the polynomial's complete
factor list instead passed. The initial through-11
replay took .26 M4 CPU seconds, .29 wall seconds.
The separate degree-13 extension took 1.76 CPU seconds,
1.79 wall seconds, peak RSS 53,100,544 bytes. Including
the failed API attempt and two FLINT interface probes
gives 2.25 CPU and 2.45 summed wall seconds. The code
now runs all windows together. There was no production
sieve, model fit, accelerator or cloud computation.

The next test is to exploit the product over complete
trace classes before constructing any individual integer
CM polynomial. Check for a direct binary expression for
the logarithmic derivative of the parent product and
measure its necessary precision at the production address.
