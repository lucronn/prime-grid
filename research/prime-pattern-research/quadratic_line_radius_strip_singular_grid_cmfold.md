# Aggregating all new power sums in four field registers

## Protocol · 2026-12-19

At an exponent bit \(s\ge4\), take **all** indices
\(i\) with \(v_2(c_i)=s\) in the [explicit series](quadratic_line_radius_strip_singular_grid_tracelift.md).
Their combined final-bit change on one parent is a
single weighted power sum. Predict a recurrence with
four live field values and one squaring, one multiplication
by the variable and one addition per step after setup,
using a cached square. Check an independent version
on an actual [class polynomial](quadratic_line_radius_strip_singular_grid_cmcheck.md)
and recover the sum by the derivative and remainder
formula. Include the signs, both parities of class size
and all square contents. Require each individual result
and every occupied parent to agree at small odd heights
5, 7 then 9, 11. Use all costs 4–15, comparing the
direct sum over actual powers with the recurrence.
Check the control that retains just the largest index.
Check whether one full turn of Frobenius makes the
sequence periodic. Try a universal recurrence of length
\(26n\) instead, on full traces and on individual values.

Estimate the exact first nonzero group-ring degree after
combining all the leading contributions at production
\(s=166096397\). For small odd heights compare the
predicted leading term and cancellations with the exact
whole field. Charge reading or representing the parent
set and distinguish the new-term response from the
full ordinary parity. Use tiny low-priority local tests.

### Revised recurrence after the first test

A common recurrence obtained by applying Frobenius
to every register at each update failed already at
height five. Record this control rather than assuming
a common period. Instead let \(\sigma\) act only on
the field coefficients of a generating series. The
identity \(G=a+(U+aU^4)\sigma G\) predicts a
denominator \(1+U^n\prod_j(1+a^{2^j}U^3)\)
for the series of each individual parameter, including
its possible shorter Frobenius orbit with repeats.
Check its recurrence from degree \(4n\) at each
sampled value, and retain the original failed control.

## A simultaneous update

Let \(I_s\) consist of odd \(i>1\) with
\(v_2(c_i)=s\), and \(W_s(A)=\sum_{i\in I_s}A^i\).
The two outer ones in the binary digits cost four.
Each interior zero costs one and each interior one
costs four. Starting at the high one and appending
digits gives
\[
 g_0=A,\quad g_j=0\ (j<0),\qquad
 g_j=g_{j-1}^2+A g_{j-4}^2\ (j>0),\quad
                     W_s=A g_{s-4}^2 .
\]
Thus four stored squares suffice. At \(s=166096397\)
one parameter needs 166,096,393 recurrence steps,
plus initialization and output. The four field values
alone occupy 166,096,424 bytes at \(n=332192845\).
This merges an exponential number of leading terms.
It does not incorporate the higher bits of previous
terms or produce the unmodified parent parity.

For a whole parent \(C\) the [final-bit response](quadratic_line_radius_strip_singular_grid_traceresponse.md)
from deleting these contributions at precision \(s+1\)
is \(\sum_{a\in C}W_s(a)\). Given the parent polynomial
\(P(T)=\prod_{a\in C}(1+aT)\), put \(d=|C|\) and
\(D(T)=T^dP(1/T)\). Evaluate the recurrence at
\(A=T\bmod D\). The result of the sum is
\[
                  [T^{d-1}]\big(W_s(T)D'(T)\bmod D(T)\big).
\]
Indeed \(D\) has distinct roots. Lagrange interpolation
of the remainder uses the summands
\(W_s(a)D(T)/(T-a)\), each with leading coefficient
\(W_s(a)\). On a disjoint union these outputs add.
With a given dense polynomial the cost is linear in
\(s\) times the cost of degree-\(d\) modular squaring
and linear operations. The [degree lower bound](quadratic_line_radius_strip_singular_grid_cmdegree.md)
rules out explicitly reading this polynomial at scale.

### The recurrence across layer numbers

Put \(G(U)=\sum_{j\ge0}g_j(a)U^j\), with \(\sigma\)
squaring field coefficients and fixing \(U\). Then
\(G=a+(U+aU^4)\sigma G\). Iterating \(n\) times gives
\[
 G(U)=\frac{\sum_{j=0}^{n-1}a^{2^j}
                 \prod_{r<j}(U+a^{2^r}U^4)}
              {1+U^n\prod_{r<n}(1+a^{2^r}U^3)} .
\]
The denominator is binary of degree \(4n\) for \(a\ne0\).
The same denominator works for \(a\sigma G\), the
sequence of \(W_{4+j}(a)\). It depends on the orbit.
If \(a\) has orbit length \(e\mid n\), the product
in the denominator is its normalized orbit polynomial
at \(U^3\) raised to \(n/e\). The initially proposed
common recurrence wrongly squared registers as they
moved between storage positions. Only the two inputs
of the new value get squared. At the production index
\(s-4<n\) the denominator still contributes only its
constant term. The numerator needs the actual orbit.

### Does the whole new layer vanish after summing?

For a fixed \(0<i<2^n-1\) the order of
\(\sum_{a\ne0}a^i[\alpha_a]\) is exactly
\(n-\operatorname{popcount}(i)\). In the
[carry proof](quadratic_line_radius_strip_singular_grid_traceresponse.md)
put in the \(i\) once at a fixed rotation. Its
complement is unique at the minimum cost and has
coefficient one. The full layer therefore starts no
earlier than \(n-r\), with \(r=1+\lfloor s/4\rfloor\).
At that degree the coefficient is
\[
             \binom{\lfloor s/4\rfloor-1+(s\bmod4)}{s\bmod4}
                      \bmod2 ,
\]
by counting arrangements with maximum ones in the
interior. Here all indices must be below \(2^n-1\).
At the target \(s\bmod4=1\) and \(\lfloor s/4\rfloor
=41524099\) is odd. The sum thus has first nonzero degree
**290,668,745**. Multiplying by \(z^{2^s}\) for the
actual perturbation still leaves this term below
\(2^{s+1}\). This establishes an effect on the whole
word. Individual parents can have zero response.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmfold.py) constructed the
complete binary class polynomials, evaluated in their
quotient rings and compared to explicit power sums over
the field orbits. It also multiplied out every occupied
parent and checked that polynomial directly. At heights
5, 7, 9 and 11 there were 85 signed traces from 90
contents. All 1,020 individual and 4,716 parent-layer
comparisons passed. Of the latter 2,252 were odd.
Retaining only the largest index changed 344 individual
results. All 28 leading-degree tests passed, including
five predicted cancellations.

A single field turn failed on all 85 sampled parameters.
The first run stopped on the common recurrence and a
diagnostic confirmed failures in five of the six initial
classes. In the full replay there were 748 discrepancies
with that recurrence and zero among the 18,607 tests
of the orbit-specific denominator. At \(n=11\) the
individual polynomial evaluations took .001648 CPU
seconds after .085473 seconds for the CM inputs,
versus .118541 for direct power enumeration given
the field classes. These timings omit parent checks
and construction of the direct input parameter lists.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmfold.py
~~~

The failed run, diagnostic and corrected replay used
.07, .07 and .41 M4 CPU seconds, .59 summed wall
seconds and 35,225,600 bytes peak RSS. No accelerator,
target powers, training or cloud.
