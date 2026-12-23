# How much can the neighboring theta counts determine?

## Protocol · December 20, 2026

The [sum of three counts](prime_norm_window_wheel_quarticthreeforms.md)
is a primality test. Test whether the two positive norms and
all neighboring triples can replace the indefinite norm,
given the same initial sieve. Explore two competing effects.
Ordinary parity might be much simpler than primitive parity
over the [odd-square field](prime_norm_window_wheel_quarticprimecolumns.md).
A square multiple might still fool every positive-form query
and agree with all the neighbors.

1. Compare direct counts with the proposed algebraic series
   \(F=\Delta H^{16}\) in characteristic two, where
   \(H=\sum_{m>0}q^{m^2}\). Derive the full correction at
   squares to match the three-count parity and check the
   exact field degree. Reproduce the prime-researcher agent's
   supports 627, 32 and 635 through 16,384 and extend the
   check to 65,536. Retain false prime marks and require the
   correction at square indices.
2. Prove or disprove an unconditional collision for fixed
   positive binary quadratic forms at integral affine indices
   and fixed periodic data. Check the six primes at
   \(1\bmod64\) through 12,000 surviving the agent's
   valuation-one test at seven for the shift 64, and
   their multiples by \(127^2\). Include 193 and 191
   as controls. Verify the one-neighbor construction
   modulo 3,528 and the failure of each single inert
   restriction by direct enumeration.
3. On a **relaxation** of the physical panel, retain the
   shallow wheel through \(2^{18}\), the center's low
   bits and all 1,913 nonzero signed differences. In the
   interval from the physical center to \(2^{2a+600000}\)
   above it, test the agent's conditional Dirichlet GRH
   construction at 70,000 low bits. Replace the auxiliary
   prime squares in the common modulus by first powers and
   debit extra multiples by a union bound. Require at least
   **152,900** shared low bits for this refinement. Use
   the first 1,913 primes in each of classes 3 and 7 modulo
   eight above the sieve. Require an assignment for every
   exponent in the 26 bins. Verify the first pair tests
   for both classes and both signs by recurrence, replay
   endpoints and a stride independently, and check actual
   matchings for selected exponents. Bound the endpoint
   errors at both prime scales, including the extra prime
   in each discarded class. Reject a nonunit class or an
   upper debit reaching the main term.

Use one low-priority M4 thread and no target verdict or
device allocation. No uniform prediction claim on the
unshifted quartic panel follows from a counterexample on
the relaxed family. Give speed credit only to a priced
coefficient evaluator on the physical panel.

## Ordinary parity has degree four

With \(q\) a formal variable in characteristic two,
\(H+H^4=\Delta\) by separating the even coordinates.
The series \(F=\Delta H^{16}\) counts the Gaussian
positive pairs with odd first coordinate at every
\(N=1\bmod8\). The other coordinate is divisible by
four. Consequently
\[
 F^4+\Delta^3 F=\Delta^{20},\qquad
 H=F/\Delta+\Delta+\Delta^4 .
\]
The rational map \(H\mapsto H^4+H\) has degree four
and derivative one. Thus \(F\) has degree exactly four
over \(k(\Delta)\), with \(k=\overline{\mathbf F}_2\).

For nonsquares, the parity of the three-count sum is
already \(F\). At odd squares \(N=m^2\), the two other
norm counts each equal half their ideal count after
subtracting the one fixed ideal. The ideal count is a
product of \(2e+1\) over split prime factors of \(m\)
of multiplicity \(e\). Modulo four this is
\(1+2\sum_{\rm split}e\). In the sum of the two parities
the only contributions come from primes split in just
one of the two fields, those at three modulo four. Thus
the full parity series for all \(N=1\bmod8\) is
\[
 F+\sum_{m>0,\ m=3\bmod4}q^{m^2}.
\]
The degree-four claim is for \(F\). At the physical
centers the extra term is zero by the
[nonsquare proof](prime_norm_window_wheel_quarticgaussian.md).

Direct enumeration through 16,384 gave 627 Gaussian
marks, 32 corrections and 635 marks after correction,
with 30 Gaussian marks at squares, matching the agent.
Through 65,536 the corresponding counts were 2,164, 64,
2,182 and 54. There were 1,614 primes and 496 false
Gaussian marks among nonsquares. The polynomial identity
held at every coefficient.

## A prime and a square multiple with identical positive counts

Fix a finite set of integral positive-definite binary
forms at affine indices \(A_i N+B_i,\ A_i>0\), and a
period \(M\) divisible by eight. Allow homogeneous cones
and periodic coordinate conditions invariant under
simultaneous negation, including the odd-first convention.
On full lattices arbitrary periodic coordinate weights
are allowed. We can prescribe an admissible residue
\(N=C\bmod M,\ C=1\bmod8\) and include every prime in
a fixed shallow sieve in \(M\).

For each nonzero shift choose a different large prime
\(\ell_i\) inert for the corresponding discriminant,
avoiding \(A_iB_iM\). For a negative discriminant \(D\),
primes at \(-1\bmod8|D|\) work by quadratic reciprocity.
Such a prime dividing the form divides both coordinates.
Impose \(A_iP+B_i=\ell_i\bmod\ell_i^2\).
Choose a further prime \(r\) congruent to minus one
modulo the combined period, all coordinate periods,
all \(\ell_i^2\), and the required discriminant moduli.
Choose it larger than the fixed sieve. CRT and Dirichlet
give infinitely many primes \(P\ne r\) meeting the
shift conditions and \(P=C\bmod M\).

For \(N=P\) and \(N'=Pr^2\), every shifted count
vanishes by valuation one. Every unshifted count agrees
exactly by scaling both coordinates by \(r\), or by
\(-r\) for full lattices with arbitrary periods. The
inverse map divides out the common \(r\). This handles
any decoder of these fixed data. Yet \(r=7\bmod8\)
is inert for both positive norms and splits for the real
one. The center triples are \((1,1,1)\) and \((1,1,3)\).
The construction permits large repeated prime divisors.

At \(M=64\) the agent's \(r=127\) control explicitly
requires valuation one at seven in both shifted inputs,
since \(127^2\) equals one modulo seven but differs
modulo 49. The six primes were 2,113, 3,457, 4,801,
7,937, 9,281 and 11,969. The two positive counts agreed
in all 36 comparisons at \(a(N+b)\) with \(a=1,5,17\)
and \(b=0,64\). Replacing 127 by 193 gave center
\((3,3,3)\) on all six. With 191 the shifted comparisons
failed nine times across the three multipliers.
For the one-neighbor toy \(N=1265\bmod3528,\ 2^{25}<N<2^{26}\),
the first fitting centers were the prime 33,566,657
and \(23^2\cdot84521=44{,}711{,}609\).
At offset 16 both triples vanished. Just the seven
condition at center 1,657 left \((0,0,2)\), and just
the three condition at 41 left \((0,2,0)\).

## Equal neighboring counts near every eligible center

Here is a finite **conditional** result for a larger input
class. Fix any physical TF18-eligible
\(N_0=X^4+tX^3+vX^2+1\), \(X=2^a\).
Allow a common displacement of the whole set of rows,
with the new center in
\[
   (N_0,N_0+X^2\,2^{600000}].
\]
Under Dirichlet GRH there are two such displaced panels,
one with a prime center and one with a composite center.
They agree with the original on **152,900 low bits and
every TF18 wheel residue** at every position. They agree
with each other on both positive counts at the center and
all three counts at every other position. The displacements
are independent for the two panels.

### Matching primes to offsets

Cover the 1,913 nonzero offsets
\[
 dX^2\ (0<|d|\le478),\qquad (d-2tX)X^2\ (|d|\le478).
\]
These include even the differences involving excluded
multipliers. Assign to each offset one prime in each of
classes three and seven modulo eight. Use the first 1,913
in each class above \(2^{18}\), excluding a match when
the prime divides the offset. A prime forbids at most
one offset, since it is larger than 956 and divides no
nonzero \(d\) in range. No offset is forbidden by both
of the first two primes in either class. Thus Hall's
condition holds for singletons and every larger subset.
In particular the products of assigned primes are fixed
independently of the matching.

The [replay](prime_norm_window_wheel_quarticneighbors.py)
advanced \(2^{a+1}\) modulo both first pairs for all
106,496 exponents. Negation covers the other sign.
At 262,147 and 262,151 it found 402 and 749 signed small
residues respectively. None agreed with the same signed
residue at the respective second prime 262,187 or 262,231.
Direct modular powers agreed at 420 paired checks.
Twenty sample matchings succeeded without repairs. Planted
one- and two-conflict assignments at both signs and classes
exposed a test implementation that rotated the original
ordering instead of the planted permutation. Rotating the
currently assigned primes passed all eight controls.
For a single conflict swap with any permitted match.
For several, cycling the conflicting primes works since
each forbids just its current offset.

### Two CRT costs

Let \(W\) be the product of all 22,999 odd primes through
\(2^{18}\), and \(A\) the product of the 3,826 assigned
primes. Their bit lengths are 377,192 and 69,774.
Take \(r=357703\), the next unused seven-class prime.
At each assigned \(\ell\) require the new center plus its
offset to have valuation one. The two primes on an offset
together force all three counts there to vanish, by
inertness for at least one of them in each field.

For the original version impose \(N=N_0\bmod2^{70000}W\)
and \(N+\delta=\ell\bmod\ell^2\) at each assigned offset
\(\delta\). The common modulus \(L=2^{70000}WA^2\)
has 586,740 bits. For the refinement impose
\(N=N_0\bmod2^{152900}W\) and \(N+\delta=0\bmod\ell\).
Then \(L=2^{152900}WA\) has 599,866 bits.
All required center classes are units by the matching
and the initial sieve. For \(h=1,r\), seek a prime in
the interval scaled by \(1/h^2\) with the center class
divided by \(h^2\). Both are permitted unit classes.

Use the [explicit cyclotomic endpoint bound](quadratic_line_radius_strip_grh.md)
for each such prime progression. The endpoint error is
less than \(\sqrt{2X^4}\log(2X^4)/h\) at both ends.
Indeed each endpoint exceeds \(X^4/(2h^2)\) and the
modulus, even with an extra assigned prime, has at most
599,885 bits. Substitution in the cited equation (39)
gives the stated upper bound. Divide the combined errors
by the lower main term
\(X^2\,2^{600000}/(h^2\varphi(L)\log(2X^4))\).
The relative error is bounded by
\[
 \epsilon(L,h)=
 \frac{2\sqrt2\, h L\log^2(2X^4)}{2^{600000}} .
\]
Since \(h<2^{19}\) and \(\log(2X^4)<2^{29}\), this
is below \(2^{-13181}\) and \(2^{-55}\), respectively.

In the refinement, for each \(\ell\) discard the single
lift to modulus \(L\ell\) where \(\ell^2\mid N+\delta\).
Its logarithmic-integral main term is exactly \(1/\ell\)
of the original, since \(\ell\mid L\). Its absolute
endpoint errors have the same uniform bound. The total
relative debit against the original main term is at most
\[
  3826/2^{18}+3827\cdot2^{-55}<.014596 .
\]
Thus both choices of \(h\) have at least one center.
The prime in the second construction greatly exceeds
\(r\), so the center triple changes from \((1,1,1)\)
to \((1,1,3)\) as claimed.

This result permits variations in the middle bits that
the actual quartics fix. It rules out a formula uniform
on that enlarged set. It supplies neither physical
counterexamples nor a bound on predictive enrichment for
the original 633 rows.

## Cost and follow-up

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticneighbors.py
~~~

Three parent runs including the failed planted control
took 3.97 CPU and 4.51 wall seconds on one M4 thread,
peak 57,769,984 bytes. No cloud, GPU or physical candidate
verdict. No priced reader. Keep the [existing projection](prime_norm_window_wheel_quarticsteps.md)
of 278,386.15 years at .500090630. Next dissect the
degree-four Gaussian parity at the **actual** low bits
and across the 633 signed positions, testing whether
the small global degree survives those restrictions.
