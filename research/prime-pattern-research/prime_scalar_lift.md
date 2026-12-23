# Lifting ordinary coefficients and root values of a product sum

## Registered controls · 2026-12-19

Use the [full-guard parameters](prime_shared_inverse.md)
and [projected formula](prime_shared_scalar.md). Test whether a
common finite sum can provide the original prime row by
grouping entire residue classes before imposing the upper
endpoint. Compare formal coefficients with root values at
the same address. Reject any exact reader on one incorrect
field phase or if the remaining visits exceed the deadline.
The comparison concerns algebraic equality, without fitting
or reusing a ranking holdout.

For a stride \(s\) and \(0<A<s\), sum over \(0<n,v<s\)
with \(nv=A\bmod s,\ n=1\bmod4\). Write
\(c=(nv-A)/s,\ x=X^n,\ y=X^v,\ Z=X^s\).
Test
\[
 \Gamma=\sum \frac{X^c}{(1+x)(1+y)},\qquad
 \Psi=\sum X^c\frac{1+xy}{(1+x)(1+y)} .
\]
Predict that the first series agrees with the true divisor
orientation through the first \(2\sqrt A\) coefficients
and the second through index \(s-1\). Compare the first
and second blocks of \(l\) coefficients to the desired
norm parity and guard zeros. Evaluate both rational
functions at roots of order \(l\), and before taking the
value divide by \(1+X^s\). Test the hypothesis that the
first nonvanishing order at those roots supplies the
requested word. Count the normalized terms and check
their actual cancellations. Use reflection of the two
coordinates and a second calculation keeping enough
of the series at the root to see the division.

* For full ordinary prefixes take strides 48, 96, 192,
  240 and 480 with all \(A=7\bmod24\) below the stride.
  Include nonunit pairs. Compare all indices below
  \(s\) against a sieve of oriented products and check
  the first departure of the two rational functions.
* For the physical-style field test use \(l=7,\ s=672\)
  and \(l=15,\ s=1440\), all \(A=31\bmod96\) below
  the stride with \((A,l)=1\) and \(-A\) a nonsquare
  modulo some prime dividing \(s\). Also use \(l=3\)
  and a fully guarded toy with \(s\equiv0\bmod96\)
  and \(s=-1\bmod11,17,23\), constructing small
  \(A\) by CRT. Use both primitive phases when distinct.
  Check toy labels directly by positive odd norms.
  A root read has to agree even on rows containing
  exactly one prime with no extra ordinary mark.
* Test complete dyadic lifts from a base stride \(d\)
  to \(kd\), \(k=2,4,8,16\), both orientations 1
  modulo 4 and 1 modulo 16. Use base strides \(32l\)
  and \(64l\) for \(l=7,15\), small admissible residues
  with and without common factors, and both phases
  where primitive. Compare the Hasse block, the
  finite lift and a weighted line computed by a
  Euclidean recurrence. Include a control omitting
  the quotient parity and a case with a singular
  geometric factor. Check ordinary low coefficients
  separately. Charge construction, inversions, output
  and any surviving boundary. Use small single-thread
  replays only.

### Additional test before any runs

If the root values vanish, normalize each reflected
pair by \(1+X^s\). For the physical order \(l=2^{21}-1\)
take \(h=2^{16}\), require \(l\mid s\), and inspect
the pairs
\[
 n=1+j s/h,\qquad v=A+j s/h-\kappa s
\]
for \(j=h/2,\ldots,h/2+41\) and
\(j=h-h/128,\ldots,h-h/128+41\).
Predict that the 84 paired contributions begin
beyond degree \(s/256\) yet span the complete 84
binary dimensions of the two values and the two
logarithmic derivatives **after** normalization.
Test both functions. Check both anchor-ratio extremes
between \(1/65\) and \(1/60\), actual orders and
root multiplicities. Use small integer surrogates
having the required congruences for \(A,s\), with
\(A+1\) divisible by \(2^{17}\) and \(s\) by
\(2^{33}l\). Test a proper subset of these erasures
against direct Taylor coefficients. The hypothesis
concerns deleting genuine reflected cells whose low
coefficients are all zero. It is a test of which
information the normalized root calculation retains,
without changing the target labels.

For comparison, group the **ordinary** proper-cell
sum at \(d=s/h\) even when \(h\) and \(d\) are not
coprime. If \(d\ge lh\) test whether just the axes of
the lifted square suffice. Check a case below this
threshold. Compare with full oriented product counts
on the same rows and charge all candidate indices
needed by the smaller stride. Use the physical wheel
for the bound on visits and small wheels with all
prime factors through \(l\) removed for field trials.

### Independent block controls

Also replay the [odd block](prime_scalar_classes.md)
checks at both proposed small strides and the seven
physical lifts of \(r\). Verify the two-field relation
on all listed five-lift patterns, including the
sufficient single-phase selections. On small strides
compare the formal expansion with the direct sum.
For the [dyadic blocks](prime_scalar_dyadic.md) include
the two order-31 examples and the case missing the
extra factor of two in the coarse stride. For nonunits
take strides multiplied by three or five away from
the field order. Compare the Euclidean word with
literal lift sums, direct local expansion and the
[existing floor word](inverse_lift.py) at order 15.
Use the same selected cells for all methods.


### Revision after the first field check

The first prefix replay passed, but the repeated-half
test failed already at \(s=672,A=31,l=7\). A second
run checked closure under reflection. I had omitted
a factor \(1/(xy)\) in the reflected numerator of
\(\Psi\). Its two numerators at \(Z=1\) are \(1+xy\)
and \(1+1/(xy)\). Test the **uncancelled** value and
logarithmic derivative of \(\Psi\) directly. For
comparison define \(\Psi_{\min}\) by using
\(1+X^{\min(n+v,2s-n-v)}\) on both members of every
reflection pair. Predict that this leaves the first
\(s\) coefficients intact and restores cancellation.
Normalize only \(\Gamma,\Psi_{\min}\). Test the 84
dimensions for all three functions. In the second
panel also use \(j=h-384,\ldots,h-343\), placing
all pairs on the same side of the reflection even
at the looser \(1/65\) endpoint. Retain the original
two panels to test the effect of switching sides.
Verify values and derivatives by extracting the four
orders \(0,1,2^{v_2(s)},2^{v_2(s)}+1\) of the original
common numerator and its denominator as appropriate.

The first two small field panels did not trigger
the requested singleton failures for both series.
Keep these panels in the report. For a fresh
singleton control use all \(l=3,\ s=96u\) with
\(1\le u\le12\), \(A=31\bmod96,\ 0<A<s\), counting
the \(s=672,A=319\) check only once. Record the
number actually qualifying before reporting failures.

The fixed CRT guard passed on its sole sample.
Seek a counterexample with the same three inert
primes on a larger controlled set. Sweep \(s=96u\),
\(1\le u\le1024\), coprime to \(11\cdot17\cdot23\).
Take \(A=31\bmod96,\ A=-gs\bmod p_g,\ 0<A<s\)
and require valuation one, one prime and no extra
mark. Use the first 12 qualifying rows or all if
fewer. Keep the fixed example. The first dyadic
cutoff panel had no below-threshold mismatch.
Extend the small \(l=3,d=12\) sweep to
\(h=32,64,128,256\) and all eligible starts.

For the dyadic comparisons choose the first positive
residue \(5\bmod16\) or \(3\bmod4\) coprime to the
field order and the first such residue divisible
by the auxiliary prime, three for order seven or
seven for order fifteen. Use base multipliers one
and the auxiliary prime. Include the second
residue shifted up by one base stride. Select
the first and last three cells and the first three
nonunit-first cells of each case. For odd blocks
use all stated projected unit cells and test both
orientations of the physical root relation.

## Outcomes and interpretation

### Ordinary coefficients and the root comparison

The [ordinary orientation](prime_scalar_boundary.md)
uses \(n=1\bmod4\) to count exactly one member of
each divisor pair, giving the requested norm bit
for every label. The true lifted product index is
\(c+av+bn+abs\), whereas \(\Gamma\) omits the
last term. Using the two axes only gives \(\Psi\)
and removes the spurious early terms. The corrected
[aligned sum and pair formulas](prime_scalar_depth.md)
show that \(\Psi_{\min}\) and \(\Psi\) both agree
with the true series below \(s\). The aligned choice
uses the smaller of the two reflected numerator
exponents on both sides.

Division by \(1+X^s\) works pairwise for
\(\Gamma,\Psi_{\min}\). For raw \(\Psi\) the
uncancelled numerator after projection is proportional
to \(xy+(xy)^{-1}\), since on reflection \(xy\)
becomes its inverse. The first failed control was
caused by losing this inverse. The corrected three
tests have independent checks from the cyclic ring
at twice the vanishing multiplicity of \(1+X^s\).
The two divisible functions consist of repeated
halves in this ring. Either half evaluates to the
quotient at each root. The raw function is evaluated
without dividing. A further sparse numerator check
uses Lucas parity at the first two required orders
of the Taylor expansion.

The [replay](prime_scalar_lift.py) verified 14,016
ordinary coefficients in 44 rows, including six
nonunit rows. Both axes-only and aligned series
agreed exactly. The uncorrected \(\Gamma\) had
5,409 incorrect bits across the complete ranges,
with all first departures respecting the predicted
low prefix. The 20 initial field rows had 95 prime
labels. Of 38 phase checks, normalized \(\Gamma\)
and normalized \(\Psi_{\min}\) each missed the
true word 35 times and raw \(\Psi\) missed it 33.
The sole initial exact singleton passed all three,
including its full guards.

The 77 additional order-three rows contained 117
prime labels. Each root method failed on 45, with
14 failures among the 23 singleton rows. All three
methods failed on seven of the 12 **fresh guarded
singletons**. These selected cases refute exactness.
Their error frequencies are not physical estimates.
The three panels checked 74,040 reflection pairs.

In the ordinary proper-cell test at base \(d=s/h\)
a full lift has quotient
\[
           (c+av+bn+abd)/h,\qquad 0\le a,b<h.
\]
If \(d\ge lh\), both lifts cannot be positive for
a product below \(ls\). Each axis has one candidate
lift since \(n,v\) are odd and \(h\) dyadic. Deduplicate
the origin. After removing the trivial pair in each
slot this agrees with all 81 covered rows. The adverse
sweep below the threshold failed on 43 of 63 rows.
This is the [earlier two-axis method](inverse_block.md)
with a nonconstant anchor. Even for a base of just
\(\sqrt{ls}\), the direct enumeration visits at
least \(\varphi(d)/2>d/2^{30}>2^{H/2-31}\) unit
first coordinates. Full pair enumeration after an
ideal filter has its own [traffic bound](prime_scalar_output.md).

The actual-order tests gave rank 84 for each of
the three functions at both anchor-ratio endpoints
on both registered panels. The [stronger construction](prime_scalar_jets.md)
allows simultaneous changes through much higher
local precision by deleting cells beginning beyond
\(.2499s\). The [new guards](prime_scalar_bands.md)
make a second ordinary band exact. They preserve
the rank argument.

### Collective evaluation on the quarter expression

For the projected quarter coefficient the [dyadic
lift](prime_scalar_dyadic.md) groups \(k\) fine pairs
using one weighted Euclidean floor sum. This reuses
the [earlier floor method](inverse_lift.py) with
a signed anchor quotient, nonunit contraction and
a full upper block of Taylor coefficients. There
are \(O(\log k)\) field operations per group and
additional integer divisions and inversions. On
the original wheel the uniform \(k=2^{55535045}\)
still gives over \(2^{276657732}\) visits. On the
full-guard design put \(k=2^{55535032}\), since
\(v_2(s/384)\ge111070065\). The corresponding
lower count is \(2^{276657745}\). These are counts
for explicit evaluation of the coarse entries.

The [block replay](prime_scalar_blocks.py) checked
2,210 valid cases and the predicted incorrect case
with the extra factor of two missing. All 2,211
Taylor blocks agreed with the Euclidean line.
They included 128 negative quotients, 672 nonunit
first indices, 57 singular ratios and 1,120 direct
comparisons with the earlier word. Across 16,584
fine pairs dropping the parity term changed 1,850
block answers.

For the [odd grouping](prime_scalar_classes.md),
all 2,400 phase comparisons agreed across 240
four-lift and 960 five-lift blocks. The two Laurent
orientations gave 320 checks. Reducing the quotient
modulo the odd order before taking parity produced
2,173 errors. At physical order, 240 local inputs
give 120 distinct support and selection patterns
after including both orientations. The seven
possible target residues give 56 primary root classes.
All 13,440 phase-pattern evaluations were nonzero,
even outside the analytic single-phase subset.
The checks use \(\beta\) in place of its fourth
root, a common Frobenius automorphism that preserves
zeros. Thus for these actual phases the full count
in (5) of the odd grouping, **more than \(2^{H-83}\)**
blocks, survives in each field separately. Further
XOR between blocks is possible.

### Reproduction

~~~sh
run_scalar_check() {
  nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B "$@"
}
run_scalar_check prime_scalar_lift.py
run_scalar_check prime_scalar_blocks.py
run_scalar_check prime_scalar_bands.py
run_scalar_check prime_scalar_jets.py
run_scalar_check prime_scalar_output.py
~~~

All computations use one low-priority M4 thread.
The physical counts, eligibility model, T4 times
and upper traffic estimates are projections or
mathematical bounds. The small replays verify the
specified identities and counterexamples.








