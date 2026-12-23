# Dividing out symmetries inside the panel sum

## Protocol · 2026-12-20

Use the [complete logarithm](prime_norm_window_wheel_factorial.md),
modulus 604,800, the very same eleven full panels, fixed
wheel and all existing supply, collision, repeated-factor,
proof and calendar allowances. Reduce precision before
working through the directed factor tuples. Detect the
price paid in extra products or coefficient work. Compare
with the integer scale 2,520 and the four-product circuit
on identical miniature inputs. This follows the agent's
preliminary timing which found four Python products
slower than nine. The goal is a smaller exact arithmetic
expression with the same answer, with actual runtime
and full acquisition checked separately.

Write \(A\) for ones off the wheel with the identity
removed, \(S\) for its dilation onto squares and
\(U=(A^2-S)/2\) for the unordered distinct pair series.
Can compute \(U\) without a modular division. Put
\(J=2U+S,\ Z=U(U+S)\). Test the identity \(J^2=4Z\)
on divisor sets where at most one prime occurs twice.
Target a scale of 315 in five products and 630 in
four. Challenge 315 with four products and seek a
lower bound in the polynomial model allowing \(J\)
and \(Z\) and two subsequent gates. Test exact
coefficients or modular arithmetic on the working ring,
constant normalization, both kinds of square corrections,
small nonunit terms, defect propagation to multiples,
and an invalid repeated-factor example. Check direct
ordered factors and weighted panels, including every
earlier failure, before claiming an improvement.

Use low-priority M4, one thread. Compare direct and
reduced modular circuits at 1,024 without a wheel and
21,761 with wheel 30, alternating order with three
values per circuit. Include all linear combinations,
calculation of the square support and result extraction
in the comparison. Avoid long runs, production labels,
GPU, Colab, fitting and predictive holdouts.

### Matched controls after the first replay

The five-product formula with scale 315 used smaller
constants and fewer linear vector passes. It took
24.247 ms versus 37.877 ms for the original four-product
code at 21,761. Include the previous nine direct powers
in a fully interleaved comparison at both sizes. Also
test evaluating only the last product on the union of
requested positions using supplied earlier arrays,
charging trial divisors explicitly. At 21,761 use
the 61 distinct requested positions underlying 837
panels. Price all stages and preserve the full-table
reference for error checks. Use four interleaved passes
or more so each implementation starts once. Report the
full spread and avoid inferring a physical speedup.

### Isolating the source of the miniature gain

At 21,761 the restricted output code took 7.229 ms
versus 11.319 ms for nine powers. It also changed the
Python linear passes. Compare it to the same specialized
linear passes with the final dense product, and direct
powers with coefficient accumulation only on requested
outputs. Stop the latter when the minimum factor power
exceeds the table endpoint. Include plain trial division
on the union of labels under the same panel extraction.
Reject the attribution to restricting the last product
if the dense variant is as fast, and claim a miniature
gain over ordinary methods only if all controls lose.

### Four-product lower bound after the timings

Test the complete integer coefficient obstruction with
\(A,J,Z,\delta\) available after the two initial products
and \(U\) allowed again as an output correction. Work on
the squarefree specialization \(S=0\) and demand an exact
formal identity. Include degree six or five at product
three, besides degree eight. For degree five, eliminate
the linear multiplier using the ninth-degree coefficient.
An initial parity argument mistakenly used \(8\mid\lambda\)
when only \(8\mid(2md+\lambda)\) is forced. The corrected
test uses the eighth-degree coefficient directly. Require
the contradictions over all admissible signs and residues.
The prime-researcher checked all three comparisons.

The first residue replay used only parity in degree
seven of the degree-six case, admitting a spurious
solution. Keeping the comparison modulo four at that
step resolves it. The proof is for the explicit block
model below. A separate integer multiple of the raw
third product bypassing that block is a different
model.

## Result

The intermediate modulus falls from 31 bits to **29
bits at four products** or **28 bits at five**. The
first product uses unordered distinct pairs. In a
miniature timing the specialized five-product reader
saved 5.50% by visiting only the requested indices
at its final product. Short direct powers and trial
division were both faster on that input. Every
version still needs an efficient physical aggregate.

### Removing divisions at square indices

Write \(A\) for the indicator of integers greater than
one coprime to the wheel. Use Dirichlet products and
let \(\delta\) be the identity at one. Define
\[
 S(n)=[n=b^2]A(b),\qquad
 U(n)=\sum_{ab=n,\ a<b} A(a)A(b),\qquad
 J=2U+S,\qquad Z=U(U+S).
\]
Here \(S(n)=0\) off squares. The ordered square
\(J=A^2\) holds identically. Also \(J^2=4Z+S^2\).
On the divisor set of any allowed label (squarefree
or one doubled prime, no cubes), \(S^2\) vanishes
identically because its support requires a product
of two nontrivial squares. Consequently \(Z=A^4/4\)
on that divisor set, even on its square divisors.
Only the **terminal** nonsquare lets us use
\(U(N)=J(N)/2\). No modular division is required.
This argument respects all intermediate convolutions
since they read divisors only.

Write \(L=L_{10}(A)=\sum_{j=1}^{10}(-1)^{j-1}A^j/j\).
Set \(H=AJ\) and \(V=Z(560A-630\delta-504J)\).
At the requested coefficient the five products are
\(U,Z,H,V\) and the last product below:
\[
 315L=315(A-U)+105H+
           Z(V+180H+252A-315\delta-210J).
\]
The term \(315S/2\) implicit in the first summand
vanishes there. This matches the full polynomial
coefficientwise on the valid terminal inputs. With
\(M=604800\) reduce all operations modulo
\(315M=190512000\), and only after weighting and
summing the panel divide the final representative
by 315 if divisible. A failed division is an abort.

A four-product version uses \(U,Z\), then one product
to form \(Q\) and one to finish:
\[
\begin{aligned}
 Q={}&(7Z-17061324J-629A)(-16Z-38994729J+1438A)\\
     &-2661206834720871Z+904508J+4205093067A,\\
 630L={}&Q(9J-10A+5823\delta)+67729878915Z\\
     &+42050895417J-24486256928511A .
\end{aligned}
\]
Reduce constants first and charge accumulator reductions
as needed. The modulus is now \(630M=381024000\).
To get these coefficients, use the
[previous long division](prime_norm_window_wheel_factorial.md)
with \(K=5823\), converting the high coefficients to
the \(Z,J,A\) basis. They give \(-112Z^2+18081ZJ+
20130ZA-11676087Z-6499371JA\). The cross term follows
from the divisor pair
\[
   (18081-32\cdot17061324)(20130-32\cdot629)
        =18081\cdot20130-224\cdot6499371.
\]
The new scale bypasses the original common-denominator
lower bound by using an unordered product. The
independent prime-researcher verified both formal
identities by integer polynomial expansion at \(A=2x\).

### Limits on the four-product block

After \(U,Z\), let the block use \(x=A,\ J=x^2,\ Z=x^4/4\)
and constants. Form \(Q\) from a product of two integer
linear combinations of those inputs, followed by
integer scaling and additions of the same inputs.
Allow one final product of \(Q\) with an integer linear
combination of \(Q,x,J,Z,\delta\), then linear corrections
from \(U,x,J,Z,\delta\). A term proportional to \(Q\)
can be included in the multiplier. Require the exact
universal identity. The proof allows this specific
arrangement of integer operations. More general
rational combinations, feeding \(U\) directly into
the products, or independently using the unscaled
third product at the output remain open.

It suffices to work on all squarefree shapes. There
\(U=x^2/2\) formally. An identity for all shapes
implies a polynomial identity in \(x\) up to the
constant coefficient, by triangularity of the
ordered-box counts \(j!{m\brace j}\). Every formal
coefficient made this way has denominator a power
of two, so 315 divides any exact integer scale
from the fifth, seventh and ninth coefficients.
At scale 315 a degree-ten output requires \(Q\)
of degree eight, six or five. Degree seven has no
source in the input product. A lower degree cannot
reach ten.

* At degree eight let the top terms of \(Q\) be
  \(aZ^2+bZJ+cZx+dZ+eJx\). The final multiplier
  must have form \(jJ+kx+m\). Degrees ten and nine
  force \(aj=-504,\ ak=560\), so \(j=-9t,\ k=10t\)
  and \(a=56/t\). Degrees eight, seven and five give
  \[
   am+4jb=-630,\qquad kb+jc=180,\qquad
        cm+kd+4je=252 .
  \]
  Thus \(t\mid\gcd(56,180)=4\). The first equation
  forces \(|t|=4\) and odd \(m\). The second makes
  \(c\) odd, contradicting the third.
* At degree six write
  \(Q=\alpha ZJ+\beta Zx+dZ+eJx+fJ+gx\), absorbing
  any constant via linear corrections. The multiplier
  is \(lZ+jJ+kx+m\), where
  \(\alpha=-9t,\ \beta=10t,\ l=56/t\).
  Degree eight gives \(ld+4\alpha j=-630\), hence
  \(4\mid t\) and exactly one of \(l,d\) is even.
  Degree seven gives \(le+\alpha k+\beta j=180\),
  so \(4\mid le\) and \(e\) is even. Degrees six
  and five then give \(dj+lf\) and \(dk+lg\) even.
  For even \(l\) this makes \(j,k\) even, and for
  odd \(l\) it makes \(f,g\) even. Neither permits
  the third coefficient \(em+fk+gj=105\).
* At degree five let \(Q=cZx+dZ+eJx+\cdots\).
  Allow the multiplier \(mQ+\lambda Z+jJ+kx+h\).
  The top three identities give
  \[
     mc^2=-504,\quad c(2md+\lambda)=560,\quad
     md^2+\lambda d+8mce=-630 .
  \]
  Since \(4\nmid c\), the middle identity implies
  \(8\mid(2md+\lambda)\). Thus \(-md^2=2\bmod8\).
  This requires odd \(d\) and \(\nu_2(m)=\nu_2(c)=1\).
  Dividing the first identity by four and using
  odd squares modulo eight gives \(m=2\bmod8\),
  contradicting \(-md^2=2\bmod8\).

The four-product scale 630 is therefore minimal in
this block model. This bound is on exact formal
identities, leaving identities required only modulo
one chosen modulus as a further possibility.

### Matched replay

The [replay](prime_norm_window_wheel_orbits.py) used 33
formal substitutions, 48 parity cases remaining at
degree six, 70,987 ordered tuple visits, and two
independent coefficient tables. It tested 821 and
5,740 admissible nonsquares respectively at all three
scales. Omitting the \(US\) correction caused 176
and 42 disagreements summed over the two reduced
versions. On disallowed inputs the three tables
had 239 and 47 differences from the full ordered
coefficients. The 837 overlapping miniature panels
use 61 distinct labels. The selective last product
visited 5,990 smaller trial indices including one
for each trivial divisor. Every aggregate agreed.

Timings are CPU milliseconds on one low-priority M4
thread. Shared input generation and reference checks
are outside the comparison. Timings include coefficient
construction, all linear passes for each method, forming
the requested index union when used and extracting the
same panel answers. The last run rotated the order so
each method led once. The 1,024 case has no wheel and
uses four rotations. The 21,761 case uses wheel 30
and eight rotations.

| Calculation | 1,024 median [range] | 21,761 median [range] |
|---|---:|---:|
| Four products at 2,520 | 2.8585 [2.826, 2.963] | 38.656 [38.411, 39.303] |
| Four at 630 | 2.4885 [2.458, 2.502] | 37.6925 [37.561, 38.495] |
| Five at 315 | 1.645 [1.617, 1.681] | 24.590 [24.481, 24.790] |
| Nine direct powers | 1.0235 [1.013, 1.044] | 11.320 [11.200, 11.493] |
| Five at 315, specialized linear passes and dense last | — | 7.6035 [7.506, 7.703] |
| Five at 315, same passes and selected last | — | 7.185 [7.069, 7.387] |
| Direct powers with support cutoff, selected accumulation | — | 4.279 [4.223, 4.308] |
| Trial division at requested labels | — | .4255 [.418, .439] |

The specialized output step saved 5.50% or 1.058×
on the complete miniature comparison with identical
earlier passes. Most of the larger apparent gain
came from changing the linear passes. The selected
version took 1.68 times the duration of short direct
powers and 16.89 times that of plain trial division.
At this small size \(7^6>21761\), allowing the
short control to stop after the fifth power.
Three full runs and two short algebra checks used
2.56 CPU and 2.63 summed wall seconds, peak RSS
25,985,024 bytes. No external compute.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_orbits.py
~~~

### Calendar

Keep all eleven panels, 5,767,168 slots, the wheel
through \(2^{25}\), no other exclusions, 20,794,572
seed bytes and over \(2^{166096620}\) prime lifts per
slot under GRH. The identical net floor .50947669
includes the all-slot exceptional debit
\(2^{-27}+2^{-215}\) and all earlier proof and sampler
losses. Charge 75 reserve days, 9,400 setup seconds,
.0010003 seconds for each of the original \(2^{23}\)
slots, one CPU second and 4,981,829.14 projected
T4 seconds for proof and independent replay. This
leaves at most 1,825,270.79 seconds per panel including
every failed search, coefficient construction and
transfer. The same [smaller-index bound](prime_norm_window_wheel_factorial.md)
of more than \(2^{166096375}\) explicit prime trials
per primitive panel still applies to a sweep. Earlier
dense products are more expensive yet. The 5.50%
miniature figure earns no time credit on a 100-million-
digit label. The [direct .50 calendar](prime_norm_window_reciprocal.md)
remains approximately 138,222 years with one T4
and one M4 thread.
