# An affine permutation inside the twisted theta coefficient

## Protocol · 2026-12-19

Use the [actual two factors](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
and the [centered field projection](quadratic_line_radius_strip_singular_grid_cmspinoddeispacket.md).
Test whether completing them to the same dyadic box
gives a permutation contraction with one physical
term per matched pair and no search over output
heights or signed slots. Then try to sum a whole
orbit by successive characteristic-two differences.
Test whether a half-orbit shift preserves any pair
of live terms and whether a short cyclic linear
recurrence can give the scalar.

Use \((K,d,s,b)=(10,7,3,1),(12,8,3,1)\).
In each first band take the first and last even
height prime to three in each class \(0,2,4,6\bmod8\).
Use the least admissible start at the first and
the largest at the last. Check the two square maps
through the complete box and the cycle lengths.
Compare integer contributions against the original
positive-sign product at every centered tag, before
and after striking through 23. Check field points
\(0,1,103\) over the field of order 256, including
each descendant and the unsigned conversion.
Test the first half of every cycle alone, and the
low matching alone before checking the exact
strides. Reject an identity on a single discrepancy.
Use one low-priority core and no production powers.

## One term fixes its partner

Let \(T=2^K\) with \(K\) even, \(m=4\sqrt T\), and use
the [banded law](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
with \(q=2^s,\ B=2^b,\ R=T/q,\ C=3T/(4B)\). Assume
\(m\mid R,C,\ m\ge64,\ d\ge4\), as at both priced
centered widths. Write \(Y=y_0/2-1,\ X=(x_0-1)/4\).
For either factor choose the sign with \(a=1\bmod4\)
instead of \(a>0\), and take \(b'\) even. Define
\[
 L=a^2+{b'}^2,\qquad W={b'}^2+2ab'-a^2,\qquad
 E(a,b')=((L-1)/4,(W+1)/8).
\]
These are exactly the two exponents of \(G\).
Changing both signs does not affect them.

Use the box \([-m/2,m/2)^2\) with those parities.
The reduced exponents give a bijection to
\[
           \mathcal A=\mathbb Z/(m/2)\times\mathbb Z/(m/4).
\]
For completeness, at modulus four the two choices
of \(b'\) are distinguished by \(L\bmod8\).
Given a solution modulo \(v\) with \(L,W\) correct
modulo \(2v\), add \(v(i,j)\) to the arguments.
The output change divided by \(2v\), modulo any
power of two \(n\mid v/2\), is
\[
             \begin{pmatrix}a&b'\\b'-a&b'+a\end{pmatrix}
                         \binom ij .
\]
The determinant is odd. This lifts the solution
uniquely to modulus \(vn\), including a jump to
\(v^2/2\) whenever needed. Write \(D(p)\) for the
centered inverse at \(p\in\mathcal A\).

For every second-factor index \(p=(A,Z)\) the
only possible first-factor index is
\[
          \boxed{\sigma(p)=(Y-3A,\ X+3Z)\quad\text{in }\mathcal A.}    \tag{1}
\]
Indeed the physical product adds its two first
exponents with weights \(1,3\), and its two second
exponents with weights \(1,-3\). The grid offsets
\((Cj/2,Ri/4)\) vanish in \(\mathcal A\). Both
multipliers are units, so this matching is a
permutation. Every physical term lies in the box
since \(L_1+3L_2=2y<2T\).

For a streamed contraction take \((c,z)=D(p)\)
in the smaller disk \(3(c^2+z^2)<2T\) and invert
(1) in square coordinates to get
\((a,b')=D(\sigma(p))\). Recover the **integer**
outputs
\[
         y=(L_1+3L_2)/2,\qquad x=(W_1-3W_2)/2 .
\]
Keep \(j=(y-y_0)/C\) integral in \([0,B)\) and
\(i=(x-x_0)/R\) integral. Impose \(3\nmid x\),
\(|x|<y,\ T^2/8\le 2y^2-x^2<T^2\) and any
strike. This implies \(-q\le i<q\).
At a child also keep only its tag prefix.
On the surviving terms set
\[
            f(p)=c_0 a_0^{\,j+B(i\bmod 2q)}
\]
in the projection field, with \(0^0=1\). Else
set \(f(p)=0\), including outside the disk. Then
the requested field element is exactly
\(\sum_{p\in\mathcal A}f(p)\). Each decoded
deletion of odd multiplicity can be XORed out
once at the new seed. This construction never
loops over the high center or address digits
for any given second term. It can accumulate
one scalar without storing the permutation.

## Characteristic two on the actual cycles

With the physical checks discarded, each complete
factor folds to the all-ones polynomial
\[
 J=(1+u)^{m/2-1}(1+v)^{m/4-1}
       \quad\bmod (2,u^{m/2}-1,v^{m/4}-1).
\]
The reflected cube permutes the monomials, and
\(J^2=0\). This cancellation counts every pair
in the complete matching, including the points
outside both physical disks.

The cycles of (1) permit a more local test with
the cuts and twist still present. Every cycle
on a given grid has the same length
\[
 \ell=\begin{cases}
         m/2,&Y\ \mathrm{odd},\\
         m/4,&Y=2\bmod4,\\
         m/8,&Y=0\bmod4 .
       \end{cases}                                                \tag{2}
\]
For the first coordinate the displacement after
\(2^r\) steps is \(Y-4A\) times the geometric
sum of powers of \(-3\). The latter has valuation
\(r\), by doubling. The second displacement is
\(X+2Z\) times the geometric sum of powers of
\(3\), whose valuation is \(r+1\) for \(r\ge1\).
The grid relation \(x_0^2-2y_0^2=1\bmod16\)
implies \(X\) odd whenever \(Y\) is even,
because then \(y_0=2\bmod4\) and \(x_0=5\bmod8\).
The second period thus divides \(m/8\) and
equals \(m/8\) when \(Y\) is even. The first
has exactly the first two periods in (2), and
divides \(m/8\) in the third case. This proves (2).

At half a cycle, each displacement is either
zero or half its coordinate modulus, and at
least one is nonzero. This follows from the
same valuations, since the last doubling adds
exactly one bit to every nonzero displacement.
The last square-map lift from \(m/2\) to \(m\)
has binary matrix with rows \((1,0),(1,1)\).
Consequently \(D(p)\) and \(D(\sigma^{\ell/2}p)\)
differ by \(m/2\) in at least one coordinate.
Every coordinate of a physical second factor
has absolute value below \(\sqrt{2T/3}<m/4\).
**At most one member of any antipodal pair can
contribute.** This holds before the two real
cuts, and survives every strike, tag restriction
and projection of the term weights.

Let \(S\) denote cyclic shift along one orbit.
The scalar on that orbit is the constant value of
\[
      (1+S)^{\ell-1} f
          =\prod_{r=0}^{\log_2\ell-1}(1+S^{2^r})f
          =\sum_{j=0}^{\ell-1}S^j f .                            \tag{3}
\]
The largest dyadic difference \(1+S^{\ell/2}\)
never cancels two nonzero terms. For any nonzero
orbit sequence its least cyclic linear recurrence
over the field must therefore have order **above**
\(\ell/2\). Indeed the minimal annihilating polynomial
divides \(s^\ell-1=(s+1)^\ell\), and
\((1+S)^{\ell/2}f\ne0\). A nonzero orbit sum
requires order exactly \(\ell\) by (3). This test
also applies to a single projected bit over
\(\mathbb F_2\). The conclusion is about cyclic
linear recurrences in this permutation order.
Other ways of computing a single sum can use
information outside that model.

## Cost and checks

At \(K=166490646\), \(m=2^{83245325}\), the
complete matching has \(m^2/8=2T\) terms.
The shortest possible nonzero sequence already
has recurrence order above \(2^{83245321}\).
Even streaming just the smaller disk visits
at least \(T/32=2^{166490641}\) terms, by taking
\(0<c<\sqrt T/2,\ 0\le z<\sqrt T/2\) in the
required classes. Each inversion uses
\(O(\log K)\) lifting stages with up to \(O(K)\)
bits in the coordinates. One operation per term
at \(10^{15}\) operations per second alone would
exceed \(2^{166490591}\) seconds per root.
The [two acquisition allowances](quadratic_line_radius_strip_singular_grid_cmspinoddeispacket.md)
are 160,945–181,560 seconds per call with
preliminary strikes and 100,082–112,900 with
leaf screening, including inputs and validation
after reserving proof and independent replay.
The streamed sum exceeds both. A remaining
question is whether the high stride tests admit
an explicit sparse description of the occupied
indices on a cycle before taking (3).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.py)
checked 2,048 then 8,192 inverse entries, and
512 then 1,024 cycles across the sixteen grids.
Of these cycles 70 then 64 contained real
centered contributions. There were 57 then 58
eligible positions for the integer comparison,
with 76 then 64 contributions and no disagreement.
Each width passed 3,024 field comparisons, including
all physical descendants. Omitting the final stride
checks admitted 68 then 476 extra terms. Taking only
the first half of each cycle changed 25 then 28
root answers. Using signed tags changed three
then ten answers at the nontrivial point.
The reference uses the original \(G\) expansion
and shares the field routines. This tests the
identities at small sizes. Independent production
timing remains open. One run used **.15 M4 CPU
seconds**, .17 wall and peak RSS 26,542,080 bytes.
No fitted ranking, production powers, GPU or cloud.
