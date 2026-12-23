# Translation of the pure dyadic coefficient

## Protocol · 2026-12-19

Use the [pure dyadic plan](quadratic_line_radius_strip_singular_grid_cmspinoddeispure.md)
at \(s=16,b=1,n=1039\), with the seven-endpoint
ceiling. Try to remove its entire power
\((1+b_* z^{-1})^{T-R}\) by translating the
univariate variable before contracting the two
theta factors. Keep one target residue in a free
module of rank \(T\) over a power series ring.
Check whether the multiplication needs only one
anti-diagonal or also a term from a carry. Price
each endpoint translation both symbolically and
when expanded. Test if the independent shifts
can cancel in the translated basis.

Try to prove that each nonzero group of endpoint
shifts leaves at least \(2^{83000000}\) low
monomials when expanded, apart from an event below
\(2^{-220}\) across the batch. Include the actual
low-root law and the dependence of the selected
powers on the rank and real cuts. Check the
distribution of the low shift by enumeration at
\(K=12,d=8,s=3\) and \(K=16,d=11,s=4\).
On all 16 small grids at \(K=7,d=4,s=3,b=1\)
compare the exact physical coefficient, translated
one-series and separate-factor formulas on the
actual odd theta product. Test omitting a carry
and translating at the inverse point. Also
exhaust all power residues at \(T=8,16,32,64\)
for the monomial identity. Reject any exact
identity on a mismatch. Use a low-priority
miniature run only.

## Removing the power by a change of variable

The prime-researcher suggested working over
\(E=\mathbb F_{2^{56}}\) with
\[
 T=2^K,\ R=2^{K-16},\ b^R=a,\quad X=z^T,\quad u=z+b.
\]
Use the free module
\[
           E[[X]][u]/(u^T-X-b^T).
\]
The alternative basis \(1,z,\ldots,z^{T-1}\)
identifies this ring with \(E[[z]]\).
Both directions are triangular and the top
coordinate is invariant under translation.
All evaluations of \(H(u+b)\) use this module
and its \(X\)-adic topology, since \((u+b)^T=X\).
Expanding an infinite power series about a
nonzero field element in ordinary \(u\)-adic
topology would have no such justification.

For an endpoint exponent \(e=2Ty+x-2\), set
\[
     d_e=(R-1-e)\bmod T,\qquad
     m_e=(e+d_e+1-R)/T .
\]
At \(F(z)=H(z)H(z^3)\) the endpoint query is
\[
 \begin{aligned}
 [z^e](1+b/z)^{T-R}F(z)
   &=[z^{m_eT+T-1}]z^{d_e}(z+b)^{T-R}F(z)\\
   &=[X^{m_e}u^{R-1}](u+b)^{d_e}F(u+b).
 \end{aligned}                                                     \tag{1}
\]
Indeed multiplication by \(u^{T-R}\) sends just
one of the \(T\) reduced powers to \(u^{T-1}\).
The higher powers wrap to strictly lower indices.
The first equality is over Laurent series, and
both coefficients on the right are ordinary.

For the entire 56-bit word, write \(c_e\) for
the corresponding field weights from the
[pure dyadic formula](quadratic_line_radius_strip_singular_grid_cmspinoddeispure.md) including the
merged extensions. Set \(m_*=\max_e m_e\) and
\[
   P=\sum_e c_e X^{m_*-m_e}(u+b)^{d_e},\qquad
   A=P H(u+b),\qquad B=H((u+b)^3).
\]
All three have unique representatives in degrees
below \(T\) in \(u\). If \(A_i,B_i\) denote
their coefficients over \(E[[X]]\), the answer is
\[
 [X^{m_*}]
 \left(\sum_{i+j=R-1} A_i B_j+
       (X+b^T)\sum_{i+j=T+R-1} A_i B_j\right).
\]
This eliminates the large geometric power. There
are \(R\) pairs on the first anti-diagonal and
\(T-R\) on the second before any sparsity. The
carry has both a constant and a higher-order term.
For one original monomial \(z^h\), taking the
\(u^{R-1}\) term after translation gives
\[
  X^{\lfloor h/T\rfloor}
      [h=R-1\bmod R]\,b^{(h\bmod T)-R+1}.
\]
This follows by expanding \((u+b)^{h\bmod T}\)
in characteristic two. It also explains why
fully multiplying each pair and translating
afterwards restores exactly the original
progression test.

## What happens to a sparse list of endpoints

Let \(r=K-16=166490630,\ d=111490646\) and
\(D=2^d\). Within one grid all \(d_e\) have
the same low \(r\) bits
\[
                       v=(1-x_0)\bmod R
\]
since \(e=2Ty+x_0+Ri-2\). Before the endpoint
failure debit, each exact draw has even
\(3\nmid y_0\) in \([T/4,5T/8)\). Its residue
modulo \(D\) is uniform among even residues,
by partition into blocks of \(3D\). Conditional
on \(h=v_2(y_0)\le256\), write \(y_0=2^h c\).
The remaining class of \(c\) is uniform odd
modulo \(2^{d-h}\). For the oriented root modulo
\(D\) write \(x_0=1+2^{2h}w\). The valuation
is exactly \(2h\) since \(v_2(x_0+1)=1\).
The defining norm condition gives
\[
 w(1+2^{2h-1}w)=c^2-2^{d-2h-1}\pmod {2^{d-2h}} .
\]
Odd squares are uniform on the residue class
one modulo eight, by the four square roots of
each admissible odd square. The polynomial on
the left permutes the residues at every binary
precision: the difference at two inputs is
their difference times an odd unit. It therefore
permutes the eight classes and each of their
lifts. Finally the free address lifts supply
all higher bits independently. Thus \(v\) is
uniform in one class modulo \(2^{2h+3}\) inside
the \(r\)-bit interval. Its top
\(L=r-515=166490115\) bits are independent fair
bits, including across different draws conditional
only on their valuations. The chance \(h>256\)
per draw is \(2^{-256}\).

For a single \(v\), the weight of the \(L\)
bits is binomial with parameter \(1/2\). For
two different draws the bitwise intersection
has parameter \(1/4\). By Hoeffding, on these
bits the chance of fewer than 83,000,001 ones
is below \(2^{-1000}\), and of over
\(42000000-515\) common ones below \(2^{-2000}\).
The [rational checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiscartier.py) use
\(2t^2/L\) at each distance \(t\) and
\(\log2<.694\). A union over 1,039 draws and
all their pairs, including the valuation loss,
costs less than \(2^{-245}\). These are
unconditional draw statements, so adaptive
choices of weights and clipping after the draw
do not need a separate independence assumption.

Group the translated endpoint polynomial by
draw. Every group is
\[
             (u+b)^v P_g(X,u^R)
\]
with \(\deg_{u^R}P_g<T/R\). It is nonzero
whenever the original endpoint list on that
grid is nonzero. Indeed different exponents
give distinct \((m_e,d_e)\), and translation
is invertible. A nonempty merged row uses three
distinct endpoints, and the other signed pieces
are disjoint after the indicated shifts. Rows
are separated by the height stride. At least
one row has a nonempty real run: for first
height ratio at least \(3/8\) the first row
has zero inner radius and upper radius at
least \(3q/8\). Otherwise the second height ratio
lies in \([5/8,3/4)\) with width exceeding
\(q/4\) on each sign.

The low powers of any nonzero group are exactly
the submasks of \(v\), each present with some
higher coefficient. This follows by expanding
the factors indexed by the set bits of \(v\);
no low-degree carry into \(u^R\) is possible.
Two lists overlap on precisely the submasks of
their bitwise intersection. Even if **all**
overlapping coefficients are discarded, each
draw retains at least
\[
           2^{83000001}-1038\cdot 2^{42000000}
                        >2^{83000000}
\]
private low indices outside the exceptional event.
Thus storing the expanded translated multiplier
already fails the time target. Its factored form
remains short. This argument leaves direct
contractions of the factored expressions open.

## Checks and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiscartier.py
~~~

The root law was uniform in all six tested
valuation classes. At \(K=12\) the two support
sizes were 16 and four. At \(K=16\) they were
128, 32, eight and two. All 10,880 monomial
checks passed. The 96 distinct endpoints of
the complete \(K=7\) grid population gave the
same answers from direct summation, translation
of the whole series and the separate factors.
Of these 63 were nonzero. Omitting the carry
changed 54 answers. Dropping its higher term
changed 47 and dropping its constant changed
21. Translation at the inverse point changed 55.
The local check used .41 M4 CPU seconds, .51 wall
and peak RSS 35,930,112 bytes.

The identity preserves the 1,039-draw plan
and its .50302908 conditional floor. The
support bound concerns one implementation only.
An evaluator of the factored expression must
include both anti-diagonals or an equivalent
wrap correction, the original 230,128,761,453
input bits, final lookup through 138,997,420
field powers, two screens and verification.
Keep the [prior price](quadratic_line_radius_strip_singular_grid_cmspinoddeispure.md) of
180.70372–203.84772 modeled T4-days for the
acquisition after proof, replay and reserves.
No production evaluation or inferred speedup.
