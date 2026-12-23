# Cutting the characteristic determinant at a change of letter

## Protocol · 2026-12-19

Try eliminating both single-letter blocks of the
[Möbius transfer](quadratic_line_radius_strip_singular_grid_cmcycle.md)
before extracting the columns of the
[completed determinant](quadratic_line_radius_strip_singular_grid_cmbilateral.md).
Predict an exact return determinant on one quarter
of the finite states, with two scalar factors for
the constant cycles. Use a separate variable for
each letter. Test whether the new branch weights vary
only through eighth powers of the group variable
after a constant is removed, and whether the return
determinant has a quadratic lower bound on the order
of its minors. Compare to a single geometric return
weight at the first nontrivial precision.

Use depths two through four, then five and six on
short characteristic columns. Compare with the
independent cone determinant and its even and odd
columns, then the normalized bilateral coefficients
where the absolute precision permits. Test both
orientations of the change. Omit the constant
cycles or the longer return paths as controls.
Reject an identity on a single discrepancy. Price
the return data and the target precision before
claiming a savings. No production powers, training,
prime labels or accelerator.

### Follow-up after the two-orientation test

The first nonzero return orders at counts one
through four were 0, 16, 32, 64. Split each
return into two changes and compare to the bound
\(16\lfloor r^2/4\rfloor\). In a basis adapted to
the length of the last constant run, predict the
stronger lower bound \(16\sum_{j<r}\delta_j^\uparrow\),
where the sorted costs come from
\(\delta_i=i-\lfloor i/2^{1+v_2(i+1)}\rfloor\).
Try equality as a separate conjecture. Check the
change marker by an independent one-letter transfer.
Repeat the tests through depth six and add depth
seven through total degree sixteen. Any nonzero
entry below the bound rejects it. A gap in this
finite range only rejects equality in that range.

## Two scalar factors and a smaller determinant

At depth \(h\ge2\) let \(N=2^h,\ D=2N,\ Y=1+z\)
in \(\mathbb F_2[z]/z^D\). Write \(A=v\mathcal A_-\)
and \(B=s\mathcal A_+\) for the two Möbius letters.
Rows are sources, so \(AB\) traverses minus then plus.
Each letter has just one cycle, a fixed point, because
each destination contracts by one bit. Write \(\alpha,\beta\)
for the group weights at those two points. Thus
\(\det(I+A)=1+v\alpha,\ \det(I+B)=1+s\beta\).

For the change from \(A\) to \(B\) let \(S\) be
the image of \(AB\), and \(T\) that of \(BA\).
Both are single residue classes modulo four with
\(N/4\) states. Indeed the two letters land in
opposite parities, each bijective from one fewer
input bit. Inductively a prescribed suffix of length
\(m\le h\) corresponds to one class modulo \(2^m\).
Define
\[
 X=\left.\sum_{p\ge0}B^p A\right|_{S\times T},
 \qquad W=\left.\sum_{q\ge0}A^q B\right|_{T\times S},
 \qquad R=XW .
\]
The paths of \(R\) are exactly \(B^p A^{q+1}B\),
ending at the first return to \(S\). With \(P_A\)
selecting states ending in \(A\), the marked identity is
\[
\begin{aligned}
 \det(I+A+B+(1+u)P_A B)
 &=\det(I+A+B+(1+u)AB)\\
 &=(1+v\alpha)(1+s\beta)\det(I+uR).                \tag{1}
\end{aligned}
\]
The first step multiplies on the right by
\(I+(1+u)P_A B\), of determinant one since \(BP_A=0\)
and \(P_A B\) goes between disjoint classes. Also
\(AP_A=A\). In the second line factor out \(I+A\)
on the left and \(I+B\) on the right, then cycle
the determinant factors to get
\((I+B)^{-1}(I+A)^{-1}AB\). Its columns outside
\(S\) vanish, and on \(S\) it equals \(R\).
The left side marks each \(A\)-to-\(B\) change by
\(u\). Every cycle has equal counts of the two
changes, so reversing which change is marked gives
the same polynomial. Formula (1) also shows that
each coefficient of \(\det(I+uR)\) separately
needs at most one copy of each scalar denominator.

For the characteristic columns set \(v=s=t,\ u=1\).
Write \(\det(I+R)=E(t^2)+t O(t^2)\). With \(w=t^2\)
the even and odd parts of \(C(t)\) are
\[
\begin{aligned}
 C_{\rm even}(w)&=(1+\alpha\beta w)E(w)+(\alpha+\beta)w O(w),\\
 C_{\rm odd}(w)&=(1+\alpha\beta w)O(w)+(\alpha+\beta)E(w).
\end{aligned}
\]
For \(q(j)=\lceil j^2/2\rceil\), recover the bilateral units as
\[
 d_j=z^{-q(j)}
 \frac{\sum_{a-b=j} C_a(z)C_b(z/Y)}
      {\sum_{a\ge0} C_a(z)C_a(z/Y)} .                           \tag{2}
\]
Thus the two sections use the same smaller determinant.
The sums in (2) still couple distinct columns.

## The cost of a return minor

Use the coordinate \(x=x_0+4y\) in each of \(S,T\),
with \(0\le x_0<4\) and \(0\le y<N/4\).
Each half-return of length \(l+1\) maps \(y\) to
a constant plus \(2^{l+1}\) times a two-adic isometry.
Its group exponent is constant if it contains only
pluses. Otherwise, with \(d\) initial pluses, it is
\[
                     e(0)+8\cdot 2^d H(y)
\]
for an isometry \(H\) with \(H(0)=0\). The first
minus at step \(d+1\) contributes twice the discrete
logarithm to base five of \(1+4x\). This logarithm
is an isometry of \(x\). Subsequent minus terms vary
at strictly higher two-adic orders, and plus weights
are constant. This proves the formula on all lifts.

For each local Mahler index write
\[
       i=2^p(2k+1)-1,\qquad k_i=k,\qquad \delta_i=i-k.
\]
On the destination cylinder replace the usual basis
element \(f_i(y)=\binom{y}{i}\bmod 2\) by
\[
  [y=c_p\bmod 2^p]\ f_k(\lfloor y/2^{p+1}\rfloor).
\]
Here \(c_p\) specifies at least \(p+1\) consecutive
copies of the preceding letter just before the final
change. The fixed last two letters already give one
copy, so this prescribes exactly \(p\) additional bits.
Lucas's theorem gives leading binary monomial \(f_i\)
with only lower indices added. Hence these elements form
a basis even at the last index. A branch \(B^l A\)
from \(S\) passes this selector exactly when \(l\ge p\),
and likewise \(A^l B\) from \(T\). After removing
the \(p+1\) low output bits, the pulled-back function
has Mahler degree at most \(k\), strictly below \(k\)
if \(l>p\) and \(k>0\), by the contraction.

After its scalar is removed, the weight expands as
\(\sum_{m\ge0}z^{8\cdot 2^d m}f_m(H(y))\).
The coefficient at \(z^{8m}\) has Mahler degree
at most \(m\). Thus each half-return matrix entry
in row \(i\), column \(j\) has order at least
\(8(i-k_j)\), and at least zero. In the principal
minor expansion of \(R\), Cauchy–Binet pairs
\(X_{I,J}\) with \(W_{J,I}\) for two sets of size
\(r\). Its total cost is at least
\(8(\sum_{i\in I}\delta_i+\sum_{j\in J}\delta_j)\).
With the finite costs sorted in increasing order,
\[
 \boxed{\displaystyle
 v_z [u^r]\det(I+uR)
   \ \ge\ \min\left(D,\,16\sum_{j<r}\delta_j^\uparrow\right).}   \tag{3}
\]
This holds coefficientwise in \(v,s\) and also
after the scalar multiplication in (1). The simpler
bound \(16\lfloor r^2/4\rfloor\) follows from
\(\delta_i\ge\lceil i/2\rceil\).
For the infinite list,
\[
   2\delta_i+1=(2^{p+1}-1)(2k+1).
\]
The number of costs below \(m\) is
\(c m+O(\log(m+1))\), where
\(c=\sum_{a\ge1}1/(2^a-1)=1.606695\ldots\).
Indeed for each \(2^a-1<2m\) count odd multiples,
then bound the missing geometric tail. The untruncated
right side of (3) for the infinite list is therefore
\((8/c)r^2+O(r\log(r+1))\), also a lower bound in
the finite list.

### Why equality breaks at five

Scale either half-return entry by \(z^{8(k_j-i)}\).
Its reduction modulo \(z^8\) retains the scalar
\(Y^{e(0)}\) of each branch. For \(j=1,3\) the index
\(k_j\) is zero and the selector requires \(l\ge1,2\)
respectively. In \(X\) these branches have a delayed
minus, so both columns are multiples of the coordinate
vector at row zero. In \(W\) the initial minus has
isometric weight, so both are multiples of the all-ones
vector. This uses the leading coefficient one in
\(f_i(H(y))\). Either pair in the same minor therefore
costs at least eight extra degrees.

The cheapest five indices are \(0,1,2,4\) and one of
\(3,6\). To avoid the collision, both sets must use
\(6\). But in \(W\) the scaled column 6 has \(k_6=3\).
The first branch is a constant-weight plus with leading
entry only at row 3. Longer branches have strictly lower
pulled-back degree, so contribute zero modulo \(z^8\).
Row 3 is absent. This proves a strict gap of at least
eight at five whenever the precision reaches it.
For \(r\ge6\) both cheapest sets must contain 1 and 3.
Any alternative set pays at least eight more, so
the gap is then at least sixteen, up to truncation.

## Verification and price

The [replay](quadratic_line_radius_strip_singular_grid_cmhalve.py)
checked both orientations at depths 2–4 through total
degree 10, depths 5–6 through 12 and depth 7 through 16.
All 1,066 bivariate coefficient slots agreed with the
independent cone determinant. A separately marked
single-letter transfer agreed on the entire polynomials,
with 862 nonzero monomial comparisons. All 10,704
weight differences passed, as did the bound for 1,526
nonzero return coefficients and 124 normalized bilateral
units against the lifted root product through at most
16 digits. At depth seven the minimum orders for
\(r=1,\ldots,6\) were
\(0,16,32,64,128,192\) against \(0,16,32,64,112,160\)
in (3). Omitting the scalar cycles or keeping only
the shortest return failed in all 12 orientations
and depths. Freezing each return at its input-zero
weight failed in all ten cases above depth two,
always first at degree eight in \(z\). Depth two
has just one return state.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmhalve.py
~~~

The first replay used .35 M4 CPU seconds and .37 wall.
The extended replay used .96 CPU and .98 wall, for
**1.31 M4 CPU seconds**, 1.35 summed wall and peak
RSS 22,560,768 bytes. These are deterministic checks.
No production power, training, inference, new prime
label, accelerator or cloud computation was used.

At the [alternate height](quadratic_line_radius_strip_singular_grid_cmlength.md)
the low precision \(D=P=2^{165309973}\) still requires
\(P/8=2^{165309970}\) states in the explicit return
matrix. Even one bit per state exceeds the approximate
\(2^{61}\)-bit traffic allowance at 8.76898 T4-days
per answer. In total degree \(n=332981293\) the
return count is at most \(\lfloor n/2\rfloor\), where
the order bound is far below \(P\). Thus (3) cuts
no such counts by precision alone. There is no
measured change to prime yield, testing or proof
cost. A next test is to sum the marked determinant
after a group-address projection without tabulating
its cylinder states, including the denominators
and the bilinear terms in (2).
