# Binary cuts of the fully summed word

## Question and scope · 2026-12-19

Take [formula (3) with one reciprocal](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgephase.md).
Can a short linear state pass from the low digits to
the high digits after **all** norm contributions and
tags have been summed? Freeze any accepted grid and
use either ordinary or primitive parity. Assume
Dirichlet GRH. Put
\[
 k=166096404,\quad X=2^{2k},\quad S=2^{k-2046},
 \quad m=SW,\quad K=2^{k+300},\quad Y=2^{k+180}.
\]
Here \(W\) is the odd primorial through 1129.
For \(2730\le b\le3000\), set \(M=2^b\).
The following two matrices have different inputs.

* When the input is the anchor \(a=u+Mt\), the
  matrix of the actual requested words has rank
  **above \(2^{364}\)** over the tag field. Every
  cross entry is a legal query.
* When the input is the coefficient index, fix its
  first \(\log_2 S\) low bits to the requested ones
  and split off the next \(b\) low bits. The full
  section matrix through the target range has rank
  **above \(2^{2676}\)**. Restriction to legal
  targets alone admits a rank-one completion in
  these coordinates.

These bounds concern linear representations across
one cut. They use the coefficients of the product
after convolution, with no requirement to recover
individual norm representations or separate tags.

## Supply and a triangular minor on the untagged tape

Write \(B(a)=A(A_0+ma)\), where \(A\) denotes the
chosen parity. Both tapes are one at a prime label
and zero when a prime \(p=5\bmod6\) has valuation
one, by the [norm criteria](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.md).
Among \(0\le a<K/2\) the fraction of prime labels
is \(\delta>2^{-26}\). Indeed the [progression
estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbox.md)
gives at least
\[
  \frac{K}{2}\frac{m/\varphi(m)}{\log X}-2^{29}\sqrt X
\]
primes, with \(m/\varphi(m)>7\) and
\(\log X<7\cdot2^{25}\).

Use the [complementary CRT construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearvertical.md)
on the rectangle \(0\le u<M,\ 0\le t<T=K/(2M)\).
Take \(s=2^{20}\) distinct \(p=5\bmod6\) between
\(2^{39}\) and \(2^{40}\). The [explicit endpoint
estimate](quadratic_line_radius_strip_grh.md) at modulus
six gives at least \(2^{39}/(80\log 2)-2^{26}>s\).
For each independently draw \(x_p\) uniformly
modulo \(p^2\) and solve for \(y_p\) modulo \(p^2\)
by
\[
                A_0+m(x_p+M y_p)=p\bmod p^2 .
\]
The map is bijective since \(mM\) is a unit there.

Use all binary words of length \(s\) with exactly
34 zeros. For each word \(\sigma\), choose \(u_\sigma\)
uniformly among low integers agreeing with \(x_p\)
at its zeros, and \(t_\sigma\) uniformly among high
integers agreeing with \(y_p\) at its ones. Use
independent lifts. The two products of moduli satisfy
\[
   Q_0<2^{80\cdot34}\le M/1024,\qquad
   Q_1<2^{80s}<T/1024.
\]
On each diagonal the residue vectors are independent
uniform vectors, as they use disjoint primes. Each
particular integer pair has probability at least
\[
  \frac1{Q_0\lceil M/Q_0\rceil Q_1\lceil T/Q_1\rceil}
          \ \ge\ \frac1{(M+Q_0)(T+Q_1)} .
\]
Thus the chance of a prime diagonal exceeds \(2^{-27}\)
without any local equidistribution hypothesis.
For \(\sigma<\tau\) in lexicographic order, the
first difference forces valuation one at its prime in
the entry \(B(u_\sigma+Mt_\tau)\). That entry is zero.
Keeping prime diagonals gives a triangular minor.
The retained indices on each axis must be distinct,
since a repetition would duplicate a nonzero diagonal
above the diagonal. As
\(\binom{s}{34}\ge(s/34)^{34}>2^{476}\), averaging gives
\[
       \operatorname{rank}(B(u+Mt))_{u<M,\ t<T}>2^{449}.       \tag{1}
\]

## Recovering the tape from conjugates of the one scalar

Let \(\zeta\) have order \(2^{24}+1\) in
\(\mathbb F_{2^{48}}\), \(c_j=\zeta^{2^j}\), and
\(E B(a)=B(a+1)\). For formal independent variables
\(X_0,\ldots,X_{23}\) put
\[
 G_i(X)=\prod_{j=0}^{23}(1+c_j^{2^i}X_j),
 \qquad i=0,\ldots,24.
\]
At each \(j\) the 25 roots of these linear factors
are distinct. A repeated conjugate would require
\(2^{24}+1\) to divide \(2^h-1\) for \(1\le h\le24\).
The requested scalar is
\(Z(a)=G_0((E^{\Delta_j})_j)B(a)\). Since \(B\)
is binary,
\[
         Z(a)^{2^i}=G_i((E^{\Delta_j})_j)B(a).
\]

There is a polynomial identity
\[
            1=\sum_{i=0}^{24} H_i(X) G_i(X),\qquad
            \deg_{X_j} H_i\le23-j .                          \tag{2}
\]
To see this, start with all 25 indices active.
At coordinate \(j\), a branch has a set \(I\) of
\(25-j\) active indices. Interpolate the constant
one at the roots of its linear factors to write
\[
  1=\sum_{h\in I} d_{I,j,h}
          \prod_{i\in I\setminus\{h\}}(1+c_j^{2^i}X_j).
\]
The coefficient \(d_{I,j,h}\) is the inverse of the
product evaluated at the root for \(h\). On the
branch chosen by \(h\), remove that index and continue.
After 24 coordinates the one surviving index \(i\)
occurs in every product along the branch. Extract
\(G_i\). The remaining degree at \(j\) is \(23-j\),
which proves (2) on collecting all branches. Each
\(H_i\) therefore has at most \(24!\) monomials.

Substituting the shifts in (2) expresses \(B(a)\)
as a linear combination of at most \(25!\) shifted
Frobenius powers of \(Z\). Each shift is between
zero and \(276Y<K/2\), since \(\sum_{j=0}^{23}(23-j)=276\)
and each \(\Delta_j<Y\). Thus for every entry in (1)
the shifted anchors are legal. For a shift \(h=qM+r\),
\(0\le r<M\), the rows \(u<M-r\) read high columns
\(t+q\) of the word matrix and the other rows read
\(t+q+1\), with the corresponding low rows permuted.
Each piece has rank at most the rank of the full
word matrix. Entrywise Frobenius preserves rank by
the field automorphism. Hence
\[
  \boxed{\displaystyle
    \operatorname{rank}(Z(u+Mt))_{u<M,\ t<K/M}
       > \frac{2^{449}}{2\cdot25!}>2^{364}.}                  \tag{3}
\]
This argument uses just the predetermined scalar
tag at each anchor. The conjugates require no extra
choice of tags. The shift identity is a rank comparison,
with no claim that evaluating its right side is cheap.

## Full coefficient sections at the geometric height

Use \(L,\omega,h_*,u_e\) from the [tilted
identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgephase.md).
Write \(L A_0=c+S v_0\) with \(0\le c<S\), and put
\[
 F_v=[x^{c+Sv}]
       \frac{U(x^L)}{1+x^{m\omega}}
             \prod_j(1+c_j x^{m u_j}),\qquad F_v=0\ (v<0).
\]
The legal indices in this section are
\(v=v_0+LW a+W\omega h_*\). Take the matrix
\((F_{u+Mt})_{0\le u<M,\ 0\le t\le t_*}\) with
\(t_*=\lfloor(v_0+LWK/2)/M\rfloor\).
The entire rectangle is below the largest legal
target. Clearing the reciprocal gives
\(C_v=F_v+F_{v-W\omega}\). As above, a translation
uses at most two row pieces, here with initial zero
columns allowed. The rank for \(C\) is at most three
times that for \(F\).

For each prime anchor in the first half take the
entry at \(v(a)=v_0+LW a\) in the cleared matrix.
It equals one since only the empty subset can have
\(m u_e=0\bmod L\). Indeed \((m,L)=1\) and
\(0<u_e<3L/4\) for every nonempty subset. The low
coordinates \(u(a)=v(a)\bmod M\) cover more than
\(2^{-26}M\) different values on these anchors, since
\(LW\) is odd and each low coordinate occurs \(T\)
times on the entire half. Choosing one representative
per residue modulo \(L\) leaves more than
\[
    \frac{2^{-26}M}{\lceil M/L\rceil}
            \ \ge\ 2^{-27}\min(M,L)
\]
entries. A nonzero cross entry using the row from
\(a\) and column from \(a'\) requires
\[
       u(a)-u(a')=W u_e\bmod L ,
\]
by reducing its exponent modulo \(L\) and canceling
\(S\). Distinct chosen rows exclude the empty subset.
Connect two rows if either directed difference occurs
for a nonempty subset. The maximum degree is at most
\(2(2^{24}-1)\). Greedy selection gives an independent
set losing a factor below \(2^{25}\), hence a diagonal
minor. As \(L>2^{2960}\), this proves
\[
     \operatorname{rank}(F_{u+Mt})
        >2^{\min(b,2960)-52}/3>2^{2676}.                     \tag{4}
\]

Here \(LW>M\), so each high column contains at most
one legal target. Copy its prescribed value down
that column, and fill unused columns with zero.
This gives a completion of rank at most one on the
legal targets. Thus (4) charges a method representing
the full section. For a method reading the anchor
digits themselves, (3) charges only legal entries.

## Cost and remaining question

Even visiting every coordinate once in a materialized
linear state for (3) exceeds the \(2^{74}\) operation
comparison. The proof permits nonlinear operations,
factored states and a contraction specialized to one
anchor to evade the dimension charge. A next test
can exploit the high column's determination of the
low target without forming the full section or a
common linear state in the anchor digits. This was
a paper calculation. No training, production tests
or timing runs were used. No acquisition speedup or
change to the proof and independent replay budget
follows from these bounds.
