# Characteristic-two separation across actual path cuts

## Protocol · 2026-12-19

For the [uncolored query](quadratic_line_radius_strip_singular_grid_plainblock.md),
encode the actual signed path outputs, normalized to one
modulo four, as monomials in the binary group algebra of
the unit classes. Every desired parity is a coefficient of
their sum. Try a separated representation across a cut,
allowing each factor an arbitrary binary word of residues
and combining the two by multiplicative convolution.

With \(h\) signs free at both ends, fix \(m\) middle signs
and set \(r=h+\lfloor\log_2 h\rfloor,\ m=r-1\). Predict
that the normalized mixed exponent becomes exactly a
product of two coordinates modulo \(2^r\), and the
corresponding matrix has all \(2^h\) nonzero Smith factors
at output precision \(m+4+r\). Test the full factor list
for \(1\le h\le4\), then fresh \(h=5\), using constant
and alternating bridges when different. Independently
expand the binary linear maps through \(h=4\). Check the
coordinate law on a further \(h=6\) case and on the same
two types of bridge. Include the smaller precision by one
bit, a control dropping the row and column corrections,
and the first three additional bits for the mixed exponent.
Compare the desired mark parity to direct small-label
divisor counts on complete unsigned residue classes.

Reject the predicted bounds on any disagreement. A lower
bound on the complete path matrix must be distinguished
from a lower bound for one coefficient or the sum with
fixed input weights. Use one low-priority thread and no
production powers, sieve or learned model.

### Follow-up after the three extra bits

Every extra test of the outer product passed. Direct
checks of the prefix and suffix determinants suggested
lower valuations nine and three, giving \(m+4\) rather
than \(m+1\) exact bits after dividing out the scale.
Predict a nonzero minor at the next bit on the explicit
two-sign corners at each end. Check every \(3\le h\le8\),
including fresh seven and eight, at \(m=r-4\). Require
failure for both the scaled difference and the cyclic
exponent one bit above the bound. The first three
complete small-label cells all had even answers. Add
\(k=8,11,14\) at lag three for an odd control.

## What is being separated

Take the [integer tree](quadratic_line_radius_strip_singular_grid_tree.md)
with \(k\) signs and signed output \(w=b+\delta a\).
Put \(\xi=(-1)^{k+1}w\), always one modulo four. At
precision \(p\ge3\) its group element \([\xi]\) lies in
\[
 \mathcal R_p=\mathbb F_2[1+4\mathbb Z\bmod 2^p]
             \simeq\mathbb F_2[z]/z^{2^{p-2}},\qquad [5]=1+z.
\]
Indeed \(v_2(5^{2^j}-1)=2+j\) by successive squaring.
The coefficient of \([1+b_0 2^{d-1}]\) in the complete
sum over paths gives the unsigned root answer at
\(p=k-\text{lag}-1\). The same sum with a finer modulus
and translated address gives any child. The tree already
excludes the multiples of three. All representations of
a label count, including those with square cofactors.

At a cut consider factorizations of the **path matrix**
\[
             [\xi(X,Y)]=\sum_{\nu=1}^L A_\nu(X)B_\nu(Y)
                        \quad\text{over }\mathcal R_p .
\]
Here \(X,Y\) are the two parts of the word. Each factor
can be any binary distribution of units, with multiplication
given by convolution. Such a representation would let us
sum the parts independently before taking the coefficient.
The following bound applies even if all factors are allowed
to depend on the prescribed endpoint. It requires that the
factorization reproduce the complete group element for each
path. Taking the coefficient before factoring, or using a
formula directly for the unweighted sum, is a different task.

## An exact product of two coordinates

Fix \(h\ge1\) free signs at both ends, with \(m=k-2h\)
fixed intervening signs. For any cut inside or at the edge
of that middle, these paths are an actual square submatrix.
Use \(i,j\) for the ends, each numbered from zero. Put
\(s=m+4\), and write
\[
     w_{ij}=R_j M V_i,\qquad
     1+2^s D_{ij}=\frac{w_{ij}w_{00}}{w_{i0}w_{0j}}.
\]
All denominators are odd. The [two-end minor formula](quadratic_line_radius_strip_singular_grid_middle.md)
makes \(D_{ij}\) integral over the 2-adics. The prefix
columns \(V_i=(a,b,c)^t\) start at \((2,3,1)^t\).
Each free or middle internal sign applies
\(T_e(a,b,c)=(2b,3c+ea,c-ea)\). The rows \(R_j\) start
at \((\delta,1,0)\) and prepend internal signs by
\((x,y,z)\mapsto(e(y-z),2x,3y+z)\).

**Three-by-three minors.** Every determinant of three
prefix columns is divisible by \(2^9\). Write
\(X=a/(2c), S=b/c\), so after division by the odd scale
the column is \((2X,S,1)^t\). The recursion gives
\(X=1\bmod4,\ S=3\bmod8\), and
\[
          4X^2+S^2+3=4^{h+2}/c^2.
\]
For three columns relabel so that \(X_1=X_0\bmod8\).
With differences from column zero, subtracting the
norm identities gives
\[
 \Delta S_i=-4\Delta X_i\frac{X_i+X_0}{S_i+S_0}
                 \pmod {2^{2h+6}} .
\]
The difference of the inverse odd squares vanishes
modulo eight. Each quotient in this display is odd.
Thus \(2(\Delta X_1\Delta S_2-\Delta X_2\Delta S_1)\)
has valuation at least \(1+3+2+2+1=9\), with the
errors of still higher valuation. For \(h\ge2\) the
bound is attained by varying one at a time the last
two prefix signs. From a common state \((a,b,c)\)
the three-column determinant has absolute value
\(256|abc|\), with \(a=2\bmod4\) and \(b,c\) odd.

For suffixes of length at least two, \(x,z\) are
odd and \(y,z\) are fixed modulo four. Subtract one
row from the others and divide the differences by two.
Only their first coordinates can survive modulo two,
giving valuation at least three for the original
determinant. Varying one at a time the two initial
suffix signs attains three. The first change affects
only \(x\) at valuation one, the second changes only
\(y\) at valuation two, and \(z\) is odd.

Since \(|\det M|=2^{3m}\), every three-by-three
output determinant has valuation at least \(3m+12=3s\).
Normalizing all rows and columns by the ratios above
uses only units. In a minor containing the reference
row and column subtract the reference row to expose
\(2^{2s}\) times a two-by-two minor of \(D\). Hence
all these latter minors vanish modulo \(2^s\), with
equality of the valuation at the stated three-sign-word
corners for \(h\ge2\).

Choose index 1 on either end to differ from zero in
the sign next to the middle. Then \(D_{11}\) is odd.
For every \(1\le r\le s\),
\[
 D_{ij}=x_i y_j\bmod2^r,\qquad
 x_i=D_{i1},\qquad y_j=D_{1j}/D_{11}.
\]
The two-end minor formula gives
\(v_2(x_i-x_{i'})=t\) for the common trailing length
of two prefixes and \(v_2(y_j-y_{j'})=u\) for the
common leading length of two suffixes. Thus the two
lists are complete modulo \(2^h\). For \(r\ge h\)
reorder so \(x_i,y_i=i\bmod2^h\), using representatives
between zero and \(2^r-1\).

At precision \(p'=s+r\), put \(\lambda=1+2^s\).
By binomial expansion the normalized ratio equals
\(\lambda^{x_i y_j}\bmod2^{p'}\). At one bit above
\(r=s\) even a product representation of the cyclic
exponent fails at the stated corners. If that exponent
were \(XY\), then
\[
 D=XY+2^s\binom{XY}{2}
   =\left(X+2^s\binom X2\right)
    \left(Y+2^s\binom Y2\right)\pmod{2^{s+1}} .
\]
The difference in the binomial identity is
\(X(X-1)Y(Y-1)/2=0\bmod2\). This would give an outer
product for \(D\) one bit above its sharp limit. Changing
the generator by an odd power merely rescales an end.

## Smith factors in characteristic two

At \(h\le r\le s\) let \(u=[\lambda]-1\). Its \(z\)-order
is \(2^{s-2}\) since \(\lambda\) generates the subgroup
of units one modulo \(2^s\). Up to invertible row and
column factors the matrix is therefore
\[
            \big((1+u)^{x_i y_j}\big)_{0\le i,j<2^h}.
\]
The list of Smith exponents in \(z\), discarding terms
at or beyond \(2^{p'-2}\), is exactly
\[
   2^{s-2}e_i,\qquad e_i=\sum_{a=1}^i2^{v_2(a)},
                    \qquad 0\le i<2^h .                    \tag{1}
\]

To prove this, first work over the full binary power
series ring using the displayed integer representatives
and any lift of \(u\) of the asserted order. Put
\(T_i=(1+u)^{x_i}\). Each minor of size \(b\) is an
alternating determinant in its selected \(T_i\)'s
over the integers, hence divisible by their Vandermonde.
Each pair contributes \(2^{s-2}2^{v_2(i-i')}\) to
its \(z\)-order. Among \(b\) distinct indices this
sum over pairs is minimized by \(0,\ldots,b-1\).
Indeed \(2^{v_2(d)}=1+\sum_{j=1}^{v_2(d)}2^{j-1}\),
and consecutive indices balance every dyadic residue
class, minimizing each count of equal pairs.

The first \(b\) rows and columns attain this bound.
The generalized Vandermonde quotient at \(T_i=1\) is,
up to sign,
\[
           \prod_{0\le i<j<b}(y_j-y_i)/(j-i).
\]
This follows by expanding in \(T_i-1\) and taking the
determinant of the first \(b\) binomial polynomials in
the exponents. The product is odd since each numerator
and denominator has the same valuation. Hence the
quotient remains a unit on substitution. Differencing
the successive minimum minor valuations proves (1)
over the full ring. Reducing its invertible Smith
operations gives the asserted truncated factors even
when the full determinant vanishes on truncation.

Each surviving factor contributes one generator to the
image, seen by quotienting the image by its multiple
by \(z\). A factorization through \(L\) terms can only
give \(L\) such generators since every submodule of
\(\mathcal R_{p'}^L\) has at most \(L\) generators by
Smith reduction. This also bounds a factorization at
any higher precision, by reducing it to \(p'\).

The largest \(e_i\) is \(h2^{h-1}\). The exact first
\(r\) with all factors surviving is
\(h+\lfloor\log_2 h\rfloor\) within the product range.
For \(k=166096422\) take
\[
 h=55365467,\quad m=55365488,\quad
 r=s=55365492,\qquad p'=110730984.
\]
This is below even the coarsest unsigned precision
\(k-23\). Every cut from position \(h\) through
\(k-h\) needs at least **\(2^{55365467}\)** terms
in the path factorization, including a balanced cut.
The conclusion uses reachable integer paths throughout.
The [complex phase transform](quadratic_line_radius_strip_singular_grid_foldphase.md)
works in a different ring and at a different precision.

## Checks, cost and scope

The [replay](quadratic_line_radius_strip_singular_grid_rawparity.py)
formed 10,916 actual entries in eleven matrices and
matched every product phase after restoring the two
scales. Omitting the scales failed on 10,914 entries.
All 122 Smith factors at the original test precision
agreed, with independent binary expansion through
\(h=4\). For \(h=1,\ldots,5\) the largest exponents
in \(u\) were \(1,4,12,32,80\). One bit less gave
ranks \(1,3,4,15,24\) instead of \(2,4,8,16,32\).
Both product laws failed at \(r=m+5\) for all six
additional corners, including \(h=7,8\).

Direct odd trial division agreed with the signed paths
on 270 admitted positions in six complete groups.
The groups had \(10,6,8,22,14,11\) marks including
11 composite marks in total. These exact comparisons
give no statistical enrichment estimate. The proof
and arithmetic replay share one derivation. The binary
rank check uses a second algorithm on the same matrices.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_rawparity.py
~~~

Two runs used .55 M4 CPU and .58 summed wall seconds,
peak RSS 22,396,928 bytes. The exploratory small
determinant calculation used untimed V8 arithmetic.
No large powers, training, accelerator or cloud.
Even one bit per separated term exceeds the annual
budget. The projected 51.45–59.14 T4-days for one
proof and replay still leave 7.96–8.23 days per
answer in a 29-answer plan with 75 reserve days.
No acquisition fits that price here. The next test
is to sum actual paths over a whole middle before
separating the ends, or apply a single coefficient
functional first. Neither operation preserves this
matrix lower bound automatically.
