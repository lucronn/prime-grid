# A finite-state permutation with a prime signal at one pole

A scalar rational function over a binary field has exactly the prime
labels in its coefficient of \((1-z)^{-2^m}\). Its defining matrix
reads one pair of binary digits at a time with at most 8,064 states
for a contiguous progression. **One 120-bit coefficient** identifies
up to four hits there. An alternative randomized reading
works for any number of hits.

**Fast extraction of the coefficient remains open.** By the eighth
squaring, every exact matrix representation that passes a linear
state from the low digits to the high digits in this order needs
width above \(2^{405}\). The [replay](proth_divisor_cycles.py)
checks the identities, the width obstruction and both decoders.

## What the permutation records

Take even \(m\ge4\), \(B=2^m\), and any set of \(1\le h<B\)
with \(h\equiv1\bmod6\). Put \(n_h=1+Bh\). This includes the
[divisor family](proth_divisor_count.md). A second option at
\(m=332192808\) uses the simpler interval
\[
  7\le h\le 6\cdot2^{27}+1,\qquad h\equiv1\bmod6 .
\]
It has \(2^{27}\) inputs of 100,000,001 through 100,000,009
digits. The [sieve counts](proth_divisor_odds.md) apply to the
divisors, which have a different distribution of small factors.

Let \(P\) map \((h,x)\) to \((h,3x\bmod n_h)\) for
\(1\le x<n_h\). Since \(n_h\equiv17\bmod24\), this is a permutation.
A cycle through \(x\) has length \(\operatorname{ord}_d(3)\), where
\(d=n_h/\gcd(x,n_h)\).

* If \(n_h\) is prime, 3 is a nonsquare by quadratic reciprocity.
  Every cycle has length \(Bg_h\) for some odd \(g_h\mid h\).
  The number of cycles is \(h/g_h\).
* On a composite input every cycle has 2-part at most \(B/2\).
  Otherwise some prime power \(q^a\mid d\) has order divisible by
  \(B\), since the order is the lcm over the prime powers. As \(q\)
  is odd, \(B\mid q-1\). The cofactor \(n_h/q\) is also one modulo
  \(B\) and is less than \(B\), so \(q=n_h\), a contradiction.

Over \(\mathbf F_2\), put \(M=I+P\). On a cycle of length \(d\),
\(M^{2^j}=I+P^{2^j}\) has nullity \(\gcd(d,2^j)\), the number of
orbits of the shifted permutation. Consequently
\[
 \frac{2}{B}\left(\dim\ker M^B-\dim\ker M^{B/2}\right)
      =\sum_{n_h\ {\rm prime}} h/g_h.
\]
The dimensions are ordinary integers. In Jordan form, each length
\(d\) cycle contributes one block at eigenvalue 1 of \(P\), of size
\(2^{v_2(d)}\). Indeed a cycle is cyclic as a linear operator, with
minimal polynomial \(X^d-1\), in which 1 has that multiplicity.
Thus the right side counts size-\(B\) blocks. A prime where 3 is
not primitive can contribute more than one.

## A scalar reading without the cycle weights

Use a field of characteristic two. Write \(e_h\) for the basis
vector at \((h,1)\), \(d_h=\operatorname{ord}_{n_h}(3)\), and
let \(u_h\) be field elements. One scalar resolvent entry is
\[
 R_u(z)=\left(\sum_h u_h e_h\right)^{\!T}
        (I-zP)^{-1}\left(\sum_h e_h\right)
       =\sum_h\frac{u_h}{1-z^{d_h}}.
\]
Expanding at zero proves the equality since a return to 1 occurs
exactly at the multiples of \(d_h\), and the components are disjoint.
Now substitute \(z=1+t\). For \(d_h=2^j b\) with \(b\) odd, the
lowest term in \(1-(1+t)^{d_h}\) is \(t^{2^j}\), with coefficient 1.
The previous order argument gives
\[
                   [t^{-B}]R_u(1+t)=\sum_{n_h\ {\rm prime}} u_h .
\]
Only one starting residue per input is used. If the sum is nonzero,
the reduced rational denominator has degree at least \(B\) because
of its pole at 1. Ordinary reconstruction of the full scalar linear
recurrence from the sequence at zero therefore needs order at least
\(B\). A direct calculation of the one coefficient could avoid that.

For any number of prime inputs in the interval, take independent
uniform \(a_i\in\mathbf F_{2^{128}}\) for \(0\le i<30\) and
\(u_h=\prod_{i:h_i=1}a_i\), using the bits of \(h\).
This weight is a product of local factors, requiring width one.
An empty set gives zero. For a nonempty set, distinct monomials
make the sum a nonzero polynomial of total degree at most 30.
Schwartz–Zippel bounds the chance of a zero reading by \(30/2^{128}\).
One initial reading and up to 27 interval halvings using fresh
randomness have total error below \(2^{-118}\), conditional on an
exact coefficient routine. A selected input still needs a Proth
test and independent verification.

For a deterministic decoding under the promise of at most four
hits, embed the 30 bits of \(h\) as the polynomial-basis coordinates
of \(b_h\in\mathbf F_{2^{30}}\). The labels are distinct and nonzero.
Take a degree-four extension of this field with power basis
\(1,\beta,\beta^2,\beta^3\). Use the single weight
\[
    u_h=b_h(1+\beta b_h^2)(1+\beta^2 b_h^4)
       =b_h+\beta b_h^3+\beta^2 b_h^5+\beta^3 b_h^7 .
\]
Each factor is an affine function of the label bits by Frobenius
linearity. A two-coordinate linear state holding the partial sum
and 1 computes it. Their product needs width at most eight by taking
tensor products. The four coordinates of the resulting 120-bit
coefficient are the odd moments \(s_1,s_3,s_5,s_7\).

Write \(s_j=\sum b_h^j\) over the hits. Squaring gives \(s_{2j}=s_j^2\),
supplying all eight moments from \(s_1\) through \(s_8\).
If the number of hits is \(r\le4\), the matrix
\((s_{i+j+1})_{0\le i,j<4}\) has rank \(r\). Its leading
\(r\)-square minor is the product of a square Vandermonde matrix,
the diagonal of the \(r\) labels and the transposed Vandermonde.
Solve
\[
 \sum_{j=0}^{r-1}s_{i+j+1}c_j=s_{i+r+1},\qquad 0\le i<r .
\]
The roots of \(X^r+\sum_{j=0}^{r-1}c_j X^j\) are the labels.
The empty case gives the constant 1. With more than four hits
these readings can be ambiguous.

## The input matrix has bounded width

For an interval \(\ell\le h\le H\) with the congruence condition
above, use \(m+\operatorname{bitlength}(H)\) pairs of digits of
\(x,y\) from low to high. Read both copies of the label at positions
\(m+i\), aligned with bit \(i\) of \(h\). Require matching labels.
The bits \(n_i\) of \(n_h\) are a 1, then \(m-1\) zeros, then the
bits of \(h\). Invalid padded coordinates have zero rows and columns
in \(P\), so \(M\) acts as the identity there.

An entry of \(P\) counts paths choosing \(j=0,1,2\) and checking
\(y=3x-jn_h\) via
\[
 c_0=0,\qquad 2c_{i+1}=c_i+3x_i-jn_i-y_i .
\]
Reject an odd right side or a nonzero final carry. The carry stays
between \(-3\) and 3. Four binary borrows compare \(x,y\) to \(n_h\)
and \(h\) to the two endpoints. Two flags exclude zero \(x,y\).
The residue of \(h\) modulo six has six states, using the prescribed
positional weights \(2^i\bmod6\). There are at most
\(3\cdot7\cdot2^6\cdot6=8064\) internal states, and a valid entry
has a unique path. The per-position matrices may use the prescribed
bound digits and weights. This width covers the contiguous interval.
A divisor-membership test would require a separate constraint.

## Exact squaring loses the bounded width

Split the paired input and output digits after \(m/2\) positions,
and let \(L=2^{m/2}\). Flatten the matrix to a new table whose row
specifies both low parts and whose column specifies both high parts
and the labels. A linear state of width \(w\) passing through this
cut factors the table through \(w\) coordinates and implies rank at
most \(w\). This is a rank across the digit split, distinct from the
ordinary rank of the permutation.

Fix any valid \(h\), take \(a=3^d\le L/2\) and for
\(0\le t<a\) choose an odd \(x_t\) in
\([tL/a,(t+1)L/a)\), possible since the interval length is at least
two. Use rows \((x_t,ax_t-tL)\) and columns \((0,t')\) with both
labels fixed at \(h\), for \(0\le t'<a\). No reduction modulo \(n_h\)
occurs up to step \(d\) since \(a x_t < L^2\le n_h\). These rows
and columns give the identity matrix for \(P^d\). Every earlier
\(P^j\), including the identity, gives zero on them because
\((a-3^j)x_t\) cannot be zero modulo \(L\). Hence the same minor
works for \(M^d\). For \((I-zP)^{-1}\) this minor begins with
\(z^d I_a\), so its determinant has nonzero lowest coefficient
over any field.

After eight squarings from \(P\) or \(M\), \(d=256\) and
\(2^{405}<3^{256}<2^{406}\), well within \(L/2\) at the prize
exponent. The proof concerns the full powers or symbolic inverse in
this digit order. It leaves open a direct calculation of the nullity
difference or the scalar Laurent coefficient.

An affine binary encoding also has a size obstruction. If one step
of a binary affine map on \(k\) bits simulates each permutation step
on a set of distinct encoded states, homogenize it to a matrix on
\(k+1\) bits. On a cycle the order on the span of its encoded states
is the cycle length. In characteristic two each nonzero eigenvalue
has odd order, and a Jordan block of size at most \(k+1\) has
unipotent part killed by raising to \(2^{\lceil\log_2(k+1)\rceil}\).
A cycle of length divisible by \(B\) therefore requires \(k\ge B/2\).
This concerns affine updates of the entire encoded state. The small
digit reader above uses carries and comparisons.

## Controls

* The bit reader agreed on 262,145 entries, including padding and an
  unequal-label test. Sixteen small inputs agreed under binary matrix
  elimination, cycle enumeration, a polynomial expansion at 1 and
  trial division.
* The prime \(790529=1+193\cdot2^{12}\) gave 193 cycles of length
  4,096. Its scalar denominator gives one pole contribution.
* The first five exponents gave the predicted identity minors of
  widths 3, 9, 27, 81 and 243, with all earlier powers zero there.
* The 120-bit decoder recovered 60 planted sets at full label spacing.
  A separate 141 weighted outputs located a planted hit or detected
  an empty set across six trials. These tests supplied the signals
  synthetically. The prize-size coefficient is unknown.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_cycles.py
