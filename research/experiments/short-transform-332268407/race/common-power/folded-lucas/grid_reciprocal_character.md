# A multiplicative character read of all translated rows

The [affine strip](grid_reciprocal_strip_bounds.md) has an exact
divisor-pair read on one finite group with a known factorization.
An extra copy of the small prime **10,007** in the modulus turns
each row of 5,000 candidate numbers into a geometric sequence.
The same incomplete character sums serve every row and both 23-bit
outputs. One can project them into the two outputs without evaluating
a separate divisor count at each candidate.

In a reduced experiment, the direct projection and independent
pair counts agreed. The full inverse check marked all 888 primes
and 29 extra positions among 1,920 labels. Computing the common
moments took 171.376 CPU ms and the first 32-position projection
took 13.615 ms. Direct FLINT primality tests on all 1,920 labels
took 0.377 ms. [Executable replay](grid_reciprocal_character.py)

At full size, **every one of more than \(2^{332192818}\) complex
characters has a nonzero weight** in a natural integer lift of each
read. In characteristic two, the bilinear rank for arbitrary input
arrays exceeds \(2^{332192808}\). These bounds concern the weights
and generic separate-factor methods. Special identities for the
particular interval moments could still shorten the sum.

## A shared unit group

For the [primorial progression](grid_reciprocal_flat.md), take
\(R=qW,\ T=5000,\ H=(T+1)R,\ k=10007,\ S=kR\).
Thus \(k\mid W\) and \(S>2H\). Set
\(G=(\mathbf Z/S\mathbf Z)^\times\).
Given the start z, unit step u and a surviving offset \(t_j\) of
the affine screen, put
\[
 c_j=(z+ut_j)\bmod W,\qquad A_j=1+qc_j,\qquad
 n_{j,d}=A_j+Rd,\quad 1\le d\le T .
\]
The screen ensures \((A_j,W)=1\) and the construction gives
\(A_j=1\bmod q\).
Thus \(A_j,n_{j,d}\) are in G. Also \(1\le A_j<R\).

Since \(S\mid R^2\), the element \(1+R\) generates a subgroup C of
order k and the identities
\[
 B_j=1+R(A_j^{-1}\bmod k),\qquad
 B_j^d=1+Rd(A_j^{-1}\bmod k),\qquad
 n_{j,d}=A_j B_j^d
\]
hold in G. Every \(B_j\) generates C. Distinct starts belong to
distinct cosets of C since reduction modulo R has kernel C.
The residue \(A_j\bmod k\) needed for the generator is already
available from the CRT description of the row.

## Divisor pairs from rectangular sums

For each dyadic \(b=2^i\) with \(b^2<H\), set \(l_b=\lfloor(H-1)/b\rfloor\).
Use the following two intervals of positive integers, retaining units
modulo S in both.
\[
 I_b=[b,\min(2b-1,l_b)],\qquad J_b=[2b,l_b].
\]
Empty intervals are allowed. For each character \(\chi\) of G define
\[
 F_b(\chi)=\sum_{s\in I_b}\chi(s),\qquad
 V_b(\chi)=\sum_{v\in J_b}\chi(v),
\]
\[
 D(\chi)=\sum_b
 \big(2F_b(\chi)V_b(\chi)+F_b(\chi)^2-F_b(\chi^2)\big).
\]
The cross term counts pairs in \(I_b\times J_b\) twice. Within \(I_b\),
the subtraction deletes equal pairs, leaving two copies of every
unordered distinct pair. Every counted product is positive and below
\(2b(H/b)=2H<S\). Hence equality to a candidate in G forces **ordinary
integer equality**, even for products beyond the candidate range.

For any \(n<H\) in G, each pair \(s<v,\ sv=n\) uses the unique b with
\(b\le s<2b\). It has \(v\le l_b\), and both factors are automatically
units. Thus orthogonality gives the integer
\[
 \frac1{2|G|}\sum_\chi D(\chi)\chi(n)^{-1}
 =\#\{s<v:sv=n\}=\lfloor\tau(n)/2\rfloor .
\]
Here \(\tau\) counts positive divisors. The interval sums can be
specified with between 166,096,412 and 166,096,426 dyadic blocks
using \(2^{332192810}\le R<2^{332192838}\). Specifying the blocks
does not evaluate the incomplete character sums.

## Projecting two words directly

Work first in \(\mathbf Z[X]/(X^{23}-X^5-1)\), extending coefficients
to include character values and the inverse of \(2|G|\) during
the calculation. Use \(h=1,3\) and \(P_T(v)=v+\dots+v^T\). For
\(m=1100\) rows indexed from zero the two lifted masks are
\[
 M_h(\chi)=\sum_{j=0}^{m-1} X^{hjT}\chi(A_j)^{-1}
                   P_T\big(X^h\chi(B_j)^{-1}\big).
\]
Each geometric polynomial can be evaluated by doubling. The two
projected values are
\[
 L_h=\frac{1}{2|G|}\sum_\chi D(\chi) M_h(\chi)
     =\sum_{j,d} X^{h(jT+d)}\lfloor\tau(n_{j,d})/2\rfloor .
\]
The right side proves integrality. Reduce its 23 coefficients modulo
two **after** the division. In the binary field the image \(\xi\) of
X has order \(2^{23}-1\). The result is the sum of \(\xi^{h(jT+d)}\)
at marked ranks. The [binary decoder](grid_reciprocal_binary.md#geometric-masks)
recovers one or two marks from the pair of words.

This is exactly the parity in the
[three-square read](grid_reciprocal_strip_theta.md#a-parity-identity-including-squares).
In particular, a composite mark must be a square or \(p v^2\)
with p prime and \(v>1\). The same pre-sampling lower bound above
50.01052459% applies to the event of one or two prime positions with
passing witnesses and no extra marks on the fresh capped strip.
Evaluating the sum efficiently remains open. Each proposed prime
needs the [order certificate](grid_radial_order_tree.md#certificate).

## Why the character weights stay dense

For the lifted masks evaluate X at a positive real root \(\lambda>1.01\)
of \(x^{23}-x^5-1\), which exists by the signs at 1.01 and 2. Put
\(s=\lambda^h\). For every complex unit phase w,
\[
 \frac{s(s^T-1)}{s+1}\le |P_T(sw)|\le \frac{s(s^T-1)}{s-1}.
\]
The magnitude of the last row of \(M_h\) is at least the lower
endpoint times \(s^{(m-1)T}\). The sum of the magnitudes of all
previous rows is at most the upper endpoint times
\((s^{(m-1)T}-1)/(s^T-1)\).
Since \(s^T-1>(s+1)/(s-1)\), the last row dominates. Every mask is
nonzero, including when offsets repeat. Moreover,
\[
 |G|=k\varphi(R)>
 \frac{10007\cdot2^{332192810}}{33.575(1+2^{-492})}
 >2^{332192818}.
\]
Thus pruning the lifted transform solely by zero mask coefficients
removes no frequencies. A moment \(D(\chi)\) itself may vanish.

## A bound directly over the binary field

Define \(a(g)=\sum_{j,d:n_{j,d}=g}\xi^{h(jT+d)}\) and consider
the bilinear form
\[
 (f,v)\longmapsto\sum_{x,y\in G}a(xy)f(x)v(y)
\]
on two arbitrary arrays over \(\mathbf F_{2^{23}}\).
Its rank is the dimension spanned by the translates of a.
Each separate product of a scalar linear measurement of f and one of
v can contribute rank at most one.

Combine repeated rows at each start A. The row multiplier is then
\(\sum_{j:A_j=A}\xi^{hjT}\). At least one such multiplier is nonzero,
since their sum is a geometric series of length m with ratio of
order \(2^{23}-1>m\). Every coset with nonzero multiplier has k
linearly independent translates within C. In coordinates along its
generator B this is the circulant with polynomial
\(P_T(\xi^h Z)\), up to a nonzero scalar and reversal.
For every \(Z^k=1\) in the algebraic closure,
\((\xi^h Z)^T\ne1\), since \(2^{23}-1\) is coprime to \(hkT\).
Therefore this polynomial is invertible modulo \(Z^k-1\).

The mask occupies at most m cosets. Translate it successively to
cover a new coset each time until every coset is covered. At least
\(|G|/(km)\) translates are required. At each step all k internal
translates are independent on the new coset, where all previous
vectors vanish. Consequently the bilinear rank is at least
\[
                   |G|/m>2^{332192808}.
\]
This argument also covers character methods that retain the even
part of G as a separate algebra. It uses neither division by the
even group order nor a Fourier basis for that part. It imposes no
lower bound on methods specialized to the two interval functions.

## Exact reduced check

Use \(W=2310,\ q=13,\ T=4,\ k=11,\ S=330330\).
All 480 accepted starts in the complete affine traversal
\(z=573,\ u=13\) were included in the inverse check. The unit group
has 63,360 elements with cyclic orders \(2,4,6,110,12\).
The replay uses nine dyadic blocks. It evaluates the transforms
over the prime field modulo 2,704,021 with a root of order 660.
All transform steps use integer arithmetic.

For eight selected rows, each exponent in the lifted read is at
most 96. Reducing a monomial replaces it by two terms of degree
at least 18 lower. Every coordinate of the integral output is
therefore bounded by
\(32\lfloor\sqrt{150150}\rfloor\,2^{\lfloor96/18\rfloor}<2704021\).
The prime field recovers the nonnegative coordinates exactly.
The projection groups characters by the 11 possible phases on
the column subgroup, doubles the geometric polynomial twice and
takes the two words before any inverse transform.

The first 32 positions yielded **7,094,803 and 4,130,283**.
Independent divisor counts marked ranks
1, 2, 4, 5, 7, 9, 14, 18, 19, 21, 22, 23 and 25.
The projected words agreed for four choices of rows, including
one with eight copies of the same start. The separate inverse check
compared all 1,920 integer counts against direct enumeration.
The toy q serves the arithmetic check only. The large-grid sampling
and order proof use the certified step distribution.

## A single mark can be composite

Two more grids have eight rows and four columns each. Set the first
start to 4,187 or 8,633 and append the seven starts 53, 937, 2,003,
4,057, 6,163, 9,803 and 10,037. Each start is a nonresidue modulo five.
The character method, the [triangular series](grid_reciprocal_series.md)
and the [square counts](grid_reciprocal_conic.md) all gave the same
words \((2,8)\) on both grids. These decode to rank one alone.

Trial division through each square root found precisely one prime
on the first grid, **34,217**. The second grid contained zero primes.
Its marked number was **38,663** \(=23\cdot41^2\). The two numbers
have one and three strict divisor pairs respectively, so their
parity agrees. A separate primality proof is essential for a decoded
candidate. The large-grid screen already excludes both small divisors
in this example.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_character.py
~~~
