# A single coefficient for a batch XOR

Work modulo two. Take \(B=2^m\), \(m=332192808\). For odd \(u\) with
\(1\le u<2^{28}\) put \(N_u=1+Bu\). The [two-square method](../tower.md)
uses the parity of positive odd/even representations as a screen. Put
\[
 \Delta(q)=\sum_{x>0\ {\rm odd}}q^{x^2},\quad
 W(t)=\sum_{a\ge1}t^{4^a},\quad F(q)=\Delta(q)W(\Delta(q)).
\]
Then \(f_u=[q^{N_u}]F\) gives the parity. Some composites also contribute.

## Changing coordinates

Let \(s=q/(1+q)^2\), with inverse \(Q(s)=\sum_{j\ge1}s^{2^j-1}\)
since \(Q=s(1+Q^2)\). For \(n,b>0\)
\[
 [s^n]Q^b=\binom{2n}{n-b}\bmod2.
\]
Indeed lift the equation \(Q=s(1+Q)^2\) to the integers. Lagrange
inversion gives \((b/n)\binom{2n}{n-b}\). The difference from the
displayed binomial is \(2\binom{2n-1}{n-b-1}\), so the parities agree
even for even \(n\). Out-of-range binomials are zero.

By Lucas' theorem the surviving \(b>0\) are exactly \(b=n-2v\) with
the bits of \(v\) a submask of \(n\). At \(n=N_u\) only \(b=1\bmod4\)
can contribute to \(F\), hence the low bit of \(v\) must be zero. Thus
\[
 c_u=[s^{N_u}]F(Q(s))
   =\bigoplus_{\substack{w\subseteq u\\2w<u}} f_{u-2w}.
\]
In particular **one coefficient** \(c_{2^{28}-1}\) gives the XOR of all
\(2^{27}\) raw parities. The change of basis is unit triangular. Every
nonempty binary combination of the raw bits is therefore a nonempty
combination of transformed bits.

## A gap in the support of a single factor

Put \(D=\Delta(Q(s))\), \(d_n=[s^n]D\), extending \(d_n=0\) at
\(n\le0\). Only odd indices contribute. For \(M=2^r,\ r\ge3\), the
nearest nonzero indices below and above \(M^2\) are exactly
\[
 M^2-2M+3,\qquad M^2+2M-1 .
\]
There are \(4M-5\) consecutive zeros between them.

For \(n=M^2-h\), \(h\) odd and \(1\le h\le2M-1\), the candidate
odd \(x\) are exactly \(0<x<M\). Lucas requires the bits of
\(y=(n-x^2)/2\) to be disjoint from \(h-1\), the complement of \(n\)
within the low \(2r\) digits. The possible \(x^2\bmod4M\) run once
through every residue \(1\bmod8\). Indeed every such class has four
odd roots modulo \(4M\), related by sign and a shift of \(2M\),
with just one in the indicated interval. Thus \(y\bmod2M\) runs once
through every residue \((n-1)/2\bmod4\). Unless all bit positions
2 through \(r\) of \(h-1\) are set, a free bit pairs the allowed
values or the fixed low bits exclude them all. The two exceptions
\(h=2M-3,2M-1\) each give one allowed residue.

For \(n=M^2+h\) in the same range, any contributing square is a
signed sum of the set bits of \(n\). The high sign must be positive.
The smallest possible square is then at least \(M^2-h\), and the
largest odd square below \(n\) is \((M-1)^2\). These bounds first
meet at \(h=2M-1\), with a unique choice of signs. The gap removes
a strip of width proportional to the square root of the index.

## Rank of the two operands after combining arbitrary output weights

Take any nonempty set \(U\) of allowed odd slopes. The corresponding
XOR is the finite binary dot product
\[
 \bigoplus_{u\in U} c_u = \bigoplus_{j>0\ {\rm odd}} d_j G_j,\quad
 G_j=\bigoplus_{u\in U,\ a\ge1} d_{1+Bu-4^a j}.
\]
Frobenius gives this expansion. It has already combined all the slopes
and all the shifts \(4^a\) at each \(j\).

Set \(k=(m-6)/2=166096401,\ L=2^k\). For either operand, use
\(j\bmod L\) as the row and \(\lfloor j/L\rfloor\) as the column,
retaining odd rows. The respective matrix ranks over \(\mathbf F_2\)
are at least
\[
 \operatorname{rank}(d)\ge L/32,\qquad
 \operatorname{rank}(G)\ge 7L/128.
\]
Thus each operand requires at least **\(2^{166096396}\)** terms in
an exact sum of products of a low-bit function and a high-bit function
at this split. This excludes separately materializing such decompositions.
It leaves open joint cancellation inside the dot product, a different
ordering of the bits, or a method that skips the two operands altogether.

### Transfer through the inverse coordinate

For the square prefix \(0\le j<L^2\), call the rank of these odd
rows \(R(H)\) for the coefficient sequence of \(H(s)\). Then
\(R(H(q/(1+q)^2))\le4R(H)\). Indeed only odd powers \(b\) of \(s\)
contribute to odd powers \(j\) of \(q\). The kernel
\[
 [q^j]s(q)^b = \binom{j+b-1}{2b-1}\bmod2
\]
is 1 exactly if \(j\ge b\) and \(j-b\) shares no set bit with
\(2b-1\). Write \(j=Lh+l,\ b=Lv+r\) with \(0\le l,r<L\). The
low-digit conditions give a borrow \(e=[l<r]\), a carry
\(c=\lfloor(2r-1)/L\rfloor\), and disjointness of
\((l-r)\bmod L\) and \((2r-1)\bmod L\). The high-digit test needs
\(h-v-e\ge0\) disjoint from \(2v+c\). For each of the four pairs
\((e,c)\) the transformation acts by separate left and right matrices
on the reshaped prefix. Rank subadditivity proves the inequality.

### First operand

On the initial \(L^2\) indices apply the transfer to \(H=D\). In
the original coordinate, \(\Delta\) has an identity submatrix of
order \(L/8\) from odd \(L/4<x<L/2\). The rows \(x^2\bmod L\)
are distinct since equal odd squares force \(x'\equiv\pm x\bmod L/2\).
The columns \(\lfloor x^2/L\rfloor\) are distinct by the gaps between
the squares. Those columns lie entirely in the selected square range,
so no other roots can add entries to this submatrix. This gives \(L/32\)
after the change of coordinate.

### Second operand

Let \(u_*=\max U\). On the final block
\(j=Bu_*/16-t,\ 0<t<L^2=B/64,\ t\) odd, every \(a\ge3\) gives
a negative index. For \(a=1\) the index is 5 modulo 8. A signed sum
of the low set bits of a number \(5\bmod8\) can only be 3 or 5
modulo 8, so \(d_{1+Bu-4j}=0\). At \(a=2\) only \(u_*\) remains.
Thus \(G_j=d_{16t+1}\). The substitution from \(t\) to \(j\)
permutes the rows and reverses a block of columns, since the low
part of \(t\) is nonzero and \(Bu_*/16\) is divisible by \(L^2\).

For \(n=16t+1\), the sign of the low bit in a contributing square
must be positive. Every contributing positive \(x\) has the unique
form \(|8z+1|\) with \(z\) integral. Dividing \(x^2-1\) by 16
gives \(4z^2+z\). Applying Lucas to the other bits yields
\[
 d_{16t+1}=[s^t]\sum_{z\in\mathbb Z}Q(s)^{4z^2+z}.
\]
In the original coordinate the quadratic series has an identity
submatrix from odd \(L/16<z<L/2\). The polynomial \(4z^2+z\)
permutes residues modulo \(L\) since differences have the odd factor
\(4(z+z')+1\) multiplying \(z-z'\). No other representative of a
selected row can lie below \(L^2\) because its absolute value exceeds
\(L/2\). The columns are distinct since the gap between consecutive
selected values is \(16z+18>L\). The \(7L/32\) selected rows give
the stated second bound after inverse transfer.

## Replay

Run `nice -n 19 python3 -B verify.py` in this directory.
[Control code](verify.py) · [Recorded results](results.json)

The check compared the Lucas kernels with direct power expansion
and integer binomials on 16,256 pairs, and checked the split formula
32,768 times. It verified the gap and both endpoints through \(M=256\),
the final-block identity at 2,304 odd indices, and both rank witnesses
at \(k=6,7,8\). At \(k=8\) the measured ranks of \(d\) and the final
block were 64 and 120. Direct lattice counts checked all 255 nonempty
binary weights on eight slopes at each of five exponents \(m=8,\ldots,12\).
The 1,275 weighted results included 640 ones and 635 zeros. The single
all-position coefficient gave 0, 1, 0, 1, 0 respectively.
