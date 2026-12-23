# Can the final parity be computed from two blocks of digits?

The first bit of the [79-bit locator](grid_affine_parity.md) has
matrix rank **greater than \(2^{4403549}\)** at one split of the
start A. This holds after summing over every position and taking all
cancellations. The same bound holds if marks are replaced by exact
prime bits. It applies to every allowed stride B for a good q in the
specified family.

In particular an exact sum of products of a high-block function and
a low-block function needs more than this many terms. A linear
digit recurrence that reads these two blocks in sequence with an
explicit state vector over a field has the same dimension constraint.
Rank measures linear separation. General algorithms can use nonlinear
interactions, and a predictor can tolerate errors. The [earlier square
product bound](grid_proth_mixdigits.md) concerned separate coordinates
before the final sum.

[Integer checks and explicit minor](grid_affine_rank.py)

## Two neighboring starts

Use \(S=4Wq,\ n(A)=1+2Wq+SA,\ M=2^{26}\) and write f(A) for the
primitive representation parity of \(n(A)\). Its support consists
of primes and certain powers of one prime. Put
\[
 F(A)=\bigoplus_{0\le i<M} f(A+iB),\qquad
 L=2^{110621950},\qquad A=Lh+c,\quad 0\le c<L.
\]
Consider the matrix \(F(Lh+c)\) over any field, filling positions
outside the accepted input domain arbitrarily. In binary arithmetic
\[
 F(A)\oplus F(A+B)=f(A)\oplus f(A+MB).
\]
It suffices to find many rows and columns on which \(f(A)\) is an
identity matrix and \(f(A+MB)\) is zero. The ordinary difference of
the two F matrices will then be diagonal with entries \(1\) or \(-1\).
On these columns the shifted matrix has rank at most twice the
original rank, since adding B causes at most two different carries
to the high block. The original rank is at least one third the size
of the identity.

## Moduli for the construction

Let the tags \(p_j\) be all primes from 4,097 through 75,178,417.
Write \(P=\prod p_j\) and \(P_0=\prod_{19<p\le4096}p\).
A segmented sieve gives \(t=4403579\) tags, with sum of bit lengths
110,615,791. The bit length of \(P_0\) is 5,788.

Choose an auxiliary prime \(2^{29}<r\le2^{30}\) that does not divide B
and such that \(4Wr\) avoids the [one possible exceptional
conductor](grid_radial_smooth_pnt.md). At most one r fails the latter
condition since \(4W<25878772920\). The
[theta bound](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
gives more than \(N/29+2\) primes in this interval, and \(B<2^N\).
The small part \(4Wr<2^{56}\) lies within the
[simultaneous estimate](grid_affine_depth.md#prime-count-on-one-attempt)
for adjoining q. With \(T=P_0rP\) we have
\[
 T/L<2^{-341},\qquad (K/L)/(rP)>2^{6149}.
\]

## Columns and rows

Take the consecutive complete blocks h with \([Lh,L(h+1))\)
inside \([K,2K-B)\). Together they have length at least
\(K-B-2L>K(1-2^{-43})\).
Draw z uniformly modulo T. Independently for each j, draw \(d_j\)
uniformly from residues modulo T that are nonzero modulo \(p_j\)
and zero modulo \(T/p_j\). Take one common uniform
\(0\le k<\lfloor L/T\rfloor\) independently. For each binary word
\(u\in\{0,1\}^t\) set
\[
 c_u=kT+\left(z+\sum_j u_jd_j\bmod T\right),
\]
where the entire sum including z is reduced. All columns are
distinct. Given all the increments, a fixed \(c_u\) is uniform on
the complete periods \([0,T\lfloor L/T\rfloor)\). In particular
its marginal is independent of the increments.

For a fixed u seek a block h such that \(A_u=Lh+c_u\) satisfies
\[
 \begin{split}
 &n(A_u)\text{ prime},\quad n(A_u+MB)=0\bmod r,\\
 &n(A_u)=(2u_j-1)S d_j\bmod p_j\qquad\text{for every j}.
 \end{split}
\]
The shifted condition selects a single reduced class of unshifted
labels modulo Sr because \(r\nmid SMB\). The uniform prime estimate
over the complete blocks gives at least
\(0.99Ka/(r-1)\) prime choices for the first line, where
\(a=(W/\varphi(W))/\log X\). This uses the same interval subtraction
as for one position, with small modulus \(4Wr\) and length greater
than \(X/2\). Discarding incomplete low-column periods removes fewer
than \(KT/L\) choices. Averaging over the column thus gives at least
\((K/L)a/(2r)\) blocks. Only now impose the second line. A prime
diagonal is a unit at every tag, so the conditional probability is
\(1/\varphi(P)\ge1/P\). This step avoids any need for prime counts
modulo the enormous tag product.

When v differs from u at j, \(n(A_v)\) in that row is divisible by
\(p_j\) since \(2u_j-1+v_j-u_j=0\). Every shifted endpoint is
divisible by r because the columns agree modulo r. To rule out
proper powers, discard blocks whose unshifted interval contains
any power of a tag, or whose shifted interval contains a power of r.
All values are in \((X,3X)\), so each base contributes at most one
block. The cost of \(t+1\) blocks leaves at least
\((K/L)a/(3rP)\) expected choices per u.

For given columns and increments each u can use at most
\(K/(LrP)+1\le 2K/(LrP)\) blocks, by the simultaneous congruences
on h. Thus with probability at least \(a/6\) it has a usable row.
Some single draw has at least \(2^t a/6\) usable columns. Their rows
are distinct by the forced off-diagonal zeros. The acceptance rule
also holds on every crossing of these rows and columns, for both
starts. A prime diagonal avoids every small prime dividing B, and
the columns agree modulo \(P_0\). The rank is therefore at least
\(2^t a/18>2^{t-30}\).

## Small check

For \(n=5+8(A+iB),\,L=2^{15},\,B=L/2,\,M=4\), an eight-column
example uses tags 5, 7 and 11, with 3 at the shifted endpoint.
Both carries occur. Direct enumeration at 320 positions agreed with
the shared calculation. The two sequences of little-endian row
masks were \((25,74,68,59,35,32,80,208)\) and
\((24,72,64,51,51,0,16,80)\). Their XOR is the identity.
