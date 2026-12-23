# Quadratic tag moments on two separate unary sums

## What the derivatives supply

Use the [23-shift grid](prime_cube_compact.md) with the
[permuted cubic tags](prime_project_six.md). Write
\(q=2^{23},\ k=166096404,\ X=2^{2k},\ Q=2^{k-1}\).
For an invertible affine assignment \(x=b+\sum e_i a_i\)
over \(\mathbb F_q\) let
\[
 \Phi(x)=(x^3,\pi(x^9)),\quad
 \mathcal B(x,y)=\Phi(x+y)+\Phi(x)+\Phi(y),\quad
 w=46-\dim\ker\pi .
\]
Here \(\pi\) is binary linear onto its output space.
The polar map \(\mathcal B\) is bilinear because cubing
and ninth powering are products with binary linear
Frobenius maps. The two components are
\(x^2y+xy^2\) and \(\pi(x^8y+xy^8)\).

Given mark bits \(m_e\), form the formal polynomial
\[
                  G(t)=\sum_e m_e\prod_{i:e_i=1}(1+t_i).
\]
Its squarefree coefficients \(G_J\) are precisely the
mixed Hasse derivatives at one of the original generating
polynomial. The requested word equals
\[
   \Phi(b)G_\emptyset+
   \sum_i\big(\Phi(b+a_i)+\Phi(b)\big)G_{\{i\}}
      +\sum_{i<j}\mathcal B(a_i,a_j)G_{\{i,j\}} .            \tag{1}
\]
This is a reduction to at most 277 binary coefficients.
It does not make each of those coefficients easy to read.
In fact **276 plus \([b\ne0]\)** individual derivative
probes are necessary if these are the only observations
and the answer must be exact for arbitrary mark vectors.
The full subset transform is invertible by triangularity.
Each first-order coefficient in (1) is nonzero by
injectivity of cubing, and each mixed coefficient has
nonzero first component \(a_i a_j(a_i+a_j)\). Flip any
unobserved necessary derivative while fixing all the
others. The observations are unchanged and the answer
changes. This argument allows adaptive probes. It does
not apply to an oracle returning linear combinations or
to a promise on the supports.

## A two-sided computation of the word

Undo the odd multiplier \(P\) in the [circle](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
For \(T_i=i(i+1)/2\) put
\[
  J=(A-7)/8,\qquad g_e=(m/8)\sum e_j\Delta_j .
\]
Separate the address bits into sets of sizes \(j,23-j\).
On the left form records at \(4T_i-g_l\), and on the
right at \(J-3T_h+g_r\), for \(0\le i,h<Q\). Here \(l,r\)
run over assignments on the two sides, extended by zero
on the opposite side. Match equal **integer** addresses.
This is exact because
\[
     4T_i+3T_h=J+g_l+g_r
        \iff 4(2i+1)^2+3(2h+1)^2=N_{l+r}.
\]
One may use equality modulo \(X\) as well, since the
unscaled positive norm is below \(7X\) and the label
is below \(X\), with original period \(8X\).

At each address and on each side keep the following
binary sums over the records there:

* the parity \(A_s\),
* the sum \(B_s\) of the linear field coordinates
  \(u=\sum e_i a_i\) for that side,
* the sum \(C_s\) of the same-side terms
  \(\sum_{i<h}e_i e_h\mathcal B(a_i,a_h)\).

Write \(L_s\) for the linear map on that side sending
\(a_i\) to \(\Phi(b+a_i)+\Phi(b)\). The contribution
of an address is exactly
\[
   A_l A_r\Phi(b)
   + A_r(C_l+L_l(B_l))+ A_l(C_r+L_r(B_r))
   +\mathcal B(B_l,B_r).
\]
This follows by distributing over all pairs at the
address. For primitive marks one must retain the actual
coordinates and check each matching pair's gcd before
aggregation. The formula alone gives ordinary parity.

The \(2^j\) left streams are increasing and the
\(2^{23-j}\) right streams can be read in reverse to
make them increasing. Merge the two heaps and process
ties at once. The stream offsets cost subset additions
once, and advancing a stream takes ordinary additions
using successive triangular differences. No all-address
array or field multiplication per stream advance is
needed. The number of input visits is
\[
                  Q(2^j+2^{23-j}),
\]
minimized at \(j=11,12\). This is a factor
\(2^{23}/6144=1365\frac13\) below the count of
low triangular matches in a literal per-tag scan.
The operations differ. Each heap action needs up to
order 12 comparisons of long signed addresses. At
6144 streams, storing even just one full-width
\(2k\)-bit key per stream would take over 255 decimal
GB, before counters, offsets, fields and heap metadata.
These costs can be traded for recomputation.
The split itself also works with multiplicative tags.

## Exact linear state width on a split

Let \(U,V\) be the spans of the processed and remaining
basis vectors, \(\dim U=j<23\). On one side consider the
table with rows \(f_u(v)=\Phi(b+u+v)\), for \(u\in U\),
and columns indexed by \(v\in V\) and an output bit.
If subsequent processing can request each remaining
branch, the minimum binary linear state dimension is
the row rank. Indeed the kernel of a valid state must
be contained in the kernel of the table. A basis of
the row space suffices.

Put \(\rho(U)=\dim\operatorname{span}\{\mathcal B(u,u'):
u,u'\in U\}\). The exact rank is
\[
                         1+j+\rho(U).                       \tag{2}
\]
To see this, take \(f_0\), the \(j\) differences
\(f_{a_i}+f_0\), and their mixed second differences,
which are the constant polar vectors. They span all
rows by the quadratic expansion. Taking a difference
between a fixed nonzero \(v\in V\) and zero sends the
linear combinations of first differences to
\(\mathcal B(u,v)\). Its first field component is
injective in \(u\in U\), since \(v\notin U\).
Dividing that component by \(v^3\) always gives trace
zero. For the same difference on \(f_0\) the trace
is one, by odd field degree. Thus \(f_0\) and the
first differences are independent modulo constants.
This proves (2) and shows that the bilateral moment
state attains it after compressing the constant polar
span.

### Saturation by the fifteenth bit

Every nonzero scalar functional of \(\Phi\) is
\(\operatorname{Tr}(\alpha x^3+\beta x^9)\) for
some \((\alpha,\beta)\ne(0,0)\), by nondegeneracy of
the trace pairing. Its polar radical consists of roots
of
\[
   \alpha x^2+(\alpha x)^{2^{22}}+
                \beta x^8+(\beta x)^{2^{20}}=0 .
\]
Raising to the eighth power gives
\[
        \beta^8 x^{64}+\alpha^8 x^{16}
                     +\alpha^4 x^4+\beta x=0 .
\]
This nonzero polynomial has at most 64 roots, so the
radical dimension is at most six. An alternating form
has even rank, leaving radical dimension \(r=1,3,5\).
Any totally isotropic subspace therefore has dimension
at most \((23+r)/2\le14\). If \(\rho(U)<w\), a nonzero
functional annihilating its polar vectors would make
\(U\) totally isotropic. Hence \(\rho(U)=w\) for
**every** \(15\le j\le22\). At the last intermediate
cut (2) is \(23+w\), even though the final output
has width only \(w\).

### A random fixed split at eleven and twelve

For a uniform affine assignment independent of the
projection, both polar spans have dimension \(w\)
with probability above .988 when \(w\le45\).
This is a statement about intermediate widths, with
no debit needed for a smaller width on another draw.

For one scalar functional write \(2m_0=23-r\).
If a random \(j\)-space intersects the radical in
dimension \(h\), its image in the symplectic quotient
has dimension \(a=j-h\). A totally isotropic image
requires \(a\le m_0\). The probability of isotropy
and this value of \(h\) is
\[
 \frac{{r\brack h}_2\,2^{(r-h)a}}{{23\brack j}_2}
        \prod_{i=0}^{a-1}
           \frac{2^{2m_0-i}-2^i}{2^a-2^i}.
\]
Here brackets are binary Gaussian coefficients.
Choose the radical intersection, an isotropic ordered
basis in the quotient up to changes of basis, and a
linear lift into the radical modulo the intersection.
At step \(i\) the next image vector must lie in the
orthogonal complement of the current \(i\)-space and
outside that space, giving the product.

The expression is at most
\[
        \frac{16}{3}\,2^{-h(2m_0-a)-\binom a2}.
\]
Each inverse finite product of \(1-2^{-i}\), \(i\ge1\),
is below four, by retaining its first three factors
and using \(1-\sum_{i\ge4}2^{-i}\) on the rest.
For \(j=11,12\), \({23\brack j}_2>3\cdot2^{j(23-j)}\)
by the first four denominator factors and the same
tail bound on the numerator. The possible exponents
\(h(2m_0-a)+\binom a2\) are

| Radical dimension | \(j=11\) | \(j=12\) |
|---:|---|---|
| 1 | 55, 57 | 66 |
| 3 | 55, 58, 64 | 65, 69 |
| 5 | 54, 58, 65, 75 | 63, 68, 76 |

The sum of the negative powers of two in either column
at any one radical dimension is below \(16/15\) times
the negative power at the column minimum. A union bound
over the two sides and all nonzero scalar functionals
costs less than
\((16/3)(16/15)2^{45}(2^{-54}+2^{-63})<.012\).
There is no assumption that the two sides are independent.

## Why cancellations before the final match are scarce

On either side, for any two distinct shift assignments
there are at most \(2^{k/2+12}\) coincidences of their
translated unary exponents. Indeed in the original
norm units a coincidence gives
\[
              c(x^2-y^2)=N_e-N_f,\qquad c=4\text{ or }3 ,
\]
up to orientation. No multiple of \(8X\) can intervene
since the unary difference is below \(4X\) in magnitude
and the label difference is below \(X/8\). The right
side is nonzero by distinctness of the rounded-grid
labels. If divisible by \(c\), write \(n=|N_e-N_f|/c\).
The two factors of the difference of squares determine
the positive coordinates, giving at most \(\tau(n)\)
choices. For primes \(p\ge16\), \(a+1\le p^{a/4}\).
For the six smaller primes, writing \(a=4u+r\) gives
\(a+1\le4(u+1)\le4p^{a/4}\). Hence
\(\tau(n)\le2^{12}n^{1/4}<2^{k/2+12}\).

Every shift consequently has private addresses, even
after the restrictions below. On each side every row
is nonzero because at most one completed tag equals
zero and both sides have at least one bit. A private
address therefore has nonzero state in any exact
linear representation which must answer the remaining
branches. Each pairwise coincidence can remove at
most two private records. Summing the pair count
on the two sides, a safe lower bound on materialized
nonzero addresses is
\[
             Q(2^j+2^{23-j})-2^{k/2+59}.
\]
Private addresses also ensure that the possible
single-record rows really occur in this input, before
contraction with the opposite side.

For a stronger control allow free projection to both
clips \(4x^2,3y^2<7X/8\) and to all the compatible
single-coordinate residues of the wheel through
\(2^{20}\) and the dyadic step. Use the [local
projection count](prime_cube_quotient.md). At the
changed residue two at five, as at every odd wheel
prime above three, either coordinate has at least
\((p-1)/2\) possible residues. This follows from
the lower conic count \(p-1\) and at most two
partners per residue. There are 82,023 such primes.
The product of the factors \(1-1/p\) there is
\(3/(m/\varphi(m))>3/25\). At three retain two
thirds of the \(x\) residues and all \(y\) residues.
Odd \(x\) needs no further dyadic cut, and \(y\)
has four classes modulo 32. The respective lengths
in units of \(2^k\) exceed .46 and .54. With
\(W<2^{1510927}\), the two input counts are at least
\[
  .46\cdot2^{k-1}\frac{2}{25}2^{-82023}-W,\qquad
  .54\cdot2^{k-3}\frac{3}{25}2^{-82023}-4W .
\]
Each exceeds \(2^{k-82030}\). The same private-address
argument now gives more than **\(2^{k-82018}\)**
materialized records across any two nonempty sides.

Even granting \(10^{15}\) records per second, the
[largest quoted read budget](prime_cube_compact.md)
of 18,361,545 seconds covers fewer than \(2^{74}\)
records. This bound is for explicit partial response
arrays or streams before their final match. It permits
neither a timing claim for an implicit coefficient
algorithm nor an impossibility claim for one that
contracts both sides without materializing those states.
