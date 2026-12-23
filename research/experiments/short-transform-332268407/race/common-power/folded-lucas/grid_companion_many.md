# A Frobenius screen for the 32 neighbors

One polynomial round rules out squarefree composites with up to \(d\)
prime factors with error below \(2^{-101}\), where \(d\) is 3, 5 or 11.
The remaining cases can use the [strong test](grid_companion_ratio.md).
With the sampling rule below, the probability of any composite pass among
all \(2^{28}\) neighbors is below **\(2.12\cdot10^{-22}\)**. The bound
uses no prime-density model or GRH. A positive result still needs a proof.
[Replay](grid_companion_many.py)

## The small modulus selected by the offset

Use the [grid positions](grid_companion_projection.md)
\(n=Y/A+u,\ u=\pm3^t,\ 1\le t\le16\). At every prime \(5\le q\le
50,331,647\) the residue of \(n\) is \(u\). Also \(n\) is odd and 1
modulo 3. In particular every prime factor exceeds \(2^{25}\).

| Powers \(t\), either sign | \(d\) | \(\ell=2d+1\) | Strong rounds |
|---|---:|---:|---:|
| \(5\nmid t\) | 5 | 11 | 20 |
| 5, 10 | 3 | 7 | 34 |
| 15 | 11 | 23 | 10 |

The group of nonzero residues modulo \(\ell\) up to sign has prime order
\(d\). In each row the class of \(n=u\bmod\ell\) generates that group.
Work with \(z\) modulo \(\Phi_\ell(z)=1+z+\cdots+z^{\ell-1}\), coefficients
modulo \(n\). Put \(e_i=z^i+z^{-i}\) for \(1\le i\le d\). These form a
basis of the symmetric subring. Indeed the products are
\(e_{i+j}+e_{i-j}\) with indices taken modulo \(\ell\) up to sign,
\(e_0=2\) and \(1=-\sum e_i\). Independence follows because a polynomial
of degree at most \(\ell-1\) with zero constant term cannot be a nonzero
multiple of \(\Phi_\ell\).

For \(\alpha=\sum c_i e_i\), test
\[
              \alpha^n=\sigma_n(\alpha),\qquad \sigma_n(e_i)=e_{ni}.
\]
The right side permutes the coefficients. The identity holds at every
prime by Frobenius. Initially take the \(c_i\) independently uniform
modulo \(n\), including zero.

## Composite cases

If \(p^2\mid n\), each passing vector modulo \(p\) has at most one
passing lift modulo \(p^2\). Adding \(p\beta\) to \(\alpha\) leaves
its \(n\)-th power unchanged modulo \(p^2\), since \(p\mid n\). The
permutation on the right is invertible. Thus the passing fraction is
at most \(p^{-d}\). Every independent strong round also costs a factor
at most \(1/p\) in probability, since passing implies
\(b^{A(n-1)}=1\bmod p^2\) and \(p\nmid A(n-1)\).

For squarefree composite \(n\) with \(k\le d\) prime factors let \(p\)
be the largest and \(r=n/p\). Then \(1<r<p^{d-1}\) and \(p\nmid r\).
Over \(\mathbf F_p\) the \(d\) embeddings of the symmetric ring are
indexed by the pairs of primitive \(\ell\)-th roots related by inversion.
Frobenius multiplies the indices by \(p\). There are two cases.

* If \(p=\pm1\bmod\ell\), the ring splits into \(d\) coordinates over
  \(\mathbf F_p\). The permutation \(\sigma_n\) is one cycle.
  The first coordinate determines every other one by successive \(n\)-th
  powers. At most \(p\) of \(p^d\) vectors pass.
* Otherwise the ring is the field \(\mathbf F_{p^d}\), and
  \(\sigma_n\) is the \(j\)-fold Frobenius for some \(1\le j<d\).
  Cancelling one Frobenius gives \(\alpha^r=\alpha^{p^{j-1}}\).
  The exponents differ since \(r>1\) and \(p\nmid r\). The polynomial
  has degree at most \(p^{d-1}\), so the passing fraction is at most
  \(1/p\).

Here \(p>2^{332192815/d}\) by the grid size bound. For \(k>d\), use
the strong test alone for the error estimate. Each independent round
on a uniform base in \(1,\ldots,n-1\) passes with probability at most
\(2^{1-k}\le2^{-d}\). A nonunit fails immediately. With \(s\) rounds
from the table, both \(ds\ge100\) and \(25(d+s)\ge100\). All cases
therefore give at most \(2^{-100}\) per composite.

## Sharing randomness and counting work

Draw 37 independent uniform integers of \(332192842+128\) bits. Each
position uses the first \(d\) reduced modulo \(n\) for its coefficients
and the next \(s\) reduced modulo \(n-1\) plus one for strong bases.
Since \(n<2^{332192842}\), each reduction increases individual masses
over uniform by a factor of at most \(1+2^{-128}\). The grid union bound
is \(2^{-72}(1+2^{-128})^{37}\). Label independence is unnecessary.

The replay enumerated 7,804 local vectors, checking both field cases
and lifts modulo nine. For \(m=27,\ L=5\cdot7\cdot11\cdot23\) it also
tested 192 positions with one fixed random draw per position. All
30 primes passed and all 162 composites failed. These controls use
the full cyclotomic polynomial.

At full width, explicitly storing the 37 integers takes about 1.54 GB.
One symmetric polynomial square uses \(d(d+1)/2\) coefficient products
by direct expansion, plus sums and reductions. The table reduces the
number of scalar rounds from 50 while adding the polynomial power.
The full-width runtime and a shared way to evaluate that power are open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_companion_many.py
~~~
