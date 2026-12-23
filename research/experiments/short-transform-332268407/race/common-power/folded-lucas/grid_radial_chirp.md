# Sharing the Proth grid’s product across 67,108,864 addresses

The grid’s spacing turns the last product in a batch of Proth tests into
**8,192 evaluations of one polynomial of degree 8,192**. One convolution
does all the evaluations. At a 40-bit control modulus the calculation
covered all 67,108,864 addresses, including a check of every block by a
second evaluation method. On a 262,144-address prefix the direct Python
loop took 41.3 ms and the FLINT polynomial method took 2.72 ms.

The common modular power and the size of the selected modulus still
dominate the prize search. The control uses known small primes for its
modulus. The [4,788,964 surviving labels](grid_radial.md) would require
over **198 TB for one full-width residue**. Their [86-bit root count](grid_radial_trace.md)
remains unknown. [Replay](grid_radial_chirp.py)

## A product that works for any selection

Let \(m=332192807,\ N=2^{26},\ h_t=2+3t,\ n_t=1+2^m h_t\)
for \(0\le t<N\). Take any subset of the labels and write \(P\) for
their product. Define
\[
  X=3^{2^{m-1}},\qquad
  A(X)=\prod_{t=0}^{N-1}(1+X^{2+3t}).
\]
The product always uses the full progression. Its modulus selects
the labels of interest. Then
\[
  \gcd(P,A(X))=\prod_{t\,\mathrm{selected},\ n_t\ \mathrm{prime}} n_t .
\]

For a prime label p we have \(p=5\bmod12\), so quadratic reciprocity
gives \((3/p)=-1\). Euler’s criterion makes its own factor
\(1+3^{(p-1)/2}\) zero modulo p.

For a composite label, no prime divisor \(\ell\) can be one modulo
\(2^m\). Otherwise its cofactor is too, forcing the label to be at
least \((1+2^m)^2\), whereas \(h_t<2^m\). Every label is coprime to
six. The order of 3 modulo \(\ell\) divides \(\ell-1\), whose
two-part is at most \(2^{m-1}\). Hence X has odd order modulo
\(\ell\), and **every** factor of \(A(X)\) is nonzero there. This
handles repeated prime factors and shared divisors of composite labels.

In particular the residue of A modulo P determines the original
weighted count if the selected labels are available. In the product
formula for that count, include \(1+2^d(3n_t+1)\) exactly for the
labels with \(A=0\bmod n_t\). The gcd already gives the product of the
prime labels before this step. A proposed prime still needs its own
independent [Proth verification](proth_eta.md).

## Evaluation by blocks

Use \(b=8192\), so \(N=b^2\). All the following calculations take
place modulo the chosen modulus. Put \(q=X^3,\ w=q^b\) and construct
\[
  f(Z)=\prod_{r=0}^{b-1}(1+X^2q^rZ)=\sum_{j=0}^b f_j Z^j .
\]
Writing \(t=bk+r\) shows that \(A(X)=\prod_{k=0}^{b-1} f(w^k)\).
A balanced product tree builds f. Geometric evaluation uses the
quadratic exponents of the chirp transform.

Put \(\tau(j)=j(j-1)/2,\ e=\tau(b+1)\). Convolve the two lists
\[
  U_j=f_j w^{\tau(j+1)}\quad(0\le j\le b),\qquad
  V_\ell=w^{e-\tau(\ell)}\quad(-b\le\ell<b).
\]
With V stored starting at index zero, coefficient \(b+k\) of their
ordinary product is
\[
  \sum_{j=0}^b U_j V_{k-j}=w^{e-\tau(k)} f(w^k),
\]
because \(\tau(k-j)=\tau(k)+\tau(j+1)-kj\).
The offset e makes every exponent nonnegative. The product of these
b coefficients equals \(A(X)w^{be-\binom b3}\). Since X is a unit
modulo P, this scale can be removed with one modular inverse or left
in place for the gcd. No differences of evaluation points are inverted.
The formula therefore works even when such differences share factors
with P.

If \(\mathcal M(b)\) is polynomial multiplication cost over the chosen
ring, the tree costs \(O(\mathcal M(b)\log b)\) and the convolution
\(O(\mathcal M(b))\). The replay uses \(O(b\log b)\) ring operations
for chirp powers and \(O(b)\) for the last product. A direct traversal
updates the geometric term and multiplies the running product at each
of the \(b^2\) addresses.

## Where the expense remains

The reduction starts **after** obtaining \(X\bmod P\). Ordinary
powering takes 332,192,806 squarings at that modulus. The full survivor
product has more than \(4788964\cdot332192807=1590859393781948\)
bits. At this width a dense array of 8,192 residues would take over
1.62 decimal exabytes. Smaller selections reduce each residue’s width
and require further queries. The polynomial calculation also precedes
extraction of the selected hits. The timing below covers the shared
address calculation only.

## Checks

* In 140 checks over seven small modular rings the scaled convolution matched
  term-by-term products, including cases with nonunit X.
* On 12 grids with \(m=9,13,17,21\) and \(b=2,4,8\), the ordinary
  product and chirp product agreed modulo the product of the labels.
  The gcd agreed with the prime product on each grid. The viewer’s
  progression sieve, FLINT, individual Proth tests and divisibility
  by the shared product agreed on all 336 appearances, including 75
  primes. The shorter grids repeat prefixes of the longer ones.
* For \(m=13,\ d=9\) the 16-address product used only the first eight
  labels in its modulus. The count recovered from this result agreed
  with the separately enumerated local weighted counts for all 256
  subsets of those labels.
* At the prize exponent, the [known divisor](grid_radial.md)
  \(p=17953674001\) of the label at \(t=2358003\) supplies a
  control modulus \(M=5\cdot7\cdot p=628378590035\).
  Reducing \(2^{m-1}\) modulo \(\operatorname{lcm}(4,6,p-1)\)
  gives \(X\bmod M=504588479686\). This shortcut uses the given
  factorization of M. The address product was
  \(625370952056\bmod M\), coprime to M as predicted.
  FLINT’s general multipoint evaluation checked all 8,192 block
  values. Literal multiplication also checked the first, middle and
  last blocks. Building the polynomial, computing the chirp and
  checking all block values by multipoint evaluation took 0.096 CPU
  seconds on one run. The prefix timings above are medians of three
  runs at this same modulus with \(b=512\) and the same X.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_chirp.py
~~~
