# What the Lambert rows can recover on the disk

The first one, two and three scales each have short exact formulas.
The first formula matched all 103 reduced labels tested. The direct
scale product took 0.024 ms, compared with 26.205 ms to form the
Lambert quotient from precomputed strips. On a separate check,
prime 65,537 and squarefree composite 60,977 give identical bits
in **all 273 initial Lambert rows**.

The global obstruction below applies to the **unbounded** continuation
of the progression. A special identity on the finite prize window
could still exist. In particular the known finite cutoff depends on
the window's upper bound.

[Replay](grid_parallel_pelldisklambdaS.py) ·
[Lambert coefficient bound](grid_parallel_pelldisklambdaR.md) ·
[Direct products and cutoff](grid_parallel_pelldiskprune.md)

## Short sums at low scales

Use binary coefficients and write
\(\Delta=\sum_{a>0,\ a\ {\rm odd}}z^{a^2}\).
The labels \(N=K+B(1+15t)\) are 17 modulo 240, hence nonsquares.
Put \(k_j=1+8\cdot4^j\) and \(p_j(N)=[z^N]\Delta^{k_j}\).
This counts positive odd solutions of \(N=a^2+8\cdot4^jb^2\)
modulo two. The XOR over j is the raw mark, equal to one at every
prime and at some composites. [Parity proof](grid_parallel_pelldisklog.md#compressing-the-marks)

For \(R_n=[X^n]\theta F/F\) retain only powers of \(\Delta\) whose
exponents exceed one and equal 1 modulo 8. All other terms give zero
at these N. The retained exponents at the relevant rows are

| n | Exponents |
|---:|---|
| 18 | 9 |
| 34 | 17 |
| 66 | 9, 17, 33 |
| 68 | 9, 17, 25, 33 |
| 221 | 9, 17, 81 |
| 258 | 9, 25, 81, 129 |

In particular \(\sum_{j=0}^Jp_j(N)=[z^N]\sum_{n\in I_J}R_n\) for
\(I_0=\{18\},\ I_1=\{34,66\},\ I_2=\{68,221,258\}\).
The replay uses the degree bound to generate these rows exactly.
It also evaluates \(R_{18}\) directly from \(\theta F=FR\) through
\(z^{24497}\), with the existing length-64 strip generator.
Including strip setup took 133.412 ms. Times are medians of three
single-thread CPU runs on \(N=17+240t,\ 0\le t<103\).

## Finite collision and rank checks

For each progression, form the 64 columns \([z^N]\Delta^{1+8i}\),
\(1\le i\le64\), by ordinary binary shifts in the variable
\(q=z^8\). Each step multiplies by \(q\psi(q^8)\), starting from
\(\psi(q)=\sum_{r\ge0}q^{r(r+1)/2}\) after removing z.

| B | K | Labels | Primes | Marks | Column rank | With mark |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 1 | 512 | 178 | 197 | 64 | 65 |
| 256 | 1 | 128 | 43 | 47 | 64 | 65 |
| 256 | 241 | 128 | 46 | 48 | 64 | 65 |

The mark came from literal \(x^2+y^2\) counts with x odd and both
coordinates positive. Clearing nonsquarefree labels agreed with
both the progression sieve and FLINT. The four columns at
\(i=1,4,16,64\) matched the independent scale products.
The rank increase rules out any XOR of rows \(R_1,\ldots,R_{1041}\)
for the full mark on each test grid. Indeed the next possible
projected exponent is 521, which first becomes eligible at row
1,042 by the degree bound.

On the first grid the two labels 65,537 and 60,977 both give
0x4c40 across the first 16 columns, with the first bit least
significant. The next possible projected exponent is 137.
Therefore any function of the first 273 row bits alone returns
the same answer for those labels. Prime 26,177 and squarefree
composite 8,897 both give zero through row 145.

## Linear identities on a complete progression

Let \(M\) be divisible by eight and let \(c\equiv1\bmod8\) be a
unit modulo M. For the disk take \(M=15B,\ c=K+B\). Every nonzero
finite binary sum f of \(\Delta^k\) for \(k>1,\ k\equiv1\bmod8\)
has \([z^N]f=1\) for infinitely many squarefree composite
\(N\equiv c\bmod M\).

Indeed write f in the Nicolas–Serre basis \(m(a,b)\) of odd powers
of \(\Delta\). The operators \(x=T_3,\ y=T_5\) lower the first and
second index by one, respectively, killing a term when the index
would turn negative. Choose a nonzero coefficient with maximal
\(a+b\). Then \(x^ay^bf=\Delta\). Here \(a+b>0\) since f is
independent of \(\Delta\). Moreover \(3^a5^b=1\bmod8\), since
\(T_p\) multiplies the residue of the support by p. Thus both
a and b are even. [Nicolas and Serre, Theorem 6.1 and §7](https://arxiv.org/abs/1204.1039)

Choose \(a\) distinct primes 3 modulo 8 and \(b\) distinct primes 5
modulo 8. Their product can be prescribed modulo M. Pick all but
the last coprime to M, then choose the last in the required unit
class by Dirichlet's theorem. The required residue modulo 8 is
automatic. Each \(T_p\) equals x or y respectively times a unit
with constant one. The product on f is therefore \(\Delta\), since
any additional degree kills it. For distinct primes the coefficient
at z of this Hecke product equals \([z^N]f\) with N their product.
Varying the last prime gives infinitely many witnesses.

The true mark vanishes on every such composite. The zero polynomial
fails on primes. Thus no finite XOR of Lambert rows gives the full
mark over the whole progression. Also, any XOR computing the scales
through J needs a row index at least \(2k_J\). Below that threshold
the term \(\Delta^{k_J}\) is missing, and the difference has a
squarefree witness. The three short sums attain this bound.

## A common zero vector for primes and composites

For the actual disk \(B=2^m,\ K=1+2^qZ\), with Z odd,
\(m=332192808,\ q=330095656\). Let \(r=2^{q-2}\).
For infinitely many primes on the unbounded progression, all
coefficients \([z^N]\Delta^k,\ 1\le k\le r\), vanish together.
The same holds for infinitely many squarefree composites. Consequently
even an arbitrary function of the bits of \(R_1,\ldots,R_{2r-1}\)
alone cannot separate primes from composites on the whole progression.

For the composite witnesses, choose r distinct odd primes whose
product is c modulo M as above, all 1 modulo 8. On odd powers every
odd-prime Hecke action lowers the degree by at least two. Even powers
are supported at even indices. [Nicolas and Serre, equation (7)](https://arxiv.org/abs/1204.1036)

For the prime witnesses, lift the powers to weight \(12r\) as
\(\Delta_{\rm classical}^k E_4^{3(r-k)}\), reducing to \(\Delta^k\).
On this level-one cusp space use the lattice of integral 2-adic
Fourier expansions. For a Galois element g let \(C(g)\) act diagonally
in the normalized eigenbasis with entries the traces of Deligne's
2-adic representations. Use the Frobenius convention
\(C({\rm Frob}_p)=T_p\) for odd p. These trace operators preserve the
lattice by continuity, density of Frobenius conjugacy classes and
closedness of the lattice. The two-dimensional trace identity gives
\[
 C(g^2)=C(g)^2-2\chi_2(g)^{12r-1}I,
\]
where \(\chi_2\) is cyclotomic. Hence
\(C(g^r)\equiv C(g)^r\bmod2\) by repeated squaring.
[Deligne, Séminaire Bourbaki 355](https://www.numdam.org/item/SB_1968-1969__11__139_0/)

Choose an odd u so that \(5^{ur}=K\bmod B\),
possible since 5 generates the units 1 modulo 4 and
\(v_2(5^{2^i}-1)=i+2\). Take a prime \(\ell=5^u\bmod B\)
outside \(2,3,5\). Then \(g={\rm Frob}_\ell^r\) has
\(C(g)\equiv T_\ell^r\bmod2\)
and cyclotomic action K modulo B. Reduction of C modulo two is
continuous with finite image, so factors through a finite Galois
quotient unramified outside 2, enlarged to include the B-th roots
of unity. Its field intersects \(\mathbf Q(\zeta_{15})\) trivially,
since the intersection would be unramified at every finite prime.
Thus we can also prescribe the action \(c\bmod15\) independently.
Chebotarev supplies infinitely many primes with both actions.
Their \(T_p\) kill all the odd powers in the list modulo two.
Taking the coefficient at z gives the claimed zero vector.
[Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf)

The retained scales end at \(k=1+2^{166096413}<r\). By the
finite cutoff their XOR is one at every prime in the prize window,
so these common-zero prime witnesses necessarily lie beyond that
window. The argument gives neither a finite-window lower bound nor
a timing estimate for extracting selected coefficients.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldisklambdaS.py
~~~
