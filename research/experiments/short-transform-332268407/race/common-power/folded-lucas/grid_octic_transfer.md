# A level-21 coefficient and the width of a binary transfer

For a single [octic candidate](grid_octic.md) the unshifted
[divisor sum](grid_octic_shift.md) equals a coefficient of a product
of two binary theta series, divided by \(-6\). A six-coefficient
check proves the identity at every size.

There is an obstruction to extracting that coefficient by scanning
the binary digits of the index with small matrices. On the progression
defined below, even a position-dependent linear transfer for its
residue modulo 64 needs width greater than **\(2^{16210572}\)**.
This bound includes the [25,313,518 trial checks](grid_octic_layers.md)
used on the octic family. It also holds for the original sum modulo
32 and its derivative modulo two. The [replay](grid_octic_transfer.py)
checks the constants, counts the screen primes and verifies a smaller
matrix with direct divisor sums.

The bound concerns algorithms correct on an entire progression with
the specified tests. It leaves open an algorithm that uses the full
polynomial \(F(2^R v)\), its factor restrictions, or the much shorter
input \(v\). The prime statuses at the surviving positions remain open.

## A coefficient from two quadratic forms

For a single index \(n\), abbreviate the case \(M=G=n\) by
\[
 C_n(z)=\sum_{d\mid n}\beta(d)d z^{\nu_2(\tau(d))},\qquad
 \alpha(d)=(d/3),\quad \beta(d)=(d/7),\quad \chi=\alpha\beta .
\]
Here \(\tau(d)\) is the positive divisor count. Define
\[
 A(n)=\sum_{d\mid n}\chi(d)d,\qquad
 \theta_D=\sum_{x,y\in\mathbf Z}q^{x^2+xy+(D+1)y^2/4},\qquad
 B=\theta_3\theta_7.
\]
Every possible prime divisor of an octic label is \(1\bmod3\), so
\(A(N_v)=C_{N_v}(1)\). The norm \(N_v=X^2+3Y^2\) already gives one
representation in the first theta factor, at \(x=X-Y,y=2Y\).

The two theta factors are weight-one forms of levels 3 and 7 with
characters \(\alpha,\beta\), by the binary theta transformation law.
For primitive characters \(\rho,\psi\) with \(\rho\psi=\chi\) and
product of conductors 21, write
\[
 E_{\rho,\psi}=c_0+\sum_{n\ge1}\sum_{d\mid n}\rho(n/d)\psi(d)d q^n .
\]
These weight-two Eisenstein series and \(B\) lie in
\(M_2(\Gamma_0(21),\chi)\). The constant term is zero except for
\(E_{1,\chi}\), where it is \(L(-1,\chi)/2=-2\), since
\(\sum_{i=1}^{21}\chi(i)i^2=168\). We obtain
\[
 2B=-E_{1,\chi}+21E_{\chi,1}+3E_{\alpha,\beta}-7E_{\beta,\alpha}.
\]
Indeed the index is 32 and the Sturm bound is \(\lfloor 64/12\rfloor=5\).
The two sides through degree five are \(2(1,8,16,30,24,72)\).
For \(n=19\bmod21\), we have \(\alpha(n)=1,\ \beta(n)=-1\).
The four Eisenstein coefficients in order are \(A,-A,A,-A\).
This proves
\[
 [q^n] B=-6A(n),\qquad [q^{N_v}]B=-6C_{N_v}(1).
\]
The replay also checked 8,193 coefficients by separate lattice and
Lambert sums, including 1,170 positive terms in the specified classes.

## The larger domain and the model of computation

Set \(T=332192809,\ k=3R+3=124572225\). Consider **all** integers
\[
 2^{T+3.7}<n<2^{T+19.81},\qquad
 \nu_2(n-1)=k,\qquad n=19\bmod21.
\]
Require in addition that \(q\nmid n\) for each prime \(q>7\) at most
4,278,059,520 in class 1 or 7 modulo 48. Denote this list by
\(\mathcal Q\). All surviving octic candidates satisfy the conditions.
Other integers in the domain can have prime components in different
classes and can fail to be octic values. The equality \(A=C_n(1)\)
is used only on the actual octic family.

A width-\(w\) transfer reads the binary digits in order, from either
end, with a fixed starting vector, a matrix per digit and position,
and a final linear output. Pad with leading zeros. Use integer matrices
or matrices modulo the requested power of two. At a cut separating high
and low words the output factors as a sum of at most \(w\) products of a
function of the high word and a function of the low word. The proof
works for this latter, more general guarantee. It applies separately
to \(C_n(1)\bmod32,\ A(n)\bmod32,\ C'_n(1)\bmod2\), and
\([q^n]B\bmod64\). It also applies when the common low \(k\) digits
are removed and the transfer reads \((n-1)/2^k\).

## Constructing many distinct rows and columns

Use the prime \(p=4294967857\), above the screen, with
\(p=49\bmod96,\ p=5\bmod7\). In particular
\(\nu_2(p-1)=4\) and \(\alpha(p)=1,\ \beta(p)=-1\). Put
\[
 m=41524168,\quad H=2^m,\quad D=2^{k+m}.
\]
Choose \(0<a<2^{k-1}\) with \(pa^2=1\bmod2^k\). This exists
because \(p=1\bmod8\), by the odd square criterion modulo powers
of two. For \(H\le t<2H\) let
\[
 x_t=a+2^{k-1}t,\qquad n_t=p x_t^2.
\]
The diagonal \(n_t\) lies between \(2^{T+7}\) and \(2^{T+10}\).
The parity of \((n_t-1)/2^k\) changes with \(t\bmod2\), since
the linear coefficient is \(pa\) and the quadratic coefficient
is \(2^{k-2}p\). Requiring odd parity and \(x_t=1\bmod21\)
therefore selects one class modulo 42, containing \(J>H/43\) terms.

Discard any term with \(x_t\) divisible by \(p\) or a screen prime.
For each such prime \(q\) the progression loses at most \(J/q+1\).
The full reciprocal sum is below \(5/6\), since even including
composites in these two classes gives at most
\[
 \frac{2}{48}\sum_{j=1}^{\lfloor p/48\rfloor}\frac1j
 \le\frac{1+27\log 2}{24}<\frac56 .
\]
As \(J>42(|\mathcal Q|+1)\), more than \(J/7>2^{m-9}\)
diagonals remain.

Write \(n_t=b_tD+c_t\) with \(0\le c_t<D\). Distinct \(t,u\)
give \(\nu_2(n_t-n_u)=k+\nu_2(t-u)<k+m\), using
\(\nu_2(x_t+x_u)=1\). The low words are distinct. Keep a largest
class of low words modulo \(21p^2<2^{69}\), leaving more than
\(2^{m-78}\) indices. Form the splices \(n_{ij}=b_iD+c_j\).
Each differs from \(n_i\) by less than \(D\). They remain in the
size window and have the required low bits and residue modulo 21.
In each splice \(p\) divides exactly once. Furthermore
\[
 n_{ij}/p\text{ is square}\quad\Longleftrightarrow\quad i=j.
\]
The gap to either neighboring multiple \(p(x_i\pm1)^2\) is at least
\(p(2x_i-1)>D\). This also shows that the high words are distinct.

## The low bits on the splices

Write \(n=pr\) for a splice. Multiplicativity and the product rule give
\[
 C_n(1)=(1-p)C_r(1),\qquad
 C'_n(1)=-pC_r(1)+(1-p)C'_r(1),\qquad A(n)=(1-p)A(r).
\]
The odd integer \(r\) is prime to 21. Thus \(C_r(1)\) and \(A(r)\)
both reduce to \(\tau(r)\bmod2\), which is one precisely on squares.
Consequently the splice matrices of \(C_n(1)\) and \(A(n)\) equal
16 times the identity modulo 32, the matrix of \(C'_n(1)\) is the
identity modulo two, and that of \([q^n]B\) is 32 times the identity
modulo 64.

## Allowing arbitrary answers at failed screen positions

The transfer only has to give those residues at splices that pass
the screen. Lift the high and low factors of its output to integers.
For each \(q\in\mathcal Q\) multiply the entries pointwise by
\[
 Z^{(b_iD\bmod q)}-Z^{(-c_j\bmod q)}
\]
in the polynomial ring \(\mathbf Z[Z]\), with least nonnegative
exponents. This kills precisely the splices failing that test.
On every diagonal its reduction modulo two is a nonzero polynomial.
Each multiplier is a difference of a row function and a column
function, so it increases the number of separated products by a
factor of at most two.

Divide the resulting matrix by 16, 1 or 32 respectively for the
three output scales above. The entries remain integral polynomials
and reduction modulo two gives a diagonal matrix with nonzero
diagonal in \(\mathbf F_2[Z]\). Its determinant is therefore
nonzero also over \(\mathbf Q(Z)\). The width must satisfy
\[
  w\,2^{|\mathcal Q|}>2^{m-78},\qquad
  \boxed{w>2^{41524168-78-25313518}=2^{16210572}}.
\]
This is a lower bound for separated linear output. General nonlinear
computation and other representations of the input are outside it.

## Replay

A segmented sieve independently counted 12,655,643 tested primes in
class 1 and 12,657,875 in class 7. For a small matrix the replay uses
\(p=241,\ k=4,\ m=31\), choosing low words directly and lifting the
quadratic congruence in \(t\). All 256 entries of a 16-by-16 matrix
agreed with explicit ordinary divisor sums. Eight off-diagonal
entries failed one or more of the four scaled trial checks.
The scaled matrix illustrates the splice and masking identities.
The large parameter counts use the inequalities above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_transfer.py
~~~
