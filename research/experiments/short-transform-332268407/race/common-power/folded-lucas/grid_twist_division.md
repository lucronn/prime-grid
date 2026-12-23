# Removing a power of two from binary trace counts

Let \(t=2d\ge2,\ Q=2^t,\ h=2^{d+1}\). For an odd integer trace
\(Z=1\bmod4,\ |Z|<h\), put
\[
 A=h-Z,\qquad B=h+Z,\qquad n=AB=4Q-Z^2 .
\]
Select \(A=3,\ B=5\bmod8\). Write \(b(m)\) for the parity of the number
of positive divisor pairs of a nonsquare \(m\). On the ordinary curves
\(E_a:y^2+xy=x^3+a\) over \(\mathbf F_Q\), \(a\ne0\), write \(Z_a\)
for the integer trace of Frobenius. With sums in the field,
\[
 \boxed{\quad
 \sum_{Z_a=Z} a=b(A)b(B),\qquad
 \sum_{\substack{Z_a=Z\\a\ \mathrm{noncube}}} a
       = [A=3x^2\text{ for some integer } x]\, b(B).
 \quad}                                                       \tag{1}
\]
The second formula isolates the family \(B=2^{d+2}-3x^2\) for **all**
\(d\ge1\), including even \(d\). It permits every odd \(x\) with
\(3x^2<2^{d+2}\). In particular \(x\) can be divisible by three.
A positive bit allows a prime times a square. An individual primality
certificate and an efficient high-precision evaluation remain necessary.

[Replay](grid_twist_division.py) · [Cubic character argument](grid_cube_trace.md) ·
[Witt transfer](grid_igusa_witt.md)

Replacing the three-isogeny condition by [a single 13-isogeny line](grid_twist_thirteen.md#an-independent-field-calculation)
selects \(B=13x^2\). The full sum then has a closed formula.

## Dividing the class counts

Write \(w(a)=\#\{u:\operatorname{Tr}(u)=\operatorname{Tr}(a/u)=1\}\)
using the absolute binary field trace and nonzero \(u\). The
[Kloosterman formula](grid_igusa_code.md#the-coefficient) gives
\(Z_a=Q+1-4w(a)\). Pairing \(u\) with \(a/u\) leaves the fixed point
\(\sqrt a\), so \(w(a)\bmod2=\operatorname{Tr}(a)\).
For \(t\ge4\) the selected trace is \(Z=5\bmod8\). At \(t=2\)
the selected trace is \(Z=1\) with \(A=3,\ B=5\). In both cases
each selected parameter has absolute trace one.

Put \(k=v_2(t)\). A parameter of degree \(f\mid t\) has absolute
trace \((t/f)\operatorname{Tr}_{2^f/2}(a)\), so the selected orbits
all have \(t/f\) odd. Each has length \(2^k\) times an odd number,
and the sum of its elements is one. Noncube status is constant on
an orbit. The two field sums in (1) are therefore the parities of
the corresponding ordinary counts divided by **exactly \(2^k\)**.

By the [class and 3-torsion formulas](grid_cube_trace.md#classifying-the-sum-at-each-integer-trace)
these ordinary counts are
\[
 H(n)=\sum_{v^2\mid n}h(-n/v^2),\qquad
 J(n)=[3\mid n]\big(H(n)-[9\mid n]H(n/9)\big).
\]
Here \(h(-m)\) denotes the class number of discriminant \(-m\).
Indeed \(Q=1\bmod3\) for every even \(t\). A unique rational
3-isogeny line detects a noncube and occurs exactly at a repeated,
nonscalar Frobenius eigenvalue modulo three.

## The ideal of norm two

Write \(n=D s^2\) with \(D\) squarefree. Since \(D=7\bmod8\), two
splits in \(\mathcal O_K\) for \(K=\mathbf Q(\sqrt{-D})\). The element
\(\alpha=(Z+s\sqrt{-D})/2\) has norm \(2^t\) and is indivisible by
two. Thus \((\alpha)=\mathfrak p^t\) for one of the primes above two.
Its ideal class has order with 2-part exactly \(2^k\). Otherwise
\(\mathfrak p^{t/2}=(\gamma)\), giving \(\alpha=\pm\gamma^2\)
because the only units are \(\pm1\). Since the norm of \(\gamma\)
is \(2^{t/2}\), either \(h+Z\) or \(h-Z\) would be the square of
its trace. The two chosen residues exclude both possibilities.

The coprime positive factors \(A,B\) are nonsquares. Hence \(D\)
has at least two prime factors. Genus theory gives 2-rank
\(\omega(D)-1\) for the class group. Three or more primes force
\(h(-D)/2^k\) even by the order just proved. With exactly two,
write \(A=\ell u^2,\ B=p v^2\) for primes
\(\ell=3,\ p=5\bmod8\). The 2-Sylow group is cyclic. The genus
character for the discriminant factor \(p\) evaluates at
\(\mathfrak p\) as \((p/2)=-1\). Its class lies outside the squares,
hence generates the 2-primary component there. Consequently
\(h(-D)/2^k\) is odd exactly in this two-prime case.

For a prime \(r\) with \(r^j\parallel s\) the multiplier of
\(h(-D)\) in \(H(n)\) has local factor
\[
 1+\sum_{i=1}^{j}r^{i-1}\big(r-({-D}/r)\big).
\]
Its parity is one except when \(r\mid D\) and \(j\) is odd.
Thus \(H(n)/2^k\) is odd precisely when \(D=\ell p\) as above and
\(v_\ell(u),v_p(v)\) are even. This is \(b(A)b(B)=1\).

For \(J(n)\) require \(3\mid n\). At three keep only the top
conductor term, interpreted as one if \(3\nmid s\). This local
factor is odd exactly when \(3\mid D\). In the two-prime case it
forces \(\ell=3\) and removes the restriction on \(v_3(u)\).
All remaining conditions give \(b(B)=1\), proving (1).

## Two matrix products and a half-degree correction

For any positive field degree \(t\) set
\[
 R_t=\sum_{a\ne0}a\,\mathcal E(W)^{\ell_a},\qquad
 S_t=\sum_{a\ \mathrm{noncube}}a\,\mathcal E(W)^{\ell_a},
 \qquad \ell_a=-\log(\beta_a)/4 ,
\]
where \(\beta_a\) is the odd root of \(X^2-Z_aX+2^t\) and
\(\mathcal E\) is the binary Artin–Hasse exponential. Take
\(S_t=0\) for odd \(t\) since cubing permutes the field.
For the matrices \(M,N\) associated to bits zero and one,
\[
 R_t=\operatorname{tr}(MN^{t-1}),\qquad
 S_{2d}=\operatorname{tr}\left((NM)^{d-1}MN+(MN)^{d-1}M^2\right).
\]
Indeed the [source product](grid_igusa_witt.md#two-transfer-matrices)
with weight \(a\) selects residue \(2^t-2\bmod (2^t-1)\). For
\(t=2d,\ L=2^t-1\), the noncube indicator is
\(a^{L/3}+a^{2L/3}\). The two selected residues are
\(2L/3-1,\ L/3-1\), with bits from low to high
\(10(01)^{d-1},\ 00(10)^{d-1}\), respectively. Destination rows
put the low bit at the right of each matrix product. Residue zero
uses the all-zero word, including the zero-carry path for the
constant term. This covers \(R_1\) and \(S_2\).

For even \(t=2d\), \(\beta_a=Z_a-Q\bmod8\) since \(Q\) is a
multiple of four. Thus \(\ell_a\) is odd exactly on the selected
traces. On the other traces, orbits with \(t/f\) odd contribute
zero because \(\operatorname{Tr}_{2^f/2}(a)=0\). The remaining
parameters lie precisely in \(\mathbf F_{2^d}\). Their unit roots
square upon extension and their noncube flags persist, because
\(2^d+1=2\bmod3\) for even \(d\), while every base element is
a cube for odd \(d\). Over this subfield the sum with weight \(a\)
equals that with \(a^2\) by Frobenius permutation. Hence
\[
 \boxed{\quad R_{2d}+R_d^2=\sum_Z b(A)b(B)\mathcal E^{\ell_Z},
 \qquad S_{2d}+S_d^2=\sum_{x>0\ \mathrm{odd}} b(2^{d+2}-3x^2)
                \mathcal E^{\ell_{h-3x^2}} .\quad}
\]
The first sum uses selected traces and the second requires
\(3x^2<2^{d+2}\).

## Independent checks

The replay sums binary field elements in a polynomial basis and
compares all trace counts to reduced quadratic forms. It separately
factors the integer complements and powers the two matrix products
modulo \(W^{64}\) through field degree 18. The half-degree identities
passed for all nine even degrees.

| \(d\) | Selected traces | Both divisor counts odd | Triple-square hits |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 |
| 2 | 2 | 2 | 1 |
| 3 | 4 | 2 | 2 |
| 4 | 8 | 4 | 2 |
| 5 | 16 | 6 | 2 |
| 6 | 32 | 12 | 4 |
| 7 | 64 | 14 | 4 |
| 8 | 128 | 28 | 6 |
| 9 | 256 | 42 | 8 |
| Total | 511 | 111 | 30 |

These even fields contain 349,515 nonzero parameters across 1,022
integer traces. A single low-priority thread used about two CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_twist_division.py
~~~
