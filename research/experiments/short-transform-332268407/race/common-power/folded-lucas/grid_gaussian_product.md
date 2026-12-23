# A theta series for the Gaussian prime bitmap

One interval of **8,388,608 coefficients** can screen the whole
[Gaussian bitmap grid](grid_gaussian_bitmap.md) without computing
the elliptic sequence V or the product of the labels. The exact
coefficients are polynomials in 27 variables over the binary field.
Evaluating at one random point in a 128-bit field compresses the
output to 128 MiB. The probability of any false pass among primitive
composites is below \(2^{-100}\). Every prime passes at every point.
The large-index coefficient extraction remains open.

The [replay](grid_gaussian_product.py) checked an exact interval in
a reduced grid and the prime criterion on 23,831 primitive inputs.
It also verified the complete full-size list of coefficient shifts
after cyclic reduction. These experiments took 0.46 CPU seconds.

## Why only the lower levels need checking

Suppose \(N=X^2+Y^2\) is odd, nonsquare, \(X\) odd,
\(\gcd(X,Y)=1,\ s=\nu_2(Y)>0\) and \(N<2^{4(s-1)}\).
Use positive representations \(N=x^2+y^2\) with x odd. Define
\(w_j(N)\) as the parity of the number having \(\nu_2(y)=j\).
The supplied representation is at level s.

**N is prime if and only if every \(w_j(N)\) below s vanishes.**
This uses the odd-exponent pairing in the
[earlier level test](grid_parallel_sqjointlevels.md). A stronger
size bound here permits dispensing with the separate total parity.

First, every other representation has
\[
 j\le1+\tfrac14\log_2 N<s.
\]
Indeed all prime factors split in \(\mathbf Z[i]\), by primitivity.
The known representation chooses just one orientation above each
prime, with its full exponent. Any other representation results from
conjugating a subproduct, allowing arbitrary splitting of exponents.
Write the two Gaussian numbers, up to signs and conjugation, as
\((a+ib)(c+id)\) and \((a-ib)(c+id)\), with a,c odd and b,d even.
No factor is real, since that would leave the representation unchanged.
Both \(ad+bc\) and \(ad-bc\) are divisible by \(2^{\min(j,s)}\).
Thus \(2^{\min(j,s)-1}\) divides b and d, so
\(N\ge 2^{4(\min(j,s)-1)}\), proving the claim. In particular the
only high representation is the one supplied.

For a prime there is just one representation. For a composite let
\(e_p=\nu_p(N)\). The total count is \(\prod_p(e_p+1)/2\):
distribute each exponent between conjugates and identify the global
conjugation. Nonsquareness prevents fixed allocations. If the count
is even, the lower levels sum to one modulo two.

Otherwise exactly one prime p has odd exponent, \(e_p=1\bmod4\),
and \(N=p u^2\). Write \(p=a^2+b^2\), a odd, \(b>0\) even.
The representation \(u(a+ib)\) is imprimitive, so it differs from
the known one. Hence \(j_0=\nu_2(b)<s\). In fact \(w_{j_0}=1\):

* Fix the sign by taking more copies of \(a+ib\) than \(a-ib\).
  The p-part \(A+iB\) is an odd power times an odd rational integer.
  Its imaginary part has valuation \(j_0\) by the binomial expansion.
  There are \((e_p+1)/2\) choices, an odd number.
* For each such choice, pair allocations of the other primes by
  conjugation, giving \(U\pm iV\) with U odd. The two imaginary parts
  are \(BU\pm AV\). If \(\nu_2(V)<j_0\) both are below \(j_0\) at
  the same level. For \(\nu_2(V)=j_0\) both are above. For
  \(\nu_2(V)>j_0\) both lie at \(j_0\).
* The one unpaired allocation has \(V=0\). It contributes once at
  \(j_0\). This also shows that \(j_0\) is the first odd level.

For example, \(425=13^2+16^2=19^2+8^2=5^2+20^2\).
Its three levels are 4, 3 and 2, the first odd level coming from
\(17=1^2+4^2\). Primitivity matters. The prime \(4993=63^2+32^2\)
and the composite \(9\cdot4993=189^2+96^2\) have the same lone
level 5. A coordinate gcd on a passing label deals with this case.

## The finite coefficient interval

On the full grid put \(M=2^{23},\ T=2^{20},\ s=83090433\).
Take the same L, \(\beta_h=u_h+iv_h,\ d_j,\ C,\ \alpha_{h,t}\)
as in the [construction](grid_gaussian_bitmap.md#construction).
Here \(X+iY=1+L\alpha_{h,t}\) has X odd and \(\nu_2(Y)=s\)
because every \(d_j\) is even and every \(v_h\) odd. Every N is
2 modulo 3 and hence nonsquare. The bound \(N<2^{332192827}\)
places every extra level at or below 83,048,207 for primitive inputs.

Over \(\mathbf F_2\) use
\[
 \Delta(q)=\sum_{x>0,\ x\ {\rm odd}}q^{x^2},\qquad
 U f(q)=f(q^4),\qquad
 z(j)=\prod_{\ell:\,\operatorname{bit}_\ell(j)=1}z_\ell.
\]
The operator U preserves coefficients, including indeterminates.
Define
\[
 H(q)=\prod_{\ell=0}^{26}(1+z_\ell U^{2^\ell})\Delta(q)
     =\sum_{j=0}^{2^{27}-1}z(j)\Delta(q^{4^j}).
\]
For any label, the coefficient at N of \(\Delta H\) is
\(\sum_j w_j(N)z(j)\) through the indicated levels. The term
with j zero vanishes since N is odd. For every primitive label the
range includes the supplied level and every other occupied level.

Build a Laurent polynomial of shifts
\[
 B(q)=\sum_{h,t} q^{hT+t-MN_{h,t}} .
\]
Then for \(0\le h<8,\ 0\le t<T\) read
\[
      [q^{hT+t}]\,B(q)\Delta(q^M)H(q^M)+z(s).
\]
The distinct residues modulo M ensure that precisely one shift can
contribute to each slot. The addition cancels the supplied level.
After filtering out imprimitive labels, the result is the zero
polynomial exactly at primes, since every level has its own monomial.

To screen, choose independent uniform \(z_\ell\) in
\(\mathbf F_{2^{128}}\) once for the whole grid. Each nonzero
polynomial has total degree at most 27. The Schwartz–Zippel bound and
a union bound give false survival probability at most
\(27\cdot2^{23}/2^{128}<2^{-100}\). No independence between labels
is required. A nonzero answer rules out that label deterministically.
Any zero still needs the coordinate gcd and a deterministic prime
certificate when using the randomized evaluation.

## Constructing the shifts without expanding the list

Start \(G_0(x,y,z)=x\). Appending sign j in the Gaussian product gives
\[
 G_{j+1}(x,y,z)=G_j(xy^{-d_j},yx^{d_j},z)
        +z^{2^j}G_j(xy^{d_j},yx^{-d_j},z).
\]
The exponents of x and y track the real and imaginary parts of the
rotation product. The z exponent is the address. In particular
\[
 B(q)=\sum_h q^{hT-M(1+L^2 C|\beta_h|^2)}
       G_{20}(q^{-2MLu_h},q^{2MLv_h},q).
\]
This is a short substitution formula. Evaluating it recursively at
unrelated arguments can still visit one leaf per position.

For a full-size control, reduce just B modulo \(q^{3375}-1\).
There were 9,248 distinct substitution states. Directly generating
all 8,388,608 Gaussian orientations modulo 3,375 and taking their
norms gave the same 1,698 nonzero cyclic coefficients. The SHA-256
of the little-bit-first packed array is

~~~text
5a1f98849f4e81b538776a041508bbfe0268a4c97ff3e82f1b673aff48799f63
~~~

This cyclic check aliases distinct shifts. It verifies the marker
arithmetic and supplies no primality decisions.

## Independent reduced checks

Use \(L=128,\ d_0=2,\ d_1=4,\ \beta_0=i,\ \beta_1=2+i\).
Each integer in the coefficient row below packs the polynomial by
placing the coefficient of \(z(j)\) at bit j. The value 128 is
the known high level before cancellation.

| Slot | N | Coefficient | Coordinate gcd |
|---:|---:|---:|---:|
| 0 | 1,394,177 | 128 | 1 |
| 1 | 1,393,153 | 136 | 1 |
| 2 | 1,392,129 | 128 | 3 |
| 3 | 1,391,105 | 136 | 1 |
| 4 | 6,961,153 | 128 | 1 |
| 5 | 6,968,321 | 132 | 1 |
| 6 | 6,967,297 | 136 | 1 |
| 7 | 6,958,081 | 132 | 1 |

Slots 0 and 4 were prime by FLINT. The replay builds the theta series
through \(2^{23}\) and checks every odd nonsquare below this cutoff
with a primitive representation satisfying the size bound. There were
5,020 primes among 23,831 cases. All 835 composites with odd total
representation count had the predicted first odd level, verified by
independent integer factorization and a separate representation of p.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_product.py
~~~
