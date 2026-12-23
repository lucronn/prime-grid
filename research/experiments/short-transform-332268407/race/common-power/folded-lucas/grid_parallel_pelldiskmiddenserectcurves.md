# Can a polynomial curve split many grid labels at once?

All **5,776,044** [survivors at the prior checkpoint](grid_parallel_pelldiskmiddenserectspot.md)
satisfy the coprimality condition below. Two classes of proposed
substitutions through these points give irreducible polynomials.

* Every nonconstant rational Laurent monomial, of any degree in any number of
  variables, through even one survivor at nonzero rational parameter
  values. This covers geometric rows,
  columns and diagonals.
* Every polynomial curve of degree \(1,2,3,4,8,16,32,64,128\) in the
  fourth-root coordinate below, through at least \(d+1\) grid values at
  distinct unsigned 26-bit parameters. For degree three at least one
  of those values must survive the coprimality screen. A separate
  leading-coefficient test covers other degrees through 128.

This rules out obtaining a pair of nonconstant rational polynomial
factors valid along the entire curve. Individual values can still be
composite. Congruence rules, such as the [periodic bands](grid_parallel_pelldiskmiddenserectclass.md),
can still eliminate many of them. This check removed zero labels.

[One-thread replay](grid_parallel_pelldiskmiddenserectcurves.py) ·
[Original coordinates](grid_parallel_pelldiskmiddenserectangle.md)

## Passing to the fourth-root coordinate

Write
\[
  V=2^{41524101}3^{26198791},\quad u_{ij}=2^i3^j,\quad
  n_{ij}=1+12(Vu_{ij})^4,\qquad 0\le i,j<8192.
\]
The [initial screen](grid_parallel_pelldiskmiddenserectangle.md#the-screen)
removes any point failing
\[
 \gcd(83048203+2i,\ 104795165+4j)=1.
\]
A failure gives a sum of odd powers with a common odd prime exponent.
The replay verified coprimality on the latest mask using blocks of
128 rows.

Let \(\beta^4=-12\), \(K=\mathbb Q(\beta)\) and
\(E=\mathbb Q(\beta^2)=\mathbb Q(\sqrt{-3})\).
The polynomial of \(\beta\) is Eisenstein at three. There is a
unique prime over each of two and three in K. At three the ramification
index is four. At two, E is unramified quadratic since the third roots
of unity have irreducible quadratic polynomial modulo two. Adjoining
\(\beta\) with \(\beta^2=2\sqrt{-3}\) is Eisenstein there, so the
ramification index at two is two. Normalize the valuations to
\[
  \nu_2(\beta)=\nu_3(\beta)=1,\qquad
  \nu_2(2)=2,\quad \nu_3(3)=4 .
\]
In particular \(\nu_2(\beta V)=83048203\) and
\(\nu_3(\beta V)=104795165\). Write these two numbers as x and y.

For nonconstant \(h\in\mathbb Q[T]\) of degree d, irreducibility of
\(1+12(Vh)^4\) follows from irreducibility of
\[
                     h(T)-1/(\beta V)
\]
over K. Indeed a root of this equation already generates K inside
its field over the rationals. Its degree over the rationals is then
\(4d\), the full degree of the composed polynomial.

## All monomial directions

Take \(h=c\prod X_j^{m_j}\), where c is a nonzero rational and
the exponents are integers, at least one nonzero. An invertible
integer change of Laurent variables reduces the exponent vector
to \((d,0,\ldots,0)\) with \(d=\gcd_j|m_j|\), by the Euclidean
algorithm. For a root of \(T^d=1/(\beta Vc)\), each valuation equals
\(-\nu_p(\beta Vc)/d\). The degree of any factor over K is a
multiple of the reduced denominator, by taking the valuation of its
constant term after making it monic.

If a rational nonzero specialization gives a survivor \(u_{ij}\),
then modulo d the two numerators agree up to sign with \(x+2i\)
and \(y+4j\). These are coprime, so the least common multiple of
the two denominators is d. The binomial is irreducible over K.
Extra independent Laurent variables preserve irreducibility.
In particular a direction \((r,s)\) through a survivor has
\(u_{i+rm,j+sm}=u_{ij}(2^r3^s)^m\). Choosing a rational base
that turns the ratio into any perfect power still gives the same
obstruction.

## The leading coefficient test for curves

Suppose \(h(t_\ell)=u_{i_\ell j_\ell}\) for \(d+1\) distinct integers
\(0\le t_\ell<2^{26}\) and \(1\le d\le128\). Write \(h=H/L\)
with \(H\in\mathbb Z[T]\), \(L>0\) integral. We may take L to be
the absolute product of all pairwise differences of the parameters.
Lagrange interpolation gives
\[
  L,\ \max_j |H_j| < 2^{240000}.
\]
Indeed \(u_{ij}\le6^{8191}<2^{21174}\). The product of d linear
terms in each numerator has sum of absolute coefficients at most
\(2^{26d}\). Including L and \(d+1\) terms gives the exponent bound
\(26d(d+1)/2+21174+26d+8\le239166\).

Put \(c=H_d\). After substituting \(X=cT\), use the monic equation
\[
 c^{d-1}H(X/c)=\frac{Lc^{d-1}}{\beta V}.
\]
The right side has valuations \(-m_2,-m_3\) with
\[
   m_2=x-2v_2(Lc^{d-1}),\qquad
   m_3=y-4v_3(Lc^{d-1}).
\]
Both are positive by the height bounds. Here \(v_p\) is the ordinary
valuation on rationals. Every root must have valuation \(-m_p/d\),
since for negative valuation the leading term dominates all the
lower terms. Thus irreducibility follows whenever
\[
 \boxed{\gcd\big(d,\ x+2v_2(h_d),\ y+4v_3(h_d)\big)=1.}
\]
This is \(\gcd(d,m_2,m_3)=1\) written using the original leading
coefficient. Both numerators are odd, settling every indicated
power of two.

## Why an exceptional cubic still cannot split

A reducible cubic over K has a root there. Suppose such a root exists.
For \(H(T)=cT^3+eT^2+fT+g\), set \(X=3cT+e\). The root satisfies
\[
 X^3+P X+Q=F,\qquad
 P=9cf-3e^2,\quad Q=27c^2 g-9cef+2e^3,\quad
 F=\frac{C}{\beta V},\quad C=27Lc^2.
\]
The integers \(P,Q,C\) have absolute values below \(2^{720006}\).
Write \(-s_p=\nu_p(F)\), giving
\(s_2\ge81608191,\ 0<s_3\le104795165\).
Thus \(\nu_p(X)=-s_p/3\) for these two primes. Everywhere else X
is integral. Under every complex embedding, \(|F|<1\) and the monic
root bound gives \(|X|<2^{720008}\).

### The trace vanishes

Let \(\sigma\) take \(\beta\) to \(-\beta\) over E, let
\(Y=\sigma X\), and put \(S=X+Y\in E\). Adding the two equations gives
\[
 S(X^2-XY+Y^2+P)=-2Q .
\]
At two, \(Y/X\) reduces to one. Indeed remove the power of the
uniformizer \(\beta\) from X. The involution acts trivially on the
residue field and the remaining sign reduces to one. Hence the
second factor above has valuation \(2\nu_2(X)\), and
\(\nu_2(S)\ge2s_2/3\). Also \(\nu_3(S)\ge-s_3/3\).

For \(z\in E^\times\) the rational norm has
\(v_2(N_E z)=\nu_2(z)\) and \(v_3(N_E z)=\nu_3(z)/2\), from the
ramification indices. If S were nonzero, integrality outside two
and three would give
\[
 \log_2 |N_E S|\ \ge\ 2s_2/3-(s_3/6)\log_2 3
                   \ >\ 26000000 .
\]
But \(|S|<2^{720009}\) in both embeddings. Therefore \(S=0\)
and \(Q=0\).

### The linear coefficient vanishes

Now \(Y=-X\) and \(Z=X^3/F\in E\). Its valuations at two and
three are zero. At every other prime of K,
\(X(X^2+P)=F\) gives \(0\le\nu(X)\le\nu(C)\), so
\[
               -\nu(C)\le\nu(Z)\le2\nu(C).
\]
Consequently \(CZ\) is integral and \(C^2/Z\) is integral.
Since E is imaginary quadratic and \(C^2/Z\ne0\), this implies
\(|Z|\le C^2\). The algebraic integer \(W=C(Z-1)\) thus has
\(|W|\le |C|(C^2+1)\). Also \(Z-1=-PX/F\), so
\(\nu_2(W)\ge2s_2/3\). A nonzero W would have norm at least
\(2^{54405460}\) and below \(2^{4320038}\). This forces \(W=0\)
and hence \(P=0\).

The polynomial identity reduces to \(27c^2H(T)=(3cT+e)^3\),
and the assumed root satisfies \(X^3=F\). Therefore at a screened
point \(t_\ell\),
\[
       \beta V h(t_\ell)=\left(\frac{3ct_\ell+e}{X}\right)^3 .
\]
Both valuations of the left side would be divisible by three,
contradicting coprimality. This settles the cubic even when the
leading coefficient test is inconclusive.

## Independent polynomial checks

For a reduced scale \(V'=2^{90}3^{91}\), the valuation pair
\((181,365)\) agrees with \((x,y)\) modulo three. In the 70-by-54
patch take the 16 smallest surviving \(u_{ij}\) also satisfying
\(\gcd(181+2i,365+4j)=1\). Interpolate every ordered-by-size
four-element subset at \(0,1,2,3\). FLINT found all **1,820**
compositions irreducible over the rationals. In **232** cases both
valuation numerators were divisible by three.

For example, the surviving addresses \((5,1),(2,7),(4,6),(15,1)\)
give the values \(96,8748,11664,98304\) and
\[
 h(T)=14910T^3-47598T^2+41340T+96 .
\]
The leading coefficient has valuation one at both two and three,
so this is an exceptional cubic at either scale.

As controls, \(h=6(T+s)^3\) for \(s=0,1,2,3\) gives
\[
       1+12(V'h)^4=1+\big(2^{122}3^{123}(T+s)^4\big)^3 .
\]
Each split into three quartics. Adding one to h made each composition
irreducible. The four tests \(h=1+T^d\) for \(d=1,2,4,8\) were also
irreducible. A full replay took 0.95 CPU seconds after imports.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectcurves.py
~~~
