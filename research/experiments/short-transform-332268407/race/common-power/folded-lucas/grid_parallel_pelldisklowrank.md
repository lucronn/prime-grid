# Conjugate orders and the rank of the disk coefficients

In the [binary basis](grid_parallel_pelldiskmix.md) at level h, let
\(L=2^h\) and let \(C_s(t)\) be the coefficient of the product with
bit mask s. The rank here is the binary linear dimension of the
polynomials \(C_s\), equivalently the rank of their coefficient matrix.
For \(h\ge128\) the following lower bounds hold.

| Scales included | Rank at least |
|---|---:|
| Every j with \(8\cdot4^j\le L/h\), with any additional finite set | \(L/(80h^4)\) |
| Scale zero alone | \(L/(4000h^4)\) |

At \(h=166096417\) the [surviving prefix](grid_parallel_pelldiskprune.md)
satisfies the first condition, since its first omitted weight is \(L/4\).
Thus the rank exceeds **\(2^{166096301}\)**. Even a minimal exact
decomposition of the full table into binary rank-one terms would
need more than that many terms. The argument leaves open an implicit
calculation restricted to the requested coefficients.

## The orders at zero

Use the [scalar tower](grid_parallel_pelldisklowlog.md) with
\(t=\Delta(z)\), and put
\[
 G_S(t)=\sum_{j\in S} t^{1+8\cdot4^j},\qquad
 R_{h,S}=\sum_{0\le s<L} C_s(t)\,\mathcal B_s,\qquad
 \mathcal B_s=\prod_{i:\ s_i=1} B_i .
\]
Here S is a nonempty finite set of scales. Write \(\Pi_r\) for
projection to exponents r modulo \(8L\) in z. The conjugates of
\(R_{h,S}^{8L}\) are \(\Pi_{b^2}G_S/\Pi_{b^2}t\), indexed by
\(b=2k+1\) for \(0\le k<L\). Write \(v_k\) for order in z
after the corresponding automorphism of the cyclic field.
Since t starts with z, \(v_k(C_s)\) is the ordinary order in t
and is independent of k.

Let \(Y_j=\sum_{a\in\mathbb Z,\ a\equiv1\bmod 2^j}z^{a^2}\).
For a bit \(i<h\) set \(M_i=2^{i+3}\). The
[scalar identities](grid_parallel_pelldisklowlog.md#two-scalar-updates)
give
\[
 B_i^{2M_i}=t^{M_i}\frac{Y_{i+2}+Y_{i+3}}{Y_{i+3}}.
\]
At k the denominator has order \(r_i^2\), where
\(r_i=\min(\pm b\bmod M_i)\) is the smaller nonnegative residue.
The numerator in the fraction is the other lift of the root class,
of order \((M_i/2-r_i)^2\). Therefore
\[
 v_k(B_i)=2^i-\min\big(k\bmod 2^{i+2},\,(-1-k)\bmod 2^{i+2}\big).
\]

For \(g(I)=I\mathbin{\rm XOR}\lfloor I/2\rfloor\), put
\(\lambda_I(k)=v_k(\mathcal B_{g(I)})\) and let \(w_I\) be the
number of one bits of \(g(I)\). Then
\[
 \boxed{\lambda_I(I)=(w_I-I)/2,\qquad
        \lambda_I(k)\ge\lambda_I(I)+\max(0,I-k).}             \tag{1}
\]
To prove this, set \(J=\min(I,L-1-I)\), \(m=\min(k,L-1-k)\).
The low bits of \(g(I)\) are \(g(J)\), and all lower-bit orders
are invariant under reflection in \(L-1\). The highest bit adds
\(L/2-k\) exactly when \(I\ge L/2\). Thus
\[
 \lambda_I^{(h)}(k)=\lambda_J^{(h-1)}(m)
                       +[I\ge L/2](L/2-k).
\]
At \(k=I\) this gives the claimed value by induction from level
zero. In the lower half the difference from that value is at least
\(\max(0,I-m)\ge\max(0,I-k)\). In the upper half it is at least
\(I-k+\max(0,J-m)\), which gives the bound since \(m\le L-1-k\).

## Isolating a coefficient

Put \(\phi(k)=k(k+1)/(2L)\). By (1) the function
\(\lambda_I(k)+\phi(k)\) is strictly minimized at \(k=I\).
The excess for \(I<k\) is at least
\((k-I)(k+I+1)/(2L)\ge k/L\), and for \(I>k\) it is at least
\((I-k)(2L-1-k-I)/(2L)\ge(L-1-k)/L\).

Let \(m_k\) be the first exponent of \(\Pi_{b^2}G_S\), with
infinite order for a zero series. The denominator \(\Pi_{b^2}t\)
starts in degree \(b^2\), giving
\[
 v_k(R_{h,S})+\phi(k)=\frac{m_k-1}{8L}>0.
\]
The minimum over k of the weighted order of the sum is exactly
the minimum over all individual terms and k. Indeed, a term
attaining this minimum at k must have \(I=k\) by strictness, so
there is no tie at that place. In particular every nonzero row
satisfies
\[
 L(2\operatorname{ord} C_{g(I)}+w_I)>I(L-1-I).                \tag{2}
\]

Write \(k(k+1)/2=Lq+r,\ 0\le r<L\), and let
\(d_k=\min(k,L-1-k)\) at interior points, \(d_k=L-1\) at either
endpoint. Whenever \(r\le d_k\),
\[
 \boxed{[t^{(k-w_k)/2-q}]C_{g(k)}=[z^{1+8r}]G_S(\Delta(z)).}   \tag{3}
\]
Indeed all other terms have weighted order strictly above \(r/L\)
by (2) and the excess bounds. The first possible numerator exponent
in the required residue is \(1+8r\). If it is present the weighted
order is \(r/L\), otherwise it is greater. Subtracting
\(\lambda_k(k)+\phi(k)\) gives the displayed index. It is integral
since the parity of \(w_k\) equals that of k. A marked right side
therefore forces the exact order of this row, namely
\[
 F(k)-w_k/2+r/L,\qquad F(k)=k(L-1-k)/(2L).                    \tag{4}
\]

## How many marks force orders

The map \(k\mapsto k(k+1)/2\bmod L\) is a permutation on
\(0\le k<L\). For distinct k and j, one of \(k-j,k+j+1\)
is odd and the other is nonzero of absolute value below \(2L\),
so their product cannot vanish modulo \(2L\).

Use a parameter \(a=1\) for the full prefix and \(a=4\) for
scale zero. Put \(X=L/(ah)\) and \(D=X/8\).
Keep k in either of the two intervals
\[
 [D,L/2-D],\qquad [L/2+D,L-1-D].
\]
All marks \(1+8r\le X\) there satisfy the hypothesis of (3).

* For the full prefix every prime \(p\equiv1\bmod8\) through X
  is marked by its unique positive representation \(p=x^2+8y^2\).
  Every scale needed for such a representation is included.
* For scale zero use \(n=3p\), where \(3<p\le X/3\) is prime,
  \(p\equiv3\bmod8\). Write \(p=x^2+2y^2\) with x and y odd.
  Multiplication of \(x\pm y\sqrt{-2}\) by \(1+\sqrt{-2}\)
  gives the two positive representations up to signs, since
  \(3,p\) are distinct split primes. The second coordinates
  \(x+y,x-y\) are both even and exactly one is 2 modulo 4.
  Thus there is exactly one representation on scale zero.
  The counts in both cases use the [norm formula](grid_circle_sections.md#reading-the-three-norms).

For either reduced class modulo 8 the sum of log primes through Y
is at least \(Y/4-Y/(840\log Y)\) for \(Y\ge8\cdot10^9\).
Take \(Y=X\) or \(X/3\), respectively, and use \(\log Y<h\).
The counts of marked integers before the interval restriction
exceed \(L/(5h^2)\) and \(L/(60h^2)-1\), respectively.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

### Loss at the three excluded intervals

For integer intervals U in \([0,L)\) and V in \([0,L)\),
\[
 \left|\#\{k\in U:k(k+1)/2\bmod L\in V\}
             -|U||V|/L\right|\le8\sqrt L(h+2)^2.              \tag{5}
\]
For a proof expand the indicator of U on \(\mathbb Z/(2L)\)
and that of V on \(\mathbb Z/L\) with normalized Fourier coefficients.
The frequency zero in V gives the main term. At nonzero frequency
\(1\le c<L\) in V and frequency b in U, the complete sum is
\[
 \sum_{k\bmod2L}\exp\!\left(\frac{2\pi i}{2L}
                       (ck(k+1)+bk)\right).
\]
Its squared modulus is at most \(2L\gcd(2c,2L)=4L\gcd(c,L)\),
by grouping pairs at difference d and summing the linear phase
in k, which vanishes unless \(2L\mid2cd\).

On a cyclic group of size n an interval has normalized coefficient
bounded by \(1/(2\min(j,n-j))\) at frequency \(0<j<n\), by the
geometric sum and the sine bound. The sum of absolute coefficients
for U is at most \(2+\log L\). For V, weighting the nonzero
coefficients by \(\sqrt{\gcd(c,L)}\) gives a total at most
\[
 \sum_{c=1}^{L/2}\frac{2^{v_2(c)/2}}c
 \le(1+\log L)\sum_{j\ge0}2^{-j/2}<4(1+\log L).
\]
Combining proves (5).

The excluded intervals together contain at most \(4D+3\) integers.
Apply (5) to each, with V the positive r through \((X-1)/8\).
The total loss is at most
\[
 \frac{L}{16a^2 h^2}+\frac3{8ah}+24\sqrt L(h+2)^2.
\]
The last two terms plus one are below \(L/(800h^2)\) for
\(h\ge128\), since \(20000h^2(h+2)^2<2^{h/2}\) there.
Subtracting from the prime counts leaves at least \(L/(8h^2)\)
good k in the full case and \(L/(100h^2)\) in the scale-zero case.

## Distinct orders imply rank

One of the two kept intervals contains at least half the good k.
Within that interval \(|F(k+1)-F(k)|\ge1/(8ah)\) whenever
both indices lie in the interval, and the sign is fixed.
If two forced orders agree, (4) bounds the difference in F by
\(h/2+1/(8ah)\). Such k differ by at most \(4ah^2+1\).
Each order therefore occurs at most \(5ah^2\) times. Rows with
distinct orders are linearly independent, which gives both stated
bounds. The replay verifies the constants and the prize exponents
by short integer inequalities.

## Checks

The [control](grid_parallel_pelldisklowrank.py) verified (1) at
all pairs through level 8. It compared (2) and (3) to the basis
calculation and direct norm enumeration for all nonempty prefixes
through \(\lceil h/2\rceil\) at levels 1 through 13. All 26,039
eligible coefficient comparisons agreed, including 8,932 marks.
At level 13 the first scale alone forced 348 distinct orders and
the seven-scale prefix forced 317. Both measured ranks were 1,365.
The replay separately checked the two witness families on 1,614
primes and 620 products below 65,536.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldisklowrank.py
~~~
