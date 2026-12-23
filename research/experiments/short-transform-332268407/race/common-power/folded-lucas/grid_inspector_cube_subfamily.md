# Detecting extra circle points by order modulo a Mersenne prime

A single binary mask on the horizontal coordinate suffices for each
of **82,589,933 order parities**. The complete set is an exact prime
test on the [quartic grid](grid_inspector_union.md). The distinguishing
property is that at an odd count, a composite has a **highest odd
order bin** arising from one specific representation. All other
representations of that order cancel in pairs.

Using one uniform **177-bit seed** compresses the test to one field
element per address. The chance of any error on a fixed batch of
6,125,494 addresses is below \(2^{-128}\), with no distribution
assumption about primes or repeated factors. A single further
coefficient returns a 163-bit word locating up to six marked addresses.
The [current independent-trial model](grid_inspector_cube_periods.md)
assigns just over 50% to having between one and six primes in this
batch. This costs 147 more addresses than the ideal any-hit threshold.

The coefficient still has a **58,841,334,309-bit index**. The short
output gives no measured discovery speedup. The [paired tables](grid_inspector_cube_joint.md)
can use the same horizontal weights directly, but enumerating them
at full size remains infeasible.

[Replay](grid_inspector_cube_subfamily.py) · [Earlier signed test](grid_inspector_signedprecision.md) · [Ordinary count precision](grid_inspector_cube_precision.md)

## The exact test

Let \(P=2^s-1\) be an odd Mersenne prime. Take
\[
      0<Y<P^3,\qquad 4P\mid Y,\qquad N=1+Y^2.
\]
On the grid \(s=82589933,\ Y=(8BV_A)^2<2^{166218460}\).
Take all points \(x^2+y^2=N\) with \(x=1\bmod8\) and \(y>0\).
There are \(C=\tau(N)/2\), including the point \((1,Y)\).
[Normalization](grid_inspector_cube_circle.md)

Reduce \(z=x+iy\) modulo P. The norm-one group in the quadratic
extension of \(\mathbb F_P\) has order \(P+1=2^s\). Let \(j(x)\)
be the integer with \(\operatorname{ord}(z)=2^{j(x)}\).
It is independent of the sign of y. Start with \(x_0=x\bmod P\)
and iterate \(x_{k+1}=2x_k^2-1\bmod P\). The first k with
\(x_k=1\) is \(j(x)\), by taking real parts of successive squares.
Assign bin zero if no k through s works, as such an x can never
occur in these circles. Let \(b_j\) be the parity in bin j. Then
\[
 \boxed{\quad N\text{ prime}\quad\Longleftrightarrow\quad
     C\text{ odd and }b_2=b_3=\dots=b_s=0.\quad}
\]
This uses the ordinary points, including every imprimitive one.

### Pairing all but the central representation

Every prime q dividing N splits in the Gaussian integers. Because
\(1+iY\) has relatively prime coordinates, it uses only one of the two
conjugate primes above each q. Choose that prime \(\pi_q\) with real
part one modulo four and even imaginary part. Such generators retain
these congruences under multiplication, fixing the unit in
\(1+iY=\prod_q\pi_q^{e_q}\).
All signed points with real part one modulo eight are obtained by
replacing \(a_q\) copies by their conjugates, \(0\le a_q\le e_q\).
Indeed the real part stays one modulo four and the norm is one
modulo 16, forcing the real part to be one modulo eight.

If C is odd, a unique prime p has odd exponent and \(e_p=1\bmod4\).
Take one point from each conjugate pair by requiring \(a_p\) even.
This can reverse the sign of y, which preserves the bin. In the
norm-one group each chosen point is
\[
          X=\prod_q g_q^{a_q},\qquad
          g_q=\overline{\pi_q}/\pi_q\bmod P,\qquad
          \prod_q g_q^{e_q}=1.
\]
The last equality uses \(P\mid Y\). Reflect each digit in its
allowed range by taking
\[
         a_p'=e_p-1-a_p,\qquad a_q'=e_q-a_q\quad(q\ne p).
\]
Exactly one choice is fixed. Every pair satisfies \(XX'=g_p^{-1}\).
If either order exceeds \(\operatorname{ord}(g_p)\), the two orders
are equal because they are powers of two. These two bin entries cancel.

If \(g_p\ne1\), the central choice has square \(g_p^{-1}\), hence
order exactly \(2\operatorname{ord}(g_p)\). This makes the highest
odd bin precisely \(1+\log_2\operatorname{ord}(g_p)\ge2\).

### Why the exceptional case forces primality

Write \(1+iY=\pi_p\beta^2\), with \(\pi_p=a+ib,\ \beta=u+iv\).
If \(g_p=1\), then \(P\mid b\) and \(b\ne0\), so \(p>P^2\).
Consequently
\[
            u^2+v^2=\sqrt{N/p}<P^2.
\]
The imaginary part modulo P gives \(2auv=0\), with a a unit.
Since \(|u|,|v|<P\), one of them is zero. The real part equals
one, forcing \(\beta\) to be a unit. Thus \(N=p\). Conversely
a prime has just \((1,Y)\) in bin zero, proving the criterion.

## A 177-bit weighted count

Use the field E of order \(2^{177}\) defined by \(X^{177}+X^8+1\).
For one uniform seed \(\rho\in E\), common across the fixed batch, use
\[
  w(x)=1+[j(x)\ge2]\rho^{j(x)-1},\qquad
  D_A=1+\sum_{(x,y)}w(x).
\]
Here the term after the one is defined as zero for bins zero and one.
At a prime \(D_A=0\). At a composite the polynomial in the seed
has either constant term one or a highest nonzero term from the
central representation. Its degree is at most \(s-1\), so a union
bound over 6,125,494 addresses gives
\[
    \Pr(\text{any composite has }D_A=0)
      \le 6125494\cdot82589932/2^{177}<2^{-128}.
\]
The seed must be drawn independently of the choice of the batch.
There is no independence requirement among the address responses.

### One coefficient for the whole batch

Write \(n_A=Y_A/4,\ K=\max_A n_A^2,\ g(u)=u+4u^2\). Take
\[
 F(q)=\sum_{j=0}^K q^j+
 \left(\sum_{\substack{u\in\mathbb Z\\g(u)\le K}}
               w(1+8u)q^{g(u)}\right)
 \left(\sum_{1\le v\le\sqrt K}q^{v^2}\right).
\]
Then \([q^{n_A^2}]F=D_A\), since \(y=4v\). Set \(e=332436917\),
\(R=2^e,\ W=1+R+\dots+R^{176}\). The size bound on N gives
\(\deg F\le2K<R\), and \(\gcd(e,177)=1\). For tags \(t_A\in E\)
the [diagonal construction](grid_parallel_pelldiskmiddenserectpack.md)
gives
\[
 [q^{R^{177}-1}]
 \left(\sum_{j=0}^K q^{jW}+F(q)^W\right)
 \sum_A t_A q^{(R-1-n_A^2)W}
            =\sum_{A:D_A=0}t_A.
\]
Indeed each shifted target has the same digit \(n_A^2\) in all
177 base-R positions. The factors of \(F^W\) cannot carry between
digits. The coefficients multiply through every binary Frobenius
conjugation once, giving \(D_A^{2^{177}-1}\), zero or one.

### Six-hit decoder and its limit

Regard a 27-bit address as a polynomial-basis element a of the field
defined by \(X^{27}+X^5+X^2+X+1\). Form the tag as the concatenated
bit strings of \(1,a,a^3,a^5,a^7,a^9,a^{11}\). Copy these 163 bits
to the low polynomial-basis coordinates in E and set the other 14
bits to zero. This map uses only binary addition. Every tag in the
formula receives a scalar multiplier of zero or one. The two fields
do not have to embed in each other.

Unpack the result as \(s_0\), the parity, and the odd power sums.
Obtain the missing sums by \(s_{2i}=s_i^2\) for positive i.
If there are r distinct marks with \(1\le r\le6\), the six-row
Hankel matrix \((s_{i+j})_{0\le i,j<6}\) has rank r, since it is
\(VV^\top\) with V a full-column-rank Vandermonde matrix. Its leading
r-row square is invertible. Solve
\[
       \sum_{j=0}^{r-1}s_{i+j}c_j=s_{i+r},\qquad 0\le i<r.
\]
The roots of \(X^r+\sum_{j<r}c_jX^j\) give exactly the marks, including
address zero if present. Check distinctness, batch membership and the
recomputed tag. Any proposal requires an individual [order proof](grid_inspector_union.md#extracting-only-certified-primes).

Larger sets can disappear or alias. All sixteen tags at addresses
0 through 15 XOR to zero. Each power used is a product of at most
three binary-linear Frobenius maps, so every coordinate has degree
under four on this four-bit subspace and sums to zero. The ten
addresses 6 through 15 therefore decode as the six addresses 0 through
5. These are synthetic tag collisions.

## Probability and controls

Use the rate \(r=\prod_{p\le2279161}(1-1/p)^{-1}/(332436920\ln2)\).
For m independent trials the model credits just
\(\sum_{j=1}^6\binom mj r^j(1-r)^{m-j}\).
At 6,125,493 it gives 0.4999999499708, and at 6,125,494 it gives
0.5000000065414. The latter remains above one half after subtracting
\(2^{-128}\). This calculation is conditional on obtaining the
coefficient and completing a proof. The assumed prime rate on a fixed
batch is heuristic.

* Direct integer square roots on 510 circles at \(P=3,7,31,127\)
  found 73 primes and 13 composites with odd C. The exact bin test
  agreed with FLINT throughout. Independent Gaussian squaring matched
  the horizontal recurrence.
* For \(Y=(Pt)^2\), the three examples below have a repeated prime
  power times one other certified prime. Replacing copies of the
  indicated Gaussian prime by its conjugate generated all C points.
  The last example passes the ordinary test modulo six.
* At \(P=31,\ Y=131941241480>P^3\), all three points land in bin zero.
  Here \(1+Y^2=15377^2\cdot73623744801569\), a false positive outside
  the size assumption.
* Over the eight-element field, direct multiplication of two radix
  blocks and convolution with a third checked all 24 masked outputs
  for two labels and all seeds. At seed one the composite 145 passed.
  At full field widths, two reduced batches recovered the four and
  six true primes among 50 labels by computing the requested unary
  coefficients and applying the field norm. Seventy synthetic lists
  of up to six addresses passed the decoder against separate power
  sums, and the replay verified both larger-set collisions.

| s | t | Repeated power | Bits of N | C | Odd bins |
|---:|---:|---:|---:|---:|---|
| 17 | 138 | \(17^2\) | 97 | 3 | 0, 14, 15 |
| 19 | 674 | \(17^2\) | 114 | 3 | 0, 18, 19 |
| 127 | 396,115,996,136 | \(41^6\) | 663 | 7 | 0, 123, 125 |

The replay used 0.96 CPU seconds in one low-priority thread. At prize
size even the smallest circle has over \(2^{166096407}\) possible
positive v values. Precomputing the horizontal mask on all admissible
residues costs \((P+3)/2=2^{82589932}+1\) entries, by pairing inverse
elements of the norm-one group. The recurrence may itself take s
steps per entry. Efficient extraction of the scalar remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_subfamily.py
~~~
