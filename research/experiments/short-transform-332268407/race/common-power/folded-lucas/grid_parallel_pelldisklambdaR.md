# A linear degree bound for the Lambert family

For the [binary Lambert family](grid_parallel_pelldisklambert.md), let
\(R_n(\Delta)=[X^n](\theta F/F)\), where
\(\theta=z\partial_z,\ \Delta=\sum_{a>0,\ a\ {\rm odd}}z^{a^2}\).
The following bounds hold at every length and give a direct algorithm.
\[
 \boxed{\deg_\Delta(R_n+[n\text{ is a power of two}]\Delta^n)
                 \le \lfloor n/2\rfloor,\qquad n\ge1.}       \tag{1}
\]
On the boundary the coefficient has a bit rule:
\[
 \boxed{[\Delta^k]R_{2k}=1\quad\Longleftrightarrow\quad
                k\text{ has at most two set bits},\quad k\ge1.} \tag{2}
\]

For length \(L=2^m\), only the first \(L/2\) terms in z are needed
to compute the entire table modulo \(X^L\). At length 64 the
[replay](grid_parallel_pelldisklambdaR.py) used 32 terms and matched
the earlier certificate through degree 24,640. At length 2,048 it
generated the table in 1.18 CPU seconds on a low-priority thread.
This handles the shared equations of the strips. The
[endpoint column](grid_parallel_pelldiskendpoint.md) still requires
an efficient computation at the prize indices.

## Poles of the individual coefficients

All coefficients are binary. Use the definitions
\[
 t=1+X,\quad b_j=(-3)^j\bmod4L,\quad
 H_{L,a}=\sum_{d>0,\ d=\pm a\bmod4L}\frac{z^d}{1+z^d},\qquad
 F=D+X\sum_{0\le j<L}t^j H_{L,b_j},
\]
where \(D=t\sum_{j<L}\lfloor-3b_j/(4L)\rfloor t^j\).
Write \(F_i=[X^i]F\). Here \(F_0=1\) and the coefficients
through index L are consistent under doubling, using D at the
larger length for the constant in \(F_L\). Coefficients of H in
\(F_i\) have weights \(\binom j{i-1}\).

Put \(x_{L,a}=H_{L,a}^2+H_{L,a}\). These strips contain the odd
multiples of the indicated divisors, so \(\theta H_{L,a}=x_{L,a}\).
Their [quadratic recurrence](../tower.md#an-exact-quadratic-recurrence-for-the-shift-by-one) is
\[
 x_{1,a}=\Delta,\qquad
 x_{L,a}^2+x_{L/2,a}x_{L,a}=\Delta^{2L}\quad(L\ge2).
\]
The cited telescoping proof applies to each odd a. In the sum with
signed exponents the two progressions use \(a+4Lj\) and
\(a+2L+4Lj\). For fixed positive difference \(2L(2s+1)\), the
lower exponent runs through \(a+2Lj\), so the same odd shift
leaves one at the ends. Also \(x_{L,a}+x_{L,a+2L}=x_{L/2,a}\).

Measure pole orders at any place above infinity in \(\Delta\), with
\(\Delta\) having pole order one. Write \(\nu\) for this pole
order, using negative values for zeros. The recurrence gives
\(\nu(x_{L,a})=L\) and
\(\nu(x_{L,a}+\Delta^L)\le3L/4\) by squaring.
All these functions and H are integral over \(\mathbf F_2[\Delta]\).

Expand the table of values as functions of the bits of j:
\[
 x_{L,b_j}=\sum_{b<L} c_b\binom jb.
\]
A binomial coefficient modulo two is the product of the bits specified
by b. Hence multiplying two basis elements uses bitwise OR of their
indices. If \(d_b\) are the coefficients at the preceding length
\(L/2\), changing the top bit of j changes \(b_j\) by \(2L\bmod4L\).
It follows that \(c_{L/2+b}=d_b\) for \(b<L/2\).
For \(0<b<L/2\), taking coefficients in the quadratic equation gives
\[
 c_b^2=\sum_{i\ {\rm OR}\ j=b} c_i d_j .
\]
Inductively \(\nu(c_b)\le L-b\), strictly when \(0<b<L/2\).
Indeed \(c_0=x_{L,1}\) starts with \(\Delta^L\) at infinity.
For b in the lower half, terms with \(i<b\) have pole order at
most \(3L/2-b<2(L-b)\). Terms with \(i=b\) have order at most
\(\nu(c_b)+L/2\), also strictly below \(2\nu(c_b)\) if
\(\nu(c_b)\ge L-b\). The upper half follows from the preceding
length. Equality occurs just at \(b=L-2^s\) for \(2^s\le L\),
and the leading term there is \(\Delta^{2^s}\).

Summing over all j gives
\[
 F_i^2+F_i=\theta F_i
   =\sum_{b:\ b\ {\rm OR}\ (i-1)=L-1}c_b,\qquad 1\le i\le L .
\]
The smallest such b is \(L-i\), hence \(\nu(F_i)\le i/2\), with
equality and leading coefficient one exactly at powers of two.
For these leading terms one may adjoin \(\sqrt\Delta\).
For \(i<L\), the original sum for \(\theta F_i\) contains
an even number of strips, so cancellation of their common leading
term gives the additional bound \(\nu(F_i)\le3L/8\).

## Induction for nonpowers

Use the earlier [Galois argument](grid_parallel_pelldisklambert.md#the-degree-of-a-strip)
over \(\mathbf F_2(\Delta)\). It applies over this field because R
and all odd norm quotients there are polynomials in \(\Delta\).
In particular every embedding multiplies F by a power of \(1+X\).
The same power acts on F in any other variable. Consequently
\[
 B(X,Y)=\frac{F(X+Y+XY)}{F(X)F(Y)}
\]
is invariant. Work at any power-of-two precision exceeding the
total degree required. Each coefficient is integral, thus belongs
to \(\mathbf F_2[\Delta]\). Its degree at \(X^iY^j\) is at most
\((i+j)/2\) by the bounds on \(F_n\), including under inversion of
a series of constant one. The same bound holds for
\[
 \theta B/B=R(X+Y+XY)+R(X)+R(Y)
\]
because \(\theta\Delta=\Delta\). The identity uses total derivatives
in z with X and Y fixed.

Suppose n has at least two set bits. Split them between positive
i and j with \(i+j=n\). At \(X^i Y^j\), the term \(R_n\) enters
with coefficient one. Lower indices satisfy (1) by induction.
An exceptional term \(\Delta^{2^s}\) at index \(2^s\) contributes
only to pure powers or to \(i=j=2^s\), excluded by the split.
This proves (1) at n.

## Induction for powers of two

Directly \(R_1=\Delta,\ R_2=\Delta+\Delta^2\) from the
[first two rows](grid_parallel_pelldisklambert.md#encoding-all-residues).
Now let \(n=L\ge4\) be a power of two. Since
\(R_n=\theta F_n+\sum_{i=1}^{n-1}R_i F_{n-i}\),
the induction hypothesis limits every ordinary contribution in the
sum to pole order \(n/2\). Exceptional terms with \(i\le n/8\)
also satisfy this bound since \(\nu(F_{n-i})\le3n/8\).
The only terms still to check, after adding the new exceptional
power, are
\[
 T=x+q^4+q^2 H+q E,\qquad
 q=\Delta^{n/4},\quad x=x_{n,a},\quad a=b_{n-1},\quad
 H=F_{n/2},\quad E=F_{3n/4}.
\]
Use units of pole order \(n/4\) for this paragraph, so q has order
one. Put \(y=x_{n/2,a},\ z_*=x_{n/4,a}\),
\(x'=x_{n,b_{3n/4-1}}\), and \(d=x+x'\).
The weights in \(\theta H\) and \(\theta E\) select the pairs
of indices differing by \(n/2\) and \(n/4\), respectively,
ending at \(n-1\). In the second pair the parents differ by \(z_*\),
since the upper bit at length \(n/2\) changes. Therefore
\[
 H^2+H=y,\qquad E^2+E=d,\qquad
 d^2=xz_*+(y+z_*)d.
\]
The pole orders of \(x,y,z_*\) are \(4,2,1\). It follows that
d has order at most \(5/2\) and E at most \(5/4\).
Set \(U=x+q^4,\ V=y+q^2\), of orders at most 3 and \(3/2\).
The identities \(U^2=xy,\ V^2=yz_*\) give, with \(J=VH+d+qE\),
\[
 \begin{aligned}
 J^2&=yz_* H+(yz_*+U)z_*+(V+z_*)d+q^2 E,\\
 T^2+yT&=q^2J+q^2 E+q V E.
 \end{aligned}
\]
Every term in the first line has order at most four, so J has
order at most two. The second line now has order at most four,
forcing T to have order at most two. This completes (1).

## The boundary coefficient

The identity \(\theta R=R+R^2\) gives
\([\Delta^{2k}]R_{2n}=[\Delta^k]R_n\), so it suffices to consider
odd k. The case \(k=1\) follows from \(R_2\).
Retain just the top possible pole term at each total degree of B,
using \(x=X\sqrt\Delta,\ y=Y\sqrt\Delta\). The leading series of
F is \(H(x)=1+\sum_{j\ge0}x^{2^j}\). Terms involving XY in the
substitution for F cannot contribute at the top. Thus B becomes
\[
 \frac{H(x+y)}{H(x)H(y)}=1+P(x)P(y),\qquad
 P(x)=\frac{1+H(x)}{H(x)}=\sum_{j\ge1}x^{2^j-1},
\]
using \(H^2+H=x\). For the logarithmic derivative of B, first
multiply each top term \(x^i y^j\) by \((i+j)/2\bmod2\), then
divide by the displayed top series. This follows from the
polynomiality of B. At \(x^1\) only y survives the derivative,
and the coefficient at \(x^2\) after division is \(yP(y)\).

For odd \(k\ge3\), the coefficient of \(X^2Y^{2k-2}\Delta^k\)
in \(\theta B/B\) is precisely \([\Delta^k]R_{2k}\).
Indeed \(\binom{2k}2\) is odd and no lower index can supply
that power of \(\Delta\) by (1), since k is odd. The coefficient
of \(y^{2k-2}\) in \(yP(y)\) is one exactly when \(k-1\) is
a power of two. This proves (2).

## Generation and independent checks

For \(L\ge4\), (1) leaves a single known term \(X^{L/2}\Delta^{L/2}\)
at degree \(L/2\) or above. Compute
\(\theta F/F\bmod (X^L,z^{L/2})\) by
\(1/F(X,z)=F(X,z)/F(X^2,z^2)\), halving both dimensions recursively.
The implementation uses integer multiplication with \(2\log_2 L\)
bits per product coefficient and a stride of \(2L\) positions per z
degree. Fewer than \(L^2\) products can contribute to any position.
Masking the low bit of each retained coefficient gives the binary result.

To change variables, use \(\Delta=z\psi(z)^8\). The coefficient
at \(\Delta^k\) is \([z^k]R\psi^{-8k}\) by residue substitution.
For even k recurse on the even z coefficients. For odd k recurse
on the odd coefficients divided by \(\psi(z)^4\), after halving
indices. This division uses the shifts \(2j(j+1)\) for \(j>0\).
At each recursion depth the total number of packed words stays
constant. The implementation takes \(O(L^{3/2})\) XORs of L-bit
words for this change of variables.

| X length | z terms used | Nonzero entries | Generation CPU seconds |
|---:|---:|---:|---:|
| 64 | 32 | 311 | 0.00094 |
| 512 | 256 | 16,579 | 0.04278 |
| 1,024 | 512 | 65,939 | 0.21688 |
| 2,048 | 1,024 | 262,587 | 1.17656 |

The separate comparison used the longer Sturm replay for all 64
initial X rows. At length 2,048 I also recomposed the polynomial in
the odd-square series, rebuilt the signed lifts and tested
\(\theta F=FR\) by direct shifts and XORs. All 2,048 X rows
agreed at each of the eight additional z exponents
\(1144,1273,1402,1531,1660,1789,1918,2047\), beyond the
generation cutoff of 1,023. The code also checks the degree bounds,
the entire boundary and every even column by Frobenius.
An additional **empirical** pattern passed through
\(X^{2047}\). Let \(b(k)\) be the first X exponent at \(\Delta^k\).
For odd k above one, start at \(2k\), delete the highest set bit,
and if the remainder exceeds one add twice that remainder. Do this
deletion and addition at most twice. For \(k=1\), use 1.
Double the result for each factor two removed initially.
Values at or above the test length were checked only for the
absence of earlier terms. This proposed order rule remains open.
For instance it predicts \(b(31)=62+30+14=106\).

Even storing one bit per entry of the rectangular table at
length \(2^{332192806}\) would require \(2^{664385611}\) bits.
The degree bound makes the small certified computations much
cheaper. Computing only the necessary entries at high precision
remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldisklambdaR.py
~~~
