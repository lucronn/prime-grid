# Excluding tightly grouped factors on the full quadratic list

Let
\[
 M=332192807,\quad A=29s^2,\quad s=3073+6i,\quad
 n=1+A2^M,\quad 0\le i<2^{26}.
\]
Suppose the **whole input** could be written as
\[
 n=\prod_{\nu=1}^r f_\nu,\qquad f_\nu=P+2^j h_\nu>1,\qquad
 0\le h_\nu<D,\qquad D^r<P.                                    \tag{1}
\]
The parameters are integers with \(D>0\). Factors may repeat and
may themselves be composite. The following exponents and every
larger exponent \(j\) are excluded, uniformly across the list.

| Number of factors | Any common residue | \(P\equiv-1\bmod 2^j\) |
|---:|---:|---:|
| 2 | 83,048,215 | 83,048,214 |
| 3 | 46,137,902 | 2 |
| 4 | 34,603,430 | 34,603,428 |
| 5 | 28,236,397 | 2 |
| 6 | 23,991,712 | 23,991,711 |
| 8 | 18,537,555 | 18,537,552 |
| 16 | 9,775,475 | 9,775,471 |
| 64 | 2,555,360 | 2,555,354 |
| 1,024 | 162,061 | 162,051 |
| All \(r\ge3\) | 46,137,902 | 34,603,428 |

The last row takes the maximum over every possible arity.
[Integer checks and independent ball verification](proth_cm58wraptriple.py)

## Why the width matters

For a product known to have form (1), let \(e_t\) be the
elementary symmetric functions of its offsets. Then
\[
 n=\sum_{t=0}^r 2^{jt}e_t P^{r-t},\qquad 0\le e_t<D^r<P
 \quad (t\ge1).
\]
The coefficient bound follows by evaluating
\(\prod_\nu(1+h_\nu)\le D^r\) and removing its constant term.
Starting with \(B=n\), for \(t=r,r-1,\ldots,1\) take
\(e_t=B\,2^{-jt}\bmod P\), then replace \(B\) by
\((B-2^{jt}e_t)/P\). Here \(P\) is odd. This recovers the
degree-\(r\) polynomial with roots \(h_\nu\) without scanning
the \(D\) offsets. If \(P\ge2^j\), then
\(P^r\le n<(PD)^r<P^{r+1}\) also determines \(r\).

For the [quarter-power method](proth_cm58wrapquarter.md), a
packet of primes \(p=2^j a-1\) gives the minus-one column.
The exclusions rule out using this direct extraction on an
entire candidate at those spacings. A separately built product
of possible divisors, a subproduct of the factors of \(n\), and
smaller spacings are outside this conclusion.

## The common congruence

Put \(L=M+63\). We have \(2^{28}<A<2^{63}\) and \(n<2^L\).
The input \(n\) cannot be a proper power. An even power would
contradict \(n=2\bmod3\), and an odd power would require the
base to be one modulo \(2^M\), exceeding \(\sqrt n\). Thus
\(D\ge2\) and \(2^{r^2}\le D^{r^2}<P^r\le n\) give
\(2\le r\le18\,226\). Also \(n-1\) cannot be a proper power.
An exponent \(r>1\) would divide \(M\) and require
\(29^r\le A<2^{63}\). No integer from 2 through 12 divides
\(M\), and \(29^{13}>2^{63}\).

Let \(v=\nu_2(r),\ b=\min(j,M)-v\) for the general column.
At the tested thresholds \(b\ge2\). There is a sign
\(\eta\in\{1,-1\}\) with \(\eta^r=1\) and
\[
                          f_\nu=\eta\bmod 2^b .
\]
Indeed \(P^r=1\bmod 2^{\min(j,M)}\). For odd \(r\), the odd
geometric quotient forces \(\eta=1\). For even \(r\) choose the
sign agreeing with \(P\bmod4\). Factoring successive differences
of squares gives \(\nu_2(P^r-1)=\nu_2(P-\eta)+v\).
For minus-one progressions odd arities are impossible already
modulo four. In even arities take \(\eta=-1,\ b=\min(j,M)\).

Write \(C=n^{1/r}\), \(g=\max f_\nu-\min f_\nu\), and
\(T=\sum_\nu(f_\nu-\eta)>0\).
Since \(2^b\le\min f_\nu+1\le C+1\), at the present sizes
\(j<M\) and \(j\le b+v\). Expanding the product modulo \(2^{2b}\)
shows
\[
 2^{\min(2b,M)}\mid T,\qquad
 T\le r(C+g+1),\qquad g<2^{b+v}D.                               \tag{2}
\]

## Pairs and the small norm check

Write \(n=pq,\ p\le q\). Independently of the spacing, the
[earlier approximation certificate](proth_diffusion_fareycenterfeed.md)
also gives \(q-p>2^{83048181}\). With
\(\alpha=2^{(M-1)/2}\sqrt{58}\), its 56-bit denominator \(v_0\)
gives \(\|s\alpha\|>1/(2v_0)>2^{-57}\). The integer
\(x=(p+q)/2>s\alpha>2^{166096417}\) then satisfies
\((q-p)^2=4(x^2-n)>8\cdot2^{166096417-57}-4\).

For (1), \(C<2^{166096435},\ D<2^{83048218}\).
Equation (2) first gives \(b\le166096435\).
Using \(T\le 2C+g+2<2^M\) then forces \(2b<M\).
Put
\[
 T=2^{2b}k,\qquad q-p=2^{b+1}z .
\]
The second quotient is integral since \(p-\eta,q-\eta\)
are multiples of \(2^b\) and their sum is a multiple of \(2^{2b}\).
Also \(0<z<D\). An exact identity is
\[
 z^2+58(s\,2^{(M-1)/2-b})^2
                    =k\big(2^{2b-2}k+\eta\big).                \tag{3}
\]
It follows by substituting \(x=2^{2b-1}k+\eta\) in
\(x^2-n=((q-p)/2)^2\).

Let \(b=83\,048\,214+h\) with \(h\ge0\). From
\(T<2^{166096436}+2^{b+83048219}+2\), division by
\(2^{166096428}\) and integrality give
\[
                    4^h k\le256+32\cdot2^h .
\]
Consequently \(0\le h\le5\). There are 808 choices counting
both signs. The following checks reduce them to eleven.

* Since \(pq=2\bmod3\), \(p+q=0\bmod3\), giving \(k=\eta\bmod3\).
* Put \(a=\min(2b-2,M-2b)>83048224\). Then
  \(z^2=\eta k\bmod2^a\). After removing powers of four from
  \(k\), its remaining part must equal \(\eta\bmod8\).
* If \(\eta=1\) and \(k=d^2\), then \(z=d\). Otherwise the
  smaller valuation of \(z-d,z+d\) is at most
  \(\nu_2(2d)\le5\) and the other is at most \(83048218\)
  by size. Their product cannot be divisible by \(2^a\).
  But \(z=d\) in (3) would equate terms with even and odd
  2-adic valuations.
* The right side of (3) must be a square modulo 29.

Every remaining right side has valuation one at the prime
in the last column below. Each such prime has
\((-58/\ell)=-1\), so it can divide the left side of (3)
only to even order. Checking the right side modulo \(\ell^2\)
suffices.

| \(h\) | Signed \(k\), meaning \(\eta k\) | Prime \(\ell\) |
|---:|---|---:|
| 0 | −95, −119, 145, 265 | 5 |
| 0 | 217, −263, −287 | 7 |
| 0 | −92 | 23 |
| 0 | 97 | 97 |
| 0 | −191 | 3,499 |
| 1 | −23 | 23 |

## Three or more factors

Define the following small integer parameters.
\[
 \begin{aligned}
 \ell&=\lceil L/r\rceil,\quad d=\lceil L/r^2\rceil,\quad
 w=\lceil\log_2 r\rceil,\quad X=2^\ell,\\
 c&=(r-2)\ell+1+(r+2)w,\qquad
 B=\lfloor(\ell+w+2)/2\rfloor,\qquad
 b_0=\left\lceil\frac{c+2v+2d}{2r-2}\right\rceil .
 \end{aligned}
\]
The excluded exponents start at \(j=b_0+v\) for arbitrary
residues and \(j=b_0\) for minus-one progressions of even arity.
The replay verifies the integer inequalities below throughout
\(3\le r\le18\,226\).

We have \(C<X,\ D<2^d,\ b\le\ell,\ 2\ell<M\).
By (2),
\[
                   2^{2b}\le r(C+1+2^{b+v}D).
\]
If \(2^b<2r2^v D\), this gives \(b\le w+v+d\le B\).
Otherwise \(2^{2b}\le2r(C+1)\le4rX\), again \(b\le B\).
As \(B+v+d+w+2\le\ell\), it follows that
\(g<X/(4r)\).

Let \(x\) be the arithmetic mean of the factors. Expanding
\(\prod_\nu (x+(f_\nu-x))\), the linear terms cancel. The
remaining terms after \(x^r\) have absolute sum at most
\(\binom r2 g^2(x+g)^{r-2}\). Since
\(x\le C+g\), both \(x+1\) and \(x+g\) are below
\(X(1+1/(2r))\). The mean-value bound for \((x-\eta)^r-x^r\)
therefore gives
\[
 0<|T^r-r^r(n-1)|
 <r^r(2rX^{r-1}+r^2 g^2X^{r-2}+1)
 <2r^{r+2}X^{r-2}\max(X,g^2).                                  \tag{4}
\]
The lower inequality uses that a rational \(r\)-th root
of an integer is integral, and \(n-1\) is no proper power.

By (2) the nonzero difference in (4) is divisible by
\(2^{\min(2rb,M+rv)}\). Consequently
\[
            \min(2rb,M+rv)<c+\max(\ell,2(b+v+d)).               \tag{5}
\]
At \(b=b_0\) we have \(2rb_0\ge c+\max(\ell,2(b_0+v+d))\),
and increasing \(b\) preserves this inequality. Through
\(r=4908\) we also have \(M+rv\ge c+\max(\ell,2(B+v+d))\).
Together these contradict (5) over the entire interval
\(b_0\le b\le B\).

For example a triple gives \(\ell=110730957,\ d=36910319\),
\(b_0=46137902\). Even allowing any common residue, every
larger spacing exponent is excluded by the same calculation.

## Large arities without large radicals

For \(4909\le r\le18226\) write \(T=2^{2b_0}k\). Dividing
(4) by \(2^M r^r\) gives
\[
 \left|2^{2rb_0-M}\left(\frac kr\right)^r-A\right|
 <2^{(r-2)\ell+1+2w+\max(\ell,2(B+v+d))-M}\le 2^{-334}.
\]
The final exponent bound follows by small integer arithmetic
for every arity. The expression before subtracting \(A\) must
lie strictly between \(2^{27}\) and \(2^{64}\), so
\[
          r2^{(M+27)/r-2b_0}< k <r2^{(M+64)/r-2b_0}.
\]
This is one interval for all labels and all \(b\ge b_0\).

The integer replay brackets \(2^{j/1024}\) with directed
96-bit rounding, starting from ten square roots of two.
Rounding the two exponents outward to that grid gives 6,143
possible \(k\) across 1,552 arities. Repeated squaring with
outward-rounded 160-bit mantissas encloses \(k^r\) and \(r^r\).
Every resulting ratio interval lies more than \(2^{-64}\)
from any integer, contradicting the required closeness to
the integer \(A\). Thirty direct comparisons used the exact
untruncated powers. A separate 160-bit Arb calculation computed
the endpoint floors from exponentials, checked the actual
5,368 possibilities and independently confirmed the separation.

## Cost and controls

The replay also tested 60 small products with three through
ten factors. It checked the divisibility and size inequalities,
then recovered all elementary symmetric coefficients from the
integer product and independently by multiplying the linear
factors. The pair filter compared its residue test to all
squares modulo 4,096.

The final nice-19 single-thread replay took 0.188964 internal CPU
seconds, 0.39 elapsed and 30,785,536 peak resident bytes. All
calculations used short integers or bounded mantissas. Earlier
checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wraptriple.py
~~~
