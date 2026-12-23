# Summing the whole low half of the binary tail by a theta identity

At \(M=2^{m-4}=2R^2\), put \(R=2^{166096401}\) for the
prize exponent. The contribution of **all** \(x<R\) in the
[two-digit calculation](proth_diffusion_compose.md) can be written
without any \(D_x\) coefficients. This includes the 11-dimensional
and 14-dimensional high-cost responses in the
[middle-rank calculation](proth_diffusion_actualrank.md).
An explicit expansion of the replacement kernel still leaves
at least \(R\) distinct raw parity requests after equal indices
are cancelled, each at an integer at least \(1+160R^2\).
The identity does not evaluate that many parities cheaply.
[Replay](proth_diffusion_sumhigh.py)

## One identity for every power-of-two cutoff

Use \(Q,z\) with \(0<\operatorname{ord} z<\operatorname{ord} Q\),
and the [bivariate expansion](proth_eta_split.md)
\[
 f(t)=\frac{t}{(1+t)^2},\quad
 X(Q,z)=\sum_{i\in\mathbb Z} f(zQ^{2i}),\quad
 \Theta(Q,z)=\sum_{i\in\mathbb Z}Q^{i^2}z^i,\quad W=1/X(Q,z).
\]
All coefficients below are in characteristic two. For any power
of two \(R\), including one,
\[
\boxed{\displaystyle
 \sum_{0\le x<R} D_x(\Delta(Q)) W^x
  =\Theta(Q,z)W^R
    \sum_{\substack{n>0\\n\equiv R\bmod 2R}}
        \sum_{-n<j\le n}Q^{n^2-j^2}z^j .}                    \tag{1}
\]
The strict lower endpoint of the inner sum matters.

### Extracting a single coefficient

Put \(y=w+w^{-1}\), \(Y=1/X(Q,w)\), with \(w\) an auxiliary
Laurent variable. Then \(X(Q,w)=1/y+y\,B(y^2)\). Indeed \(f(w)=1/y\)
and the other terms expand in \(w^i+w^{-i}\) for positive odd
\(i\), each an odd polynomial in \(y\). Thus
\(Y=y(1+O(y^2))\) with only odd exponents. Write
\[
 G(w)=\Theta(Q,w)\frac{X(Q,z)}{X(Q,z)+X(Q,w)}
     =\Theta(Q,w)\frac{Y}{W+Y}.
\]
Expanding the last factor in \(Y/W\), the left hand side of (1)
is \(W^R[Y^R]G\). This equals \(W^R[y^R]G\), since a positive
power \(Y^i\) has every exponent of valuation \(\nu_2(i)\).
Among \(i\le R\), only \(i=R\) contributes, with coefficient one.

Also
\[
       [y^R]\,(w^n+w^{-n})=[n\equiv R\bmod 2R]\quad(n>0).
\]
For odd \(n\) the polynomial is odd with linear coefficient one,
by the recurrence \(S_n=yS_{n-1}+S_{n-2}\), \(S_0=0,S_1=y\).
For even \(n\) use \(S_{2n}=S_n^2\). It remains to obtain the
Laurent coefficients of \(G\).

### Cauchy kernel and telescoping

Let \(g(t)=t/(1+t)\). The rational identity
\[
 (f(b)+f(c))\big(g(bc)+g(b/c)\big)=f(b)
\]
follows by clearing denominators. Sum it over
\(b=zQ^{2i}, c=wQ^{2j}\), for \(-N\le i,j\le N\), then pass
to the coefficientwise limit. The right side tends to \(X(Q,z)\)
since \(2N+1\) is odd. For fixed \(i\) the inner \(g\)-sum
tends to
\[
 K=\sum_{l\in\mathbb Z}
      \big(g(zwQ^{2l})+g(zQ^{2l}/w)\big).
\]
Both ranges shift by \(i\), and the constants at the negative
end cancel in pairs. For fixed \(j\) the corresponding ranges
shift by \(j,-j\). Their combined end correction vanishes in
characteristic two as well. The \(f\)-factors tend to zero at both
ends and the inner sums have nonnegative order. This proves
\((X(Q,z)+X(Q,w))K=X(Q,z)\). All these expansions treat \(w\)
as order zero. Each coefficient of the underlying parameter is a
finite Laurent polynomial for \(K\) and \(G\). The symmetric
polynomials can therefore also be read in the coordinate \(y\).

Write \(h_n=[w^n]K\). Expanding \(g\) directly at positive order,
and using \(g(t)=1+g(1/t)\) at negative order, gives \(h_0=0\) and
\[
 h_n=h_{-n}=\frac{z^n+Q^{2n}z^{-n}}{1+Q^{2n}}\quad(n>0).
\]
The identity after clearing this denominator holds at every
integer \(n\), including zero. Set
\(b_n=[w^n]G=\sum_i Q^{i^2}h_{n-i}\). Then \(b_0=0\) by symmetry,
and shifting \(i\) by one in the second term gives
\[
 \begin{aligned}
 b_n+Q^{2n-1}b_{n-1}
  &=\sum_i Q^{i^2}(1+Q^{2(n-i)})h_{n-i}\\
  &=\Theta(Q,z)\big(z^n+Q^{2n-1}z^{1-n}\big).
 \end{aligned}
\]
Unrolling proves the inner sum in (1) for \(b_n/\Theta(Q,z)\).
The endpoint condition follows from the coefficient in \(y\)
above. All relevant series are locally finite for the indicated
orders, including the factor \(W^R\) at fixed \(R\).

## Applying it to both masks

Take \(a=1,3,5\), \(S(q)=\sum_{i>0}q^{i^2}\), and define
\[
 U_a(v)=v^{-a}X(v^{16},v^a),\qquad
 C_a(v)= U_a(v)^{-R}
       \sum_{\substack{n>0\\n\equiv R\bmod 2R}}
       \sum_{-n<j\le n} v^{16(n^2-j^2)+a(j-R)} .
\]
The unit \(U_a\) has constant term one. Write
\[
 J_a^{<R}(h)=[q^{hM}]\,
       S(q)\Theta(q^4,q^a) C_a(q^4).                          \tag{2}
\]
This is the original raw row at \(a^2+h2^m\) restricted to
tail weight \(x=x_2<R\) after the first two upper digits.
Indeed the [two-digit theta expansion](proth_diffusion_highdigits.md)
starts with \(S(q)\Theta(q^4,q^a)\), where the terminal factor
is \(\Theta(q^{16},q^a)^4=\Theta(q^{64},q^{4a})\).
Its expansion has \(D_x(\Delta(q^{64}))X(q^{64},q^{4a})^{-x}\)
at tail \(x\). Formula (1) gives exactly the multiplier \(C_a(q^4)\)
when that factor is truncated. The zero-weight tail is included.

In the [raw masks](proth_diffusion_bandinverse.md), evaluate a
positive signed height \(h\) as \(J_1^{<R}(h)\) and a negative
one as \(J_3^{<R}(-h)\). Here \(m\) is odd and all mask heights
are odd, so the completely empty digit path gives zero because
its only raw degrees are squares. The 33-term tail sum is the XOR of
the cap-29 mask and one, since its singleton has \(x_2=0\).
For the [29-term tail sum](proth_diffusion_highdigits.md), take
the cap-49 mask and add \(1+J_3^{<R}(1)+J_5^{<R}(1)\).
Both original singletons have \(x_2=0\) and cancel. Stripping
the high part of the first digit preserves \(x_2\), and the
singleton in the \(J_5(1)+J_3(1)\) identity also has \(x_2=0\).
In that identity the second-digit Catalan expansion is the
constant-one branch for \(a=3,5\) since the order at level five
equals the order at level four. Thus the same restriction applies.

## A shifted Lambert series and its unavoidable raw indices

Through \(v^{29R^2/2}\), for \(R\ge4\), an equivalent formula is
\[
 C_a(v)=U_a(v)^{-R}\!
     \sum_{1-R\le k<R}
       \frac{v^{R(|32k+a|-a)-16k^2-ak}}{1+v^{2R|32k+a|}} .
                                                               \tag{3}
\]
Partition \(j\) as \(n-k\) for \(0\le k\le n\) and
\(-n-k\) for \(-n<k<0\). At \(|k|\ge R\) the exponent is at
least \(16R^2-aR>29R^2/2\), by minimizing over allowable \(n\)
on each side. For \(|k|<R\) every positive odd multiple \(n\)
of \(R\) is allowed, giving the geometric series.

Consider \(a=1\). Every summand in (3) occupies one residue
modulo \(R\), namely \(-16k^2-k\), since also \(U_1^{-R}\)
has exponents divisible by \(R\). The map is a permutation
modulo \(R\) because its difference at \(k,l\) is
\(-(k-l)(16(k+l)+1)\). For \(1\le k<R\), the two possible
representatives \(k,k-R\) give initial exponents
\[
  E_+=32Rk-16k^2-k,\qquad
  E_-=16R^2-16k^2-R-k .
\]
They differ by \(R(16R-32k-1)\ne0\) up to sign.
For \(k\le R/2\) the first is at most \(12R^2\). For
\(k\ge R/2\) the second is at most \(12R^2\). The smaller
exponent therefore survives uniquely through that precision.
The missing residue zero starts at degree zero. This proves
there are \(R\) distinct leading exponents \(E\).

In (2) at \(h=29\) each such exponent asks for the ordinary raw
parity of
\[
          1+16\cdot29M-64E\ \ge\ 1+160R^2 .
\]
A lower height with the same \(a\) would need a strictly smaller
exponent in the same residue class, since \(M/4=R^2/2\) is a
multiple of \(R\). The other offsets have different squares
modulo 64. Thus none of these requests cancel by index matching
even after combining the two rows of either mask. This is a
support bound for expanding the kernel into raw indices.
Additional arithmetic relations or a direct coefficient
calculation could combine them.

The complementary sum over \(x\ge R\) replaces \(C_a\) by
\(1+C_a\), since the unrestricted row has multiplier one.
This removes the unshifted target term and preserves the \(R-1\)
earliest requests in all nonzero residue classes. The additive
singleton corrections have tail zero and are absent on this side.

## Checks

The replay compares 61,440 individual coefficients of (1) with
direct radix-four rows, using \(Q=q^{16}\), six odd \(a\) and
five cutoffs. It verifies (3) against both sides of the triangle,
and checks the first surviving degree in every residue for
\(a=1,\ R=4,8,16,32,64\). At those cutoffs the direct tail
counts for the 33-term mask were \(2,4,20,151,855\), and for the
29-term mask \(1,5,29,124,735\). All ten parities agreed with (2).
The low-priority replay took 1.6097 CPU seconds internally,
1.87 seconds elapsed and 45,776,896 bytes peak resident memory.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_sumhigh.py
~~~
