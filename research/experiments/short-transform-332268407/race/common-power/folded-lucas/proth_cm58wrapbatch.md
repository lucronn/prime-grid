# One exact part of the prime sum for all 67,108,864 inputs

For the full [quadratic list](proth_diffusion_fareypool.md), an
exact prime indicator can be split into terms \(C_m(n)\).
I evaluated **the complete \(m=58\) term** at prize size using
117 binary tables with just 13,689 entries in total. Constructing
the tables took 3.32 CPU seconds. A range query costs at most
two prefix parities per table with precomputed prefix XORs.

For the eight consecutive blocks of \(2^{23}\) labels the XORs
of this term are **1, 1, 1, 1, 0, 1, 1, 0**. The entire interval
gives zero. All other terms still contribute to the prime test.
There are more than \(2^{332192833}\) positive indices \(m\) even
for the smallest candidate. Computing one term supplies no
estimate of the prime count or discovery speedup.
[Replay](proth_cm58wrapbatch.py) · [Independent check](proth_cm58wrapbatch_check.py)

## Rearranging the full cyclic sum

Use the [cyclic product and notation](proth_cm58wrap.md).
All polynomial identities in this note are over the binary field.
Take \(n=17\bmod24,\ W=(n-5)/4,\ E=\prod_{j\ge1}(1+X^j)\),
\(D_b=\prod_{j=1}^b(1+X^j)\), and \(F_b=E/D_b\).
For each \(0\le m\le W\), put \(d=W-m\) and
\[
 C_m(n)=\sum_{a+b\le d}\sum_{h=1,2}[X^{mn+3a+h}]F_b .
\]
Here \(a,b\) are nonnegative. Summing (1) from the cyclic
calculation by \(m\) gives
\[
                [\omega(n)=1]=\sum_{m=0}^W C_m(n).
\]
At our exponents this is the prime bit. Even \(C_{58}\) has
quadratically many raw entries in \(n\).

Let \(T=mn+3d+2,\ t=mn-1,\ A=(1+X)/(1+X^3)\).
First sum geometrically over \(a\) to obtain
\[
 C_m=[X^T]A\left(\sum_{b=0}^d X^{3b}F_b+
                  X^{3d+3}\sum_{b=0}^d F_b\right).
\]
The two infinite series needed for extending these sums have
simple closed forms,
\[
 \sum_{b\ge0}X^{3b} F_b=(1+X)(1+X^2),\qquad
 \sum_{b\ge0}(F_b+1)=\Theta(X)=\sum_{j\ge1} X^{j^2}.
\]
For the first use \(\sum z^bF_b=E/\prod_{j\ge0}(1+zX^j)\)
at \(z=X^3\). For the second, \(F_b+1=\sum_{r>b}X^r F_r\),
so the sum is \(\sum rX^rF_r\). Apply \(z\,d/dz\) before setting
\(z=X\). This gives \(\sum_{j\ge1}X^j/(1+X^j)\), whose parity
at positive indices is one exactly on squares.

The first extended series contributes the first term below.
In the second sum split off \(d+1\) copies of one. The remaining
correction at index \(t\), before multiplying by \(A\), is
\[
 \frac{1}{1+X^3}
    +\sum_{h\ge0}(1+X^{3h})(F_{d+1+h}+1).
\]
Expanding the final product by the number of distinct parts gives
\(F_b+1=\sum_{r\ge1}X^{rb+r(r+1)/2}/D_r\).
Summing the two geometric series in \(h\) gives
\(X^r(1+X^3)/((1+X^r)(1+X^{r+3}))\). Hence
\[
\begin{aligned}
 C_m(n) ={}&
    [X^T]\frac{1+X^4}{1+X^3}
    +[X^t]A\left(d+1+\Theta(X)+\frac{1}{1+X^3}\right)\\
 &+\sum_{r=1}^{4m-1}
    [X^{t-r(d+2)-r(r+1)/2}]
    \frac1{(1+X^r)(1+X^{r+3})\prod_{j=2}^r(1+X^j)}.           \tag{2}
\end{aligned}
\]
Negative indices vanish. At \(r=4m>0\) the subtracted shift is
\(mn+4m^2+5m\), already too big. At \(m=0\) the answer is zero
since \(T=3d+2\).

The square term requires just one integer square root.
Writing \(R=\lfloor\sqrt{mn-1}\rfloor\), it contributes the
parity of \(R-\lfloor R/3\rfloor,\ R,\ \lfloor R/3\rfloor\)
at \(m=0,1,2\bmod3\) respectively. Indeed the coefficients
of \(A\) forbid just the argument 2 modulo three.

## The special slice and shared calculation

For \(m=58\) and \(n=1+58S^2\), \(S=2^u(3073+6i)\),
\(R=58S\) exactly. Thus this square term vanishes. Also \(d\)
is odd, \(t=1\bmod6\) and \(T=1\bmod3\) with \(T>4\).
The first two terms of (2) cancel. Only the 231 rational terms
remain. For the prize exponent \(u=166096403\), each index is
\[
             (232-r)\,29\,2^{2u-1}(3073+6i)^2
                   +(r+1)57-r(r+1)/2 .
\]

Write a rational term as \(N/D\), initially \(N=1\). Factor
\(D\) as a product of binary cyclotomic polynomials
\(\Phi_e^{a_e}\) for odd \(e\), using the odd divisors of the
parts in (2). For a fixed next low bit, multiply numerator
and denominator by every \(\Phi_e\) with odd \(a_e\).
The denominator is now a square. Keep the specified parity
of coefficients in the numerator, halving their indices after
subtracting the bit, and take the square root of the denominator.
The new exponents are \(\lceil a_e/2\rceil\). Proper fractions
stay proper. At most ten low bits, all common to the whole list
for each \(r\), make the denominator \(D_*\) squarefree.

For the resulting numerator \(N_*\), the component with
denominator \(\Phi_e\) has numerator
\[
          \left(N_* \Phi_e' / D_*'\right)\bmod\Phi_e
\]
by ordinary partial fractions. Multiplying both parts by
\((1+X^e)/\Phi_e\) returns a numerator of degree less than \(e\)
over \(1+X^e\). Its coefficients repeat with period \(e\).
The index after removing \(h\) low bits only needs the power
\(2^{2u-1-h}\bmod e\) and the label \(i\bmod e\). Thus we
can sum every component with a given \(e\) into a single binary
row indexed by that label residue. The maximum degree of \(D_*\)
was 10,985. There were 13,571 component calculations, 117 final
odd periods through 233 and 113 nonzero rows.

A query XORs the row values over the requested positions by
stripping complete periods and summing the remaining prefix.
For an arbitrary subset one can instead form the parity of its
occupancy in every residue class of each period and take the
binary dot products. The rows include **all raw indices**, even
those with known factors. The zero prime bit of a known composite
applies to the sum of all \(C_m\), so such an input can affect
any individual slice.

## Limits of the direct extrapolation

For each fixed \(m\), the same method works where the large
binary exponent absorbs the required low bits and every requested
index in the last sum of (2) is nonnegative. Shorter candidate
indices require applying their own negative-index cutoffs.
The square terms can require the fractional part of a large
irrational multiple. The family \(m=58j^2\) avoids this step for
\(58j^2-1<116jS+1\).

The straightforward method still visits each \(m\). One potential
shortcut is summing over \(m\) first. For fixed \(r\), the
rational terms sum by stepping the index by \(n+r\) and ending at
\(Wn-1-2r-r(r+1)/2\). This introduces a factor \(1+X^{n+r}\)
in the denominator. The large period can be avoided formally,
but a natural partial fraction expansion returns the starting
product. In detail, with \(y=X^r\), separate
\[
           \frac{y^2}{(1+y)(1+X^3y)(1+X^n y)}
\]
into simple fractions in \(y\). The coefficient of
\(1/(1+X^n y)\) is \(1/((1+X^n)(X^3+X^n))\).
The resulting sum over \(r\) uses
\[
     \sum_{r\ge0}\frac{X^{r(r+1)/2}}{D_r(1-zX^r)}
             =\sum_{k\ge0} z^k F_k
             =\frac E{\prod_{j\ge0}(1+zX^j)}.
\]
Expand in \(z\) and use the distinct-parts identity to check it.
At \(z=X^n\) this gives \(D_{n-1}\), with the \(r=0\) term
subtracted separately. After the factor \(1+X\) from (2),
this component contains the original \(Q_n\) divided by
\(1+X^n\), multiplied by \(X^{-3}(1+X)\). Thus this reversal
reintroduces a long cyclic coefficient. A faster summation of
the full range remains open.

## Verification

The direct products for \(n=17,41,65,89,113\) checked all 80
individual diagonals and five complete decisions against (2).
For index 2 at the prize exponent an independent calculation
kept the entire unmodified denominator in each of the 231 terms.
A valid period is the lcm of the parts multiplied by the next
power of two strictly above their count. The corresponding
binomial is divisible by the full denominator, since each part
divides the lcm. Reducing the index by this period and applying
binary coefficient extraction with the original denominator
gave the same bit at **every** \(r\). Repeating each final table
into an explicit block mask and counting set bits separately
reproduced all eight interval answers.

The first 64 slice bits in increasing raw label order were

~~~text
0010000110110001110101011000100111010101101000111000001101000000
~~~

The first single-thread run used 3.361 internal CPU seconds,
3.54 elapsed and 45,727,744 peak resident bytes. The independent
verification including rebuilding the tables took 7.673 CPU
seconds, 8.12 elapsed and 99,549,184 peak resident bytes.
No GPU or Colab use.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapbatch.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapbatch_check.py
~~~
