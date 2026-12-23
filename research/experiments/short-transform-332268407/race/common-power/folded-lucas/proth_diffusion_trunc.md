# The even triangle loses its algebraic term after the eight-offset sum

At \(L=166096401\), put \(R=2^L,\ T=R/1024,\ B=640T=5R/8\).
The all-even triangle arising from the [six groups](proth_diffusion_fifthcheck.md)
splits into an algebraic term and a restricted divisor sum.
The algebraic term contributes **zero** after combining the eight
offsets. Its individual ones occur at \(a=1,5,11,13\).
The restricted divisor sum and the correction for excluded
multiples of \(64T\) require separate evaluation.
[Replay](proth_diffusion_trunc.py)

## A rational expansion of the triangle

Work in characteristic two with \(0<\operatorname{ord}z<
\operatorname{ord}Q\). Use the theta and Lambert functions of
the [power-of-two truncation](proth_diffusion_sumhigh.md). Define
\[
 K_{\mathrm{even}}(Q,z)=
 \sum_{\substack{n>0\\2\mid n}}\sum_{-n<j\le n}Q^{n^2-j^2}z^j,\qquad
 h_n=\frac{z^n+Q^{2n}z^{-n}}{1+Q^{2n}},\qquad H=\sum_{n>0}h_n .
\]
Then
\[
 \boxed{\displaystyle
 \Theta(Q,z)K_{\mathrm{even}}(Q,z)
       =H^2+\sum_{n>0}Q^{n^2}h_n .}                            \tag{1}
\]

First allow all positive \(n\), and call that sum \(K\).
For \(j\ge0\) set \(n=j+r\), \(r\ge0\), omitting \(j=r=0\).
For \(j<0\) set \(n=-j+r\), \(r>0\). Geometric summation gives
\[
        K=1+A,\qquad A=\sum_{r\in\mathbb Z}
                         \frac{Q^{r^2}}{1+zQ^{2r}} .
\]
For negative \(r\), expand using the inverse of \(zQ^{2r}\).
Thus for \(j\ge0\) the coefficient of \(z^j\) in \(A\) is
\(\sum_{r\ge0}Q^{r^2+2rj}\). For \(j>0\) the coefficient at
\(-j\) is the same sum without \(r=0\).

Put \(J_n=[z^n]\Theta A\). Pairing the positive and negative
indices gives \(J_0=1\), since
\(\sum_{r,j\ge0}Q^{(r+j)^2}+\sum_{r,j>0}Q^{(r+j)^2}=1\).
For \(n>0\), grouping by \(s=r+|j|\) gives
\[
 J_n=Q^{n^2}+\sum_{s>0}Q^{s^2+n^2}
 \left(\sum_{j=0}^{s}Q^{-2nj}+\sum_{j=1}^{s-1}Q^{2nj}\right).
\]
Multiply by \(1+Q^{2n}\). Each bracket leaves the two endpoints,
so
\[
 (1+Q^{2n})J_n=Q^{n^2}(1+Q^{2n})
    +\sum_{s>0}\left(Q^{(s-n)^2}+Q^{(s+n)^2}\right)
    =1+Q^{n^2+2n}.
\]
Also \(J_n+J_{-n}=1+Q^{n^2}\) by the coefficient difference
of \(A\) above and \(\Theta(Q,1)=1\).
Consequently \(\Theta K=\sum_{n>0}(1+Q^{n^2})h_n\).
The odd-\(n\) part multiplied by \(\Theta\) is \(X(Q,z)\)
by the power-of-two truncation at cutoff one. Since
\(H+H^2=X\) by \(g(w)+g(w)^2=w/(1+w)^2\) with
\(g(w)=w/(1+w)\), removing the odd part proves (1).

## Divisors and the remaining constant term

For each odd \(a<16\), write
\[
 {\cal D}_a=\{d>0:d\equiv\pm a\bmod32\},\quad
 h_a(q)=\sum_{d\in{\cal D}_a}\frac{q^d}{1+q^d},\quad
 G_a(q)=\sum_{\substack{n>0\\ d\in{\cal D}_a}}q^{n(16n+d)} .
\]
At \(Q=q^{64},\ z=q^{4a}\), formula (1) becomes
\[
 \Theta(q^{64},q^{4a})K_{\mathrm{even}}(q^{64},q^{4a})
                       =h_a(q)^8+G_a(q)^4 .
\]
The coefficient at \(q^N\) in \(G_a\) counts the positive
divisors \(n\mid N\) with \(N/n>16n\) and
\(N/n-16n\equiv\pm a\bmod32\).

Use \(t=\Delta(q)\), \(S=\sum_{i\ge0}t^{4^i}\), and the
[theta roots](proth_diffusion_highdigits.md) \(A_i=A_{i,a}\). Then
\[
 X_a=X(q^{16},q^a)=tA_5^2,\qquad
 h_a+h_a^2=X_a,\qquad
 \frac{\Theta(q^4,q^a)}{\Theta(q^{64},q^{4a})}
             =\frac{A_3A_4}{A_5^2}.
\]
The all-even contribution at the hard cutoff \(B\) is therefore
\[
 \bigoplus_a\operatorname{CT}_q S\Theta(q^4,q^a)
       X(q^{64},q^{4a})^{-B}K_{\mathrm{even}}(q^{64},q^{4a})
 =
 \bigoplus_a\operatorname{CT}_q
       S\frac{A_3A_4}{A_5^2} X_a^{-5\cdot2^{L-1}}
                       \left(h_a^8+G_a^4\right).
\]
The exponent uses \(4B=5\cdot2^{L-1}\). The calculation below
removes the \(h_a^8\) summands from this XOR.

## Exact even sections at the prize exponent

The \(h_a^8\) part is algebraic in \(t\). The constant term is
preserved on substituting \(t=\Delta(q)\) because all exponents
of a nonzero integer power have the valuation of that power.
Let \(C\) discard odd exponents of \(t\) and halve the rest.
For each \(k\ge0\) compute
\[
 \operatorname{CT}_t X_a^{-5}
     C^k\left(S A_3 A_4 A_5^{-2} h_a^8\right),
\]
which removes \(2^k\) from the power of \(X_a\).

The replay maintains a set of monomials in
\(t,S,A_3,A_4,A_5,h_a\), with duplicates cancelled. For odd
powers of \(S,h_a\) replace one copy by \(S^4+t\) or
\(h_a^2+t A_5^2\), respectively. Descend from \(i=5\) to 3
and replace a single copy of each odd root power by
\((A_i^2+t^{2^{i-2}-1})/A_{i-1}\), where \(A_2=1\).
This also works for negative powers. Now only \(t\) can have
an odd exponent. Discard those terms and halve all exponents
of the others.

The symbolic sets at steps 18 and 16 agree exactly, and the
intervening set is different. Each periodic set has 22 terms.
Multiplication by \(X_a^{-5}\) and extraction using 96 unit
coefficients gives the following masks at steps 0 through 17,
with bit \(i\) corresponding to \(a=2i+1\). The replay verifies
the pole order in every term is below 96.

~~~text
00 90 f5 fc d4 9f 4b 50 18 36 b4 de 06 a6 3f 84 65 82
~~~

Every mask has even weight. The target step \(L-1=166096400\)
uses the mask 65 in hexadecimal. This proves cancellation and
also proves it for every nonnegative section length \(k\).

Direct enumeration of both sides of the even triangle agreed
with the Lambert and divisor expression on 8,192 coefficients.
At steps zero through six all 56 individual constant terms
agreed with an independent calculation using the original
theta series and Lambert sums in \(q\). The low-priority M4
replay used 0.041 internal CPU seconds, 0.52 seconds elapsed and
40,583,168 bytes peak resident memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_trunc.py
~~~
