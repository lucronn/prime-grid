# Forcing every extra term to vanish for one multiplier

For \(n=1+29\cdot2^{332192807}\) I constructed an auxiliary
theta row at level **166,096,390**. Each of the **15,720**
noncentral terms that pass the residue filter has a verified
prime divisor \(3\bmod4\) to exponent one in its shifted argument.
Their total contribution is zero. The central term is the desired
raw parity and still needs evaluation. Its new coefficient index
has **166,096,421 bits**. This reduces the field level at the
expense of a larger index and a large power in the formula.
[Replay](proth_diffusion_auxiliary.py) ·
[Original level split](proth_diffusion_cartier.md)

## The coefficient identity

Use the [filtered series](proth_diffusion_cusps.md)
\(F=(W+W^4)W^4,\ W=\sum_{x>0,\,3\nmid x}q^{x^2}\) in
characteristic two. Thus \(F\) is supported at exponents
\(2\bmod3\), and each coefficient counts positive odd/even
two-square representations with both coordinates prime to three,
modulo two. Write \(m=332192807,\ h=29,\ n=1+h2^m\). At level
\(j\ge3\) set \(M=2^j,\ Q=q^{2M}\). Write
\[
 Y_a(q)=\sum_{x\equiv a\bmod M}q^{x^2},\qquad
 H=\sum_{v\equiv1\bmod 2M}([q^v]F)q^v .
\]
In \(Y_a\) the variable \(x\) runs over all integers. Choose
\(0<a<M/2,\ 3\mid a,\ a\) odd, and put
\[
 c=1+7a^2,\qquad
 Z_a(Q)=H\,\frac{Y_a(q^7)}{Y_1(q)^c}.
\]
The leading powers of \(q\) cancel after taking the factor \(q\)
out of \(H\), and the remaining series is in \(Q\). Suppose
\(2^s\mid c\) and \(2^s(M^2-2M)>h2^m\). Then
\((Y_1/q)^{-c}\) is one through the entire requested range,
by Frobenius. Since \(n\equiv1\bmod 2M\) for \(j<m\), we get
\[
 [Q^{h2^{m-j-1}}]Z_a
  =\bigoplus_{\ell\in\mathbb Z}[q^{N_\ell}]F,\qquad
 N_\ell=n-7M\ell(M\ell+2a).
\]
A negative index gives zero. Modulo three, \(N_\ell=2-\ell^2\),
so only multiples of three survive. The central argument \(N_0=n\)
is independent of \(a\). We can choose the auxiliary row to
control the others without using information about the answer.

### Why the additional row has fixed base cost in field degree

For \(x,y\equiv a\bmod M\), write \(u=(x+7y)/8,\ v=(x-y)/8\).
Then \(x=u+7v,\ y=u-v\) and \(x^2+7y^2=8(u^2+7v^2)\).
For the row \(B_b(q)=\sum_{z\equiv b\bmod8}q^{z^2}\) this gives
\[
 Y_a(q)Y_a(q^7)=
 \sum_{b=0}^7Y_{a+bM/8}(q)^8 B_b(q^7)^{M^2/8}.
\]
Indeed \(v=(M/8)z\) and \(u\equiv a+v\bmod M\). Divide by
\(Y_a(q)\) to express the new row using the ordinary level-\(j\)
tower and the rows modulo eight at \(q^7\).

In fact one additional scalar \(T=\Delta(q^7)\) suffices. Put
\(t=\Delta(q),\ Y=B_1(q),\ Y'=B_1(q^7)\). At \(M=8,\ a=1\)
the same identity gives
\[
 YY'=Y^8+(Y')^8+t^8T^{32}+t^{32}T^8.
\]
For \(a=3\), replace \(Y,Y'\) by \(t+Y,T+Y'\) respectively.
Adding the equations and dividing by \(tT\) gives
\(1+Y/t+Y'/T=(t+T)^8/(tT)\). By the
[theta quadratic](proth_eta_field.md),
\((Y/t)^2+Y/t=t^8\) and likewise for \(Y'/T\). Squaring the
last sum and adding it back now gives
\[
 (t+T)^8=tT(1+tT),\qquad tY'=TY+t^2T^2 .
\]
Here \((t+T)^8\) is nonzero, so cancellation is valid.
The remaining rows are \(B_0=1,\ B_4=0,\ B_{\pm2}(q^7)=T^4\)
and the odd rows already given. Thus the extension has degree
at most eight. This field description leaves the cost of powering,
sectioning and reading the coefficient open.

## A concrete choice for the prize candidate

Take \(j=166096390\) and \(s=32\). Here
\[
 h2^m/M^2=29\cdot2^{27}=3892314112<2^{32}.
\]
For \(a<M/4\) the last possible absolute row is exactly 23,580.
Indeed for \(L=23580\),
\(7L(L+1/2)<3892314112<7(L+1)(L+1/2)\).
This leaves 7,860 nonzero rows on each side after the residue
filter.

Start with the root \(a=1\bmod 4\) of \(1+7a^2=0\bmod8\).
If the equation holds modulo \(2^i,\ i\ge3\), adding \(2^{i-1}\)
toggles bit \(i\) of \(1+7a^2\) and preserves all lower bits.
Use this lift through \(i=31\), fixing one residue modulo \(2^{32}\).
Also impose \(a=0\bmod3\). In increasing order of nonzero
\(\ell\equiv0\bmod3,\ |\ell|\le23580\), take successive
primes \(p_\ell>23580,\ p_\ell=3\bmod4\), beginning with
23,599 and ending with 402,263. Impose
\[
 a\equiv
 (n-7M^2\ell^2-p_\ell)(14M\ell)^{-1}\pmod{p_\ell^2}.
\]
Every inverse exists, and all the moduli are pairwise coprime.
A balanced Chinese remainder tree gives the least nonnegative
solution. It has 546,170 bits, giving \(0<a<M/4\), and the power
\(c\) has 1,092,342 bits. The SHA-256 of the minimal unsigned
big-endian encoding of \(a\) is

~~~text
f0e6980d9b55ba610519dc5d2c44f9de31dcb775befde7754402573296677b3c
~~~

A second pass reduced the constructed integer through the tree
and checked each prime and
\[
 n+7a^2-7(a+M\ell)^2=p_\ell\bmod p_\ell^2
\]
using separate modular powers for \(2^m\) and \(2^j\).
Since minus one is a nonsquare modulo each such prime, divisibility
of a sum of two squares would force divisibility of both coordinates,
contradicting the remainder modulo \(p_\ell^2\). All 15,720
extra coefficients vanish. This proves the isolated equality
\[
 [Q^{29\cdot 2^{166096416}}]Z_a=[q^n]F .
\]
The divisibility checks address only the shifted arguments.
The unknown bit on the right can still be zero or one.

### Can the eight-row identity give the central bit directly?

In a point \(x^2+y^2=n\) with \(x\) odd, \(4\mid y\) by
reduction modulo eight, so \(x^2=1\bmod16\). In contrast,
\(16\mid1+7a^2\) forces \(a^2=9\bmod16\). Thus \(x\) is
never \(\pm a\bmod8\). The product formula for matching
indices cannot take the odd square of the central point as
its first input. On the prime control these residues are
1 and 5 modulo eight.

Choose the sign \(X=\pm x\) with \(X=a\bmod4\). Then
\(u=(X+7a)/4,\ v=(X-a)/4\) are odd and
\[
 x^2+7a^2=2(u^2+7v^2),\qquad 2X=u+7v,\qquad 2a=u-v .
\]
The analogous transformation with divisor four works but keeps
the constraint on the difference of the new coordinates. All
440 checks of these residue and inverse identities passed.

## How far can bounded trial division take this construction?

At level \(j=166095380\), every choice \(0<a<M/2\) leaves
more than \(2^{1001}\) distinct positive shifted arguments with
no prime divisor through \(B=2^{34}\). This bounds the technique
of removing each extra term by a small prime when the denominator
is invisible. Other identities for the combined sum remain possible.

Take \(\ell=3r,\ 1\le r\le X=2^{1020}\). Then
\(m-2j=2047\), so \(7\ell(\ell+1)<29\cdot2^{2047}\) gives
positivity, and the shifts increase strictly. The arguments
are odd, 2 modulo three, and 5 modulo seven. Each other prime
\(5\le p\le B\) removes at most two residue classes of \(r\)
by the quadratic formula over the finite field. Write
\(\delta_p\le2/p\) for their fraction. We have
\(\sum\delta_p<7\). In detail, putting \(z=1+1/\log B\),
\[
 \sum_{p\le B}\frac1p
 \le \log\zeta(z)+\frac1{\log B}\sum_{p\le B}\frac{\log p}p
 \le \log(1+\log B)+1+\frac{\log4}{\log B}.
\]
The first step uses \(1-e^{-x}\le x\) and the Euler product.
The second uses the integral estimate for \(\zeta\) and
\(\log(B!)\ge B\sum_{p\le B}(\log p)/p-\sum_{p\le B}\log p\).
The last sum is at most \(B\log4\) by multiplying the bounds
on primes in successive dyadic intervals from the central
binomial coefficients. Subtract \(1/2+1/3\) and double for the
claimed bound. Thus
\(\prod(1-\delta_p)>\exp(-35/3)>2^{-17}\), since
\(-\log(1-u)\le5u/3\) for \(0\le u\le2/5\).

Truncate inclusion-exclusion after 27 primes per intersection.
This is a lower bound. In the product model it differs from the
full product by at most \(7^{28}/28!<2^{-19}\) by the next
Bonferroni bound. For the integer interval each intersection of
\(r'\) conditions uses at most \(2^{r'}\) residue classes, so all
rounding errors together are less than
\((2B)^{28}=2^{980}\). Hence more than
\(X2^{-18}-2^{980}>2^{1001}\) arguments survive. This counts
arguments requiring further work, with no assumption on primality
or on their two-square parities.

## Controls and cost

The [script](proth_diffusion_auxiliary.py) directly compared the
theta change of variables on 30 rows through degree 4,095 and
checked both final identities for \(T,Y'\) to that precision.
It checked the shifted coefficient formula against direct
two-square counts on 2,418 smaller inputs, including 771 set bits.
Ten outputs changed when using auxiliary rows without the extra
divisibility constraints.

For the certified prime \(1+29\cdot2^{93}\), at \(j=44,\ a=13725\),
the six relevant noncentral rows \(-9,-6,-3,3,6,9\) have respective
prime divisors \(67,491,1283,71,11,227\), each exactly once.
The central coefficient is one by the Proth and two-square checks.
The new expression therefore preserves this prime.

On one low-priority Apple M4 thread the script used 0.2776 CPU
seconds internally, 0.61 seconds elapsed and 47,284,224 bytes
peak resident memory. This times the construction and checks.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_auxiliary.py
~~~
