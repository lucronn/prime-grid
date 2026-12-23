# Cancellation in the octic divisor sum

For the [6,072,399 final survivors](grid_octic_strips.md), suppose
one can draw independent, exactly uniform divisors of their product.
**If even one label is prime**, the sign of the ordinary sample mean
succeeds with probability at most **53.8% after a trillion draws**.
The root-mean-square error exceeds the signal until at least
\(1.118\cdot10^{14}\) draws. These are bounds on that estimator,
assuming exact arithmetic and free sampling.

For direct summation, the product has at least \(2^{6072399}\)
divisors. Either it has more than \(2^{6218136576}\) divisors,
or the cosine sum on each of the two sample circles loses over
10,532 bits to absolute cancellation in the condition-number sense
below. This alternative holds for any prime count. Algebraic evaluations
that avoid adding the terms individually need a separate analysis.
[Contour calculation](grid_octic_frequency.md) · [Replay](grid_octic_frequency_noise.py)

## Factors and phases

Write \(n=6072399,\ T=332192809,\ C=T+12\),
\(M=\prod_v N_v\), \(\tau=\tau(M)\) and \(D=\log_2\tau\). Use the
product, including all multiplicities. Define
\[
 X_d=\pi\log_2(d/\sqrt M),\qquad
 f(z)=\sum_{d\mid M}\cos(X_d/z)=\sum_{d\mid M}\exp(iX_d/z).
\]
Pairing opposite divisors proves equality. For a uniform divisor,
each valuation at \(p^e\parallel M\) is independently uniform
on \(0,\ldots,e\). With \(b=\log_2 p,\ a=(e+1)b/2\),
\[
 \frac{f(z)}{\tau}=\prod_p f_p(z),\qquad
 f_p(z)=\frac{\sin(\pi a/z)}{(e+1)\sin(\pi b/(2z))}.
\]
Removable zeros use the continuous value.

Each label has \(T+3<\log_2 N_v<T+20\) by
\(16t^8<F(t)<32t^8\) and the [grid range](grid_octic.md).
Every prime divisor exceeds \(536838145>2^{28}\).
A prime label occurs once and has \(a=b\in(T+3,T+20)\).
A proper factor satisfies \(b<T-8\). A shared prime occurs on at
most eight labels, because it exceeds the index span and there are
eight root classes. The [pairwise bound](grid_octic_batch.md) gives
at most 1,650 bits of that prime's contribution on every label except
one of maximal valuation. Hence
\[
 eb<T+11570,\qquad \omega(M)>nT/(T+11570)>6072187 .
\]
For a shared prime \(b<1650\), so \(a<(T+13220)/2\).
For an unshared prime of multiplicity at least two,
\(a<3(T+20)/4\). In particular every composite contribution has
\(a<T-8\). At \(T\) its factor is positive and every prime label
gives a negative cosine. The sign is exactly the parity sign of the
prime count.

A sharper count works for **any subset** of \(n\) labels with \(r\)
prime hits. Write \(\delta=\log_2(9)/8\). Then
\[
                         D\ge n+(n-r)\delta .
\]
Split \(\log_2(e+1)\) equally among the \(m\le8\) labels containing
\(p\). Each gets at least \(\log_2(m+1)/m\ge\delta\), and an
unshared factor gives at least one. Prime labels get exactly one.
A composite with an unshared factor gets at least \(1+\delta\)
if there is another factor, or at least \(\log_2 3\) for a prime
power. Four distinct shared factors already give
\(4\delta=\log_2 3>1+\delta\). If all factors are shared and
there are at most three distinct ones, then \(b<1650\) for each.
At least one exponent exceeds \(T/(3\cdot1650)>65536\), so that
factor gives more than two bits to the label. Summing proves the claim.

## Absolute cancellation, including the sample circles

For every \(|z-C|\le30\), put \(B_z=\log_2(\tau/|f(z)|)\), infinite
at a zero. The condition number \(\sum|\exp(iX_d/z)|/|f(z)|\)
is at least \(2^{B_z}\) by opposite pairing. We have
\[
                 D B_z \ge
 \frac{0.99999\,\pi^2 n^2}{8\log 2}>6.56\cdot10^{13}.                 \tag{1}
\]
Here and below \(\log\) without a subscript is natural.

In Euler's product for \(f_p\) the denominator cancels precisely the
indices divisible by \(e+1\), leaving factors
\(1-(a/(z\ell))^2\) over positive \(\ell\) with \(e+1\nmid\ell\).
Let \(w=(a/(|z|\ell))^2<1.0000003\). Then
\[
 |1-w e^{-2i\arg z}|
 \le |1-w|+2w|\sin\arg z|\le \exp(-0.999999w).
\]
Indeed \(2|\sin\arg z|<2\cdot10^{-7}\). For \(w\le1\) use
\(1-u\le e^{-u}\), and for \(w>1\) the middle expression is
below \(10^{-6}\). Summing the logarithmic bound over \(\ell\)
and using \(|z|\le T+42\) gives
\[
 -\log|f_p(z)|\ge \frac{0.99999\,\pi^2 e(e+2)b^2}{24T^2}.             \tag{2}
\]
For a composite contribution at real \(T\), the coefficient 0.99999
can be replaced by 1 since \(a<T\). By Cauchy–Schwarz,
\[
 (nT)^2<\left(\sum eb\right)^2
 \le\sum e(e+2)b^2\cdot\sum\frac e{e+2}
 \le\sum e(e+2)b^2\cdot D/3 .
\]
The last inequality follows from \(3e/(e+2)\le\log_2(e+1)\)
by equality at one and comparison of derivatives. This proves (1).
If \(D\le1024n\), the unrounded bound gives \(B_z>10550\).

If a prime is present, separate its cosine. On the disk this factor
has magnitude at most \(\sinh(39\pi/(2(T-18)))\) by \( |z-b|<39\).
Every other term in (2) has \(e(e+2)b^2>3\cdot28eb\).
With \(A=\pi^2\cdot28(n-1)/(8T)>0.63\) this yields
\[
 |f(z)|/\tau<9.9\cdot10^{-8},\qquad
 |f(T)|/\tau\le(10\pi/T)\exp(-A)<5.1\cdot10^{-8}.
\]
At \(T\) the separated prime contributes at most \(10\pi/T\).
Each additional prime also satisfies (2) with coefficient 1 there,
since its cosine is below \(10^{-7}\) and
\(\pi^2 b^2/(8T^2)<2\).

## Ordinary sampling at the sign frequency

Let \(Y=\cos(X_d/T)\), with mean \(\mu\) and variance \(\sigma^2\).
For each prime power write
\[
 U_p=(2J_p-e)x_p,\quad x_p=\pi b/(2T),\qquad
 g_p=\mathbb E\cos(2U_p)=
 \frac{\sin(2(e+1)x_p)}{(e+1)\sin(2x_p)} ,
\]
where \(J_p\) is the divisor valuation. Symmetry gives
\(\mathbb E Y^2=(1+\prod g_p)/2\).

Assume a prime label is present, and separate its phase
\(\pm x\) from the remaining independent sum \(U\). Conditioning gives
\[
 \mu=\cos x\,\mathbb E\cos U,\qquad
 \sigma^2\ge \sin^2x\,\mathbb E\sin^2 U.
\]
In fact \(\mathbb E\sin^2 U\ge(\mathbb E\cos U)^2\).
If any remaining \(g_p<0\), then
\[
 2\mathbb E\sin^2 U\ge1-|g_p|=2\mathbb E\cos^2 U_p
                  \ge 2 f_p(T)^2\ge2(\mathbb E\cos U)^2.
\]
Otherwise all remaining factors are composite contributions with
\((e+1)b\le T\). Indeed \(g_p\) is negative for a prime label and
for a composite contribution with \(T<(e+1)b<2T\).
The real Euler product thus applies also at twice their frequency.
It gives \(\prod g_p\le e^{-4A}\) and
\((\mathbb E\cos U)^2\le e^{-2A}\). Their required ratio is at least
\(\sinh(2A)>1\). Consequently
\[
            \frac{\sigma^2}{\mu^2}\ge\cot^2(10\pi/T)>1.118\cdot10^{14}. \tag{3}
\]
No balance assumption on the sizes of the factors enters this estimate.

### A uniform moment bound

The next two estimates apply to any prime count. They hold also with
\(T\) replaced in the phases by \(H\in[T-2,T+42]\) whenever
\(|b-H|\ge1\) at every factor of multiplicity one.

First, \(\mathbb E|Y|^3\le2.402(\mathbb E Y^2)^{3/2}\).
If \(\mathbb E Y^2\ge1/4\), use \(|Y|\le1\).
Otherwise \(\prod g_p<-1/2\), so every \(|g_p|>1/2\).
For \(e\ge2\) a negative \(g_p\) requires
\(2x_p\in(\pi/(e+1),2\pi/(e+1))\). There
\((e+1)\sin(2x_p)>2\), excluding this case.
Thus every negative \(g_p\) comes from a two-point phase
\(\pm x_p\). Subtract the corresponding \(\pm\pi/2\) from each
such phase. Since their number is odd, \(|Y|=|\sin V|\) for the
resulting independent sum \(V\).

Each centered uniform grid has fourth moment at most three times its
squared variance, by summing fourth powers, so \(\mathbb E V^4\le3s^2\)
for \(s=\operatorname{Var}V\). Also \(|\prod g_p|\le e^{-2s}\).
For unmodified phases this follows from the doubled-frequency Euler
product with variance \(e(e+2)x_p^2/3\). Modified two-point phases
use \(\cos y\le e^{-y^2/2}\) for \(|y|\le\pi/2\).
Thus \(s<(\log2)/2\) and
\[
 \mathbb E Y^2\ge(1-e^{-2s})/2\ge s/(2\log2),\qquad
 \mathbb E|Y|^3\le\sqrt{\mathbb E Y^2\cdot3s^2}.
\]
This proves the first estimate since \(2\sqrt3\log2<2.402\).

Second, if the distance from \(b\) to \(H\) at all single factors
is at least \(\Delta\), using \(\Delta=3\) at \(T\) and 1 elsewhere,
\[
 \mathbb E Y^2\ge
       \frac{1-\exp(-\pi^2\Delta^2\cdot6072188/(2H^2))}{2}.             \tag{4}
\]
For \(e=1\), bound \(|\cos(\pi b/H)|\) by the Gaussian at its
distance to the nearest multiple of \(\pi\). For \(e\ge2\),
the negative case has magnitude below \(1/2\) and the positive
case satisfies the stronger doubled-frequency bound since \(b>28\).
Multiply these estimates. At \(T\) the lower bound exceeds \(2^{-30}\).

### Sign probability

With a prime present, Minkowski's inequality for the third absolute
moment and (3) give
\[
 \frac{\mathbb E|Y-\mu|^3}{\sigma^3}
 \le\left(2.402^{1/3}\sqrt{1+(\mu/\sigma)^2}
                     +|\mu|/\sigma\right)^3<2.41.
\]
By the Berry–Esseen inequality with constant 0.56, the probability
that the mean of \(m\) iid draws has the correct sign is at most
\[
 \Phi_{\rm normal}\!\left(\sqrt m\tan(10\pi/T)\right)
                       +1.36/\sqrt m .
\]
This even credits ties as successes. The replay bounds this by
54.4% for \(1000\le m\le10^{12}\), 53.8% at \(10^{12}\),
and 95% for \(10^{12}\le m\le3\cdot10^{14}\).
The bound concerns the ordinary mean at \(T\) with a fixed sample
count. Structured sampling and other statistics are outside it.
[Berry–Esseen constant for iid draws, Shevtsova](https://arxiv.org/abs/1111.6554)

## Pairing opposite terms

Cauchy–Schwarz gives
\(\mathbb E|Y|\ge(\mathbb E Y^2)^2/\mathbb E|Y|^3
\ge\sqrt{\mathbb E Y^2}/2.402\).
At \(T\) this exceeds \(2^{-17}\). With a prime present, (3) also
gives \(\mathbb E|Y|/|\mu|>4300000\).

On either \(|z-C|=14\) or the Möbius sample circle
\(z=T-7+16(1+w)/(1-w),\ |w|=1/2\), write \(z=a+iy\).
Then \(T-2\le a\le T+41\), and the second circle has center
\(T+59/3\) and radius \(64/3\).
If \(a\le T+1\) or \(a\ge T+22\), use
\[
 |\cos(X_d/z)|\ge|\cos(X_d/H)|,\qquad H=|z|^2/a .
\]
This \(H\) satisfies the stated range and separation conditions.
Equation (4) with \(\Delta=1\) gives mean absolute cosine above
\(2^{-18}\). On the remaining arcs \(|y|>8\), and writing
\(1/z=u+iv\) gives \(|(u-1/T)/v|<23/8\).
For any real \(X\),
\[
 |\cos(X/T)|\le|\cos(uX)|+|X||u-1/T|
 \le\sqrt{1+(23/8)^2}\,|\cos(X/z)|.
\]
Here \(|\cos(X/z)|^2=\cos^2(uX)+\sinh^2(vX)\).
Using the unrounded (4) at \(T\) gives the same \(2^{-18}\) bound.
Thus the absolute cosine condition number on both circles exceeds
\(2^{B_z-18}\).

The replay evaluated 180 divisors on five small products with repeated
and uneven factors. The direct sums at real and complex frequencies
agreed with the sine products and both moment regimes occurred.
The production estimates use the certified size and sieve bounds only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_frequency_noise.py
~~~
