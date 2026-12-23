# Low bits of the multiplication-walk traces

On the [11,186,716-label pool](proth_cm58wrapkernel.md) let
\(M=332192807,\ n=1+k2^M,\ k=29(3073+6i)^2<2^{63}\).
Use the random multiplication transition
\(B_{xy}=\gcd(x,n)[\gcd(x,n)\mid y]/n\).
An exact test uses at most 24 positive powers, accounting
for cancellation between different prime factors.
\[
 \boxed{n\text{ prime}\quad\Longleftrightarrow\quad
    \operatorname{Tr}(B^t)\equiv1\bmod 2^{189824498}
                \quad\text{for }t=1,\ldots,24 .}
\]
The denominators are odd. A much smaller precision of
\(24(r+1)\) bits rejects every composite having any prime
factor \(p\) with \(\nu_2(p-1)\le r\).
A second construction uses one trace modulo a randomly chosen
prime of at most 160 bits, with false inclusion probability below
\(2^{-107}\) across the pool. Its polynomial readout gives
the shortlisted indices when at most twelve pass the check.

Both constructions require the trace values. Evaluating the
one-step trace by direct row counts took 46.883 ms for 73 small
inputs, versus 0.02116 ms for their base-three Proth tests.
Fast evaluation at the prize scale remains open.
[Replay](proth_cm58wrapwalktrace.py)

## A parity polynomial protects against cancellation

Grouping rows by the GCD gives the integer traces
\[
 C_t=n^t(\operatorname{Tr}B^t-1)
    =\sum_{\substack{d\mid n\\d>1}}z_d^t,\qquad
 z_d=\frac nd\varphi(d).
\]
Indeed the GCD class \(n/d\) has \(\varphi(d)\) elements and
stay probability \(\varphi(d)/d\), with triangular transitions
between classes. For a prime \(C_t=(n-1)^t\). Otherwise set
\[
 r=\min_{p\mid n}\nu_2(p-1),\quad
 A=\sum_{\substack{p^a\parallel n\\\nu_2(p-1)=r}}a,\qquad
 b=1+\nu_2(A).
\]
All prime factors exceed \(2^{29}\), so their number with
multiplicity satisfies \(\Omega\le\lfloor(M+63)/29\rfloor
=11454926<2^{24}\). Thus \(b\le24\). Each \(z_d/2^r\) is
integral. Exactly \(A\) of these integers are odd, since
\(\nu_2(z_d)=\sum_{p\mid d}\nu_2(p-1)\).

For positive \(b\), put
\[
 F_b(x)=\sum_{j=1}^{b}(-2)^{j-1}\binom{x}{j}
       =\sum_{t=1}^b f_t x^t.
\]
Its coefficients have odd denominators by
\(\nu_2(j!)\le j-1\). By the binomial expansion of
\((1-2)^x\) the polynomial agrees with the oddness indicator
modulo \(2^b\) for every nonnegative integer \(x\). Its degree
is minimal for this particular pointwise property since the
\(b\)-th forward difference of oddness at zero is
\((-2)^{b-1}\), nonzero modulo \(2^b\).
Consequently
\[
               \sum_{t=1}^b f_t C_t/2^{rt}
                   \equiv A\ne0\bmod2^b.
\]
For at least one \(t\le b\),
\(\nu_2(C_t)\le rt+b-1\). In particular precision \(b(r+1)\)
suffices whenever the prime trace would vanish after subtracting
one at that precision. The test can check all 24 powers directly
without knowing \(A,b,r\).

## Bounding the worst precision

Write the prime factors with repetitions as \(p_j=1+xu_j\)
with \(x=2^r\) and \(u_j\) positive, ordered increasingly.
Since \(n\ge(1+x)^2\), \(r<M\). The sum \(\sum u_j\) is
divisible by \(2^{\min(r,M-r)}\) by expanding the product
modulo \(x^2\). Thus \(A\) is even. If \(2r>M\), the largest
prime exceeds \(2^M/\Omega\) while another exceeds \(2^r\),
contradicting \(n<2^{M+63}\) since \(\Omega<2^{24}\).
Hence \(z=\sum u_j/x\) is a positive integer. Since
\(u_\Omega\ge xz/\Omega\), with \(V=\prod_{j<\Omega}u_j\),
\[
        n>x^{\Omega+1}Vz/\Omega,\qquad
        (\Omega+1)r<M+87 .                                  \tag{1}
\]

For \(\Omega=3\), \(b=2\). When \(\Omega\ge5\) use
\(\Omega\ge 2^{b-1}\), giving \(b/(\Omega+1)\le1/2\)
as for \(\Omega=3\). Thus in these cases \(b(r+1)\)
is below \((M+87)/2+24\). The remaining two cases admit
sharper estimates using the special size of \(n-1\).

### Two factors

Here \(b=2\). Write \(u=u_1\). Equation (1) gives
\(uz<2^{M+64-3r}=L\). From
\[
         n=(1+ux)(1-ux+zx^2)
\]
we obtain \(z\equiv u^2\bmod 2^{\min(r,M-2r)}\).
Equality as integers would give \(n=1+u^3x^3\). The two
\(u_j\) are odd since \(A=2\), so this would force
\(M=3r\) despite \(M\equiv2\bmod3\). Since \(z,u^2<L^2\),
\(\min(r,M-2r)<2(M+64-3r)\). Therefore
\[
           r<\max\{(2M+128)/7,(M+128)/4\}
             =(2M+128)/7.
\]
This gives \(2(r+1)\le189824498\).

### Four factors

Now \(b\le3\), \(Vz<2^{M+65-5r}=L\), and \(4r\le M\) by (1).
Let \(h_j\) be the sum of all monomials of degree \(j\) in
\(u_1,u_2,u_3\) with coefficient one. The reciprocal of the
first three factors modulo \(x^4\) gives
\[
   1-h_1x+zx^2=1+xu_4\equiv1-h_1x+h_2x^2-h_3x^3\bmod x^4.
\]
Thus \(z\equiv h_2-xh_3\bmod x^2\). But \(z<L\),
\(0<h_2<6L^2\) and \(0<h_3<10L^3\).
If \(x\ge16L^3\), first reducing modulo \(x\) gives
\(z=h_2\), then \(x\mid h_3\), a contradiction.
Hence \(16r<3M+199\), so \(3(r+1)\le186858492\).
All three precision bounds lie below \(M\), proving the test.

## A collision through 27 bits at every time

Use the 181-bit inputs from the [Jacobi diffusion control](proth_cm58wrappaley.md),
with \(M=125\). One is prime. The composite has three distinct
prime factors with valuations of \(p-1\) equal to \(13,15,13\).
It matches the prime traces through 27 bits **for every
positive integer time**.

Indeed for any squarefree \(n\), writing \(E_j\) for the
elementary symmetric sums in \(p-1\) gives
\[
 D=C_1-(n-1)=\prod_{p\mid n}(2p-1)-2n+1
            =\sum_{j\ge2}(2^j-2) E_j .
\]
The unique pair of minimum valuation gives \(\nu_2(D)=27\),
and \(\nu_2(C_1)=27\) as \(125>27\). At \(t=2\) the two
minimal \(z_d\) give odd squares summing to two modulo four
after division by \(2^{26}\), and all other terms vanish
at that precision. For \(t\ge3\) every term vanishes modulo
\(2^{39}\). In general for \(n=pq\) with distinct primes,
\(D=2(p-1)(q-1)=2\varphi(n)\), so knowing the entire one-step
trace recovers \(p+q=n+1-D/2\) and hence both factors.
The example contains small factors and illustrates a limitation
of fixed low precision.

## A short randomized residue for the pool

There is a nonnegative one-step discrepancy for every odd \(n\),
\[
         D=n\operatorname{Tr} B-(2n-1)
            =\sum_{x=1}^{n-1}(\gcd(x,n)-1).
\]
It vanishes exactly on primes. For a composite,
\(0<D<n\tau(n)<2^{M+63+11454926}\) since
\(\tau(n)=\prod(a+1)\le2^\Omega\).
Choose one fresh uniform prime \(q\) in \([2^{151},2^{160})\)
after fixing the labels. It is enough to evaluate each \(D_i\)
as an integer residue modulo \(q\). Using \(n_i B_i\) with
integer entries also handles \(q\mid n_i\).

Across the whole fixed list there are at most
\(11186716\lfloor(M+63+11454926)/151\rfloor
=25458873700108<2^{45}\) primes of this size dividing a
positive \(D_i\). For \(X=2^{160}\), the central binomial
coefficient is at least \(2^X/(X+1)\), and each prime contributes
a power at most \(X\) by the factorial valuation formula.
Hence \(\pi(X)\ge(X-161)/160\), leaving more than \(2^{152}\)
primes after removing all integers through \(2^{151}\).
The probability that any composite joins the zero set is
below \(2^{-107}\). Every actual prime belongs to it for
every choice of \(q\).

### Truncated readout

Use the [384-bit weights and Newton decoder](proth_cm58wrapgate.md).
Split each weight \(w_i\) into three unsigned 128-bit limbs
\(w_{i,l}\). In the field modulo \(q\), retain only degrees
zero through twelve in
\[
   P(Z)=\prod_i(Z+D_i),\qquad
   Q_l(Z)=Z\sum_i w_{i,l}\prod_{j\ne i}(Z+D_j).
\]
When inserting one label, update each numerator to
\((Z+D_i)Q_l+Z w_{i,l}P\) using the old \(P\), then update
\(P\) to \((Z+D_i)P\). If the truncated \(P\) is zero,
more than twelve labels passed. Otherwise its first nonzero
degree \(c\) counts the passes. For each limb,
\[
        \frac{[Z^c]Q_l}{[Z^c]P}=\sum_{i:D_i=0\bmod q} w_{i,l}.
\]
Each sum is less than \(12\cdot2^{128}<q\), so ordinary
recombination gives the exact integer weight sum. The decoder
recovers all passing indices, including any accidental zeros.
The resulting shortlist still requires direct primality proofs.
The compression concerns the readout. Computing the initial
traces from explicit rows visits \(n_i-1\) locations per label.

## Checks

For all 73 Proth inputs \(1+k2^m\le25000\) with odd
\(k<2^m,\ 3\le m\le13\) and residue 17 modulo 24, 1,752 trace
residues from direct GCD class counts agreed with independent
factor products. The exact one-step discrepancy, FLINT and
base-three Proth agreed on 29 primes and 44 composites.
At these smaller exponents, reducing every trace only modulo
\(2^m\) left two composite collisions, 545 and 17,153.
The large-\(M\) bounds apply at the stated prize parameters.

Compressed prime powers exercised each \(b=1,\ldots,24\).
A second calculation checked the reciprocal congruences on 390
two-factor and 211 four-factor inputs at smaller exponents.
The pooled decoder passed all counts from zero to twelve,
recognized overflow at thirteen, and retained an injected
modular collision alongside the true zero. The replay uses
a fixed seed for its test prime. The probability bound assumes
a fresh uniform draw independent of the list.

The timing at the top uses the median of three runs per method.
The final replay took 0.233 internal CPU seconds, 0.63 seconds
elapsed and 58,408,960 peak resident bytes. Earlier runs were
additional. One low-priority thread ran without GPU or Colab.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapwalktrace.py
~~~
