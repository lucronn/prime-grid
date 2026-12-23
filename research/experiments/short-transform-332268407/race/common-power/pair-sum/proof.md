# Pairing divisors by their distance from 1

Let \(m=332192808,\ N=1+2^m u\), with \(1\le u<2^{28}\) odd. For every
nontrivial divisor pair of \(N\), give both factors the same sign so each
is \(1\bmod4\). Let \(d\) be the factor of smaller absolute value, and set
\(a=v_2(d-1)\).

**Result.** In every class \(a\ge84\,709\,167=\lceil0.255m\rceil\),
the only possible pairs come from the identity
\[
 N=1+2^m x^3=(1+2^{m/3}x)(1-2^{m/3}x+2^{2m/3}x^2).
\]
Each odd cube \(u=x^3\) contributes exactly one pair in these classes.
There are 323 such positions, so the XOR over this part of the divisor
count and the full odd batch is 1. On a subset the answer is the parity
of the cubes it contains. All these positions are composite.

The elementary size bound alone leaves classes through \(110\,730\,946\).
The interpolation below settles another 26,021,780 classes including
the cube exception. This counts classes only. The remaining low classes
still require an efficient evaluation to give a prime screen, and the
screen would still need a primality proof for any survivor.
The separate [odd-multiplicity sieve](sieve.md) certifies 124,283,118
zero bits directly.

## Orientation and elementary size bound

An odd square root of \(1\bmod2^m\) is \(\pm1\bmod 2^{m-1}\) since
the two adjacent even numbers on either side of it have smaller
valuation 1. As \(1<\sqrt N<2^{m-1}-1\), \(N\) is nonsquare. Write
\(de=N\), \(1<|d|<|e|\). The chosen signs exist since \(N\equiv1\bmod4\).
Now \(2\le a<m\) by the size of \(d\), so \(v_2(e-1)=a\) too. Put
\(L=2^a,\ d=1+Lx,\ e=1+Ly\). The integers \(x,y\) are odd, have the
same sign, and \(|x|<|y|\). Thus
\[
 x+y+Lxy=2^{m-a}u,\qquad 0\ne x+y\equiv0\bmod 2^{\min(a,m-a)}.
\]
It follows that \(|e|\ge L|y|/2\ge2^{a+\min(a,m-a)-2}\).
If \(a>m/2\), this would give \(|d|<2^{30}\), contradicting
\(|d|\ge L/2\). Hence
\[
 |d|<2^{m-2a+30},\qquad 3a\le m+31.
\]
In particular \(a\le m-2\), so \(x+y\equiv0\bmod4\). Exactly one
signed factor is \(1+L\bmod4L\) and the other is \(1-L\bmod4L\).
With the [Lambert notation](../stationary/conjugates.md) over \(\mathbf F_2\),
\[
 X_{a,b}(q)=\sum_{d>0,\ d\equiv\pm b\bmod 4L}\frac{q^d}{(1+q^d)^2},
 \qquad
 \frac{\tau(N)}2\bmod2=1+\sum_{a=2}^{\lfloor(m+31)/3\rfloor}
 [q^N]X_{a,1+L}(q).
\]
Here the leading 1 counts the trivial pair. The expansion of each
summand counts odd multiples of one positive divisor, and the signed
orientation chooses exactly one member of each nontrivial pair.

## Small factors within the high classes

Assume \(a\ge0.255m\). Put \(\beta=\log_2|d|/m\). The elementary bound
gives \(\beta<0.4902\). When \(\beta<0.375\), write \(t_0=(x+y)/L\).
This is integral by \(a\le m/2\). Then
\[
 x^2-t_0=Lxt_0-2^{m-2a}u\equiv0\bmod2^{a-31},
\]
using \(3a\le m+31\). On the other hand
\[
 |x|<2^{(0.375-0.255)m+1},\qquad
 |t_0|\le4N/(|d|L^2)<2^{m-3a+31}.
\]
Consequently \(|x^2-t_0|<2^{a-31}\), forcing \(t_0=x^2\), and
\(N=1+L^3x^3\). Since \(u,x\) are odd and \(u>0\), \(3a=m\) and
\(u=x^3\). Conversely the displayed factorization has smaller signed
factor \(1+2^{m/3}x\), yielding exactly this class and pair.

## Finite Laurent interpolation for the remaining factor sizes

Suppose \(0.375\le\beta\le0.4902\). Set \(Y=d-1,\ W=N-1\), both
\(-1\bmod |d|\). The following certificate rules out this entire
range. Partition it at the points
\[
 (3750,4193,4444,4545,4615,4666,4705,4736,4761,4782,4799,4814,4902)/10000 .
\]
For successive numerators \(b_0,b_1\), use every integer pair
\(0\le i\le75,\ -25\le j\le25\) satisfying
\[
 2550i+10000j\ge1,\qquad
 \min\{b_0(25-i),b_1(25-i)\}-10000j\ge1.
\]
Make a column \((\binom{i}{b}\binom{j}{c})_{b,c\ge0,\ b+c<25}\)
for each such pair. Here negative upper arguments use the polynomial
binomial coefficient. Each interval gives 325 or 326 columns and
rank 325 modulo both 1,000,003 and 1,000,033. [Replay](verify.py) checks
the ranks with exact modular arithmetic and both primes by trial division.

Choose any 325 rationally independent columns and append the column
for \((0,0)\). The signed maximal minors give integer coefficients
\(C_{ij}\) in the kernel, with \(C_{00}\ne0\). Thus
\[
 P(Y,W)=\sum C_{ij}(-Y)^i(-W)^j
\]
vanishes to total order at least 25 at \(Y=W=-1\), by the binomial
expansion around that point. Multiplication by \(W^{25}\) clears the
negative exponents and preserves the vanishing. The resulting integer
polynomial evaluates to a multiple of \(|d|^{25}\), since \(Y+1,W+1\)
are both multiples of \(d\). As \(W=2^mu\) and \(d\) is odd,
\(A=u^{25}P(Y,W)\) is itself an integer divisible by \(|d|^{25}\).
Indeed every term contains \(u^{25+j}2^{ai+mj}x^i\) up to sign and
coefficient, with nonnegative exponents.

Each matrix entry has absolute value at most \(\binom{125}{24}<2^{85}\).
For negative \(j\), replace \(\binom{j}{c}\) in absolute value by
\(\binom{-j+c-1}{c}\), then use Vandermonde's inequality for the
product of the two binomials. Hadamard gives
\[
 |C_{ij}|\le325^{325/2}2^{85\cdot325}<2^{30000}.
\]
The first support inequality gives \(ai+mj\ge m/10000>33219\)
for every nonconstant term. Since \(u\) is odd, the constant term
\(C_{00}u^{25}\) has valuation below 30000. Hence \(A\ne0\).

The second inequality and \(|Y|\le2|d|\) imply
\[
 |u^{25}Y^iW^j|\le 2^{28\cdot50+75-m/10000}|d|^{25}.
\]
This holds also for the constant term. Even after multiplying by
\(326\cdot2^{30000}\), the right hand side is below \(|d|^{25}\).
This contradicts nonzero divisibility and completes the certificate.

## A separate product formula for any oriented block

Set \(M=4L,\ t=\Delta(s)=\sum_{x>0\ {\rm odd}}s^{x^2}\) and
\(\Theta_{a-1}(s)=\sum_{z\in\mathbb Z}s^{Lz^2+z}\). Then
\[
 T_a(s)=\sum_{k\ge0}[q^{1+Mk}]X_{a,1+L}(q)s^k
 =\frac{t^{3L/4}\Theta_{a-1}(s)}{X_{a-1,1}(s)}.
\]
In particular, with \(U\) taking even-index coefficients and halving
the indices, for \(a\ge3\)
\[
 t^{L/8}U(T_a)=h_{a-1}\Theta_a,
\]
using the [Lambert functions](../tower-rank/merged.md). The requested
coefficient of \(T_a\) has index \(2^{m-a-2}u\).

To see the first formula, write \(E(p)=(p;p)_\infty\) and
\(\theta(z;p)=(z;p)_\infty(p/z;p)_\infty\). Use the bilateral
Kronecker identity
\[
 \sum_{n\in\mathbb Z}\frac{z^n}{1-xp^n}
 =\frac{E(p)^2\theta(xz;p)}{\theta(x;p)\theta(z;p)}.
\]
Take \(A_0=L+1,\ C_0=3L+1,\ p=q^{M^2},\ x=q^{MA_0},\ z=q^{MC_0}\)
and multiply by \(q^{A_0 C_0}\). For \(n\ge0\) the expansion pairs
a positive factor \(A_0+Mn\) with all positive factors \(C_0\bmod M\).
For \(n<0\) the expansion in inverse powers pairs the negative factors,
with sign immaterial modulo two. Thus after dividing by \(q\) and
writing \(s=q^M\), the product equals \(T_a\). As
\(\theta(pv;p)=-v^{-1}\theta(v;p)\), splitting and recombining the
product factors gives
\[
 T_a=s^{3L/4-1}E(s^{4L})^2
 \frac{\theta(s;s^{2L})^2}{\theta(s^{L+1};s^{2L})}.
\]

For completeness put \(p=s^{2L}\) and
\(X(z;p)=\sum_{j\in\mathbb Z}zp^j/(1-zp^j)^2\). The identity
\[
 X(z;p)-X(w;p)=
 -wE(p)^4\frac{\theta(zw;p)\theta(z/w;p)}{\theta(z;p)^2\theta(w;p)^2}
\]
follows over \(\mathbb C\), \(0<|p|<1\), by matching the principal
parts at \(z=1\) of the multiplicatively periodic functions in \(z\).
Indeed at \(z=\exp(v)\) both are even in \(v\), with leading term
\(v^{-2}\), and the only poles occur at \(p^\mathbb Z\). Their
difference is therefore constant, and vanishes at \(z=w\).
Specialize \(z=s,\ w=s^L\) and reduce the integral series modulo two.
The symmetry of the two halves gives \(X(w;p)=0\), and
\(\theta(w;p)=E(s^L)^{-2}\) in characteristic two. Thus
\[
 X_{a-1,1}(s)=s E(s)^{12L}
 \frac{\theta(s^{L+1};s^{2L})^2}{\theta(s;s^{2L})^2}.
\]
Jacobi's triple product gives
\(\Theta_{a-1}=E(s^{2L})\theta(s^{L+1};s^{2L})\) and \(t=sE(s)^{24}\)
modulo two, which gives the asserted formula.

Finally write \(h=h_{a-1},\ X=X_{a-1,1},\ Z=X_{a,1}\). Logarithmic
differentiation gives \(s\Theta_{a-1}'/\Theta_{a-1}=h\). Therefore
the odd part of the theta series is \(h\Theta_{a-1}\), while the even
part \((1+h)\Theta_{a-1}\) equals \(\Theta_a^2\) by taking even \(z\).
The factor \(t^{3L/4}/X\) has only odd powers. The tower relations
\(h^2+h=t^L/X\) and \((1+h)^2=Z/X\) give
\[
 U(T_a)^2=\frac{t^{3L/4}}{X}\frac{h}{1+h}\Theta_a^2
 =t^{-L/4}h^2\Theta_a^2,
\]
as required.

## Replay

Run the following in the parent directory with the cached Python FLINT
dependency. [Results](results.json) include both modular certificates,
12,288 product coefficients, 5,120 even-section coefficients and
160 small direct divisor checks. The small direct cases test the
orientation and cube examples. The large-\(m\) inequalities apply
to the actual exponent.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B pair-sum/verify.py
