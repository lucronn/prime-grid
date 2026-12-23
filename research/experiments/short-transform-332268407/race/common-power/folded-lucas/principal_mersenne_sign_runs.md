# How much can an orientation compress the power-sign summand?

For the [power-sign test](principal_mersenne_power_sign.md), every orientation
giving output one forces **at least \(2^{(p-1)/2}\) monomials** in the
multilinear expansion of its summand in the bits of x. One can fix either
polarity of each input bit independently. For ordinary input bits this
means more than \(2^{167772088}\) cyclic classes of monomials throughout
the screened range. The exponent is sharp up to a factor p, even for an
actual power-sign summand. Weighted short-run counts face a separate
degree bound below. [Replay](principal_mersenne_sign_runs.py)

## Endpoint and degree

Let p be an odd prime at least 5 and \(M=2^p-1\). For units U and V and
any admissible orientation L set \(P(y)=L(y)(1-L(V^p y))\). On all
p-bit words x use the actual summand
\[
 f(x)=P(x^{2p})\oplus P(U^p x^{2p}),
\]
reducing residues modulo M. Both representations of zero, the all-zero
and all-one words, give zero. Rotation multiplies x by two, complementation
negates it, and both preserve \(x^{2p}\). In the unique multilinear
polynomial over the binary field, the coefficient of the product of
all p bits vanishes by complement pairing. The coefficient of the
product of the other \(p-1\) bits after dropping the top bit is
\[
 \bigoplus_{x=0}^{(M-1)/2} f(x)=B_p(U,V).
\]
Indeed every smaller monomial occurs an even number of times in this
half-cube. Rotation gives the same coefficient for every dropped bit.
Thus the degree is exactly \(p-1\) for output one. These leading
coefficients also survive replacing any fixed subset of inputs by their
complements, since the degree-p term is absent.

The event includes actual composite rejections. For \(k=\omega(M)\)
distinct prime divisors write \(a,b\) for the two local negative
Legendre bit vectors and c for the multiplicity-parity vector.
Then \(B_p=a\cdot b\), while the prime prediction is
\((a\cdot c)(b\cdot c)\). Since M is seven modulo eight, c is nonzero.
Independent uniform units give independent uniform vectors. The event
\(a\ne0,\ a\cdot c=0,\ a\cdot b=1\) therefore has probability
\((1/2-2^{-k})/2\ge1/8\) at every composite.

## A support inequality

For a multilinear polynomial g write \(s(g)\) for its count of nonzero
monomials and \(Tg(X)=g(1+X)\) for simultaneous complementation.
If g has degree n on n variables then
\[
 s(g)s(Tg)\ \ge\ 2^n .
\]
For n zero the unique polynomial is 1. Inductively write
\(g=a+X_n b\) and \(Tg=c+X_n Tb\), with \(c=T(a+b)\) in the first
\(n-1\) variables. Then b has full degree and exactly one of a and c
has full degree, by comparing their top coefficients. Exchange g and
Tg if necessary to make a full degree. By induction
\[
 s(b)s(Tb)\ge 2^{n-1},\qquad
 s(a)(s(c)+s(Tb))\ge s(a)s(Ta)\ge2^{n-1},
\]
because \(Ta=c+Tb\). Adding proves the inequality.

Take g to be the top-bit-zero slice of f in any fixed polarity.
The top-bit-one slice equals Tg by complement symmetry. Setting a
bit to zero or one can only decrease the number of monomials. Thus
\(s(f)^2\ge s(g)s(Tg)\ge2^{p-1}\) whenever \(B_p=1\).
With ordinary polarity every monomial present has a cyclic orbit of
size p, since the constant and full product are absent. Here
\(335544235\le p\le500000000<2^{29}\).

## A matching cyclic construction

Assume M prime for this example, choose a primitive root V, and take
\(U=-1,\ r=(M-1)/(2p),\ W=V^p\). The order of W is \(2r\) and
\(W^r=-1\). Write \(m=(p-1)/2,\ z=2^m-1,\ h=z^{2p}\bmod M\).
Orient \(W^j h\) by zero for \(1\le j\le r\) and by one on their
negatives. Extend arbitrarily to the other opposite pairs.
Every nonzero \(y=x^{2p}\) lies in \(\langle W^2\rangle\), which
has odd order r. The two terms of f now sum to
\(L(y)\oplus L(Wy)\). The cycle changes orientation only at
\(h,-h\), and exactly h lies in this odd-order subgroup.
Thus \(f(x)=1\) precisely for \(x^{2p}=h\), equivalently the signed
rotations of z because the \(2p\) signed powers of two exhaust the kernel.

These are precisely rotations of the contiguous words with m or
\(m+1\) ones. One cyclic pattern suffices, consisting of m consecutive
ones followed by m zeros and one free position. Each selected word
matches in just one rotation. Its polynomial is
\[
 \bigoplus_{i\bmod p}
 \left(\prod_{j=0}^{m-1}x_{i+j}\right)
 \left(\prod_{j=m}^{2m-1}(1+x_{i+j})\right).
\]
In the ordinary expansion each rotation supplies \(2^m\) terms. To
see that they are distinct, the free position is absent from each
term and the next m positions are present. A cyclic subset of \(2m+1\)
positions has at most one such start, because two runs of length at
least m separated by two gaps need \(2m+2\) positions. This gives
exactly \(p2^m\) monomials.

The example uses advance knowledge of primality and a generator.
It also shows why this support bound applies to explicit expansion.
A compact factored expression using both polarities in different
terms can have a short description and a cheap sum.

## Weighted local features

Let each \(W_j(x)=\sum_i c_{ij}A_{ij}(x)\) be an integer weighted sum
of Boolean features of algebraic degree at most \(d_j\).
The weights can be negative and may depend on p, U and V. A Boolean
function of the residues \(W_j\bmod 2^{r_j}\) has algebraic degree at most
\[
                  \sum_j d_j(2^{r_j}-1).
\]
Indeed, bit k of a signed integer W is the coefficient of
\(t^{2^k}\) in \((1+t)^W\) over the binary field. This follows by
reducing W modulo \(2^{k+1}\) and factoring by binary digits, using
\((1+t)^{2^{k+1}}=1+t^{2^{k+1}}\). For each Boolean A the factor
\((1+t)^{cA}=1+A((1+t)^c-1)\) costs at least one power of t
whenever A is selected. Thus bit k of \(W_j\) has degree at most
\(2^k d_j\). Multiplying all the available bits gives the stated bound.

In particular, a single weighted count of arbitrary patterns on
windows of at most 64 input bits, followed by any use of its bottom
22 bits, has degree at most \(64(2^{22}-1)<335544234\).
It cannot represent the full summand with \(B_p=1\).
The locality condition is on x itself. A local pattern after modular
powering can have high degree in x. Also, if an expression agrees
only on nonzero residues and has a freely chosen endpoint value,
a low-degree extension simply forces that value to equal the desired
bit. The bounds impose the actual zero endpoint. They leave direct
coefficient extraction, structured products and arithmetic identities open.

## Replay

The script checked the support inequality on all 32,906 full-degree
polynomials through four variables and 42 weighted pattern tables with
signed coefficients. It checked 320 orientation and multiplier cases
at \(p=5,7,11,13,17\), including 156 positive outputs and 16 such
composite rejections. Orientations used the high bit, a pseudorandom
choice, popcount parity and popcount parity toggled by the parity of
runs of length at least two. At \(p=17\) the positive outputs in this
sample used 64,090 through 131,070 ordinary monomials. The matching
construction used 4,352 at that exponent. All five generator cases
through \(p=19\) matched the contiguous-word indicator exactly.

~~~sh
rtk proxy nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_sign_runs.py
~~~
