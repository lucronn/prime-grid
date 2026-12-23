# Jacobi diffusion can reproduce the prime result for 27 bits

On two 181-bit Proth inputs, one prime and one with three distinct
prime factors, every circuit described below produces matching
results modulo \(2^{27}\) at zero and matched unit queries.
The next bit can distinguish them. The full arrays obey the
prime convolution table through 13 bits. The example uses small
factors to make all identities checkable and would be rejected
by the [large sieve](proth_cm58wraptorus.md).
[Replay](proth_cm58wrappaley.py)

## What the autocorrelation measures

On \(\mathbb Z/n\mathbb Z\) for positive odd \(n>1\) use
\[
 \delta(x)=[x=0],\qquad U(x)=[\gcd(x,n)=1],\qquad
 \chi(x)=(x/n),\qquad C(d)=\sum_x\chi(x)\chi(x+d).
\]
Here \((x/n)\) is the Jacobi symbol. The CRT gives
\[
 C(d)=\prod_{p^e\parallel n}p^{e-1}
 \begin{cases}
 p-1 & p\mid d,\\
 -1 & p\nmid d,\ e\text{ odd},\\
 p-2 & p\nmid d,\ e\text{ even}.
 \end{cases}
\]
For an odd exponent and a unit shift, substituting
\(u=x/(x+d)\) modulo \(p\) gives the sum of the Legendre
symbol over all \(u\ne1\), hence minus one. Each local term
has \(p^{e-1}\) lifts. Thus **all unit shifts of a squarefree
input give exactly \(\mu(n)\)**. In particular, an odd number
of distinct prime factors gives the same answer as a prime.

For the Proth family \(n=1+29s^2 2^M\) with odd \(M\ge3\) and
\(s\equiv1\bmod6\), \(n\equiv17\bmod24\). Even with repeated
factors, at any unit shift
\[
 C(d)\equiv(-1)^{\omega(n)}\pmod4,\qquad
 C(d)\equiv (U*U)(d)\pmod8 ,
\]
where \(\omega\) counts distinct prime factors and \(*\) is
cyclic convolution. The first congruence follows locally since
each factor is \(-p^e\bmod4\), and \(n=1\bmod4\).

For the second, the substitution above is a bijection on valid
summands to the set of \(u\) with \(u,1-u\) units, of size
\(N=(U*U)(d)\). On that set, \(1-u\) and \(1/u\) generate
the six permutations of the three marked points \(0,1,\infty\).
The transpositions have fixed points \(1/2,-1,2\), respectively
for their three actions. A fixed point for a three-cycle would
solve \(u^2-u+1=0\), impossible at a prime \(p\equiv2\bmod3\)
dividing \(n\). These odd primes have no sixth roots of order
six. Thus the three exceptional points form one orbit, contributing
three because \(\chi(-1)=\chi(2)=1\). A free orbit contributes
\(2(a+b+ab)\equiv-2\bmod8\) with \(a=\chi(u),b=\chi(1-u)\).
Hence \(C(d)\equiv 3-2(N-3)/6\equiv N\bmod8\).
The orbit count itself retains the parity-of-factors problem.

## Three functions at every position

Assume now \(n=\prod_{i=1}^r p_i\) is squarefree, \(r\) odd,
\(p_i\equiv1\bmod2^k\) for every \(i\), and \(k\ge2\).
Start with \(\delta,U,\chi\). Permit addition, integer scaling,
pointwise multiplication, cyclic convolution
\((f*g)(d)=\sum_x f(x)g(d-x)\) and any dilation
\(f(x)\mapsto f(ax)\) by a unit \(a\), including reversal.
Pointwise products satisfy
\[
 \delta^2=\delta,\quad U^2=U,\quad U\chi=\chi,\quad
 \chi^2=U,\quad\delta U=\delta\chi=0 .
\]
Dilation fixes the first two functions and multiplies the third
by \(\chi(a)\). The convolution identity is \(\delta\), and
modulo \(2^k\) the remaining products are
\[
                  U*U=-U,\qquad U*\chi=-\chi,\qquad
                  \chi*\chi=-U.                             \tag{1}
\]
Indeed the exact local table for a prime \(p\equiv1\bmod4\) is
\[
 U*U=(p-1)\delta+(p-2)U,\quad U*\chi=-\chi,\quad
 \chi*\chi=(p-1)\delta-U.                                   \tag{2}
\]
Each convolution factors by CRT. If any coordinate of \(d\)
is zero the \(p-1\) factor or a zero symbol kills the result
modulo \(2^k\). Otherwise the local minus signs multiply to
minus one. This proves (1), matching (2) evaluated formally
at \(p=1\).

Thus three coefficients suffice at any depth for the whole
array modulo \(2^k\). Adding the constant array \(\mathbf1\)
requires at most a fourth. It is the pointwise identity,
\(\mathbf1*\delta=\mathbf1\), \(\mathbf1*U=\mathbf1*\chi=0\)
and \(\mathbf1*\mathbf1=\mathbf1\) modulo \(2^k\).
For a composite the constant array can differ from \(\delta+U\)
at nonzero nonunits.

## More precision at zero and units

Assume \(r\ge3\) and \(n\equiv1\bmod2^{2k+1}\) as well.
At zero and every unit, **all these circuits**, even with
\(\mathbf1\), agree modulo \(2^{2k+1}\) with the field rules
(2) evaluated at \(p=1\). This stronger result allows intermediate
values at nonunits to differ from their low-precision forms.

To prove it, distribute additions formally through all bilinear
operations. Move integer scalars outside. For each resulting
term, CRT factors the output into local outputs. At a prime
coordinate expand in \(\delta,U,\chi\), with
\(\mathbf1=\delta+U\) locally. Formula (2) and the pointwise
table give coefficients in \(\mathbb Z[p]\). Every term with
an odd number of character leaves has only a character component,
and every even term has only \(\delta,U\) components. Consequently
each dilation of an odd subterm contributes a single local
Legendre factor, whose product over primes is the observable
Jacobi sign. Strip these signs and likewise the character sign
at a unit query. The relevant component, at zero or at a unit,
is a single integer polynomial \(f(p)\) common to all primes.
At \(p=1\) the local tables send any single term to zero or a
signed member of \(\{\delta,U,\chi,\mathbf1\}\), so
\(f(1)\in\{0,1,-1\}\).

Write \(u_i=p_i-1\) and \(S_1=\sum u_i,\ S_2=\sum_{i<j}u_i u_j\).
Modulo \(2^{2k+1}\), products of three \(u_i\) vanish even with
repeated indices. Expanding \(n\) gives \(S_1=-S_2\), so
\(S_1\) is divisible by \(2^{2k}\) and
\(\sum u_i^2=S_1^2-2S_2=0\) at this precision.
If \(f(1)=0\), its product over the primes vanishes.
Otherwise put \(c=f(1)=\pm1,\ b=f'(1)\). Since \(r\) is odd,
\[
 \prod_i f(p_i)\equiv c+bS_1+cb^2 S_2
   \equiv c+(cb^2-b)S_2\equiv c\pmod{2^{2k+1}} .
\]
The last coefficient is even. This proves the statement term
by term. Computing the field result uses the three coefficients,
replacing \(\mathbf1\) by \(\delta+U\) for these queries.

Scalar branching on previous reduced answers is allowed by
induction. Comparing two moduli requires matched scalar inputs,
matched Jacobi signs of the chosen unit dilations and matched
query types and signs. A nonzero nonunit query itself exposes
a proper GCD. A whole-array equality test or separate branching
at every position can see the support of
\(\mathbf1-\delta-U\). Arbitrary translations and products
of differently centered arrays also lie outside the proof.
The proof uses divisibility of \(p_i-1\) for **each** prime,
which the large power of two in \(n-1\) alone does not imply.

## A sharp example and numerical checks

Use \(M=125,\ s=3073+6i\). The prime has index 6,138,463.
The composite at index 6,123,896 factors as
\[
   40961\cdot557057\cdot72997506231664763497422044328369315844120577 .
\]
The valuations \(\nu_2(p_i-1)\) are \(13,15,13\), respectively.
Both labels have 181 bits and \(\nu_2(n-1)=125\). FLINT proved
the three factors and the prime label prime, and the base-three
Proth criterion gave the expected opposite decisions. The
Jacobi signs match at all 53 positive integers through 53.
This includes arbitrary unit queries and dilations generated
multiplicatively by those integers and their inverses.

At the composite, querying \(C(40961)\) gives \(40960\), which
first differs from the array prediction \(-U(40961)=0\)
at bit 14. At the unit query \(d=1\), \(U*U\) gives
\(\prod(p_i-2)\) versus the prime value \(n_{\rm prime}-2\).
Modulo \(2^{28}\) these are **134,217,727** and **268,435,455**.
In fact only one pair of \(u_i\) has product of valuation 26.
Expanding the two cubic products gives
\(\prod(p_i-2)+1\equiv-2S_2\bmod 2^{28}\).
Thus 27 bits is sharp for these scalar queries. For the original
\(C\) alone, all unit shifts agree even over the integers and
\(C(0)=\varphi(n)\) distinguishes the pair at bit 42.

The replay checked 867 choices of \(f\) on the large pair,
with all three possible constant terms in the expansion at one.
For two smaller squarefree moduli it computed **full cyclic
convolutions** by polynomial multiplication and folding. In
addition to (1), it checked five updates of
\[
 A_{j+1}=A_j^2+(x\mapsto A_j(a_j x))*
             (u_j\delta+v_j U+w_j\chi)
\]
against the three-coefficient rules. Squares here are pointwise.
It checked the higher precision at every unit and zero, the
lower precision everywhere else, and a failure one bit above
each bound.

| Modulus | \(k\) | Scalar bits | Position comparisons |
|---|---:|---:|---:|
| \(12545=5\cdot13\cdot193\) | 2 | 5 | 100,360 |
| \(95489=17\cdot41\cdot137\) | 3 | 7 | 763,912 |

The replay took 0.709 internal CPU seconds, 1.06 seconds elapsed
and 50,610,176 peak resident bytes on one low-priority thread.
Example searches were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_cm58wrappaley.py
~~~
