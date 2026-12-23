# Completing a box product under cube-root rotations

An extra norm calculation found **four additional factors** on
128 reduced inputs. It keeps every zero of the original difference
product and detects some zeros at conjugate radices. A bound on
each individual resultant makes the extra zeros valid composite
certificates. The total cost on the sample was more than three
times the cost of deciding every input by Proth's test.

There is also an obstruction to replacing the product by a few
small polynomials in the label. At the actual binary radix, a
finite adaptive decision tree of Jacobi symbols correct for
**every** \(s=1\bmod6\) on the positive progression has a path
whose queried resultants together exceed
\(2^{54\,365\,166}\) bits. The proof uses labels outside the
finite search range and leaves specialized methods for that
range open. [Replay](proth_diffusion_fareyboxaggregate.py)

## Keeping the zeros

Write \(D=928s^2,\ n=1+DY^6,\ F(t)=1+Dt^6\). For the
[box](proth_diffusion_fareyboxcollision.md) use low digits
\(0,\ldots,E\) and five high digits \(0,\ldots,L-1\).
There are \(K=(E+1)L^5\) points. Suppose \(Y\) is an even
power-of-two radix greater than \(2\max(E,L-1)\). Put
\[
 Z(t)=\sum_{j=0}^5z_jt^j,\qquad |z_0|\le E,\qquad |z_j|<L
 \quad (1\le j\le5).
\]
Choose one representative of each pair \(Z,-Z\) with \(Z\ne0\)
and write \(P(t)=\prod Z(t)\). The Jacobi symbol
\((P(Y)/n)\) is zero exactly when some two distinct box points
coincide modulo a prime factor of \(n\). This is independent
of the sign convention since \(n=1\bmod4\).

Using all unordered point pairs raises the factor at \(Z\) to
the power
\[
                  (E+1-|z_0|)\prod_{j=1}^5(L-|z_j|).
\]
Each positive multiplicity can be reduced to one for the zero
test. To preserve the sign as well, replace even multiplicities
by two and odd ones by one. Removing the even ones entirely
lost 31 of the 39 collisions in the reduced test below.

For the explicit computation write \(Z=a+b\), with \(a\) the
even powers of \(t\), \(b\) the odd powers. Pick positive
representatives from each nonzero block at \(Y\), in sets
\(\mathcal A,\mathcal B\). Up to a constant sign,
\[
 P(t)=\prod_{a\in\mathcal A}a(t)\prod_{b\in\mathcal B}b(t)
      \prod_{a,b}\big(a(t)^2-b(t)^2\big).
\]
Thus \(P(-t)=\epsilon P(t)\), where
\(\epsilon=(-1)^{|\mathcal B|}\).

A further rotation cannot in general be achieved by changing
multiplicities within the box. Assume \(E\ge L,\ E\ge3\).
For \(\sqrt E<k\le E\), the factor \(t-k\) occurs.
Let \(\omega^2+\omega+1=0\). No allowed nonzero difference
vanishes at \(\omega k\). Its minimal polynomial
\(t^2+kt+k^2\) would divide the difference, even after
stripping all leading powers of \(t\) at zero. Its nonzero
constant coefficient would then be divisible by \(k^2>E\).
So any positive weighting retaining every difference still
lacks this root. This is a statement about polynomial identities
before reduction modulo \(F\).

## Adding the conjugate factors

In the quadratic ring use
\[
 \mathcal N(u+v\omega)=u^2-uv+v^2,\qquad
 B=P(Y)\,\mathcal N(P(\omega Y)).
\]
This is a fixed nonzero integer independent of \(s\). Nonvanishing
at \(\omega Y\) follows from the same minimal-polynomial argument
with \(Y^2>E\). Multiplicativity allows each norm to be taken
on the individual factors of the preceding block formula.

Set \(\delta=\sum_Z\deg Z\) and
\(R_Z=\operatorname{Res}(F,Z)\). Then
\[
             \prod_Z R_Z\equiv \epsilon D^\delta B^2\pmod n.
                                                               \tag{1}
\]
Indeed the six roots used in the resultant formula can be written
as the three pairs \(\pm t,\pm\omega t,\pm\omega^2t\) for
\(t^6=-1/D\). Pair each \(P(t)\) with \(P(-t)\). This gives
the claimed polynomial relation modulo \(F(t)\) over
\(\mathbb Z[1/D]\). Specialization at \(Y\bmod n\) is valid
since \(D\) is a unit. Equivalently the Jacobi symbol of the
left side equals zero or \(+1\), because \(-1\) and
\(D=-Y^{-6}\bmod n\) have symbol \(+1\).

For positive odd \(s\), \(F\) is irreducible over the rationals.
For example the reciprocal \(t^6+D\) has roots with 2-adic
valuation \(5/6\), so the degree of any rational factor must be
a multiple of six. Each \(R_Z\) is positive by conjugate pairing
and nonzero by irreducibility. If \(E\ge L-1\), the complex
roots of \(F\) have magnitude below one, so
\[
                 0<R_Z\le D^5(6E)^6 .
\]
At the actual \(Y=2^{55\,365\,467}\), \(E=2^{49\,365\,167}\),
\(L=2^{1\,000\,000}\), \(s=3073+6i,\ 0\le i<2^{26}\), this
is below \(2^{6\cdot49\,365\,167+356}<n\).
Thus a zero symbol at \(B\) proves compositeness even when there
is no collision at \(Y\). Any prime dividing both \(n\) and \(B\)
divides some positive \(R_Z<n\) by (1). When the aggregate gcd
is \(n\), checking individual resultants recovers a proper
divisor. This procedure adds factors to the original test.
It gives a one-sided decision at the actual label sizes.

## Shared computation and checks

Take \(Y=2^{31}, E=4,L=2\) and the first 128 labels surviving
trial division through \(K-1=159\). The last index is 187.
The same size inequality holds on all these inputs. Both the
ordinary product and its norm extension use 573 factors after
pairing. Each product is computed once modulo the product of
the 128 candidates. Taking a single gcd with the latter and
then a gcd with each label gives exactly the individual gcds,
even in the presence of shared primes.

| Calculation | Composite detections | Median CPU ms |
|---|---:|---:|
| Trial division through 1,093, the number of positive differences | 29 | 0.082 |
| Ordinary box product | 39 | 0.867 |
| Extra rotated product alone | 22 | 1.569 |
| Union of the two products | 43 | 2.436 combined |
| Direct base-three Proth decisions | 121 | 0.733 |

The combined time adds the two medians. The 1,093 cutoff and
the box catch 29 common inputs. The box with rotations catches
14 more. No prime was marked. Of the 22 rotated hits, 18 were
also in the ordinary box. The four others each admit a zero
at one of the nontrivial cube-root rotations modulo the
indicated prime. All four primes are one modulo three.

| Index | Prime | One difference polynomial |
|---:|---:|---|
| 4 | 727 | \(t^5+t^4+t^2-t+3\) |
| 9 | 2,389 | \(t^4-t^3-t^2-t-3\) |
| 111 | 2,221 | \(t^5+t^4+t^3+t^2+t+4\) |
| 141 | 20,047 | \(t^5+t^4+t^3+t^2+t+3\) |

The replay checked each prime, the zero at a rotated root,
and (1) by direct integer resultants at all 1,093 differences
for ten labels, including all four added hits. There were 80
differences with odd triangular multiplicity. The sign-only
shortcut retained eight of the 39 ordinary detections.

The product remains enormous at the target sizes. In this
particular split, the even block has
\(((2E+1)(2L-1)^2-1)/2\) positive entries. The
[balanced list bound](proth_diffusion_fareyboxcollision.md)
already requires more than \(2^{27\,182\,586}\) entries
for a two-list implementation. Sharing products across labels
does not remove this construction cost.

## A lower bound for universal Jacobi summaries

Fix the actual radix and the entire difference support. Let
\(A=29\cdot2^{332\,192\,807}\) and \(N(s)=1+As^2\).
Let \(T\) be any fixed nonzero integer multiple of \(P(Y)\),
for instance \(P(Y)\) or \(B\). Ask whether \(\gcd(N(s),T)>1\)
for **all** positive \(s=1\bmod6\). Consider a finite decision
tree that obtains its information on \(s\) from symbols
\((W(s)/N(s))\) with integer polynomials \(W\) chosen adaptively.
A polynomial multiple of \(N\) returns constant zero, and we
drop such queries.

On at least one path, the nontrivial polynomials queried, of
degrees \(d\) and norms \(\|W\|_1\) given by sums of absolute
coefficients, satisfy
\[
 \sum_W\big((332\,192\,807+5)d+2\log_2\|W\|_1\big)
                 >2^{54\,365\,166}.                              \tag{2}
\]

### Which primes can affect an answer?

For \(m=\lfloor d/2\rfloor\), reduce \(A^mW(s)\) modulo
\(N(s)\) to \(u+vs\) by replacing \(As^2\) with \(-1\).
The coefficients are integers. Write
\(R_W=\operatorname{Res}_s(N,W)\ne0\). Evaluation at both
complex roots of \(N\) gives
\[
           Au^2+v^2=A^{2m+1-d}R_W,\qquad
           0<R_W\le A^d\|W\|_1^2 .
\]
The Jacobi symbol of \(A\) modulo \(N(s)\) is \(+1\), since
\(N(s)=1\bmod 8\) and \(N(s)=1\bmod29\). Extract
\(g=\gcd(u,v)>0\) and put \(u=g\alpha,\ v=g\beta\).
The factor \((g/N(s))\) depends only on \(s\) modulo odd
primes of \(g\), by reciprocity. Away from \(w=\alpha+\beta s=0\)
let \(w_o\) be the positive odd part of \(|w|\). Then
\[
       \left(\frac{w}{N(s)}\right)
       =\left(\frac{N(s)}{w_o}\right)
       =\left(\frac{\beta^2+A\alpha^2}{w_o}\right).
\]
The last step uses \(\gcd(\beta,w_o)=1\) and reduction of
\(\beta^2 N(s)\) modulo \(w_o\). Thus for all sufficiently
large \(s\) the symbol is fixed by residues modulo the odd
primes dividing \(A R_W\) and by a 2-adic residue fixing the
valuation and odd part modulo eight of \(w\). This includes
zero symbols. A single dyadic class for the whole finite tree
can be chosen by starting at any odd integer avoiding its
finitely many linear zeros and fixing sufficiently many low bits.

### Forcing a collision with the same answers

Choose a sufficiently large \(s_0\) in that dyadic class,
one modulo three and zero modulo every prime at least five
dividing \(T\). These requirements are compatible. Since
\(N(s_0)\) is also coprime to six, this is a collision-free
input. Record the queries on this path.

For every split prime \(p<K\), meaning \((-58/p)=1\), one
has \(p\mid T\) by pigeonhole on the \(K\) box points.
Such \(p\) are coprime to \(6A\) and \(N(s)=0\bmod p\)
has a solution. If \(p\) divided none of the \(R_W\) on this
path, choose a new sufficiently large \(s_1\) equal to a root
modulo \(p\), preserving the dyadic class, the class modulo
three, and the residues of \(s_0\) at all other primes of
\(AT\prod R_W\). CRT gives such a label. It has exactly the
same answers along the path and \(p\mid\gcd(N(s_1),T)\), a
contradiction. So all split primes below \(K\) divide the
product of the queried resultants.

The [explicit split-prime bound](proth_diffusion_fareybalance.md)
gives
\(2\sum_{p\le z,\ (-58/p)=1}\log p\ge z(1-0.7/\log z)\)
for \(z\ge8\cdot10^9\), with natural logarithms.
At \(z=K-1>2^{54\,365\,167}\) their combined base-two logarithm
exceeds \(2^{54\,365\,166}\). The upper bound on \(R_W\) proves
(2). The replay also constructs twelve CRT pairs with opposite
collision decisions sharing a transcript of five symbols
\((1,-1,1,1,-1)\) in the reduced example.

This restriction measures polynomial degree and coefficient
height for universal formulas. Compressed circuits for a large
integer, additional nonpolynomial inputs and algorithms limited
to the finite search interval are separate possibilities.

## Resources

A single low-priority M4 thread used 0.090961 internal CPU seconds,
0.17 elapsed and 30,982,144 peak resident bytes. The timings
above use seven repetitions including product construction and
gcds. Sample preparation took a median 0.187 ms. Independent
resultant checks, CRT examples and controls are included in the
total CPU figure. Exploratory runs were additional. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxaggregate.py
~~~
