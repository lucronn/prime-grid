# One coefficient for the 32 Proth layers

All \(2^{28}\) [layer positions](grid_proth_windows.md) have an exact
prime bitmap at one common coefficient of a rational function. Here
the numerator in every summand is constant. A shared block evaluated
one field point in 0.114 CPU seconds, versus 0.350 with separate
blocks. An earlier index with the **same field observations** has
an all-zero bitmap. The requested coefficient itself is still unknown.
[Replay](grid_layers_series.py)

## Common polynomial

Set \(m=186964201,\ Y=2^mL^2,\ E=Y/2,\ x=3^E,\ A_j=6j+5\) and
\[
 n_{j,t}=1+4^tY/A_j,\qquad d_{j,t}=A_j n_{j,t}=4^tY+A_j,
 \quad 0\le j<2^{23},\quad 0\le t<32.
\]
Define
\[
 P(Z)=\prod_{s=0}^{31}(1+Z^{4^s}),\quad
 G(X)=\sum_{j,t}\frac{2^{32j+t}}{1-X^{d_{j,t}}},\quad I=Y P(x).
\]
Then \([X^I]G\) is the 32 MiB bitmap, with bit \(32j+t\) set exactly
when \(n_{j,t}\) is prime. Indeed \(d_{j,t}\mid I\) is equivalent to
\(n_{j,t}\mid P(x)\), since \(Y/A_j\) is a unit modulo \(n_{j,t}\).
At a prime, \(3\) is a nonsquare because \(n_{j,t}=17\bmod24\).
Euler's criterion raised to the odd \(A_j\) gives \(x^{4^t}=-1\bmod n_{j,t}\).

Conversely, a common prime divisor \(q\) of \(P(x)\) and \(n_{j,t}\)
has the order of three divisible by \(2^{m+2s}\) for some \(s\).
Thus \(q=1\bmod2^m\). Its cofactor in the label must also be one
modulo \(2^m\), forcing that cofactor to equal one because every
label is below \(2^{332192904}<2^{2m}\). In particular a composite
contributes **no factor** to the gcd. This works across layers even
when two composite labels share divisors.

Writing \(V=\prod_{j,t}n_{j,t}\), the product of all prime labels is
\[
 \gcd(V,P(x))=
 \frac{\gcd(V,x^{2^{63}}-1)}{\gcd(V,x-1)} .
\]
Every odd prime divisor of \((x^{2^{63}}-1)/(x-1)\) also has order
of three divisible by \(2^m\), so the same cofactor argument applies.
The quotient is coprime to \(x-1\) at odd primes because its value
at one is \(2^{63}\). This also gives the equivalent two-index formula
\[
 [X^{Y(x^{2^{63}}-1)}]G-[X^{Y(x-1)}]G .
\]
These identities avoid choosing a different power for each layer.
The direct common-modulus implementation would still require a
product \(V\) exceeding 11 decimal petabytes in dense binary form.

## Shared evaluation

At \(z=2\) in the field of prime size \(p=576460752303405479\), let
\(a_t=z^{4^tY+5},\ v=z^6,\ w=2^{32}\). Then
\[
 G(z)=\sum_{t=0}^{31}2^t\sum_{j<2^{23}}\frac{w^j}{1-a_t v^j}.
\]
All 32 starts are distinct. Use the [geometric block](proth_interval_nodes.md)
once at width \(b=16384\). Evaluate the numerator and denominator of
\(\sum_{j<b}w^j/(1-Zv^j)\) at the 16,384 points
\(Z=a_t v^{bi}\), \(0\le i<512\), by a single multipoint tree for each.
Combine the quotients with weights \(2^t w^{bi}\).

The replay checked every block denominator for invertibility. Three
alternating runs against 32 separate geometric convolutions agreed.
The medians above exclude building \(Y\). With \(q=(p-1)/2\) prime,
two has order \(q\). Computing \(x\bmod q\) requires only \(E\bmod(q-1)\),
and 32 modular factors then give \(I\bmod q\).

| Value | Result |
|---|---:|
| \(G(2)\bmod p\) | 364117388353875018 |
| \(I\bmod q\) | 96551046981101980 |
| \(2^{-I}G(2)\bmod p\) | 360212555353496744 |

## A control for every point in this field

Even retaining the first \(p^a\) Taylor coefficients at every nonzero
field point, for \(0\le a\le10^6\), permits an earlier all-zero control.
Let \(T=(p-1)p^a\) and let \(b\) be the odd part of the Carmichael
exponent of \(T\). Its two-part is exactly two since \(p=2q+1\)
and \(q=3\bmod4\). In particular \(b<2^{59(a+2)}\). Take
\[
 E'=E-2^{m-64}b,\qquad I'=Y P(3^{E'}).
\]
This \(E'\) is positive by the 145,228,641-bit size of \(L^2\).
Then \(3^{E'}=3^E\bmod T\), so \(I'=I\bmod T\).
At every nonzero \(z\in\mathbb F_p\), \((z+Z)^T=1\bmod Z^{p^a}\).
Consequently both target monomials, or their reciprocals, give
identical truncated data there. The rational function is identical,
including its numerator and denominator when supplied separately.

Yet \(v_2(E')=m-64\). Any prime dividing both \(P(3^{E'})\) and a
label would be one modulo \(2^{m-63}\), so the same cofactor argument
still forces primality since \(2(m-63)>332192904\). At an actual
prime label the order of three has two-part \(2^{m+2t}\). A return
to minus one at \(4^s E'\) would require two-part
\(2^{m-63+2s}\), at most \(2^{m-1}\). Thus \([X^{I'}]G=0\).
This comparison limits recovery from these point data alone whenever
the true bitmap is nonempty. It allows other methods exploiting the
known integer index.

## How short can the common polynomial be?

Among characteristic-zero polynomials that vanish at all the target
primitive roots of orders \(2\cdot4^s\) but survive at one, \(P\)
simultaneously minimizes degree and number of nonzero terms. Its degree
is \((4^{32}-1)/3=6148914691236517205\), since the required cyclotomic
factors \(Z^{4^s}+1\) are pairwise coprime. It has \(2^{32}\) terms.
For minimality of the latter, group coefficient sums by exponent
modulo \(4^s\). Divisibility by \(Z^{4^s}+1\) says the two sums
in every pair of subclasses modulo \(2\cdot4^s\) are equal. Each
nonzero parent therefore has two nonzero descendants. Further
refinement cannot decrease their count. Starting from a nonzero
total at one, 32 doublings require at least \(2^{32}\) terms.
The factored expression stores these terms implicitly.

There is a conditional version for the actual inputs. If an integral
polynomial \(Q\) satisfies \(Q(x)=0\bmod n\) at every prime label of
one layer \(s\), their product divides
\(\operatorname{Res}(Z^{4^s}+1,Q)\), by the common root modulo each
distinct prime. This resultant has magnitude at most
\(\|Q\|_1^{4^s}\) by evaluating on the unit circle. Whenever the
prime product exceeds that bound, the resultant is zero and the
irreducible cyclotomic factor is forced. For \(\|Q\|_1\le2^{64}\),
one prime suffices in any layer through 11. Each forced layer doubles
the support requirement if \(Q(1)\ne0\).

Four scaled batches covered 480 labels including 23 primes. FLINT,
individual Proth checks, both common-index tests and the two product
formulas agreed. Exhausting all 6,561 polynomials of degree below
eight with coefficients in \(\{-1,0,1\}\) found ten admissible for
the first two layers, with minimum support four.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_layers_series.py
~~~
