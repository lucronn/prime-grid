# What a compact class-order certificate would need

The [order construction](../palindrome/orders.md) forces distinct
primes behind the parity classes. Here we test three ways to recover
a specific prime. Write \(d=3^K\), with \(K=104795184\) in the
large-order experiment. The results restrict particular constructions.
They give no general lower bound on prime discovery.

## The first genus-theory window is empty

Suppose a proposed prime \(D\equiv7\bmod8\) has a class of order
divisible by \(d\) at discriminant \(-D\). For a fundamental
discriminant, an upper bound \(h(-D)<2d\) would imply \(h(-D)=d\).
Gauss genus theory would then force a single prime divisor of \(D\).
For a general odd discriminant the corresponding order version gives
a prime power, with a separate perfect-power exclusion needed.

But the size bound used for existence,
\(U(D)=\sqrt D(1+\log\sqrt D)\), leaves **no prime** of the desired
size where \(U(D)<2d\) and \(d\mid h(-D)\) both hold. In fact
\(h(-D)<U(D)/2\) at every fundamental discriminant of this size.

To see this, every class has an integral representative of norm at
most \(x=2\sqrt D/\pi\) by Minkowski. Remove all rational integer
factors of that ideal. At a split rational prime all of its valuation
then goes to just one side. Inert primes disappear and ramified ones
can only occur once. This leaves at most \(2^{\omega(a)}\) possible
primitive ideals of norm \(a\). Hence
\[
 h(-D)\le\sum_{a\le x}2^{\omega(a)}
 \le x\sum_{\substack{b\le x\\4\nmid b}}\frac1b
 \le x\left(1+\tfrac34\log x+\tfrac14\log4\right).
\]
Here \(2^{\omega(a)}\) counts squarefree divisors, and removing
multiples of four subtracts at least \(\log(x/4)/4\) from the harmonic
sum for \(x\ge4\). Since \(2/\pi<16/25\) and \(\log4<2\), this is
below \(U(D)/2\) whenever \(\log\sqrt D\ge24\).
An effective certificate would need a stronger upper bound for the
chosen discriminant or an independent way to exclude a second genus.

## A direct norm relation needs very long coordinates

For every positive odd \(d\) and integer \(X\) with \(X^2<2^{d+2}\),
\[
 \boxed{\displaystyle 2^{d+2}-X^2>2^{2d/25-21}.} \tag{1}
\]
Consequently \(X^2+Dv^2=2^{d+2}\) forces
\(\log_2 v>d/25-(21+\log_2 D)/2\). Even if \(D\) has roughly
\(2\log_2 d\) bits, the multiplier itself takes order \(d\) bits.
This applies to direct constructions using close squares or continued
fraction approximants with a power-of-two denominator. Compact
representations and reduced ideal powers require separate analysis.

### Proof by a rational approximation with a highly even denominator

Write \(s=(d+1)/2,\ t=\lceil s/10\rceil,\ m=3t,\ n=t-1\).
For \(s\le120\) the bound is immediate from integrality. Otherwise
\(t\ge13\). Define
\[
 Q(z)=\sum_{j=0}^n(-1)^j {m+n-j\choose m}{m-1/2\choose j}z^j ,
 \qquad P(z)=[Q(z)\sqrt{1-z}]_{\le m}.
\]
The brackets retain the Taylor series through degree \(m\). For
\(|z|<1\) one has
\[
 Q(z)\sqrt{1-z}-P(z)=
 -\frac{z^{m+n+1}}{\pi}\int_0^1
  \frac{x^{m-1/2}(1-x)^{n+1/2}}{(1-zx)^{n+1}}\,dx . \tag{2}
\]
For completeness the coefficient of \(z^k\) in \(\sqrt{1-z}\) for
\(k\ge1\) is \(-\pi^{-1}\int_0^1x^{k-3/2}(1-x)^{1/2}dx\) by the
beta integral. Sum its geometric tail after multiplying by \(Q\).
The remainder is \(-z^{m+1}/\pi\) times the integral of
\(x^{m-n-1/2}(1-x)^{1/2}x^nQ(1/x)/(1-zx)\).
The numerator equals
\[
 \frac{(-1)^n}{n!}\frac{d^n}{dx^n}
       \left[x^{m-1/2}(1-x)^{n+1/2}\right].
\]
This follows by Leibniz expansion and Vandermonde's binomial identity.
Integrating by parts \(n\) times gives (2), since all boundary terms
vanish.

At \(z=-1/8\), set \(q=3\cdot2^{15t}Q(z)\) and
\(p=4\cdot2^{15t}P(z)\). These are integers with
\(2^{10t+5}\mid q\). Indeed \(4^j\) clears the denominator of each
half-integral binomial coefficient of index \(j\), by expanding
around \({-1/2\choose j}=(-1)^j{2j\choose j}/4^j\).
The powers of \(z\) then cost at most five binary digits per degree.

Since \(x^3(1-x)\le27/256\), (2) gives
\[
 0<p-q\sqrt2\le4(27/32)^t<1/2
\]
using \(\int_0^1[x(1-x)]^{-1/2}dx=\pi\).
Also \({m+n-j\choose m}/{m+n\choose m}\le4^{-j}\) and
\({4t\choose t}\le(256/27)^t\) by the binomial theorem. Thus
\[
 Q(-1/8)\le\left(\frac{256}{27}(1+1/32)^3\right)^t
  =(1331/128)^t<2^{17t/5},\qquad q<3\cdot2^{92t/5}.
\]
Now \(p2^s-q|X|\) is a positive multiple of \(2^s\).
Subtract the approximation error to obtain
\(2^s\sqrt2-|X|\ge2^{s-1}/q\).
Multiplication by \(2^s\sqrt2+|X|>2^s\) bounds the gap below by
\(2^{2s-92t/5}/6\). Since \(t<s/10+1\) and \(6<2^{13/5}\),
this proves (1).

## Reduced class products and arbitrary signed collisions

Suppose a certificate uses \(g\) binary products of abelian classes.
Allow any number of starting labels and free identifications of equal
or inverse labels. Only the product relations and these identifications
are used to force an element to be torsion in the presented group.
If its image in the actual class group has order divisible by \(3^K\),
then
\[
 \boxed{\displaystyle 3^K\le\tfrac32\,2^g .} \tag{3}
\]
This requires **at least 166,096,437 products** for the experiment.
It concerns total products, with arbitrary parallelism and reuse.
It does not convert products to a time estimate. Extra number-theoretic
relations or facts about the group can change the conclusion.

### Proof

Work over \(\mathbf Z_{(3)}\), so every integer coprime to 3 is a
unit and only the 3-primary part of a finite order survives. Collapse
free identifications to one signed label per equivalence class.
Any label forced equal to its own inverse becomes zero.
A product gives a relation with at most three signed occurrences.
Cancel opposite occurrences and divide single-label coefficients of
2 by 2. The remaining rows are of two kinds.

* A doubled label gives \(2x=\pm y\), including the loop
  \(2x=-x\) for \(3x=0\).
* Every other row has distinct labels and Euclidean norm at most
  \(\sqrt3\).

Treat doubled rows as graph edges. Include isolated labels as vertices.
Propagating along a spanning tree assigns each label in a component
the value \(\pm2^{h_v}w\), for a single new generator \(w\), with
\(\min h_v=0\). This substitution is reversible since 2 is a unit.

If any edge is inconsistent, a simple cycle of length \(l\) including
that edge gives \(w=\pm2^j w\), \(|j|\le l\), with a nonzero relation.
For \(j=0\) this kills \(w\). Otherwise, if the coefficient is
divisible by 3, factoring \(2^{2|j|}-1\) and lifting the exponent
shows its 3-adic valuation is \(1+v_3(|j|)\).
Let \(c\) count all doubled rows in all such inconsistent components.
Set these components to zero. The kernel of this quotient has exponent
at most \(3c\) if \(c>0\), since all the killing powers are powers
of 3 and their least common multiple is their maximum.
For \(c\ge1\), \(3c\le(3/2)2^c\). For \(c=0\) the kernel is trivial.

Each remaining component \(T\) has a spanning tree with \(e_T\)
edges. Ignore redundant consistent edges. Put \(H=\max h_v\).
Every height from 0 to \(H\) occurs on the tree, and \(H\le e_T\).
Thus its substitution column, rescaled by \(2^{-e_T}\), has
squared Euclidean norm
\[
 \sum_{v\in T}4^{h_v-e_T}
 \le4^{H-e_T}(e_T-H+4/3)\le4/3.
\]
Distinct columns have disjoint supports. The rescaled substitution
therefore sends every remaining relation row to a vector of norm at
most \(\sqrt3\sqrt{4/3}=2\).

Let \(r\) be the rank of the remaining rows after substitution.
Hadamard bounds every \(r\)-row square minor in the original unscaled
integer matrix by \(2^{r+\sum_T e_T}\).
The 3-primary torsion exponent divides the 3-part of any nonzero
maximal minor, by Smith normal form. This also holds for rank zero
with empty determinant one. Since \(r+\sum_T e_T\le g-c\), multiplying
by the kernel bound proves (3). The signed triangle
\(2x=y,\,2y=z,\,2z=-x\) gives order 9 with three products, illustrating
why \(2^g\) alone would fail for free inversions.

### Externally supplied relations

For direct principal relations of integral ideals, written in prime
ideal labels with norm at most \(2^B\) for each product, every row
has coefficient sum in absolute value at most \(B\). This follows
from prime ideal norms being at least 2. Signed identifications
preserve the bound. With only these rows, Hadamard and Smith form
give \(3^K\le B^r\) for rank \(r\). At \(B=332192809\), one needs
at least **5,867,589 independent relations** in this model.
With \(g\) product gates and \(u\) external rows of norm at most
\(B\ge1\), the same rescaling proof gives
\(3^K\le(3/2)2^g(2B/\sqrt3)^u\). External rows are kept outside
the doubled-edge graph. This leaves open succinct constructions using
additional identities or much larger implicit norms.

## Checks

[Integer controls](check.py) use exact inequalities
\(2^{25781}<3^{16266}\), \(3^{47468}<2^{75235}\), and
\(332192809^{940}<2^{26609}\) for the stated thresholds.
They check the first 64 rational approximants and the nearest squares
at 4,096 odd exponents. An independent FLINT Smith-form enumeration
checks 140,315 presentations with up to four labels and products,
including singular cases. For four labels the enumeration uses rows
of absolute coefficient sum exactly three. [Results](result.json)

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
~~~
