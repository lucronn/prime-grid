# A fixed binomial series with a common ternary signature

The 8,388,608 labels in the [Proth interval](proth_binary_interval.md)
can use one fixed series. At one index with **24 nonzero ternary
digits**, a coefficient of the series gives a screen for all labels.
The chance that even one composite passes is below **0.000298** with
a fresh 320-bit seed. Increasing the weight to 49 digits gives a
bound below **3.506 × 10⁻¹⁶**. The guarantee concerns the screening
error on these fixed inputs. It requires no model for the number of primes.

An early coefficient for all labels took 0.57 seconds after setup.
The required index is much farther out. The direct jump to it still
needs one large modular power per candidate. Two bounds below address
proposals to speed up this jump by predicting the aggregate or
composing rational functions of the individual series.

[Replay](proth_interval_trits.py) · [Full interval kernel](proth_interval_trits.cpp)
· [Another 25-digit test](proth_interval_quadrature.md) · [A modular alternative](proth_interval_singular.md)

## One synchronized digit block

Keep \(K=2^{23}\), \(A_j=6j+5\), \(Y=2^m L^2\), \(m=186964201\),
\(n_j=1+Y/A_j\), \(E=Y/2\) and \(B=3^E\).
Each \(n=n_j\) is 2 modulo 3 and exceeds \(2^{332192815}\).
At a prime \(B=-1\bmod n\), and at a composite
\(\gcd(B+1,n)=1\). Indeed any common prime would be 1 modulo
\(2^m\), forcing its cofactor in \(n\) to be 1 modulo \(2^m\)
and smaller than \(2^m\).

Choose \(s=24\) or \(49\), \(D=s+1\), \(q=3^s\), \(c=3^D-1\).
Both choices of \(D\) divide \(E\). For each label take a positive
integer \(u<2n/3\) congruent to 2 modulo 3. Put
\[
    w=[u/n-1]_q,\qquad \alpha=u/n-w/c,\qquad
    G(X)=(1+X)^\alpha\quad\text{over }\mathbf F_3 .
\]
Here \([\,]_q\) uses an inverse of the denominator modulo \(q\).
For the trits \(\alpha_i\) of this 3-adic number, define \(G\) by
\(\prod_{i\ge0}(1+X^{3^i})^{\alpha_i}\). This equals the binomial
series by reducing the exponent first modulo each power of three.
The correction has a short repeating expansion
\[
       -w/c=w(1+3^D+3^{2D}+\cdots).
\]
The series is independent of the index requested.

Set \(J=(q-1)3^E\). The coefficient \([X^J]G\) is one if the
\(s\) consecutive trits of \(\alpha\) starting at position \(E\)
are all 2, and zero otherwise. This follows by multiplying the
displayed factors, since there are no carries between their powers.

For a proof of the signature, let \(D\mid k\), \(b=3^k>nc\),
\(h=[-u/b]_n\), and \(\delta=\lfloor h/n+w/c\rfloor\). Then
\[
  \alpha+b(h/n+w/c)=(u+bh)/n+(b-1)w/c\in\mathbb Z .
\]
The number \(h/n+w/c\) cannot be integral. Otherwise \(\alpha\)
is an integer strictly between minus one and one. Yet
\(\alpha=1\bmod3\) since \(u=n=2\bmod3\) and \(w=0\bmod3\).
The fractional part is at distance at least \(1/(nc)\) from
both endpoints. Hence \([\alpha]_b=\alpha+b(h/n+w/c-\delta)\).
The high block is
\[
 \left[(\alpha-[\alpha]_b)/b\right]_q
     =[\delta-h/n-w/c]_q
     =[-1-(h-u-\delta n)/n]_q.
\]
At \(k=E\) a prime gives \(h=u\), \(\delta=0\), and all 2s.
A composite gives
\[
             0<|h-u-\delta n|<n .
\]
The strict upper bound holds since both \(h/n+w/c-\delta\) and
\(u/n+w/c\) lie in \((0,1)\). Nonvanishing follows modulo \(n\)
since \(h-u\equiv(-B^{-1}-1)u\), the parenthesis is a unit at
a composite and \(0<u<n\).

There is an exact longer version. Take \(D=5^{12}=244140625\),
\(s=D-1\), and \(u=2\) everywhere. Since \(5^6\le6K-1\),
\(D\mid L^2\), and \(q>2^{332192842}\) by \(3^2>2^3\).
No nonzero error can be a multiple of \(q\). This length costs
much more to handle directly.

## A common seed with a bound for all the fixed labels

With independent uniform random choices of \(u=2+3t\) over
\(0\le t<(n-1)/5\), at most \(2\lfloor(n-1)/q\rfloor\) choices
per composite can pass. Each possible nonzero multiple of \(q\)
in the error range fixes \(u\bmod n\). This gives the union bound
\(10K/q\) even when the choices are coupled with these marginals.

To use a short shared seed, draw a uniform prime
\(2^{159}\le P<2^{160}\), then a uniform integer \(0\le U<P/5\).
Use
\[
             u=2+3\lfloor nU/P\rfloor .
\]
This is below \(2n/3\) as \(n>30\). Compute \(w\) using just
\(Y\bmod Pq\) and short arithmetic. In particular
\[
  n\bmod Pq=[1+YA_j^{-1}]_{Pq},\qquad
  [\lfloor nU/P\rfloor]_q=\lfloor[nU]_{Pq}/P\rfloor .
\]
The high trits used for the decision still require the actual series.

At a composite put \(a=[(-B^{-1}-1)/q]_n\), a unit. A pass implies
\(\|a u/n\|<1/q\), with distance to the nearest integer denoted by
\(\|\,\|\). Bound this interval event first with \(U\) uniform on
all residues modulo \(P\). The following Fourier estimate uses the
same short-seed idea as the [near-pole test](proth_interval_quadrature.md).
For \(1\le r<n\), put \(H_P(x)=P^{-1}\sum_{v=0}^{P-1}e^{2\pi i xv/P}\).
Expanding the dependence on \(v=[nU]_P\) gives
\[
 \mathbb E_{U\bmod P} e^{2\pi i r\lfloor nU/P\rfloor/n}
   =\sum_{|j|\le(P-1)/2}H_P(-r/n-j)\,[P\mid r+jn].
\]
This holds also when \(P\mid n\), by the Fourier expansion before
substituting for \(v\). Use the bound 1 at zero and
\(1/(2|j|-1)\) otherwise by the geometric sum and the distance
of \(r/n+j\) to \(P\mathbb Z\). Over the union of possible ranges
the majorants sum to less than \(3+\ln(2^{160})<115\).
Each nonzero \(r+jn\) has absolute value below \(2^{332192842+161}\).
The Rosser–Schoenfeld estimates \(x/\ln x<\pi(x)<1.25506x/\ln x\)
at the endpoints give more than \(3\cdot10^{45}\) prime choices.
Thus the magnitude after averaging over \(P\) is at most
\[
       \eta=115\lfloor(332192842+161)/159\rfloor/(3\cdot10^{45}).
\]

The interval on \(\mathbb Z/n\) has mean at most \(2/q+1/n\)
and sum of absolute normalized Fourier coefficients at most
\(3+\ln n\). Indeed opposite nonzero frequencies \(b,n-b\) each
contribute at most \(1/(2b)\) for \(b<n/2\). Multiplication by
\(3a\) permutes the frequencies, and the translation \(2a\) affects
only phases. Restricting to \(U<P/5\) costs at most five per prime.
The total bound is
\[
       5K\left(2/q+2^{-332192815}+(3+332192842)\eta\right).
\]
The replay bounds the final Fourier term by \(1.116\cdot10^{-21}\)
and uses \(1/n<2^{-256}\) for the remaining correction.

## One aggregate coefficient

Use the ordinary base-three digits of \(j\) as polynomial-basis
coordinates \(z_j\in\mathbf F_{3^{15}}\). For the sum of the \(G_j\)
weighted by \((1,z_j,z_j^2)\), one coefficient gives the match
count modulo three, sum \(S\), and sum of squares \(T\).
The vector takes 31 trits. With at most two matches the count is
exact. A single match is \(S\), and the two roots for a pair are
\((S\pm\sqrt{2T-S^2})/2\). Three or more matches may alias.
An alternative for any number of hits uses the separate binary
indicators. Every proposed winner still requires the independent
Proth check \(3^{(n-1)/2}=-1\bmod n\).

## Testing two ways to jump to the distant index

**Predicting the single aggregate.** Take \(D=25\). Vary just
\(k=25t\) and let \(a_t\) be the match count modulo three at
index \((q-1)3^k\). For sufficiently large \(k\) only the \(h_j\)
in the block formula vary. At a prime, the order of \(3^{25}\)
modulo \(n\) has 2-part \(2^m\), by Euler's criterion for the
nonsquare 3. At a composite every prime divisor has 2-part of
its predecessor below \(2^m\), by the cofactor bound. Lifting
orders to odd prime powers adds only odd factors.

Let \(T_0\) be the lcm of those orders over all labels. If there
is a prime, \(T_0\) is a period of the tail with 2-part \(2^m\).
Advancing from \(t=E/25\) by \(T_0/2\) fixes every composite and
sends \(h=u\) to \(h=n-u\) at every prime. This latter word fails
even modulo three, since \(n-2u-\delta n\) is 1 or 2 modulo three.
The comparison can be repeated arbitrarily late by adding \(T_0\).
Thus whenever the prime count is nonzero modulo three, the least
eventual period of this **one output** has 2-part \(2^m\).

A fixed linear orbit of dimension \(r\) over \(\mathbf F_{3^d}\)
has eventual period dividing a power of three times the lcm of
\(3^{di}-1\) for \(1\le i\le r\), by Jordan blocks. Even with
arbitrary nonlinear decoding of any finite collection of such
orbits, at least one must have \(rd\ge2^{m-2}\). Indeed the
2-part of an lcm is a maximum, and the order of 3 modulo \(2^m\)
is \(2^{m-2}\) by repeated squaring starting at \(3^2=9\).
This rules out fast-forwarding the whole output sequence with
small fixed linear states when there are one or two primes.

**Composing a rational half jump.** Define the section operator
\(C\sum a_i X^i=\sum a_{3i}X^i\). For \(G=(1+X)^\alpha\),
\(C^kG=(1+X)^{(\alpha-[\alpha]_{3^k})/3^k}\).
Suppose a particular label has prime \(p=n_i\).
Even if all other labels and their sections are supplied for free,
expressing \(\sum_j C^{E/2}G_j\) as a rational function of
\(G_i\) needs degree at least \(\sqrt{p-1}\) in numerator or
denominator. Coefficients may be arbitrary rational functions of
\((1+X)^{1/l}\) where \(l=\operatorname{lcm}(c,n_j:j\ne i)\),
over the algebraic closure of the constant field.

In fact \(p\nmid l\) by pairwise coprimality and \(p>c\) at \(D=25\).
Writing \(V=(1+X)^{1/(lp)}\), the coefficient field is
\(\overline{\mathbf F}_3(V^p)\). Powers of \(V\) with different residues
modulo \(p\) are linearly independent over it. The exponent of \(V\)
in \(G_i\) is \(lu_i\bmod p\), a unit. Each section multiplies this
class by \(3^{-1}\). At the half jump the multiplier \(\gamma\)
satisfies \(\gamma^2=-1\bmod p\) since \(3^E=-1\bmod p\).
After subtracting the known terms and clearing the denominator,
two monomial degrees must differ by \(\gamma\bmod p\). The smallest
possible absolute difference is at least \(\sqrt{p-1}\).

More generally, allow all \(C^kG_i\) for \(0\le k\le R\) as separate
inputs. A monomial of total degree at most \(d\), after normalizing
the exponent classes by \(3^R/(lu_i)\), has an integer representative
between zero and \(d3^R\). After cancellation inside each polynomial,
a nonzero denominator still needs a matching numerator class. Its
difference \(v\) satisfies \(p\mid v^2+3^{2R}\), hence
\[
                        (d^2+1)3^{2R}\ge p .
\]
At \(R=100000000\), the bound \(3^{1000}<2^{1585}\) gives
\(d>2^{7596407}\). A division circuit with binary arithmetic gates
has degree at most two to the power of its depth. The result
limits this half-jump approach even with very long free prefixes.
It leaves open computing only the requested coefficient by other
means, including exploiting its known index.

## Measurements

Literal binomial arithmetic passed 132 short cases. Direct
3-adic division at the full scaled offset for \(Y=800,3200,12800,17600\)
covered 1,696 label and seed choices per width. All 448 prime
instances passed. At four trits, 17 composites passed. At 24
and 49 trits there were zero false matches and 210 carries each.
An independent block-division test using a common seed range
checked another 1,312 cases per width, including 145 carries at
24 trits. The short prime seed passed 2,000 checks. The replay
also compares 1,120 finite Fourier identities and 1,000 synthetic
decodes. Four scaled count sequences at \(D=5\) had least periods
1,408, 240,960, 66 and 128 at prime counts 2, 1, 0 and 1.

For \(P=2^{160}-47,\ U=2^{156}+1\) the actual 24-trit corrections
for indices \(0,1,K-1\) are 11407586352, 74364499515 and
243476813241. This is an illustrative fixed seed.

For the full interval at the **early** offset \(k=25\) use the
fixed \(u=2+3Y/(10A_j)\). The first two base-\(R=3^{25}\) digits
of \(u/n=(3Y/10+2A_j)/(Y+A_j)\) are \(a,b\), least significant first.
Adding the repeating correction gives \(b+w+[a+w\ge R]\bmod q\).
The kernel batches inversions modulo \(R\) and checks the number
of consecutive initial 2s in this word. Only the first two base-\(R\)
digits of \(Y\) and \(3Y/10\) are needed, respectively
\((780726923822,255902549222)\) and \((64760355258,415686208544)\).

| Required consecutive 2s | Labels | Sum of zero-based indices |
|---:|---:|---:|
| 1 | 2,798,644 | 11,735,845,332,956 |
| 6 | 11,755 | 49,300,787,184 |
| 10 | 154 | 603,391,092 |
| 12 | 17 | 55,637,467 |
| 13 | 2 | 9,853,464 |
| 14 | 1 | 2,857,871 |
| 15–24 | 0 | 0 |

An independent GMP run using direct rational inversion modulo \(R^2\)
reproduced all 24 counts and sums. Three kernel timings were 0.57,
0.60 and 0.58 seconds, excluding parameter construction and compilation.
At \(k=25\) these counts check the arithmetic only. The prime guarantee
requires \(k=E\), and the direct modular jump to that point uses
about 332 million full-width squarings per label.

Even giving screening a full 365 days, the direct binary powering
loop would have to execute \(K\cdot332192840=2786635515166720\)
squarings, one every 11.32 nanoseconds across all hardware. An
implementation that reads one dense 41,524,102-byte residue per
step from device memory would require 3.67 decimal petabytes per
second in reads alone. This calculation applies to that implementation.
The short target is useful for methods that can omit those steps.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_interval_trits.py
~~~
