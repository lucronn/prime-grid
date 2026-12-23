# Odd answers after removing trace powers

## Protocol · 2026-12-19

Use \(A_n=2^{n+2}\) at odd heights \(n=29q\).
Take two consecutive acceptable primes \(q\)
above each of \((L+4096)/29,(2L+4096)/29\),
where \(L=332192807\). Require \(q\ne7\bmod24\).
At the first pair require a forced odd answer at
29 bits, at the second pair at 30. Demand an
exact-order version four bits lower at each pair.
Test whether discarding all positions inherited
from proper divisors of the height gives distinct
prime parts with a proved lower bound. Check an
in-band conclusion for the larger pair. Reject
on one false identity.

* On all odd heights through 21, then 23 through
  27, compare direct divisor marks with primitive
  orders computed by first appearance. Include
  all lower-height lifts at every divisor. Check
  their intersections and each dyadic permutation
  through eight bits, including the exceptions
  from multipliers divisible by seven. Compare
  all certified zero rows and all exact-order
  predictions with the actual XOR by class.
  Test the special \(3q\) analogue at 15 and
  fresh 33, modulo 16. Include the tiny examples
  of what breaks after clipping by size.
* Enumerate the \(h=29\) seeds once, count true
  primes and extra marks, verify the minus-one
  label, all distinct shifted residues and the
  four predicted exact-order answers without
  forming a large power. Use a second modular
  recurrence for the trace. Bound prime parts by
  counting reduced leading coefficients with the
  obstruction at three. Check the count by direct
  summation up to 300. Compare the direct threshold
  at each height pair, the capacity for proof,
  and the remaining query size. Small local inputs,
  one nice-19 thread, no fitted model.

Before running, include a prime-researcher's
paired construction. At each range take the
first **three** such \(q\) and pair \(29q,31q\).
Delete all proper lifts at both heights, transport
the \(q\)-row by its trace permutation and cancel it
between the two answers. Require an odd XOR on
the minus-one pair at full depth. Also count all
the forced pairs by the same permutation. Check
the 31-exception by its norm order, and the
small analogue at \(3q,5q\) using \(q=7\) with
its explicit correction or direct marks. Compute
the price using the largest height in each range.

Also require that the trace lifts themselves
miss the deep proof residue. A lift from an odd
height \(d\ge3\) with odd multiplier \(k>1\)
should never give \(N=-1\bmod2^{d+2}\). Check
all these cases on the small data.

## Separating the prime parts of two rows

Use \(w>0,\ w^2<A_n,\ (w,6)=1\) and the same
\(f(N)=\tau(N)/2\bmod2\) on \(N=A_n-w^2=7\bmod24\).
Call the positive squarefree part \(P\), so
\(N=Pz^2\). It is seven modulo 24. A mark requires
\(P\) prime and \(v_P(z)\) even. Write \(o(P)\)
for the order of the class of a prime ideal above
two in the maximal order of \(\mathbb Q(\sqrt{-P})\).
Either choice gives the same order.

**A position is uniquely determined by its core and
height.** The element
\((w+z\sqrt{-P})/2\) has norm \(2^n\). Its trace
is odd, so its ideal cannot be divisible by both
primes over two. It generates one of their pure
\(n\)-th powers. Units are just the two signs.
Conjugation and an overall sign give exactly one
positive pair. Conversely if \(o(P)\mid n\),
a generator of the indicated power has odd trace,
since the two components modulo two are zero and
one. Its two half-coordinates are odd and nonzero.
Both are units at three, since their squares sum to
two modulo three. This recovers a unique position.
This argument applies to composite squarefree
\(P\) too.

Write \(V_k(W,Q)\) for the sum of \(k\)-th powers
of the roots of \(x^2-Wx+Q=0\). At any \(d\mid n\),
lifting the \(d\)-row by \(k=n/d\) gives exactly
the positions with \(o(P)\mid d\), via
\[
                        w=|V_k(W,2^d)|.
\]
The new label equals the old one times a square,
since the imaginary coefficient is multiplied by
\((\alpha^k-\bar\alpha^k)/(\alpha-\bar\alpha)\).
At a prime core \(P\), reducing this integer at the
ramified prime gives \(k\alpha^{k-1}\). Thus the
mark is unchanged if \(P\nmid k\). If \(P\mid k\),
the multiplier has valuation \(v_P(k)\) at \(P\).
Indeed factor the power into primes. At a step of
length \(P\), expand the geometric quotient around
the conjugate root. Its first term is \(P\) times
a unit, its middle terms have an extra factor of
the root difference, and the last term has at
least \(P-1\) factors of that difference. In
ramified valuation the first term costs two and
all others cost more. Each such step toggles the
mark. Composite cores never mark.

Two lift sets at divisors \(d,e\mid n\) therefore
intersect in the lift from \(\gcd(d,e)\). Deleting
**all** proper lifts leaves exactly order \(n\).
The definition is by the displayed polynomial
images. It needs no class group calculation on
a candidate.

### A trace permutation and a missing deep class

For odd \(k\) the polynomial \(V_k(W,2^d)^2\)
in \(W^2\) reduces to \((W^2)^k\) modulo two,
with odd derivative on odd arguments. It permutes
the units at every dyadic depth by simple lifting
and preserves square units in both directions.
Through \(s\le d+1\) it acts as the \(k\)-th power
on squares. At \(s=d+2,\ d\ge3,\ k>1\) the first
correction is
\[
 V_k(W,2^d)^2=W^{2k}-2^{d+1}\pmod {2^{d+2}}
\]
for odd \(W\), from the term \(-k2^dW^{k-2}\).
A lift reaching \(N=-1\bmod2^{d+2}\) would first
need \(W^2=1\bmod2^{d+1}\). Since \(0<W<2^{d/2+1}\)
the only possibility is one. The other positive
roots are at least \(2^d-1\). The extra bit now
fails. At \(d=1\) the lone seed has core seven.
The odd root of \(x^2-x+2=0\) equals three modulo
eight, so the trace squared at odd heights at least
three is nine modulo 16. Consequently every
position in the deeper minus-one proof class in
the plans below automatically has exact order.
Its parity is a separate problem.

## Cancel the unknown middle row

Take \(d=29,31\) and the same prime \(q>31\)
different from seven modulo 24. Put \(n=dq\).
For the ranges below the raw row at \(n\) is
even in every class by the [two-adic bound](quadratic_line_radius_strip_singular_grid_carry.md)
with \(E=n-1\), or directly by the [sharper
elementary criterion](quadratic_line_radius_strip_singular_grid_tree.md).
Normalize a cell by \(w^2=y^d\bmod2^s\), for each
square unit \(y\). Removing the two proper lifts
from \(d\) and \(q\) requires adding back their
intersection from one. All marks transport
unchanged. The only possible exception is the
multiplier 31 on the \(q\)-row. The core 31 has
order three by the norm-eight element
\((1+\sqrt{-31})/2\) and absence of any norm-two
element, so it does not occur there.

Let \(C_q(y)\) be the parity on the \(q\)-row
at \(W^2=y\bmod2^s\). Lifting by \(d\) supplies
exactly \(C_q(y)\). The common height-one trace
also has the same normalized class in the two
rows, by first lifting to \(q\). Thus XOR across
the two exact-order rows is **exactly** membership
in the symmetric difference of the two small sets
\[
 S_d=\{(V_q(W,2^d)^2)^{1/d}\bmod2^s:
           f(2^{d+2}-W^2)=1\}.
\]
Here \(1/d\) denotes the inverse exponent modulo
\(2^{s-3}\). In this display the exponent applies
to the square unit. The seed classes are distinct
within each set at these precisions. There is no
need to evaluate \(C_q\).

At depth at most 30 the sets can instead be
compared after a common power \(29\cdot31/q\).
This gives \(W^{62}\) and \(W^{58}\). The
[independent replay](quadratic_line_radius_strip_singular_grid_order_check.py)
found just \((26059,26605),(40309,90707)\) in
the intersection at 29 bits and only the second
pair at 30 bits. The two seeds have 2,976 and
5,564 marks respectively, including 2,713 and
5,102 actual primes. At \(y=1\) the first seed
uses the prime \(2^{31}-1\), and the second
has the unmarked \(2^{33}-1\) with 7 and 23
both to exponent one. Each pair has odd sum
in the specified minus-one classes. At four bits
less, the \(q\)-row vanishes by the old bound,
so the \(29q\) row is itself odd there. The
height-one term is off that class.

| Depth | Three primes \(q\) | Forced pairs per prime | Least order |
| ---: | --- | ---: | ---: |
| 29 | 11455097, 11455109, 11455121 | 8,536 | 332,197,813 |
| 30 | 22910003, 22910011, 22910039 | 8,538 | 664,390,087 |

### Size without a cutoff oracle

For the larger triple at fixed \(d\), at most
one label over the three heights can be at most
\(X=2^L\). At height \(n\) its position has
\[
        0<\sqrt{A_n}-w\le X/\sqrt{A_n}<1.
\]
For two heights \(n<n'\), both
\(2^{(n'-n)/2}w\) and \(w'\) would then be strictly
within one below \(\sqrt{A_{n'}}\), using
\(2n-n'+2>2L\). These are integers of opposite
parity. The replay verified the strict inequality
at both extremes. Allowing one lost label for
each \(d\), at least \(3\cdot8538-2=25612\)
disjoint pairs retain odd answers **above** \(X\).
At least one minus-one pair survives intact.
Each forced mark has a different prime core by
the norm argument and the distinct orders. The
proof gives a count, leaving the location of the
marks unresolved. At the smaller triple the same
cutoff argument does not apply.

### An unconditional minimum core

A reduced form of fundamental discriminant \(-P\)
has leading coefficient \(a\le B=\sqrt{P/3}\),
with \(3\nmid a\) since \(-P\) is nonsquare at
three. For each such \(a\) there are at most
\(2^{\omega(a)}\) middle coefficients in
\((-a,a]\). At each odd prime dividing \(a\)
there are at most two roots of \(-P\), including
the ramified case by squarefreeness. At two the
four roots modulo \(2^{v_2(a)+2}\) reduce to at
most two modulo \(2^{v_2(a)+1}\) when \(a\) is even.
The form count bounds the class number and hence
\(o(P)\). Therefore
\[
 o(P)\le \sum_{\substack{a\le B\\3\nmid a}}2^{\omega(a)}
        =\#\{(u,v)>0:uv\le B,\ (u,v)=1,\ 3\nmid uv\}.
\]
Count by Möbius inversion on the gcd and two
halves of the hyperbola. At \(P\le2^{53}\) this
gives 332,066,199, short of the smaller minimum
order by 131,614. At \(P\le2^{54}\) it gives
477,775,663, below the larger minimum order.
Consequently all the exact-order cores exceed
\(2^{53}\) or \(2^{54}\) respectively. This also
rules out marks with any smaller prime occurring
to odd valuation. It allows arbitrarily many
smaller factors with even valuation within the
size bound.

## Computation and price

For each \(d\), take a ceiling \(H=dq_{\max}+2\)
and \(a=\lceil(H+4)/3\rceil\). Then \(A_n<2^{3a-3}\).
Use \(w=1\bmod3\cdot2^{a-1}\) up to
\(2^{\lfloor(n+2)/2\rfloor}\) for the minus-one
proof positions. These satisfy \(N>X\). They
survive the order condition automatically. They
give more than \(2^{\lfloor(n+2)/2\rfloor-a-2}\)
positions. The same count with \(s\) in place
of \(a\) holds after deleting at most
\(2^{(q+2)/2}+2^{(d+2)/2}\) lift positions.
There is no pre-existing trial sieve on this
family. Primes with \((2/l)=-1\) never divide
any label.

| Depth | \(d\) | \(H\) | \(a\) | Lower exponent for proof positions | Proof and replay, projected T4-days |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 29 | 29 | 332,198,511 | 110,732,839 | 55,366,066 | 85.74–110.10 |
| 29 | 31 | 355,108,753 | 118,369,586 | 59,184,416 | 91.65–117.69 |
| 30 | 29 | 664,391,133 | 221,463,713 | 110,731,329 | 171.47–220.19 |
| 30 | 31 | 710,211,211 | 236,737,072 | 118,367,973 | 183.30–235.37 |

The [trace projection](quadratic_line_radius_strip_singular_grid_shift.md)
holds 6.6899224 ms per square and 0–1 ms per
linear operation fixed even for doubled inputs.
With 75 reserve days the most expensive row leaves
54.63–106.70 days for localization, sieving,
generation, retries and all other work. The
odd cells are exponentially larger than the
proof class. There is no measured enrichment.

The [main replay](quadratic_line_radius_strip_singular_grid_order.py)
checked 15,446 small labels, 51 proper lifts
including three toggles, 99 intersections, 175
permutations, 70 exact-order tables and 24
certified raw tables. Clipping at half the
center changed 62 tables. The minus-one exact-order
cells modulo 16 at heights 15, 21, 33 and 35 had
21, 113, 4,836 and 9,237 primes plus 2, 8, 437
and 789 composite marks. A separate implementation
checked 31,744 trace transports, 494,288 deep
exclusions, both prime triples and the 53-bit
sum by least-prime recursion. These are arithmetic
controls, with no extrapolation of prime rates.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_order.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_order_check.py
~~~

The main replay used .54 M4 CPU, .56 wall seconds
and 35,602,432 bytes peak RSS. The independent
replay used .54 CPU, .57 wall seconds and
21,495,808 bytes. The full labels were never
constructed. The [tree calculation](quadratic_line_radius_strip_singular_grid_tree.md)
extends the transport one bit, with a shift in
the desired residue at the larger heights.
