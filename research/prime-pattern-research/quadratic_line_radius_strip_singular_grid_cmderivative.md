# Both marked branches and the missing square of the true determinant

## Protocol · 2026-12-19

Use \(t\partial_t\) and \(Y\partial_Y\) on the true
[cone determinant](quadratic_line_radius_strip_singular_grid_cmcycle.md).
Predict three independent visible parity classes and
an undetected square factor. Test whether the square
can be obtained arithmetically from the original two
letters. The pilot on lengths through eleven agreed
with integer order-class counts except for five
labels where the discriminant was divisible by 25.
Predict removal of the entire square part at five.
Use a maximal quaternion order to prove the integer
word multiplicities, then divide out repetitions and
rotations before any binary reduction.

Compare every label against matrix words through eleven,
then twelve through fifteen. Test both marked derivatives
and the reconstructed determinant against the finite
transfer at depths two through five, with depth six
reserved. Check the reflected even words by separate
binary quadratic forms through length twelve, then
fourteen and sixteen. Drop the local correction at five,
the even-even factors, and the high binary multiplicity
digits as controls. Reject a proposed formula on its
first discrepancy. Price both arithmetic inputs and
the single-address convolution. No large powers,
accelerator, training or prime labels.

## Two derivatives on the fixed cone

Let \(D=2^{h+1}\), \(Y=1+z\), and work first in the
binary cyclic ring \(Y^D=1\). Write the two-dimensional
[slope transfer](quadratic_line_radius_strip_singular_grid_cmcycle.md)
as \(\mathcal A=M_-+M_+\), with weights
\([(1+4x)^2]\) on the fractional linear branch and
\([b^2/5]\) on the affine branch, where \([5]=Y\).
These weights have even and odd group exponents
respectively. Use \(K=\det(I+t\mathcal A)\) and
\(D_t=t\partial_t,\ D_Y=Y\partial_Y\). The derivative
in \(Y\) descends to this ring since \(D\) is even.
Differentiation of the determinant gives
\[
 \begin{aligned}
       P=D_tK/K&=\sum_{d\ge1} t^d\operatorname{tr}(\mathcal A^d),\\
       Q=D_YK/K&=\sum_{d\ge1} t^d\operatorname{tr}(M_+\mathcal A^{d-1}),\\
       P+Q&=\sum_{d\ge1} t^d\operatorname{tr}(M_-\mathcal A^{d-1}).
 \end{aligned}                                                   \tag{1}
\]
Thus the affine deformation in the
[phase calculation](quadratic_line_radius_strip_singular_grid_cmphase.md)
has an exact companion marking the other branch.
The two Euler operators commute and are idempotent.
Consequently
\[
 D_Y P=D_t Q,\qquad (1+D_t)P=P^2,\qquad (1+D_Y)Q=Q^2.
\]
At odd length the even addresses of \(P\) come from
the minus mark and the odd addresses from the plus mark.
The additional independent part is the even-length
odd-address component of \(Q\). Its fixed words under
reversal have opposite central signs, as shown below.

Two units of constant \(t\)-coefficient one have the
same \(P,Q\) exactly when their ratio is a square.
Indeed the two derivatives must both kill the ratio,
so only even degrees in both variables survive, and
each such series is a square in the cyclic ring.
Determining this factor matters even at odd length
and even address, because multiplication mixes the
shorter coefficients.

## Integer counts give the missing factor

For \(\epsilon=0,1\), odd \(y>0\) and \(5^\epsilon y^2<4q\)
put
\[
 q=2^d,\qquad u=5^\epsilon y^2,\qquad
 \Delta=5^\epsilon(4q-u),\qquad
 \Delta_0=\Delta/25^{\lfloor v_5(\Delta)/2\rfloor}.
\]
Write \(H(-m)=\sum_{g^2\mid m}h(-m/g^2)\) for the
ordinary class count including square contents.
For **every** \(d\ge1\) the number of rooted binary words
of length \(d\) with adjusted spin label \(u\) is the integer
\[
 \boxed{\displaystyle
       W_d(u)=\frac{1-\left(\frac{-\Delta_0}{5}\right)}{2}
                                                   H(-\Delta_0).} \tag{2}
\]
The label is \(\operatorname{tr}P_{\rm word}+2^d\)
in the three-dimensional integer matrices of the cone.
All labels have the displayed form. At odd length
the [Cartier bridge](quadratic_line_radius_strip_singular_grid_cmbridge.md)
already identifies \(H(-5(4q-5y^2))/2\) as an unordered
isogeny-edge count and proves the required parity
agreement with the plus branch. It also gives the
ordinary vertex count on the minus side. Equation (2)
counts the original matrix words as integers, includes
even length and handles the extra conductor at five.
This permits division by an even rotation length
before binary reduction.

To recover a coefficient use **integer** cyclic
polynomials at first. Put
\(f_d(v)=v+2^{d+1}+4^d/v\bmod 4D\).
The label at group exponent \(r\) is \(f_d(5^r)\)
modulo \(4D\); the cone proof gives bijectivity on
units one modulo four. Let
\[
 T_d(r)=\sum_{u=f_d(5^r)\bmod 4D} W_d(u),\qquad
 T_d=\sum_r T_d(r)Y^r,\qquad \psi_a(Y)=Y^a .
\]
The polynomial \(N_d\) of multiplicities of primitive
rotation orbits, counted once per orbit, satisfies
\[
 T_d=\sum_{j\mid d}j\,\psi_{d/j}(N_j),\qquad
 dN_d=\sum_{a\mid d}\mu(a)\psi_a(T_{d/a}).                       \tag{3}
\]
Each sign word has exactly one closed walk from its
specified starting time by contraction, and repeating
it multiplies its group exponent by the repetition
count. This proves the first formula and Möbius
inversion gives the second. In particular division
in (3) takes place after collecting all colliding
addresses. The true binary determinant is
\[
 \boxed{\displaystyle
 K=\prod_{j\ge1}\prod_{0\le r<D}(1+t^jY^r)^{N_j(r)}
   =\prod_{j,r}\prod_{\substack{b\ge0\\\operatorname{bit}_b(N_j(r))=1}}
                      (1+t^{2^bj}Y^{2^br}).}                  \tag{4}
\]
Here the bit test reads binary position \(b\).
For the first equality, lift the finite transfer with
the same monomial weights to the integral cyclic ring.
Over the rational ring (3) gives precisely the
logarithmic derivative of \(\prod(1-t^jY^r)^{N_j(r)}\)
with the minus sign for \(\det(I-t\mathcal A)\).
The constant coefficients are one and the integral
cyclic ring is torsion-free. Reducing modulo two and
using Frobenius gives (4). This fixes the square
ambiguity from (1) without independent determinant
columns.

## Why (2) counts the words

### A quaternion order and its short letters

Let \(E=\mathbb Z[\zeta]\) for a primitive cube root of
unity, \(s=1+2\zeta=\sqrt{-3}\). Work in the quaternion
algebra with \(\pi^2=-5,\ \pi a=\bar a\pi\) for
\(a\in\mathbb Q(\zeta)\). The order
\[
 \mathcal O=\{s^{-1}(a+b\pi):\ a,b\in E,\
                                      a+b\equiv0\bmod s\}
\]
uses left multiplication by \(s^{-1}\).
Its reduced norm is \((a\bar a+5b\bar b)/3\).
For multiplication the numerator pair of two such
elements before dividing by \(s^2\) is
\((ac+5b\bar d,\ ad-b\bar c)\).
Both entries are divisible by \(s\). Writing
\(c+d=sx\), their sum is \(s(ax+b\bar x)+6b\bar d\),
divisible by \(s^2\). The order contains \(E+E\pi\)
with index three. The latter has reduced discriminant
15 from its trace matrix, so the new order has reduced
discriminant five. The algebra is definite and ramifies
at five: \(\mathbb Q_5(\zeta)\) is unramified quadratic
and \(-5\) has odd valuation. Thus the order is maximal
and the other finite primes are split.

Every right ideal is principal. For a rational numerator
pair first round \(b\) to \(E\), then round \(a\) to
the prescribed coset of \(sE\). The squared covering
radii of the hexagonal lattices are \(1/3,1\).
The norm error is at most \((1+5/3)/3=8/9\). Applying
this approximation to \(x^{-1}y\) for a nonzero
element \(x\) of least norm in an integral right
ideal shows \(y\in x\mathcal O\) for each \(y\) in
the ideal. Fractional ideals follow by scaling.
The norm formula gives exactly the units
\(\{\pm1,\pm\zeta,\pm\zeta^2\}\).

Take the two letters
\[
              e=s^{-1}(-\zeta+\zeta\pi),\qquad f=\pi e .
\]
Their traces are \(-1,-5\), norms \(2,10\), and
\(\operatorname{tr}(ef)=5\) by cyclicity and
\(e^2=-e-2\). Thus \(f^2=-5f-10,\ ef+fe=-5e-f\).
These are the same reductions and initial traces
as the two spin matrices. Every word has the same
trace in the two representations, since the reductions
span \(1,e,f,ef\). If there are \(m\) letters \(f\),
the adjusted label is the square of this trace divided
by \(5^m\), by the spin identity in the cone proof.

### Exactly two elements per word

Modulo two, the order acts on \(E/2=\mathbb F_4\)
with \(\pi\) acting as conjugation. This identifies
\(\mathcal O/2\) with the full binary matrix ring
since the maps \(x\mapsto a x+b x^2\) are distinct.
Both letters have kernel \(\mathbb F_2\); their
images are the other two lines, generated by
\(\zeta,\zeta^2\). Thus every nonempty product
has rank one, the same kernel, and odd trace.
At five the unique prime of the maximal order is
\(\pi\mathcal O=\mathcal O\pi\); \(\pi\) normalizes
the displayed order and is a local uniformizer.
Hence a factor \(5^{\lfloor m/2\rfloor}\) divides
the product. After dividing and choosing the sign
of positive trace, its norm is \(5^\epsilon2^d\),
where \(\epsilon=m\bmod2\). Its trace is \(5^\epsilon y\)
with \(y\) positive odd, since the ramified prime
has trace divisible by five. Definiteness gives
\(5^\epsilon y^2<4q\); equality would require a
scalar, impossible by the odd trace.

Conversely consider all elements with this norm
and trace, imposing kernel \(\mathbb F_2\) modulo two.
Peel the leftmost letter \(g=e\) or \(f\) by choosing
the one with the image of the element modulo two.
Left division by \(g\) is integral at two because
its adjugate kills that image. At five the division
by \(f\) is integral for \(\epsilon=1\); for
\(\epsilon=0\) multiply the quotient by five.
The new norm is \(2^{d-1}\) times either one or
five. While \(d-1>0\) the quotient has rank one,
and its kernel equals the original kernel since
the product still has rank one. Its image avoids
the kernel of \(g\), so the process continues.

The terminal element has norm one or five and must
stabilize the kernel line. The unit list and the
prime over five leave just \(\pm1,\pm\pi\).
Thus the two forms of the result are a word followed
by \(1\) or by \(\pi\), divided by the appropriate
power of five with sign fixed by the trace. In the
second case move \(\pi\) to the front under the
trace. It toggles the first letter by
\(\pi e=f,\ \pi f=-5e\), with the scalar absorbed
by the normalization. Both constructions are reversible
and are distinguished by the terminal element up to
sign. Each word with the specified label contributes
exactly two elements of the specified trace, norm
and kernel.

### Counting these elements by order classes

The units modulo sign permute the three binary lines
simply transitively. Every conjugacy class of the
elements with the specified trace and norm therefore
has one representative with the selected kernel.
Their polynomial has discriminant \(-\Delta\).
Sending its distinguished root to the element gives
an embedding of the quadratic order generated by the
root. The intersection of the quadratic field with
\(\mathcal O\) gives its exact overorder, of discriminant
\(-\Delta/g^2\) for some \(g^2\mid\Delta\).

Here are the local details of the optimal-embedding
count. By the quadratic field embedding theorem for
quaternion algebras, an imaginary quadratic field
embeds precisely when it does not split at five,
the only finite ramified prime. Fix one embedding
of that field \(F\). By conjugacy of field embeddings,
the count for an exact overorder \(R\) is the number
of fractional right \(\mathcal O\)-ideals \(I\) with
left multiplier order in \(F\) equal to \(R\), modulo
\(F^\times\). Indeed \(I=g\mathcal O\) by principality
and the embedding is \(x\mapsto g^{-1}xg\).

At a split algebra prime \(p\ne5\) such a local
ideal is determined by the lattice of its columns
in \(F_p\). Up to \(F_p^\times\) a lattice with
multiplier order \(R_p\) is \(R_p\) itself. Scale
its maximal-order span to the maximal order, then
divide by a unit in the lattice. Such a unit exists
also in the split field case because both projections
are surjective modulo \(p\), and two proper linear
subspaces cannot cover a vector space. The normalized
lattice contains one and is of the form
\(\mathbb Z_p+p^a\mathcal O_{F,p}\), its own multiplier
order. At five the local right ideals are powers of
the unique prime, and the multiplier order is always
maximal in the field. This forces removal of exactly
the full square part at five. The local field acts
on the prime powers with step one when ramified and
two when unramified quadratic, giving respectively
one and two orbits.

For each local orbit choice the stabilizers are
\(R_p^\times\). Patching the local lattices and
dividing by \(F^\times\) thus gives the invertible
ideal classes of \(R\), of number \(h(R)\). The
local orbit count, including zero in the split case,
is \(1-(\frac{-\Delta_0}{5})\). The remaining square
divisors are prime to five and do not change this
symbol. Since \(-\Delta\equiv1\bmod8\), every
overorder discriminant is also one modulo eight:
neither \(-3\) nor \(-4\) can occur. Summing over
the overorders and dividing by the two word
representatives proves (2).

## The even reflection classes directly

An alternative gives the parity of the primitive
orbit count at the full length, the part of (4)
where only the low multiplicity digit matters.
Reversal preserves the label. For a primitive
rotation orbit that equals its reversal, a reflection
fixes one rooted word at odd length. At even length
there are two choices of reflection type, through
letters or through gaps. For one type there are two
fixed rooted words and for the other there are none.
Indeed rotations conjugate a chosen reflection by
twice their displacement; a primitive orbit has at
most one fixing reflection at a chosen root.
The sum of the two fixed-word counts divided by two
therefore counts each reversible orbit once. This
remains true with repetitions, reducing the two
reflections to the primitive period. The average is
over the integers. Subtract repeated shorter
reversible orbits by the same Möbius inversion as
(3), now without the rotation factor \(j\).
Nonreversible orbits pair off in the binary count.

Here are the fixed-word counts for \(d=2k,\ k\ge1\).
Use the three-dimensional letters \(M_a\), norm
matrix \(Q_0\), adjoint \(A^*=B^{-1}A^{\rm t}B\),
row \(\ell\), seeds \(p_a\), and \(d_-=1,d_+=5\)
of the cone proof. Write
\(v=Q_0^{-1}\ell^{\rm t}=(0,-1,-1)^{\rm t}\),
\(T=Q_0^{-1}B=2I-v\ell\).
For a word \(A\) of length \(k-1\), expansion of
\(M_a=T+p_a b_a\), where \(b_-=(2,1,0)\),
\(b_+=(-2,1,0)\), gives
\[
 \operatorname{tr}(M_a A M_b A^*)+4^k
                    =(d_a/d_b)(b_a A p_b)^2.
\]
Indeed \(A T A^*=4^{k-1}T,\ T^2=4I\),
\(b_a T p_a=-8\), and
\(b_a=-p_a^{\rm t}B/(4d_a)\).
For an edge reflection take \(|A|=k\). Substituting
\(A^*=4^{k-1}T A^{-1} T\) gives
\[
   \operatorname{tr}(A A^*)+4^k=(\ell A v/2)^2
\]
since \(\ell A^{-1}v=4^{-k}\ell A v\). Flipping
the leftmost sign turns \(\ell A v/2\) into the
ordinary last tree coordinate.

For a square label \(y^2\) put \(m=4^{k+1}-y^2\).
The three counts equal the numbers of **positive**
solutions to the following equations.

| Reflection | Equation |
|---|---|
| Two minus letters | \(5b^2+2x^2=m\) |
| Two plus letters | \(5c^2+10x^2=m\) |
| Two gaps | \(a^2+5b^2=2m\) |

For the label \(5y^2\) either mixed orientation gives
\(a^2+2x^2=4^{k+1}-5y^2\). This is the independent
marked component in (1). The two mixed orientations
agree by rotating the word.

To see completeness, the [minus tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md)
at height \(k-1\) has
\(a^2+5b^2+2x^2=4^{k+1}\), with
\(a=2u+v_1,\ b=2u-v_1\), using \(v_1\) for the
second coordinate. The [plus seed](quadratic_line_radius_strip_singular_grid_cmbridge.md)
gives \(b^2+5c^2+10x^2=4^{k+1}\) after its two
divisions by five. Fixing the indicated output in
each case gives the displayed forms. For the edge
seed \(v\) the norm instead gives
\(a^2+5b^2+2x^2=2\cdot4^{k+1}\).
At \(k=1\) its two children have positive coordinates
\((5,1,1),(3,1,3)\), exhausting that level.
Higher levels use the same inverse normalization as
the minus tree, since the current norm is divisible
by sixteen and the preceding one by eight. The
parities forced in these equations are odd, and the
tree sign normalization chooses one representative.

## One requested coefficient and its cost

In (4) call \(p=2^bj\) the degree of an available
factor. List only the factors of degree at most
\(\lfloor n/2\rfloor\). At degree \(p\) there are
\(O(2^{p/2})\) choices, since the support at each
length is bounded by the number of possible labels
there, and the smaller \(j=p/2^b\) give a geometric
bound. Primitive orbit support is contained in rooted
word support by nonnegativity in (3).

For a specified target \(t^nY^r\), loop over the
integer partitions of \(n\) in descending order.
At each repeated part use the available factors in
strictly increasing list order. This counts each
subset exactly once. If the largest part exceeds
\(n/2\), enumerate only the complementary choices.
The missing factor can be queried directly at the
address difference. For each \(p=2^bj\) solve the
linear congruence \(2^b s=r_{\rm missing}\bmod D\),
then read bit \(b\) of \(N_j(s)\) via (3). At each
rooted address solve
\(5^\epsilon y^2=f_d(5^s)\bmod 4D\) by binary
lifting. There are at most four roots modulo \(4D\)
for each square class and \(O(1+2^{d/2}/D)\)
positive labels. The congruences in (3) have at
most \(n\) preimages each.

Otherwise take the shortest initial segment of the
partition of weight at least \(n/3\). Its weight and
the complementary weight are at most \(2n/3\).
List the two sets of choices separately, grouping
their sums modulo \(D\). If the cut splits equal
parts, sweep by the last left and first right list
indices to enforce their strict order. This gives the
target parity by a sorted join. No intermediate
determinant column is required.

Counting one class-count query as one operation,
the list and query cost is bounded by
\[
              2^{n/3+o(n)}+2^{n/2+o(n)}/D .
\]
Indeed a set of parts of total weight \(s\) has
at most \(2^{s/2+o(n)}\) distinct choices: group equal
parts and bound each binomial by \(C^k 2^{pk/2}/k!\)
for multiplicity \(k\), with \(O(\sqrt n)\) distinct
parts and bounded \(C^k/k!\). There are only
\(\exp(O(\sqrt n))\) partitions. For a large part
\(p\) the additional label work multiplies
\(2^{(n-p)/2+o(n)}\) by \(1+2^{p/2}/D\).
This estimate charges polynomial-time address arithmetic
when \(\log D=O(n)\). The replay obtains class counts
by listing reduced forms. At discriminant magnitude
\(m\), direct enumeration of \(1\le a\le\sqrt{m/3}\)
and \(|b|\le a\) with the reduction and integrality
conditions costs \(O(m)\) trials for a single query.
That additional cost is outside the unit-query estimate.

At the [alternate height](quadratic_line_radius_strip_singular_grid_cmlength.md)
\(n=332981293\), even the input loop at
\(d=\lfloor n/2\rfloor=166490646\) visits exactly
**\(2^{83245323}\)** positive odd square labels for
\(\epsilon=0\). The explicit construction exceeds
the \(2^{61}\)-bit allowance even at one bit per
label. This prices the enumerated method. An identity
that sums the necessary class counts directly could
avoid that loop.

## Checks

The [replay](quadratic_line_radius_strip_singular_grid_cmderivative.py)
compared (2) with all 65,534 words through length
fifteen. All 219 possible labels through eleven and
671 at the four new lengths agreed. Omitting the
square removal at five failed on five and fifteen
labels respectively. The fixed-reflection formulas
passed 492 earlier and 1,494 new comparisons.
The independent original graph determinant and the
two marked slope walks matched (1) and (4).

| Depth | Determinant slots | Marked slots | Omit even-even factors | Omit high multiplicity bits |
|---:|---:|---:|---:|---:|
| 2 | 120 | 240 | 9 | 5 |
| 3 | 240 | 480 | 20 | 7 |
| 4 | 480 | 960 | 42 | 7 |
| 5 | 960 | 1920 | 66 | 9 |
| 6 | 1920 | 3840 | 110 | 19 |

The last two columns count changed odd-length,
even-address bits. All 256 single-address joins
at lengths 9, 11, 13 and 15 and width 128 agreed,
including 132 ones. Independent paper review checked
the quaternion peeling and terminal-unit multiplicity,
ramification, the two reflection formulas and the
extra edge seed. The arithmetic and graph checks are
different implementations on the same small lengths.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmderivative.py
~~~

The determinant, reflection and class-count pilots
took .04, .03 and .10 M4 CPU seconds. The full replay
took 1.32 CPU seconds. Total **1.49 M4 CPU seconds**,
1.56 summed wall, peak RSS 20,824,064 bytes. A next
test is to sum the class-count inputs within each
congruence before enumerating the short orbit factors.
No production coefficient or discovery-odds gain has
been established.
