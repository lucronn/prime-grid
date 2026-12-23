# Separation of the two norms after summing all directions

[Protocol and integral coefficient](quadratic_row_fold.md) ·
[Finite controls](quadratic_fold_rank.py)

Let \(X=2^{166096422}\), \(\ell=Z/2\), and
\(m\) the odd part of \(\ell\). Throughout
\(X/2^{27}<\ell<X/2^{26}\) by the
[one-layer intervals](quadratic_single.md).
Use the full integer matrix \(K(a,b)\) of the
oriented row count at squared lengths \(a,b\)
before forming \(a+2b\). Sum all nonisotropic
odd directions, retaining all memberships. An
entry requires absolute determinant \(\ell t\)
for \(t\) odd and positive. The chart fixes both
slopes at two modulo eight. The matrix is symmetric.

Two lower bounds hold over **every field**.

* For every permitted spacing, on the box
  \(a,b\le X/3\) the rank exceeds \(2^{166079320}\).
  The constructed sums are at most \(X\).
* For more than \(2^{-14708}\) of raw second-coordinate
  choices, the rank exceeds \(2^{40104014}\) on
  \(a,b<X\) even after masking out every sum
  outside the accepted progression at this spacing.
  The same minor works unmasked and for any deletion
  retaining its diagonal.

These bounds restrict sums of separable functions
of the two norms. The second bound uses different
accepted sums at a common spacing. Selecting a single
prescribed sum during computation may give a different
cost. The previous [angular construction](quadratic_class_product.md)
had a \(2^{35188}\) minor with admissible diagonal.

## Common ingredients

For a vector \(x\), write \(c(x)\) for the gcd
of its two coordinates. At \(p^e\parallel\ell\)
odd, a vector of norm \(a\) in a nonisotropic line
satisfies
\[
 \min(v_p(c(x)),e)=\min(\lfloor v_p(a)/2\rfloor,e).
\]
If its content has valuation \(f<e\), divide by
\(p^f\) and the remaining vector lies on a unit
line with nonzero reduction modulo \(p\). Its norm
is then a unit. The other case is immediate.
The first coordinate is odd. Hence the truncated
content \(\gcd(c(x),\ell)\) depends only on \(a\).
On a determinant-\(\ell\) edge it is the full
content. On another edge at the same norm and
determinant \(\ell t\), the content is at most
\(t\) times this truncated value.

At determinant \(\ell\), the two rows cannot both
vanish at a prime of \(\ell\) while sharing its
line. Otherwise the determinant would gain another
factor of that prime. Thus \((a,b,\ell)=1\). At
each odd prime the common line is unique. Also
the absolute dot product is determined by
\(u^2=ab-\ell^2\). The [Gaussian product identity](quadratic_class_product.md)
has no common-divisor correction for this contribution,
as the divisor would divide \(a,b,\ell\). Up to the
two row signs and conjugation there is just one
product. Therefore every such norm pair contributes
one at slope one. Distinct parent lines giving these
pairs have distinct norm pairs.

A second slope in the same entry requires
\((u_1-u_2)(u_1+u_2)=\ell^2(t^2-1)\).
The first dot product fixes \(ab\). As in the
[collision bound](quadratic_class_product.md),
both divisor arguments are below \(X^2\) and
each divisor count is below \(2^{21441300}\).
There are fewer than \(2^{27}\) slopes.
Even charging \(2^{50}\) slope pairs, the number
of affected entries at any one spacing is below
\(2^{50+2\cdot21441300}\). Remove those entries
from the potential diagonal in both constructions.

For the minor, keep a list of designated unit entries.
Choose one, delete every designated entry whose column
lies in the full support of that chosen row, and repeat.
All later columns give zeros in the chosen row.
This produces a unit triangular submatrix. If a chosen
row meets at most \(D_1\) designated columns and
each column occurs at most \(D_2\) times on the list,
one choice removes at most \(D_1D_2\) entries.
In particular this works if many initial entries
share a row. The full support can be measured before
any additional masking.

## Diagonal on actual accepted starts

Let \(H_1\) count positive square pairs at slope one.
On accepted starts the [mean](quadratic_reverse.md)
is above 0.99986 and the
[third moment](quadratic_class_product.md) below
\(2^{29400}\). By Hölder
\[
  \Pr(H_1>0)\ge(E[H_1]^3/E[H_1^3])^{1/2}>2^{-14701}.
\]
Since raw acceptance exceeds \(1/21\), the raw
probability of both acceptance and a hit exceeds
\(2^{-14706}\). Thus more than \(2^{-14707}\) of
raw \(\beta\)'s have a fraction above \(2^{-14707}\)
of their \(A\)'s satisfying both conditions. Otherwise
the raw joint probability would be at most \(2^{-14706}\).

On the second-coordinate interval of length \(V\)
the divisor mean is below \(2^{28}\). In fact for
\(\beta_{\max}<2^{86630893}\) and \(V>2^{85730891}\)
the hyperbola bound is
\[
 E[\tau(\beta)]\le
  2(1+\log\sqrt{\beta_{\max}}+\sqrt{\beta_{\max}}/V).
\]
We may drop the fraction below \(2^{-14872}\)
where \(\tau(\beta)>2^{14900}\) and still retain
more than \(2^{-14708}\) of the raw choices.

Fix one of these spacings. The raw \(A\) interval
has more than \(2^{55365441}\) entries. Pick one
slope-one pair for each good \(A\), necessarily
with distinct norm pairs since each pair fixes \(A\).
Removing all higher-slope collisions costs less
than half. Transpose if needed so that on the
retained part the first content is at most the second.
Group by this choice and by the exact larger content
\(d\). It is odd and divides \(L\beta\), so the
number of groups is at most
\[
        2\tau(L)\tau(\beta)\le2^{1+1031727+14900}.
\]
The largest group has more than \(2^{54304105}\)
designated entries. Its accepted sum convention is
either \(a+2b\) or \(2a+b\) throughout.

### Bounds on both degrees

For \(n<X\), \(\tau(n)<2^{7100000}\).
Charge \(n^{1/25}\) and the maximal excess of
\((e+1)/p^{e/25}\) at each prime. For \(p\le2^{16}\)
the excess is at most 16 by direct comparison
through \(e=50\) and the decreasing ratio thereafter.
There are at most 32,768 such primes. Above this
range the maximum is attained at exponent zero or
one, and there is no excess from \(p\ge2^{25}\).
Using \(\pi(t)<1.256t/\log t\) on the intervening
dyadic endpoints, the log bound is
\[
 \frac{166096422}{25}+4\cdot32768+
 \frac{1.256\cdot 2^{26}}{25\cdot17\log 2}
 <7061057 .
\]
Here a prime in \((2^{j-1},2^j]\) contributes at
most \((26-j)/25\), so summing the cumulative
prime counts from \(j=17\) through 25 suffices.

For a chosen first norm \(a\), every possible vector
\(x'\) in an edge to **any** designated column has
\(|x'|\ge\ell/\sqrt X\) and content at most \(td\)
by the common lemma. Every possible partner \(y'\)
has both coordinates divisible by the **same** \(d\)
by that lemma applied to its norm. At fixed \(x'\)
and signed determinant, solutions lie on a progression
with primitive difference \(x'/c(x')\). Requiring
\(d\mid y'\) forces parameter differences divisible
by \(d\), since the step is primitive. The distance
is at least \(|x'|/t\). Thus there are at most
\(1+2Xt/\ell<2^{56}\) possibilities in the entire
box. Charge \(4\tau(a)\) choices of Gaussian vector,
\(2^{27}\) slopes and two signs. This gives
\(D_1\le2^{7100086}\).

For fixed designated column norm \(b\) and a vector
\(y\) of that norm, fix the determinant sign at slope
one. The first vector is \(x=x_0+jy/c(y)\).
Its squared norm is prescribed modulo \(F/2\)
by the accepted sum condition \(A=-1\bmod F\),
\(F=2^{110730950}\), in either orientation.
The leading quadratic coefficient \(|y/c(y)|^2\)
is odd. Completing the square gives an odd square
target, since
\[
 |y/c(y)|^2\,|x|^2
     =(x\cdot(y/c(y)))^2+(\ell/c(y))^2
\]
and the determinant term is even before squaring.
There are at most four possible parameter residues
modulo \(F/2\), and the parameter interval has
length at most \(2\sqrt X<F/2\). Charging both signs
and \(4\tau(b)\) vectors gives \(D_2\le2^{7100005}\).
The triangular deletion therefore leaves exponent
\(54304105-7100086-7100005=40104014\).

## Unrestricted norm box at every spacing

The prime-researcher construction starts with the
parent lines at modulus \(\ell\). Put \(H=\sqrt{X/3}\).
There are at least \(\ell/160\) parent lines by
the [line count](quadratic_line_theta.md). Indeed
\(\prod_{p\mid m}(1-1/p)^{-1}<20\) since the
odd wheel costs less than 16 and its additional
prime factors cost at most
\(\exp(166096422/(25\cdot2^{25}))\).

Each line gives a lattice of determinant \(\ell\).
At most \(640Q^2\) have a nonzero vector of length
below \(Q=3\ell/H\). For a fixed vector \(u\) put
\(d=\gcd(\ell,u_1,u_2)\). At most
\(d\prod_{p\mid d}(1+1/p)\) lines contain it,
by counting projective lifts locally. For a given
\(d\) there are at most \(8Q^2/d^2\) nonzero
multiples of \(d\) in the box. Summing uses
\[
 \sum_{d\mid\ell}\frac{\prod_{p\mid d}(1+1/p)}d
 \le\prod_{p\mid\ell}\frac{1+p^{-2}}{1-p^{-1}}
 <80 ,
\]
including two. Hence fewer than \(\ell/320\)
lines are discarded. On each remaining lattice
a shortest vector has length \(\lambda\) between
\(3\ell/H\) and \(\sqrt{2\ell}\). A reduced
companion has length at most
\(\sqrt{(\ell/\lambda)^2+(\lambda/2)^2}\).
Both are below \(H/2\). A basis must include
a vector of odd first coordinate. If needed add
it to the other vector. Both rows are now in
the correct horizontal chart with lengths at most
\(H\) and determinant of magnitude \(\ell\).
This gives more than \(\ell/320\) distinct entries
before the collision and size filters.

### Keeping both degrees small

For a first row \(x=c z\) with \(z\) primitive,
\(c\mid\ell\). Fixing the positive determinant by
the second row's sign gives at most
\(1+2H/|z|\le1+2H^2c/\ell<2^{28}c\) partners.
The number with \(c>2^{8192}\) is at most
\[
 3X\,2^{28}\sum_{\substack{c\mid\ell\\c>2^{8192}}}1/c
 <X2^{-354}.
\]
Indeed the sum is bounded by \(2^{-512}\) times
\(\prod_{p\mid\ell}(1-p^{-15/16})^{-1}<2^{128}\).
For its logarithm use \(-\log(1-u)\le2u\)
up to \(2^{-15/16}\), and
\(\sum_{p\mid\ell}p^{-15/16}\le
16((2^{28}+1)^{1/16}-1)<41\) by the integral
bound on distinct integers starting at two.

For the same basis pairs sum \(\tau(a)\) over
first norms. Using \(r_2(n)\le4\tau(n)\),
\(\tau(n)^2\le\tau_4(n)\) and
\(\sum_{n\le T}\tau_4(n)\le T(1+\log T)^3\),
the upper bound is
\[
 2^{28}\,4H^2(1+\log X)^3
       \sum_{c\mid\ell}\tau(c^2)/c<X2^{127}.
\]
The last sum is bounded by
\(\prod_{p\mid\ell}(1-1/p)^{-3}<40^3\)
since \(2e+1\le\binom{e+2}2\).
Thus \(\tau(a)>2^{256}\) removes fewer than
\(X2^{-129}\) entries. Apply both filters to both
endpoints and remove higher-slope collisions.
More than \(\ell/512\) remain.

Each retained endpoint in the full matrix now has
at most \(2^{258}\) possible row vectors, \(2^{27}\)
slopes and two determinant signs. For each the
content is at most \(2^{27+8192}\) by the truncated
content lemma, and the progression bound is at
most \(2^{28}\) times that content. Thus both degrees
are at most \(2^{8533}\). Triangular deletion gives
rank exceeding \(2^{166096422-27-9-2\cdot8533}\).

## Replay and interpretation

Use [quadratic_fold_rank.py](quadratic_fold_rank.py)
with the [one-core command](quadratic_prefix.md).
Across eight spacings, 14,604 oriented incidences
matched the direct common-line count, including
162 nonunit row memberships. There were 82 higher-
slope collisions and 32 groups for the accepted
quadratic-root check. Of 43 parent lattices, 18
had a short vector under the specified threshold.
Every other lattice supplied a determinant basis.
The sum of the minor sizes across the eight matrices
was 74 unmasked and 11 with the toy accepted diagonal
from 16 admissible unit entries. Each minor was checked
entry by entry on and above the diagonal. A first
pilot mutated a dictionary on a missing tag. The
replay uses a non-inserting lookup. On the M4 the
final run took 0.25 CPU seconds, 0.27 wall seconds
and 48,775,168 bytes peak. The independent
prime-researcher audit confirmed both exponents.

An unrestricted representation as a sum of products
of functions of the separate norms therefore has
prohibitive length, including when the class
summation is performed first. A method exploiting
a prescribed sum at an earlier stage is still open.

