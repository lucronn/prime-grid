# A family with known parts on both sides of a generalized Fermat number

Let \(B=2^{340}c^7\), with c any odd integer strictly between \(2^{42}\)
and \(2^{43}\), and \(D=2^{19}\). The \(2^{41}\) distinct numbers
\(N=B^D+1\) exceed \(10^{100000000}\). Since \(c^7<2^{340}\)
they are Proth numbers. On the other side,
\[
 N+1=2(Y^7+1),\qquad Y=2^{25465417}c^D,\qquad J=Y+1\mid N+1,
\]
because \(340D-1=7\cdot25465417\). Here
\(47,485,513<\log_2 J<48,009,802\). This identity supplies a
divisor and leaves its primality open.

In the group model below, certificates forcing a product of orders
greater than the cube root need **at least 22,728,701 binary
products** on a successful input. The archived quartet family
with \(D=2^{22}\) and \(2^{40}\mid B\) needs at least
**60,806,225 products** to force an order above the same threshold
using the minus side alone. [Bounds and scaled replay](construction_gfn_transfer.py)

## Model

For prime N consider the cyclic groups of orders \(M_-=N-1\) and
\(M_+=N+1\). These can be the units of the prime field and the
norm-one elements over its quadratic extension. Work independently
with each group, allowing a common sign of order two and synchronized
branch choices. The allowed observations in each group are

* Count t binary group products. Allow free signs, inversions,
  copies and successful equality checks, plus at most \(2^{78}\)
  failed equalities. Any number of witnesses can be supplied,
  including intermediate values.
* Shifts by products of powers of h marked bases. In group log
  coordinates every free link is \(x=\pm y+a\cdot b+\epsilon H\),
  where H is the sign and b the vector of marks. The sum of
  \(\|a\|_1\) over all links, including links in comparisons
  and links introducing a marked value, is at most \(S=2^{120}\).
  Take \(h=78,499\), enough for every prime through one million
  and B. On the minus side include \(DB=H\) in additive notation.
* On the minus side all logs modulo \(2^s=2D\) are observable,
  relative to a generator whose \(M_-/(2D)\)th power equals B.
  Such a generator exists because B has order \(2D\). Indeed, for a
  generator g, write \(B=g^{jM_-/(2D)}\) with j odd. Adjust j
  by a multiple of \(2D\) to avoid all odd prime divisors of
  \(M_-\), then take \(g^j\).
  On the plus side preserve parity.

The order inference must follow from this transcript of group
relations. In the smaller realization all group orders divide
the originals. The marked elements are abstract and their
observations are preserved. Their numerical values as field
elements, addition of field elements, extra identities in the
field, a supplied large-order axiom and early rejection of
composites are outside the bound. This model extends the earlier
[single-shift](principal_checkpoints.md) and
[two-mark](proth_diffusion_promised.md) analyses.

## A shared bound for torsion and failed comparisons

Let G be the abelian group presented by the successful equalities.
A given realization maps G into a cyclic group \(C_M\). Let d be
the size of the image of its torsion. For each failed comparison
whose difference has nonzero free component in G, let w be the
gcd of its coordinates in any integral basis of the free quotient.
Write \(A_-\) and \(A_+\) for the side-specific values of A below.
Then
\[
 d\le4A,\qquad dw\le4A,\qquad A=2^{124h}10^{(t+1)/2}.
\]

First kill the sign. Following a spanning forest of the free links
expresses each label as \(\pm v+a\cdot b\), with root v and
\(\|a\|_1\le S\). The zero component has v zero. Remaining free
equalities impose either pure marked rows or ties \(2v=a\cdot b\)
of norm at most \(3S\) in the marked coefficients. Keep one tie
per tied root, turning any conflicts into pure rows.

Form an auxiliary group K. Send \(b\mapsto2b'\), each tied root
to its chosen \(a\cdot b'\) and untied roots to new variables.
Impose the images of the product rows and the pure rows with b
replaced by \(b'\). The reverse map sends \(b'\mapsto b\) and
untied variables to twice the old roots. The composition is
doubling modulo the sign. Thus the map \(G\to K\) has kernel
killed by four, and \(d\le4|\operatorname{Tor}K|\). Indeed
the original image of the torsion is cyclic, and multiplying
it by four factors through the image in the torsion of K.

A label under the substitution has at most one ordinary entry
and marked coefficient 1-norm at most \(2S+3S\). Thus
every product row and every failed-comparison row in K has ordinary
coefficient norm at most 3 and marked coefficient norm at most
\(15S\). A pure row has only marked coefficients of norm at most
\(6S\). After multiplying all marked columns by \(2^{-124}\),
the Euclidean row norms are at most \(\sqrt{10}\) and 1
respectively. There are at most \(t+1\) rows of the first kind
after appending a single failed comparison. Hadamard contributes
at most \(10^{(t+1)/2}\) to a determinant. Undoing the column
scaling costs at most \(2^{124h}\), giving the bound A.

The order of the torsion of K divides the maximal nonzero minors.
A failed comparison with nonzero free part in G retains a nonzero
free part in K by the doubling composition. Its coordinates in
the free quotient of K are all divisible by w. In Smith coordinates
an enlarged maximal minor must include a free column, so it is
divisible by \(w|\operatorname{Tor}K|\). Unimodular changes preserve
the ideal of minors. These facts prove both bounds.

## Smaller cyclic realizations

Split G into its torsion and a free summand. For \(L\mid M\)
with \(d\mid L\), embed the torsion image in \(C_L\) using its
unique subgroup of order d. Torsion comparisons are unchanged.

On the minus side let v be the largest two-adic valuation among
the row contents w, or zero for an empty list. Since
\(d2^v\le4A_-\) and \(s\le23\) in both families, take
\[
 L_-=d2^{s+79+v},\qquad
 \log_2 L_- <124h+106+\tfrac12t_-\log_2 10 .
\]
The order \(L_-\) divides \(M_-\) whenever the displayed upper
bound is at most \(v_2(M_-)\), since \(d\mid M_-\).
Torsion images have zero low
s bits in both groups. Give each free generator independent
uniform lifts of its old low s bits modulo \(L_-\).
Each failed comparison with a free part can become an equality
with probability at most \(2^{-79}\), by conditioning on all
but a coordinate attaining the lowest valuation in that row.
The union bound preserves all inequalities simultaneously.
Using the subgroup generator \(g^{M_-/L_-}\) retains B and all
power symbols. Indeed, if the old and new coordinates j and k
agree modulo \(2D\), then
\[
 (g^j)^{M_-/(2D)}= B^j=B^k=
 \big((g^{M_-/L_-})^k\big)^{L_-/(2D)}.
\]

On the plus side \(M_+\equiv2\bmod4\). The sign forces d even.
Put \(L_+=\operatorname{lcm}(d,J)\mid M_+\). The injected
torsion has the original parity. Lift each free generator
independently with its original parity. The image of a free
row of content w ranges uniformly in a coset of a subgroup
of size \(L_+/\gcd(L_+,2w)\). Equality probability is at
most \(2w/L_+\le8A_+/J\). Hence \(J>2^{81}A_+\) suffices.

For \(t_-+t_+\le22,728,700\), the replay gives
\(\log_2 A_++81<47,485,513\) and
\(\log_2(L_-L_+)<105,229,218<634D/3\) by \(L_+\le4A_+J\).
Thus any order proof requiring more than \(N^{1/3}\) from
the product of the two group exponents fails in this model.
This uses separate products in the two cyclic groups. The
threshold applies to the product of the two forced orders,
including any least common multiple dividing it. No bound on
producing the initial witnesses is needed.

## Scaled controls

At \(N=768^4+1\) the group generator 14 has eighth-power symbol B.
Across 96 reduced examples, 6,496 true and 651,968 false product
comparisons and 1,824 power symbols agreed with their smaller
realizations. The source group had order 347,892,350,976 and
subgroup indices 13,824, 4,608 and 1,536. At
\(N=(2^{23}5^7)^4+1\), FLINT and Proth's
criterion verified primality. Here \(J=5,120,001\).
In \(C_{2J}\) the comparison retained 5,408 true and 214,080
false product equalities and 608 parities from \(C_{N+1}\).

For the separate [quartet archive](../../quartets/characters/README.md)
the minus-side ceiling at
60,806,224 products is 110,730,933.925 bits, below
\(99,999,999\log_2(10)/3\). Compare its reference 61-bit
[model of 2,121,894 attempts](../../quartets/odds/next/comparison.json)
at 5.814 ms per product. This
would allow about 2,558 products per label in one year.
If every label paid the successful-path lower bound at this
rate, the cost would be 23,771 T4-years. The separate
[Keller archive](../../gfn-archive/audit.json) left ten open
cases among 41 small-ratio entries. Its candidates have their own
screening history.

The offline replay took 0.20 CPU seconds. Run from this directory.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B construction_gfn_transfer.py
~~~
