# Choosing one factor by the low bits of a norm representation

For the [new quadratic pool](proth_diffusion_fareypool.md), put
\(n=1+58S^2,\ S=2^u s,\ u=166\,096\,403\).
Take \(g=1,29,\ w=58/g,\ b,c>0,\ b\) odd, \(\gcd(b,c)=1\)
and \(d=g b^2+w c^2\) prime to 29. Set \(t=\nu_2(c)\).
There is exactly one representative of every nontrivial factor
pair of \(n\) under the following tests
\[
 \boxed{
 0\le t\le83\,048\,216,\qquad
 \epsilon\,b\, (c/2^t)\equiv1\bmod4,\qquad
 d\mid g b S+\epsilon c,\qquad\epsilon\in\{-1,1\}.
 }
\]
The middle condition picks a single sign before reading the label.
The two choices within each pair have opposite low bits in
this test. This replaces the earlier comparison \(d<\sqrt n\)
and permits evaluation from either end of the pair. For the
prime bit one must still count only the unitary pairs, including
the trivial pair. [Replay](proth_diffusion_fareyphase.py)

## A direct complementary row

Each \(1<d\mid n\) has a unique matching typed row and sign by
the [norm projection](proth_diffusion_fareypool.md), independently
of size. Define
\[
          q=(gb S+\epsilon c)/d,\qquad r=(wc S-\epsilon b)/d.
\]
The second quotient is integral by multiplying its numerator by
\(gb\) and reducing modulo \(d\). At \(1<d<n\) both are positive.
Indeed \(wc^2\le d-1<58S^2\) and
\(gb^2\le d-1<58S^2\) give \(c<gb S,\ b<wc S\). Then
\[
      bq+cr=S,\quad wcq-gbr=\epsilon,\quad
      n/d=g r^2+w q^2,\quad gr S+\epsilon q=c(n/d).
\]
Here \(r\) is odd and \(\gcd(r,q)=1\). Thus the complementary
row uses \(r,q\) in place of \(b,c\) and the same sign.
The norm point is \((gbr+wcq,|bq-cr|)\).

Put \(V=cq\). We have
\(wV^2\le gS^2/4+V\) because \((bq)(cr)\le S^2/4\).
Consequently \(V<2S\) for \(S\ge4\), including the extreme
\(g=29,w=2\). Since \(s<2^{29}\), neither \(c\) nor \(q\)
can be divisible by \(2^u\). Otherwise the equation for \(S\)
forces both to be so divisible. Thus their valuations are equal
to \(t\) and \(2^{2t}\le V<2^{u+30}\). This gives
\(t\le\lfloor(u+29)/2\rfloor\), and in particular \(t\le u-2\).
The sole row for \(d=n\) has \(g=b=1,c=S,\epsilon=-1\)
and is excluded.

Modulo four we have
\[
 bq/2^t\equiv\epsilon b(c/2^t)d^{-1},\qquad
 cr/2^t\equiv\epsilon r(q/2^t)(n/d)^{-1}.
\]
The two odd left sides have sum \(S/2^t\equiv0\bmod4\).
The two denominators agree modulo four since \(n\equiv1\bmod4\).
Exactly one of the marks in the box is one. Also
\(\nu_2(bq-cr)=t+1\), indexing the original norm point by its
second coordinate.

At the target every one of the 10,593 matched form types with
\(1<d\le131\,072\) is below the square root for every label.
Of their 98,856,231 divisibility incidences, the rule chooses
the small member in 49,428,146 cases and its partner in
49,428,085. All these totals use the raw count. The complementary
calculation requires only the sign and residue of the small member.
These are the same pairs already covered by the sieve prefix.

## A cyclic group for the full divisor calculation

Put \(z(1)=0\) and \(z(d)=\epsilon c/(gb)\bmod2^u\) for the
matching row at \(d>1\). For any \(d_1d_2\mid n\),
\[
        z(d_1d_2)=z(d_1)*z(d_2),\qquad
        x*y=\frac{x+y}{1-58xy}\bmod2^u.                         \tag{1}
\]
Indeed multiply the two numbers
\(X_i+Y_i\sqrt{-58}=g_i b_i+\epsilon_i c_i\sqrt{-58}\).
When \(g_1=g_2=29\), divide both product coordinates by 29
to obtain the type-one row. Otherwise use type \(g_1g_2\).
For the product coordinates \(X,Y\) before this division,
\[
 S(SX+Y)=(SX_1+Y_1)(SX_2+Y_2)-nY_1Y_2.
\]
This is zero modulo \(d_1d_2\) even when the factors share a prime.
The complementary evaluation \(SX-Y\) is a unit at each prime
of \(d_1d_2\). In fact, with \(Y\) negated the right side is
a product modulo that prime. For each input dividing there,
\(SX_i-Y_i=-2Y_i\) modulo the prime, a unit. For the other input,
vanishing would force its norm to be divisible by that prime.
Since the norm after normalization is the new type times
\(d_1d_2\), any common prime of the resulting \(b,c\) would
contradict this unit property. Simultaneous sign reversal makes
the first coordinate positive. Uniqueness now proves (1).

This is the group law on ratios of formal products with odd
first coordinate. Inverses are negatives. Doubling sends \(x\)
to \(2x/(1-58x^2)\), increasing its valuation by exactly one
until reaching zero. Hence 1 generates the whole cyclic group.
Write \(\ell(d)\) for the exponent of \(z(d)\) in this group.
The exponent of \(n\) is zero since \(z(n)=-S\). For \(t=0\)
the selector in the box uses \(\ell(d)=1\bmod4\).
For \(t\ge1\) it uses
\(\ell(d)=-2^t\bmod2^{t+2}\). The first doubling divides by
three modulo four and later doublings divide by one modulo four.
Negation exchanges the two odd parts, so both signs have the
same total.

## Cancellation criteria and their input cost

For the prime powers \(p_i^{e_i}\parallel n\) put
\(L_i=\ell(p_i^{e_i})\). Assume at least two different prime
divisors. The unitary layer parity at valuation \(t\) is the
coefficient of \(X^{2^t}\) in
\[
              \prod_i(1+X^{L_i})
              \bmod (X^{2^{t+2}}-1)
              \quad\text{over }\mathbf F_2 .
\]
This follows by assigning each prime power wholly to one member
of a pair. Complementation negates the exponent. Two sufficient
conditions for the layer to vanish are

* \(\sum_i 2^{\nu_2(L_i)}\ge2^{t+2}\), since the modulus is
  \((X+1)^{2^{t+2}}\) and the factors vanish to the indicated
  orders at one.
* Any \(\nu_2(L_i)>t\). Toggle that prime power in each subset.
  This preserves the valuation of the sum whenever it was \(t\).
  Together with complementation, the orbits in that layer have
  size four, hence two selected members each.

At \(t=0\) the selected parity is odd exactly when there are
two primary factors and both are three modulo four. Indeed
\(t=0\) is equivalent to \(d=3\bmod4\). If an odd exponent
occurs, exactly half of the subsets have odd sum and half
of these are selected. The primary exponents require factor
information. Using this polynomial directly would already require
knowing the factors being sought. The open question is whether
the same coefficients can be obtained from norm progressions
in aggregate.

## Tests

The replay checked 2,260 ordered divisors, 14,043 multiplication
identities including overlapping factors, and 5,965 cyclic layers
on 385 small labels. Of these layers 523 met at least one stated
zero condition, and 332 were odd. All tests used the direct
bound \(2^{2t}<2S\) where needed. The final low-priority M4
replay took 0.3738 internal CPU seconds and 0.60 elapsed seconds,
with 50,872,320 peak resident bytes. A pilot that enumerated
forms up to each full small candidate took 8.05 user CPU seconds.
The saved replay instead starts with lattice reduction on known
small factors. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyphase.py
~~~
