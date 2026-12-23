# Removing the borrowed cost at the fifth split

Let \(D_x(z)\) count the legal strings of binary weight \(x\),
with \(z\) marking the radix-four cost and coefficients modulo two.
In the [six surviving groups](proth_diffusion_fifthcheck.md), set
\[
 T=R/1024,\quad F=32T=R/32,\quad A_0=258F^2,\quad
 x=20F-e,\qquad e>0.
\]
For \(0\le\delta<F^2\) and \(x\ge0\) the exact coefficient is
\[
 \boxed{\displaystyle
 [z^{A_0+\delta}]D_{20F-e}(z)=
 \bigoplus_{\substack{w=2,4,8,\ldots,F\\w\ge e}}
                         [z^\delta]D_{w-e}(z).}                \tag{1}
\]
Every string on the left has fifth-split lower cost \(F^2+\delta\).
For \(0\le\delta<T^2/2\) the exceptional group \((125,2047,2)\)
is precisely the part with \(w\le T\). The other five groups give
one value of \(w\) each. The correspondence holds for the actual
strings, before taking parity. [Replay](proth_diffusion_borrow.py)

## A single borrowed unit

Let \(F\) be a power of two and let \(u\ge0\) be the binary weight
already supplied at place \(F\) by fixed higher digits. Below \(F\)
take strings of binary weight \(3F-e\) and cost \(F^2+\delta\),
with \(e>0,\ \delta\ge0\). The digit test uses
\(x_j=d_j+2x_{j+1}\) and requires \(d_j\) to be a binary submask
of \(2x_j+1\).

Consider a remaining scale \(2t\) with requested cost
\(4t^2+\delta\) and binary weight \(6t-e\). For the next digit
\(\ell\) at place \(t\), one must have \(\ell\le5\).
The cost of the lower positions is at most \(t/2\) times their
binary weight. Therefore \(\ell\le2\) would give a total cost
strictly less than
\[
           \ell t^2+(6-\ell)t^2/2\le4t^2 .
\]
This leaves exactly the following possibilities.

* A digit 3 passes the submask test and leaves binary weight
  \(3t-e\), cost \(t^2+\delta\) and an odd new upper weight.
  This continues the same problem at scale \(t\).
* A digit 4 or 5 is legal exactly when the incoming weight is odd.
  Indeed \(2x_j+1=4x_{j+1}+2\ell+1\), and bit two must be set.
  Replace \(\ell\) by \(\ell-4\). The resulting string has
  ordinary binary weight \(2t-e\) and cost \(\delta\).

The second step is reversible. Put \(w=2t\). A string of ordinary
weight \(y=w-e<w\) has no digits at or above \(w\), and its digit
at \(t\) is zero or one. Change that digit to 4 or 5 and prepend
the required threes at all positions \(w,\ldots,F/2\) in powers
of two. At positions below \(t\) the change in binary weight,
including the incoming upper part, is a multiple of \(w\).
After division by each position the same multiple of the scaled
\(w\) is added to the local weight. Every lower digit is smaller
than the scaled \(w\), so its submask test is preserved in both
directions. A string of threes down to the units place would
have cost \(F^2-1\), too small. Thus there is a unique stopping
place for each original string.

Define
\[
 B_F(u,e,\delta)=
 \bigoplus_{\substack{w=2,4,\ldots,F,\ w\ge e\\w<F\ \text{or }u\text{ odd}}}
 [z^\delta]D_{w-e}(z).
\]
This equals the requested lower-string parity. The possible
exclusion of \(w=F\) is exactly the initial even incoming weight
case. When \(F=1\) the sum is empty.

## Arbitrary upper offsets

Write \(V\ge0\) in ordinary radix-four digits \(r_i\), least
significant first and padded with zeros. Set
\[
 h_i=r_i-[r_i=2]+4[r_{i+1}=2],\qquad H=\sum_{i\ge0}2^i h_i .
\]
Let \(P\) be one if and only if the ordinary high-to-low word
for \(V\) contains no adjacent **23**. This is precisely the
submask test for the high digits \(h_i\). Without a preceding 2
the digit is 0, 1 or 3, all legal. Following a 2, the previous
upper weight is odd because the higher replacement is 1 or 5.
Digits 4 and 5 then pass. A following 3 would give 7, for which
\(4x_{i+1}+15\) has bit two zero. In particular an adjacent
**22** gives 5 and passes.

To see when these digits are forced, recall the
[nonnegative carry rule](proth_diffusion_contract.md). If \(a_j\)
are the ordinary digits of the whole cost and \(d_j\) an arbitrary
representation, then
\[
 d_j=a_j+4c_j-c_{j-1},\qquad
 x=\sum_j2^j a_j+\sum_j2^{j+1}c_j,\qquad c_{-1}=0 .
\]
All carries are nonnegative. A digit congruent to two modulo four
is impossible, since it is even and needs bit one of \(2x_j+1\).
Thus every \(a_j=2\) forces \(c_{j-1}\ge1\). A final ordinary 2
at the units place makes the coefficient zero.

Take the cost \(VF^2+\delta\), \(0\le\delta<F^2\), and \(x\ge0\).

**Last digit 2.** The least possible binary cost from the high
ordinary digits and their compulsory carries is \((H+2)F\).
The carry into place \(F\) supplies four units one position below,
accounting for \(2F\) in addition to \(HF\). Every extra carry
into \(F\) or above costs at least \(F\). Hence for \(x<(H+3)F\)
the high digits must be exactly \(h_i\), with the lower cost
\(F^2+\delta\). The preceding bijection gives
\[
 [z^{VF^2+\delta}]D_x(z)=P\, B_F(H,(H+3)F-x,\delta).           \tag{2}
\]
Here \(H\) is odd. At \(F=1\) the units-place obstruction gives
the same zero as the empty sum.

**Last digit 0, 1 or 3.** For \(x<(H+2)F\), put \(y=x-HF\)
and take \(D_y=0\) if \(y<0\). The exact result is
\[
 [z^{VF^2+\delta}]D_x(z)
 =P\left([z^\delta]D_y(z)\ \oplus\
   [h_0\in\{1,4,5\}]\,B_F(H-1,(H+2)F-x,\delta)\right).         \tag{3}
\]
Omit the second summand when the indicator vanishes. In the
absence of extra carries the high weight is \(HF\). The lower
weight is below \(2F\) and the cost below \(F^2\), so all its
digits lie below \(F\) and the upper weight does not affect their
submask tests. The only possible extra high carry is a single
one into \(F\), since a carry into \(2F\) costs \(2F\).
It reduces \(h_0\) by one. The result is legal for
\(1\to0,\ 4\to3,\ 5\to4\). The other transitions are negative
or give 2 or 6. An illegal 23 higher up is unaffected, and a
terminal 23 gives the forbidden \(7\to6\). The remaining cost
is \(F^2+\delta\) with incoming weight \(H-1\), giving (3).

## Identification of the six groups

For \(V=258=4^4+2\) one gets \(H=17,\ P=1\). Equation (2)
gives (1) immediately. The original high digits are one each at
\(16F\) and \(F\). Their cost is \(257F^2\), leaving
\(F^2+\delta\) below \(F\). Within \(0\le\delta<T^2/2\) the
ordinary residual string on the right of (1) has no digits at or
above \(T\), since even one such unit costs \(T^2\).

| \(w\) | Stopping place | Upper \((s,v)\) in units of \(T,T^2\) below \(4F\) | Lower cost below \(T\) | \(q\) |
|---:|---:|---:|---:|---:|
| \(32T\) | \(16T\) | \((96,2048)\) | \(\delta\) | 0 |
| \(16T\) | \(8T\) | \((112,2048)\) | \(\delta\) | 0 |
| \(8T\) | \(4T\) | \((120,2048)\) | \(\delta\) | 0 |
| \(4T\) | \(2T\) | \((124,2048)\) | \(\delta\) | 0 |
| \(2T\) | \(T\) | \((126,2048)\) | \(\delta\) | 0 |
| \(2\le w\le T\) | below \(T\) | \((125,2047)\) | \(T^2+\delta\) | 2 |

Here \(q\) is twice the lower cost divided by \(T^2\), rounded
down. In the last row the upper word has a 1 at \(F\) followed
by five threes through \(T\). Its full incoming weight at
\(T\) is \(512+125=637\), odd. This explains why the exceptional
group supplies exactly the remaining smaller powers.

In the actual [fifth-split response](proth_diffusion_fifthcheck.md),
after applying the individual constant-term formula, the sum on
the right can use all costs of each \(D_{w-e}\). Indeed terms
with \(\delta\ge T^2/2\) have order at least
\(64\delta-60x-13>0\) for \(x<640T\). This permits that extension
inside the constant term.

## Direct controls

For \(F=1,2,4,8,16,32\) and \(u=0,1,2,17,637,638\), enumerate
lower strings from the top down by the submask rule. Separately
build the inverse strings bottom up from all \(D_y\), retaining
each string before parity. All 2,124 strings agreed over 36 cases.

At \(T=1,2,4,8,16\) independently enumerate the six groups, the
direct strings below \(F=32T\) at incoming weight 17, and the
lifted strings from (1). The three sets and their cardinalities
agree at each scale, with 5, 12, 42, 234 and 2,472 strings.

Finally compare (2) and (3) against the full digit recurrence
for every \(V=0,\ldots,63\) and \(V=258\), every allowed \(x\)
and every \(\delta<F^2\), for \(F=1,2,4,8,16\).
All 4,287,796 coefficient checks agreed, including 15,827 ones.

The low-priority replay used 0.6882 internal CPU seconds,
1.05 elapsed seconds and 37,486,592 bytes peak resident memory.
Exploratory checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_borrow.py
~~~
