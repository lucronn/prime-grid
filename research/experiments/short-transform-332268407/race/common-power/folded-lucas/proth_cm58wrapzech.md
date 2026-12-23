# A single Zech permutation for all observed additions

For \(n=1+k2^M\), \(k=29s^2<2^M\), \(s=1\bmod 6\) and odd
\(M\ge5\), translation by one can pass a large family of local
logarithm checks on **every** candidate, including composites.
Requiring translation to commute with scaling in the precise sense
of (3) at **every** input characterizes primality.
[Replay](proth_cm58wrapzech.py)

## Completing the labels

Let \(G=\mathbb Z/(n-1)\), \(h=(n-1)/2\), and add one label
\(\infty\) for zero. Let \(S_v\) add \(v\) to finite labels and
fix \(\infty\). Choose a signed set \(W\) of units containing 1
and 3 with a log \(\ell\) that preserves and reflects pair-product
equalities, has Jacobi parity and sends \(1,-1\) to \(0,h\).
At prize size use either the [rational](proth_cm58wraplogrational.md)
or the [polynomial](proth_cm58wraploglift.md) separating assignment.
Embed the dyadic logs in \(G\) by taking their odd component zero
modulo \(k\). This preserves parity, signs and separation.

On \(R=W/W\), set
\[
                 f(a/b)=\ell(a)-\ell(b).
\]
Equality of two ratios is a pair-product equality and conversely.
Thus \(f\) is well defined and injective. It agrees with \(\ell\)
on \(W\), sends inversion on \(R\) to negation of the label and
satisfies \(f(-x)=S_h f(x)\). Its parity gives the Jacobi sign.

Set \(f(0)=\infty\). Complete \(f\) to a bijection from
\(\mathbb Z/n\) to \(G\cup\{\infty\}\), preserving the sign rule
and Jacobi parity on units. Indeed \(n=17\bmod24\), so
\((3/n)=-1\) and \((-1/n)=1\). Multiplication by 3 exchanges
Jacobi signs on units. There are \(\varphi(n)/4\) unordered
\(\{x,-x\}\) unit pairs of each sign, and \((n-1)/4\)
\(\{u,u+h\}\) label pairs of each parity, since \(h\) is even.
Every already assigned pair consumes one slot on each side of
its parity. Match unused unit pairs first, then place the
\((n-1-\varphi(n))/2\) nonzero nonunit pairs in the remaining slots.
An observed Jacobi zero at a nonzero residue directly gives a factor.

## What translations enforce

Define the Zech permutation \(Z(f(x))=f(x+1)\). It is an \(n\)-cycle,
\(Z(\infty)=0\), \(S_h Z S_h=Z^{-1}\), and all powers translate
by their exponents. For \(u=\ell(a)-\ell(b)\) and any integer \(t\),
\[
                    Z^t(u)=f((a+tb)/b).                         \tag{1}
\]
For every unit \(c=a+tb\) this has sign \((c/n)(b/n)\).
If \(c\in W\) or \(c=0\), its exact label is \(S_{-\ell(b)}f(c)\).
In particular for \(t=1\) and such a sum, exchanging \(a,b\) gives
\(Z(-u)=S_{-u}Z(u)\).

Let \(v=\ell(3)\), which is odd. If \(3a\in W\) and
\(c,3c\in W\cup\{0\}\), multiplication of the numerator by 3
adds \(v\) to the label of each nonzero ratio. Hence
\[
                  S_v Z^t(u)=Z^{3t}S_v(u).                      \tag{2}
\]
Both sides label \(3(a+tb)/b\). These identities hold simultaneously
for all covered inputs, so iterating or reweighting those constraints
cannot reveal an inconsistency.

For example, take signed integer words \(\pm 2^e a\) with
\(a<2^R\), \(R=41\,524\,096\), \(0\le e<M\). If two shifts differ
by at most \(R\), their sum after removing the smaller shift has
absolute mantissa below \(2^R(1+2^R)<2^{83\,048\,193}\).
Every unit sum lies in the rational assignment's integer range.
Using mantissas below \(2^{R-2}\) also covers the triples required
in (2) at \(t=1\).

## The global identity

Allow all labels to be chosen afresh. Seek an \(n\)-cycle \(Z\)
with \(Z(\infty)=0\) and an odd \(v\) satisfying
\[
                       S_v Z=Z^3 S_v                              \tag{3}
\]
on the whole label set. A prime has this identity by taking actual
primitive-root logs and the log of 3. Conversely define
\(f(x)=Z^x(\infty)\). Equation (3) implies \(S_v f(x)=f(3x)\)
for every residue. Thus the order of multiplication by 3 modulo
\(n\) equals the order of \(S_v\), a multiple of \(2^M\).
On a composite, a prime divisor \(p=1\bmod2^M\) would have a
cofactor also one modulo \(2^M\), exceeding the size bound on
\(n\). Every prime power dividing a composite therefore has
unit group order with two-part below \(2^M\). The least common
multiple of the component orders gives the contradiction.

## Direct checks

Take \(n=237569=353\cdot673\) and the 52 words
\(\pm 2^e,\pm3\cdot2^e\) for \(0\le e<13\). All 960 distinct
nonzero sums are units. A deterministic choice of prime labels
(seed 3, selected for this example) fixes 1,476 labels including
the words, sums, ratios and normalized sums before completion.
The replay checks the full cycle, reflection, and both Jacobi
classes of 59,136 unit pairs each. There are 512 nonunit pairs.
All 2,704 ordered word pairs passed the addition and inverse rules,
including sums outside the words. All 190 covered checks of (2)
at \(t=1\) passed.

This completion violates (3) at 222,802 inputs. At \(u=f(12)=124761\)
the left and right labels are 158316 and 4. Failure of one choice
of labels leaves other choices open. For a certificate covering
**every** odd \(v\), the replay verifies \(3^{7392}=1\bmod n\),
which would require \(7392v=0\bmod(n-1)\), impossible since
\(2^{13}\nmid7392\). The prime control \(929=1+29\cdot2^5\)
passes (3) on all 929 labels using genuine base-three logs.
The complete permutation has \(n\) entries. The local construction
gives no efficient way to certify the global identity at prize size.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_cm58wrapzech.py
~~~
