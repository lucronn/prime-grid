# Cancellation between different nodes under multiplication by five

Take the [interval correction](proth_diffusion_fareycap.md) with
\(p=1\) in the \(D=x+y\) orientation. At the target
\(h=83,048,201\) I get **one** from a family at \(C=1\) and
**one** from its lifts at \(C=5\). Their joint parity is zero.
The paired calculation uses only a table of small residues.
Computing each side separately uses a certified square root.
This sums selected terms within a coordinate of a screening bit.
[Replay](proth_diffusion_fareyfive.py) · [All common scales](proth_diffusion_fareyjoin.md)

## Matching a node to two lifted nodes

Write \(P=2^\ell,\ K=2^k,\ \ell+k=h+1\) with \(\ell,k\ge3\).
Let \(D=a\le P/5\) with \(5\nmid a\), and let \(0<y<a\) be
even with \(y^2\equiv-P^2\bmod a\). This gives one node
\((a-y,y,(P^2-(a-y)y)/a)\). At \(D'=5a\), exactly two nodes
have \(y'\equiv\pm y\bmod a\). Indeed \(y'\equiv\pm2P\bmod5\),
and each opposite pair has one even representative.

Put \(x=a-y\). For the first node and \(C=1\), count signed \(w\)
with
\[
   w=y+sa,\qquad |w|<\sqrt{K^2a^2-P^2},\qquad w^2\equiv\pm a\bmod32 .
                                                               \tag{1}
\]
For the two lifted nodes with \(C'=5\), use exactly (1) with
multiplicity
\[
       m(w)=\#\{(\epsilon,\eta)\in\{-1,1\}^2:
                  w\equiv2\epsilon P+\eta Ka\bmod5\}.
                                                               \tag{2}
\]
In fact the lifted linear expression divided by five is
\(y'+s'a\), with \(s'\equiv\pm K\bmod5\). Change the sign of
this expression if necessary to use \(+y\bmod a\). After this
choice, the two possibilities for \(y'\) supply the two different
signs of \(2P\), and the coefficient filter supplies the other sign.
Dividing the squared inequality and the trace identity by 25 leaves
(1) exactly. Thus the joint parity keeps just the \(w\) for which
\(m(w)\) is even.

## Whole paired intervals at the target

Set
\[
 t=27,682,733,\quad S=2^t,\quad P=2S^2,\quad K=4S .
\]
Here \(\ell=55,365,467,\ k=27,682,735\). Take every positive
odd \(v<S/4\) for which
\[
        a=\frac{P-2Sv+v^2}{17}
\]
is integral and coprime to five. Use \(x=v^2,\ y=a-x\).
These are distinct nodes as \(a\) decreases strictly, and
\(P/22<a<P/17,\ 0<x<a\).
The identity \(x^2+P^2=(P-2Sv+v^2)(P+2Sv+v^2)\) proves
the root condition. The lifted nodes are disjoint from the base
family and from one another.

First use the full interval \(-K\le s<K\). The residue test in
(1) either has no solutions or permits two odd classes modulo 16.
Thus the base count is even. Since \(P/a<22\) and \(K>243\),
the true radius lies between \((K-1)a\) and \(Ka\).
Only the odd index \(s=K-1\) can drop from the count. Its linear
expression is \(w=Ka-x\). It drops if
\[
           P^2+x^2>2Kax,\qquad x^2\equiv\pm a\bmod32.          \tag{3}
\]
Equality of the two integers is excluded by parity.

For the following finite calculation \(S\bmod2720=32\) and
\(S/4\bmod2720=2048\). The classes of \(v\bmod1360\) determine
\(a,x\bmod80\). In the full interval, reducing \(K\bmod80\)
removes matching complete periods of (1) and (2) from the two
ends. The replay obtains these counts.

| Predicate on the classes | Number |
|---|---:|
| Integral \(a\) coprime to five | 48 |
| Odd lifted count on the full interval | 20 |
| Among those 20, an odd number of occurrences below \(S/4\) | 10 |
| Eligible for the residue in (3) | 12 |
| Among those 12, \(m(Ka-x)=1\) | 12 |

Consequently each possible endpoint change cancels across the
two scales **before computing the endpoint**. The ten remaining
full-interval contributions also cancel. There are more than
\(2^{t-7}\) base nodes because \(48(S/(4\cdot1360)-1)>S/128\).

## Checking each side of the cancellation

The twelve boundary classes are
\(7,57,279,295,329,567,585,839,857,1095,1129,1145\bmod1360\).
To evaluate (3), put \(W=\sqrt{17S}/2\). Dividing the margin
\(17(P^2+x^2-2Kax)\) by \(16S^3\) gives
\[
   M(v)=W^2-v^2+v^3/S-(1/2-17/(16S))v^4/S^2.
\]
This decreases strictly on \(0<v<S/4\) by differentiation.
At \(v=W+c,\ 2\le c\le5/2\),
\[
    |M(W+c)-W(17/4-2c)|<100.
\]
For example \(W>1000,\ W^2/S=17/4\), and the error is bounded
by \(c^2+3c(W+c)^2/S+(W+c)^4/(2S^2)<100\).
Thus the crossing lies between \(W+2\) and \(W+5/2\).
Squaring consecutive integers brackets \(8W\) and certifies
\(\lfloor8W\rfloor\equiv8552\bmod21760\).
The fractional part of \(W\) is below \(1/8\), so the last
integer below the crossing is \(\lfloor W\rfloor+2\equiv1071
\bmod2720\). Exactly nine boundary classes occur an odd number
of times. The individual parities are therefore one and one.

## A positive fraction of nodes with paired rows

A separate cut at \(k=6,\ \ell=83,048,196\) shows that pairing
can reach a fixed fraction of an entire level. Write \(T=2^{\ell/2}\)
and choose coprime integers
\[
  5T/16<u<6T/16,\quad 2T/16<v<3T/16,\quad
               u\equiv1,\ v\equiv0\bmod20 .
\]
Then \(D=u^2+v^2\) is \(1\bmod40\) in \((P/10,P/5)\).
Use the even representative of \(\pm P u/v\bmod D\) as \(y\).
Different primitive pairs give different nodes. For equal norms,
equality of the roots up to sign would force \(D\mid uv'\pm u'v\).
Both expressions have magnitude less than \(D\) since the vectors
lie below the diagonal, so only equal pairs coincide.

Write \(J=T/320\). Removing all pairs with any common odd
factor leaves at least
\[
       (J-1)^2-J^2/4-2J(1+\log T)-T > J^2/2>P/2^{18}.
\]
Indeed the number removed is bounded by summing
\((J/d+1)^2\) over odd \(3\le d\le T\), using
\(\sum_{d\ge3,\ d\ {\rm odd}}1/d^2<1/4\) by telescoping
\(1/(d^2-1)\). Thus the base nodes constitute more than
\(1/65536\) of \(S_\ell\).

Here \(K=64,\ P/K\equiv\pm1\bmod5\), so (2) takes value
one on every nonzero residue and zero at zero. For
\(-63\le s<63\) we have \(|w|<63D\) inside the true radius.
Enumerating \(D\bmod160\) and even \(y\bmod160\) gives at
least 11 marked pairs with \(5\nmid w\) at each base node.
These paired rows cancel exactly. Other rows, the three other
heights and the baseline still contribute. This calculation uses
a different cut from the preceding one, so their counts cannot
be added as disjoint savings.

## Controls

At \(11\le t\le16\), direct counting of the original coefficient
triples on each of the three nodes matched the signed interval
calculation in integer counts for 1,138 groups. The low-priority
one-thread M4 replay took 0.1693 internal CPU seconds, 0.48 seconds
elapsed and 79,970,304 bytes peak resident memory. A separate pilot
tested the full margin at consecutive integers. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyfive.py
~~~
