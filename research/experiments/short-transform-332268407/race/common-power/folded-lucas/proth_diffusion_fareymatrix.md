# Eight complete valuation layers on the quadratic pool

For the [67,108,864 actual labels](proth_diffusion_fareypool.md), every
extra positive point of \(x^2+58y^2=1+58S^2\) has
\[
                    t=\nu_2(y)-1\le83\,048\,208.
\]
The eight highest layers allowed by the
[determinant bound](proth_diffusion_fareyphase.md) therefore contribute
zero to both the raw and the unitary counts, simultaneously for all
labels. The sieve leaves all 19,616,945 previously open candidates
unresolved. A fixed residue obstruction below explains the limit of
this approach. [Replay](proth_diffusion_fareymatrix.py)

## One row for every possible first coordinate

Write \(u=166\,096\,403,\ B=2^u,\ s=3073+6i,\ 0\le i<2^{26},\
S=Bs\). Omit \((1,S)\). The determinant equations
\(bq+cr=S,\ wcq-gbr=\epsilon\), with \(g=1,29,\ w=58/g\),
give \(cq=4^tL,\ br=v\) for positive odd \(L,v\), and
\[
 v=(w4^tL-\epsilon)/g,\quad x=2w4^tL-\epsilon,\quad
 y=2^{t+1}j,\qquad j^2=4^{u-t-1}s^2-Lv.                         \tag{1}
\]
Here \(\epsilon=\pm1\) and \(j\) must be positive odd.

For a direct verification, write \(x=58a+\delta,\ \delta=\pm1\)
using the norm modulo 58. Then \(a>0\) and
\[
 a(29a+\delta)=2^{2t+1}(4^{u-t-1}s^2-j^2).
\]
Exactly one factor on the left is even. If \(a\) is even, put
\(a=2^{2t+1}L,\ g=1,\ \epsilon=-\delta\). Otherwise put
\(29a+\delta=2^{2t+1}L,\ g=29,\ \epsilon=\delta\).
These give (1), and substitution proves the converse. For
\(1\le t\le83\,048\,216\), integrality of \(v\) and the square
condition modulo eight give a single progression
\[
 w4^tL=\epsilon\bmod g,\qquad \epsilon L=g\bmod8 .
\]

At the high layers \(K=w2^{2t-u+1}\) is integral.
Since \(x=KBL-\epsilon<8Bs\), we have \(KL\le8s\). The real
bound \(x^2<1+58S^2\) is equivalent to
\[
             (KL)^2-58s^2<2\epsilon KL/B .
\]
The right side has magnitude below one and the left side is a
nonzero integer since 58 is nonsquare. Thus \(KL<\sqrt{58}s\).
Using the largest label in this inequality bounds the entire row set
without constructing the large candidates.

## Exclusions

When \(g=1,\epsilon=1,L=m^2\), equation (1) implies
\[
 j^2-m^2=4^{u-t-1}s^2-58\cdot4^t m^4 .
\]
The two terms on the right have unequal valuations \(2u-2t-2\)
and \(2t+1\). Hence \(j\ne m\), and one of \(j-m,j+m\) is
divisible by \(2^{\min(2u-2t-3,2t)}\) since the other has valuation
one. But \(4^t m^2=cq<2S<2^{u+30}\) gives
\(m<2^{u/2+15-t}\), and \(j<2^{u-t+28}\). Therefore
\(j+m<2^{u-t+29}\), an impossibility for
\(55\,365\,478\le t\le83\,048\,216\) since \(3t\ge u+29\)
and \(u-t\ge32\).

For every odd prime \(p\), the residue
\[
             s^2-d_p,\qquad d_p=Lv\,4^{t+1-u}\bmod p
\]
must be square, including zero. We compute \(w4^t\bmod pg\)
before dividing by \(g\), retaining the quotient even at \(p=g=29\).
A second computation from \((x^2-1)/(58\cdot4^u)\) verifies all
offsets. The replay first checks the common residue modulo three,
then the power-of-two obstruction. A wheel over \(5,7,11,13\)
gives origins \(a\bmod5005\) for labels \(i=a+5005b\).
For each remaining prime through 73, one periodic bit mask selects
the possible \(b\)'s per origin. The replay verifies the first
period directly, the repetition by shifting, and the residue tables
by Euler's criterion. Higher primes are needed only for individual
surviving bits.

| \(t\) | Rows | Removed mod 3 | Additional square exclusions | Largest odd prime needed |
|---:|---:|---:|---:|---:|
| 83,048,216 | 0 | 0 | 0 | — |
| 83,048,215 | 0 | 0 | 0 | — |
| 83,048,214 | 1 | 0 | 0 | 149 |
| 83,048,213 | 1 | 0 | 1 | — |
| 83,048,212 | 6 | 2 | 2 | 167 |
| 83,048,211 | 26 | 8 | 4 | 149 |
| 83,048,210 | 102 | 34 | 7 | 151 |
| 83,048,209 | 402 | 134 | 14 | 181 |
| Total | 538 | 178 | 28 | 181 |

The remaining 332 rows have no surviving label after the odd-prime
checks. The previous small-factor sieve was unnecessary for this
calculation.

## A common survivor for more than 83 million layers

Let \(P\) be the product of all odd primes through 181. Take
\(g=1,\epsilon=-1,\ L=P(-P\bmod8)\), where the residue is
in \(1,3,5,7\). This \(L\) has 244 bits, is seven modulo eight
and makes every \(d_p\) zero for these primes. For all
\(1\le t\le83\,048\,083\),
\[
 L<2^{u-2t+7},\qquad
 Lv<59\cdot4^tL^2<4^{u-t-1}s^2
\]
because \(4\cdot59\cdot2^{14}<3073^2\).
The proposed square is one modulo eight, hence a square modulo
every power of two by lifting. Thus this one row parameter passes
the real and local tests for every label in each of these layers.
An actual integer square still requires a global test.
More generally each \(L\) in the same progression modulo \(8P\)
below that bound has the same property.

Grouping equal coordinates across labels also gives no cancellation
on the extra points. Equal \(y\) implies equal odd \(x\) squares
modulo \(2^{2u+1}\), hence \(x_1=\pm x_2\bmod2^{2u}\).
The positive coordinates are below \(2^{u+32}\), forcing equality.
Equal \(x\) implies \(y_1^2=y_2^2\bmod2^{2u}\). Their valuations
must agree at some \(h\le83\,048\,217\). Dividing by \(2^{2h}\)
and comparing odd squares gives \(y_1=\pm y_2\bmod2^{2u-h-1}\),
again forcing equality. Either coordinate therefore determines
the label uniquely.

## Controls and cost

A direct scan over \(y\) recovered exactly the 82 points from (1)
across 1,056 small label-layer cases. The target row set also
matched enumeration from the weaker bound \(cq<2S\) and an
independent check of \(v\bmod8\). The low-priority single-thread
M4 replay used 0.7903 internal CPU seconds for the small controls
and 4.3897 for the target, 9.14 seconds elapsed and 56,311,808
peak resident bytes. Pilots were additional. GPU and Colab use
was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareymatrix.py
~~~
