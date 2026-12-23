# How soon does squaring return on the divisor grid?

An explicit **100,000,054-digit composite** passes trial division
through 16,411 and mimics the absence of early signed returns at a
prime. Its squaring orbit enters a cycle before step 110,730,996.
The cycle takes at least 1,073,751,551 steps. At the tested lag of
1,260 it never returns. [Arithmetic replay](grid_return_cycle.py)

## Exact test using two ordinary returns

Take \(m\ge2,\ D=2^k-1,\ d\mid D,\ 0<d<2^m\), with \(2^m d=1\bmod3\).
Write \(n=1+2^m d,\ x_i=3^{2^i}\bmod n,\ y_i=x_i^D\bmod n\). For
\(\operatorname{ord}_n(3)=2^a u\) with \(u\) odd, the exact rule is
\[
       x_{i+k}=x_i\quad\Longleftrightarrow\quad
       i\ge a\ \text{ and }\ u\mid D.
\]
Indeed the ratio is \(y_i\). The first index on the cycle is \(a\),
and its length is the order of 2 modulo \(u\), taken as 1 for \(u=1\).

At a prime, \(n=5\bmod12\), so 3 is a nonsquare. Hence \(a=m\)
and \(u\mid d\), with \(y_{m-1}=-1\). At a composite, \(a<m\).
Otherwise some prime divisor \(p\) has \(2^m\mid p-1\), since the
order modulo \(n\) is the lcm of the orders at its prime powers, each
dividing \(p^{e-1}(p-1)\). The complementary factor is also 1 modulo
\(2^m\), contradicting \(n<2^{2m}\).

A stronger elementary bound applies when \(b\) is the bit length
of \(d,\ t=\lceil(m+b)/3\rceil\) and \(2t\le m\). Then **every
composite has \(a<t\)**. Put \(B=2^t\). A proper divisor greater than
one congruent to 1 modulo \(B\) would give
\(n=(1+Bv)(1+Bw)\) with positive \(v,w\). As \(B^2\mid n-1\),
\(v+w\ge B\), hence \(vw\ge v+w-1\ge B-1\). This gives
\(n\ge 1+B^3>n\). [Stronger bounds with extra assumptions](suffix.md)

Consequently an exact criterion under this last size condition is
\[
 n\text{ prime}\quad\Longleftrightarrow\quad
 x_{t-1+k}\ne x_{t-1}\quad\text{and}\quad x_{m+k}=x_m.
\]
The early comparison rejects composites with \(u\mid D\).
Composites with \(u\nmid D\) fail to return at **every** index.
The later comparison still requires reaching step \(m+k\) by direct
iteration, one step beyond the usual signed check.

## A composite at the requested scale

Take
\[
 \begin{aligned}
 m&=332192809,\quad k=1260,\\
 d&=434818908825321968531557486033157259984812169854990855.
 \end{aligned}
\]
The bounds \(2^{m+178}<n<2^{m+179}\) give the digit count.
The replay verifies \(d\mid D,\ d=2\bmod3\), the small trial divisions
and \(q\mid n\), where
\[
 s=1073751551,\qquad r=2s+1=2147503103,\quad q=2r+1=4295006207 .
\]
All three are prime by trial division. Since \(3^r=1\bmod q\) and
\(2^s=1\bmod r\), their respective orders are \(r\) and \(s\).
In particular \(r\nmid D\). Both \(x_i\) and \(y_i\) reduce modulo
\(q\) to elements of odd order \(r\). In either sequence an equality
at distinct indices requires a gap divisible by \(s\), and a negative
equality is impossible because the ratio has odd order.

For a prime in this family, each sequence separately has no signed
pair equality for \(0\le i<j\le m-1\). Squaring such a relation would
require \(2^m\mid 2^{i+1}(2^{j-i}-1)\). The example gives the same
answers to all these comparisons, and to all signed lag-\(k\)
comparisons starting before \(m-1\). This obstruction covers full
residue equalities and signs within each sequence. A gcd with a
difference can reveal a proper divisor. [Earlier gcd screens](grid_proth_returns.md)

For a check against independent trial division, the replay uses the
same \(k\), all \(9\le m\le18\) and admissible divisors with
\(d<2^{3\lfloor m/2\rfloor-m}\). Both exact tests agreed on 25 primes
and 91 composites. Of these composites, 70 never returned at lag
1,260 and 62 of those also had no signed pair equality through index
\(m-1\) in either sequence. These are control counts for this small
grid.

~~~sh
rtk proxy nice -n 19 python3 -B grid_return_cycle.py
~~~
