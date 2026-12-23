# How much work can binary sections share?

The [three-series product](grid_inspector_mersenne_total.md) and
each individual [Mersenne parity series](grid_inspector_mersenne_bins.md)
have the maximum possible binary section rank at every depth.
This rules out a fixed-dimensional linear update for their general
coefficient sequences. At the special Mersenne indices, a different
argument requires **at least 41,294,966 states** in a deterministic
machine that gives the total parity at every odd exponent from
3 through 464,061,209 by repeatedly applying a single transition.

These are limits on two specific evaluation strategies. A method
using the exponent directly, a method restricted to prime exponents
or a formula for one special coefficient can evade them.
[Replay](grid_inspector_mersenne_sections.py)

## Arbitrary sections

Write \(F(n)\) for the coefficient at n of either
\(E(q)H_2(q)H_2(q^3)\) or one fixed
\(\Delta(q)^{T/4}/H_j(q)\), \(T=2^j,\ j\ge3\).
The [pair interpretation](grid_inspector_mersenne_total.md) gives
the following parities for \(n>0\).

| Series | Number N | Divisors d of N counted |
|---|---|---|
| Product | \(24n+7\) | \(d=1\bmod8\) |
| Individual level | \(4Tn-1\) | \(d=T+1\bmod2T\) |

The other divisor has the required opposite residue in both rows.
For example \((T+1)(T-1)=-1\bmod 2T\). In the second row the
condition modulo \(4T\) also gives the required even half-cost.

For either series separately, all functions
\[
                  m\longmapsto F(2^t m+r),
                 \qquad t\ge0,\quad 0\le r<2^t
\]
are linearly independent over the binary field, even after dropping
any finite initial segment. Take any finite set of these rows and
choose one distinguished row. Their numbers N are positive for
large m and have the form \(L_i(m)=A_i m+B_i\).
Each \(\gcd(A_i,B_i)=1\), and no two rows have proportional forms.
Indeed their intercepts are odd while the valuation of the slope
distinguishes different depths.

For every other row choose a separate prime \(\ell_i\) equal to
one modulo 8 or \(2T\), respectively. Avoid all slopes and nonzero
pairwise determinants \(A_iB_k-A_kB_i\). This is possible by
Dirichlet's theorem on primes in arithmetic progressions.
Prescribe \(L_i(m)=\ell_i\bmod\ell_i^2\) by the Chinese remainder
theorem. This forces that row to vanish. Multiplication by
\(\ell_i\) pairs the divisors free of this prime with those containing
it and preserves the counted residue. The distinguished form stays
coprime to all these primes by the determinant condition.

For the product, the distinguished form can now be prime for
arbitrarily large m by Dirichlet's theorem. This gives exactly one
counted divisor, namely one. For the individual level choose an
additional prime \(u=T+1\bmod2T\) avoiding the same finite list.
Prescribe \(L_*(m)=u\bmod u^2\). On this final progression,
\(L_*(m)/u\) is an integral linear form with coprime coefficients.
Its intercept is a unit at u, at the earlier primes and at every
prime of the original slope. It can be a prime v greater than u.
Then \(v=T-1\bmod2T\), so only u is counted. This constructs a
column with a single one at any requested row, proving independence.

In particular the first \(k+1\) layers have rank \(2^{k+1}-1\).
Even just the rows with \(r=0\) have unbounded rank. This argument
uses arbitrary high parts m. It supplies no upper bound for the
location of its witness columns. In a separate finite check on both
series, the first 1,048,576 coefficients already gave rank **1,023**
on all levels zero through nine using 2,048 high parts per row.

## Why a composite odd exponent always gives even total parity

For odd composite p write \(p=ab\) with b its least prime divisor
and \(a\ge b\). Put \(x=2^a\) and
\[
       2^p-1=(x-1)R,\qquad R=1+x+\cdots+x^{b-1}.
\]
The factors are coprime. Their gcd is \(\gcd(x-1,b)\), and the
order of two modulo b cannot divide both a and \(b-1\), since
all prime divisors of a are at least b. The first factor is seven
modulo eight. The second is also a nonsquare, as follows.

For \(b=3\), R lies strictly between \(x^2\) and \((x+1)^2\).
For \(b\ge5\) set \(h=(b-1)/2,\ H=x^h\) and use the integer
\[
             S=\sum_{i=0}^h {2i\choose i}(x/4)^i .
\]
Expanding \((1-x)^{-1/2}\) in the 2-adic integers gives
\(S^2=R\bmod H\). Indeed every omitted term has valuation at least
\((a-2)(h+1)+1\ge ah\) by \(a\ge2h+1\), and \(x^b=0\bmod H\).
Suppose \(R=y^2\) for positive y. Since S and y are odd,
one of \(y-S,y+S\) has valuation one, hence
\(y=\pm S\bmod H/2\).

But \(0<y-H<H/(x-1)\). The largest binomial coefficient in
\((1+1)^{2h}\) gives \(S/H\ge1/(2h+1)>1/(x-1)\).
The leading term is at most \(3/8\) of H since \(h\ge2\),
and the remaining terms sum to less than \(H/(x-1)\).
As \(x\ge32\), this puts S strictly between \(H/(x-1)\) and
\(H/2-H/(x-1)\). Both congruences are impossible.

Each coprime nonsquare contributes an even divisor count. Thus
\(\tau(2^p-1)/2\) is even for every odd composite exponent. Direct
integer checks verified the conditions on 715 composite odd
exponents through 2,047.

## Pure powers and the two known positive outputs

The special coefficient of \(E(q)^3E(q^3)^5\) at \(2^{p-2}-1\)
has a binary index consisting entirely of ones. Equivalently the
index \((2^{p-3}-1)/3\) for the other product advances by
\(n\mapsto4n+1\) when p increases by two. Consider any deterministic
state sequence beginning at \(p=3\), with the same transition for
each increment of two and an output read from the state.

Two outputs must be one at \(p_0=82{,}589{,}933\) and
\(p_1=136{,}279{,}841\), the published Mersenne primes.
Every output at an odd composite exponent must be zero.
[First prime](https://www.mersenne.org/primes/?press=M82589933) · [Second prime](https://www.mersenne.org/primes/?press=M136279841)

If any state through \(p_0\) repeats, both positive outputs are
in a cycle with period \(1\le s\le(p_0-3)/2=41{,}294{,}965\).
Every exponent \(p_i+2ks\) through 464,061,209 would have to be
prime. At least four future steps fit for \(p_0\) and three
for \(p_1\). The first four force both 3 and 5 to divide s.
Writing \(s=15d\), the replay eliminates the residue classes of d
that would make any of these seven exponents divisible by a prime
through 251. Only 1,741 choices remain. Testing the successive
exponents with FLINT eliminates them all by the seventh repeat.
Thus every state through \(p_0\) is distinct. The replay took
0.283 CPU seconds total on one low-priority M4 thread, including the
two rank checks and the composite-exponent checks.

This finite bound translates to 26 bits for a state identifier.
A direct table of states is feasible at that size. Building the
correct outputs cheaply is the unresolved part. On an unbounded
range, a positive output in a cycle would imply an infinite
arithmetic progression containing only primes, which is impossible.
Hence an exact finite machine of this kind would have to put every
positive output in its transient.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_inspector_mersenne_sections.py
~~~
