# Squared occupancies of the fixed six-coordinate box

A sweep of interval endpoints handles the entire low range once the
divisors are supplied. A binary recurrence that sums by low offsets
while preserving which ones contribute has a large state requirement.
The obstruction uses the original box and a single fixed width.
There are also order bounds for recurrences across consecutive widths.
[Replay](proth_diffusion_fareyboxoccupancy.py)

Use the [collision box](proth_diffusion_fareyboxcollision.md) with
\[
 E=2^{49\,365\,167},\quad L=2^{1\,000\,000},\quad
 Y=2^{55\,365\,467},\quad D=928s^2,\quad n=1+DY^6,
 \qquad s=3073+6i,\quad 0\le i<2^{26}.
\]
Fix \(V=\{\sum_{j=1}^5 c_j Y^j:0\le c_j<L\}\).
The box is \(V+[0,W)\) at \(W=E+1\), with integer coordinates.
Let \(N_{d,r}(W)\) count its elements congruent to \(r\bmod d\).
Consider the ordered excess
\[
 C(W)=\sum_{\substack{d\mid n\\ d>1}}\varphi(d)
 \left(\sum_{r\bmod d}N_{d,r}(W)^2-WL^5\right).
\]
By the totient divisor sum this equals the sum of
\(\gcd(n,x-y)-1\) over distinct ordered points. Thus it is positive
exactly for a collision. All differences have absolute value below \(n\).

For each divisor, put \(W=qd+r\). Every high point contributes \(q\)
on the whole residue circle and one on an arc of length \(r\).
Sort the start and end events of these arcs, including wrapped
arcs in the initial occupancy. On each segment add its length times
the square of the current occupancy. This costs
\(O(L^5\log(L^5))\) comparisons per supplied divisor and \(O(L^5)\)
stored events. The replay checks this independently of the formula
below. The input divisors already reveal compositeness, and even one
sweep at full size involves \(2^{5\,000\,000}\) high points.
For comparison the [norm-grid screen](proth_diffusion_fareygrid.md)
through \(EL^5\) uses lists of scale \(2^{27\,182\,583.5}\)
without supplied factors. The sweep supplies no search speedup.

## Separation of occupied offsets

Suppose the least prime divisor satisfies \(p\ge2^{48\,500\,000}\).
There are at most six prime divisors because \(n<2^{332\,192\,870}\).
For \(1\le t\le E\), define
\[
 A(t)=\sum_{u,v\in V}(\gcd(n,t+u-v)-1),\qquad B=2^{8\,000\,000}.
\]
For each fixed prime divisor, at most **one** offset in any \(B\)
consecutive offsets can contribute through that prime. To see this,
two hits would give a polynomial \(G\) of degree at most five,
constant coefficient of absolute value below \(B\) and high
coefficients of absolute value below \(2L\), with \(G(Y)\) divisible
by the prime. For distinct offsets the polynomial is nonzero.
The polynomial \(1+Dx^6\) is irreducible over the rationals since
every root has 2-adic valuation \(-5/6\) and a rational factor would
have degree divisible by six. Thus the prime divides a nonzero integer
\[
 |\operatorname{Res}(1+Dx^6,G)|\le D^5(B+10L)^6
 <2^{340+6(8\,000\,001)}<p .
\]
This contradiction also works against the zero offset with equal
high points. It rules out both distinct high points colliding at
zero and any hit at \(0<t<B\). Set \(A(0)=0\).
Now
\[
 C(W)=2\sum_{1\le t<W}(W-t)A(t),\qquad
 C(t+1)-2C(t)+C(t-1)=2A(t).
\]

## Binary contraction at the fixed width

Let \(m=\lceil L/\lceil p/E\rceil\rceil\).
Group the residues of \(hY\bmod p,\ 0\le h<L\), by consecutive
buckets of width \(E\). In a bucket of size at least \(m\), subtract
its smallest residue, indexed by \(h_0\). This gives at least \(m\)
distinct offsets \(0\le t_h<E\) with
\[
 t_h+(h_0-h)Y=q_h p.
\]
The positive ones are occupied, using just the first high stride.
Their low parts \(t_h\bmod B\), including that of zero, are distinct.
Indeed equal low parts force \(B\mid q_h-q_k\) since \(B\mid Y\)
and \(p\) is odd. For \(h\ne k\), the quotient difference is nonzero
since \(Y>E\), and its magnitude is below
\((LY+E)/p<B\).

Flatten the offsets \(0\le t<E\) into rows \(a=\lfloor t/B\rfloor\)
and columns \(j=t\bmod B\). Consider any real matrix having a
nonzero exactly where \(A(aB+j)>0\). This includes the actual
contributions \(2(E+1-t)A(t)\) to \(C(E+1)\), leaving the single
endpoint \(t=E\) separate. Every row has at most six nonzeros,
and at least \(m-1\) columns occur. A basis of rows must cover all
these columns. Therefore the rank is at least
\[
                         \left\lceil(m-1)/6\right\rceil.
\]
This exceeds \(2^{999\,997}\) if \(p\le E\), and \(2^{499\,997}\)
if \(p\le E\sqrt L\), subject to the lower bound on \(p\).

In a binary matrix product with the upper offset bits on one side
of the cut and the lower bits on the other, the state dimension at
the cut bounds that rank. This holds for level-dependent matrices
in either direction, even when summing the product directly.
Independent high-digit choices interspersed among the offset bits
can be summed into their respective local matrices. For Boolean
nondeterministic recognition, each state supplies a rectangle in the
support, covering at most six columns, giving the same bound.
The argument requires preservation of the occupied offsets. A
direct identity for the final scalar can bypass that requirement.

There is a related bound for a bit recurrence returning the exact
value \(C(W)\) at arbitrary widths \(0\le W<E\). The matrix with
entries \(C(aB+j)\) gives \(2A(aB+j)\) by taking second differences
within columns \(1\le j\le B-2\). This discards at most one of the
\(m-1\) distinct positive columns above. Its rank is at least
\(\lceil(m-2)/6\rceil\), since column operations cannot increase
rank.

## Consecutive-width recurrences

Assume also \(p<EL^5\). The box at width \(E\) forces a collision
by pigeonhole and \(C(0),\ldots,C(B)\) all vanish. Thus a homogeneous
constant-coefficient recurrence valid from its order onward requires
order greater than \(B\).

If its first and last coefficients are nonzero, the order must
exceed \(2^{43\,499\,991}\). Indeed for \(1\le t\le E\) the number
of occupied offsets is at most
\[
 S=6(2L-1)^5\lceil E/p\rceil<2^{5\,865\,175}
\]
by enumerating high differences and prime divisors. The same
order-\(r\) recurrence holds on the second differences. A run of
\(r\) zeros would propagate in both directions through this finite
sequence. Hence \(E\le S+(S+1)(r-1)\), giving the claim.

For polynomial coefficients consider
\(\sum_{i=0}^r a_i(W)C(W-i)=0\) at \(r\le W\le E+1\), with
\(a_0\) a nonzero polynomial and all degrees at most \(d\).
If \(6(r+d+1)<B\), then \(d\ge(m-1)/6\).
Group hits into clusters by joining successive offsets at distance
at most \(r+d+1\). A cluster has at most six hits by separation.
At a cluster start \(t\), let \(v\) be the preceding hit or zero.
On \([v,t]\), \(C(W)\) is affine. Substituting this affine function
in the recurrence gives a polynomial of degree at most \(d+1\)
vanishing throughout \([v+r,t]\), hence identically. At \(t+1\)
only the current term diverges from that affine extension, by
\(2A(t)>0\). Therefore \(a_0(t+1)=0\). Every cluster supplies a
distinct root. These bounds concern the exact counts, while a
decision alone as a function of width is just a threshold.

## Independent checks

At \(s=1,\ Y=2^{28},\ E=2^{27},\ L=4\), the replay verifies
\[
 n=81217931\cdot13036586040945494257\cdot327922676982250790388199507 .
\]
For this reduced case it checks separation directly. The circular
gaps between high-difference residues have respective minima
132, \(2^{28}\), \(2^{28}\). At \(B=128\), there are 27,753
occupied offsets with first 498 and last 134,216,181. Every row
has at most one hit, and all 128 columns occur, giving rank 128.
The \(137\,438\,954\,496\)-point box has ordered excess
\(18\,878\,952\,360\,859\,654\,064\,240\). The seven-divisor sweep
took 0.005559 CPU seconds with factors and starts supplied.
It matched the weighted offset enumeration at three widths.
On four additional small moduli, including a prime and a repeated
prime factor, all 24 width checks matched direct ordered pairs.

The low-priority single-thread M4 replay used 0.101699 internal CPU
seconds, 0.41 elapsed seconds and 36,880,384 peak resident bytes.
Development and the small factor search were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxoccupancy.py
~~~
