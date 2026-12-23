# The first variable bit of the Mersenne quarter count

For odd \(p\ge3\), put \(M=2^p-1\). Let C count
\(0\le x\le(M-1)/2\) for which \(x^2/M\) has distance less than
\(1/4\) to an integer. Include zero. The deficit
\(\Delta=2^{p-2}-C\) is even. For \(p\ge5\),
\[
 \boxed{\quad\frac{\Delta}{2}\equiv C_0+C_1
 \equiv\sum_{\substack{q^e\parallel M\\q\equiv7\bmod16}}
                \left\lceil e/2\right\rceil\pmod2.\quad}
\]
Here \(C_j\) are the [square-pair parities](principal_mersenne_triples.md).
A one certifies compositeness because a prime M is 15 modulo 16.
At \(p=23\) the deficit is 288, so this bit alone misses a composite.
[Exact replay](principal_mersenne_quarter_lags.py)

## Counting transitions

Write \(b_j(t)=\lfloor 2^{j+1}t\rfloor\bmod2\) for fractional bits,
numbering from zero. Over the same half interval of x take
\[
 C_j=\sum_x b_0(x^2/M)b_j(x^2/M)\bmod2,\qquad D_j=C_0+C_j\bmod2.
\]
For prime p this agrees with summing over cyclic rotations of one
member per rotation and complement orbit. Reversing bit order
preserves the pair counts. The half interval also works for
composite p with shorter orbits.

Multiplication by \(2^{(p+1)/2}\) permutes opposite pairs modulo M.
Its square equals two modulo M, so every bit has the same total
count. The transitions 10 and 01 between bits 0 and j therefore
occur equally often, and \(D_j\) is the parity of the 10 count.
For \(j=1\), unequal bits mark the open central half of the unit
interval. The endpoints are impossible since M is odd. Consequently
\[
 2D_1\equiv 2^{p-1}-C=2^{p-2}+\Delta\pmod4 .
\]
This also explains \(D_1=1,\ \Delta=0\) at \(p=3\).

## Linear floor sums for every lag

For odd d dividing M let
\[
 S_r(d)=\sum_{1\le b<d/2}\left\lfloor\frac{2^r b}{d}\right\rfloor .
\]
Then
\[
 \boxed{\quad D_j\equiv
 \sum_{\substack{q^e\parallel M\\q\equiv7\bmod8}}
 \sum_{a=1}^e \frac{S_{j+1}(q^a)}2\pmod2.\quad}
\]
Every prime divisor is 1 or 7 modulo eight because two has odd
order. The formula replaces the square enumeration by one
[Euclidean floor sum](proth_diffusion_auxtrace.py) per indicated
prime power and lag when the factors are available.

For \(1\le b<d/2\), let P double b modulo d and choose the positive
representative below \(d/2\) up to sign. At \(P^j b\) the sign of
the uncentered multiple is negative precisely when \(b_j(b/d)=1\).
On each orbit of \(P^j\) the number of sign reversals is even.
Indeed, applying the map p times returns the initial residue with
positive sign since \(2^{jp}=1\bmod d\), and traverses the orbit
an odd number of times. In particular \(S_r(d)\) is even for
\(r\ge1\), and \(S_0(d)=0\).

By the [half-root count](principal_mersenne_runs.md#crt-calculation),
a nonzero square residue contributes odd multiplicity only if
exactly one prime-power component is nonzero. At \(q^e\parallel M\)
its valuation is \(e-a\) even, with \(a=e,e-2,\ldots>0\).
Put \(d=q^a\). The two possible fractions are \(b/d\) and \(1-b/d\),
where \(1\le b<d/2\) and q does not divide b. The sign is present
with odd multiplicity precisely when
\(\pm(M/q^e)b\) is a square modulo q. This follows by lifting the
unit square roots and dividing the count by two for the opposite
x pair. The zero square contributes no bits.

When \(q=1\bmod8\), both signs occur or neither does. This choice
is constant around a \(P^j\) orbit. The 10 count from an included
orbit equals the number of sign reversals and is even.
When \(q=7\bmod8\), exactly one sign occurs. Let \(e_b\) indicate
selection of the negative sign. Since two is a square,
\(e_{P^j b}=e_b\oplus b_j(b/d)\). A 10 contribution occurs precisely
on a change of \(e_b\) from one to zero. Half of all changes have
that direction. Thus the contribution is half the count of
\(b_j(b/d)=1\) on these unit representatives, reduced modulo two.

Over all representatives this count is \(S_{j+1}(d)-2S_j(d)\).
Subtracting the multiples of q removes the corresponding count at
\(q^{a-1}\). Divide by two and use the evenness of \(S_j\). As a
runs over \(e,e-2,\ldots>0\), the two exponents a and \(a-1\)
cover 1 through e once each, with a possible zero exponent giving
zero. This gives the formula including repetitions.

## The short lags and the triple

Before removing multiples of q, the bit-one and bit-two counts
both equal \((d-\epsilon)/4\) for \(d\equiv\epsilon\bmod8\),
\(\epsilon=\pm1\), by counting their intervals below one half.
At bit three the count is a multiple of four, as seen on the four
possible classes \(1,7,9,15\bmod16\). For \(q=7\bmod8\), its even
powers equal 1 modulo 16 and its odd powers equal q modulo 16.
Hence \(D_1=D_2\) equals the displayed prime-power count and
\(D_3=0\).

The [complement triple](principal_mersenne_triples.md) depends only
on differences, giving \(T_{i,j}(-1)=N\oplus D_i\oplus D_j\oplus
D_{j-i}\). Here \(N=(M-\prod_q q^{\lfloor e/2\rfloor})/2\bmod2\)
counts nonzero squares on the half interval, since the product is
the number of roots of zero on the full interval. In particular
\(T_{1,2}(-1)=N\oplus D_1\).

## Controls

The replay checked all lags at each odd exponent from 3 through 23.
Eight additional divisors of odd-exponent Mersenne numbers test
repeated powers up to \(7^5\) and \(73^3\). Literal squares and
the floor formula agreed in all 244 comparisons.

| p | Quarter deficit | \(D_1\) |
| ---: | ---: | ---: |
| 9 | 2 | 1 |
| 11 | 6 | 1 |
| 15 | 36 | 0 |
| 21 | 166 | 1 |
| 23 | 288 | 0 |

~~~sh
rtk proxy nice -n 19 python3 -B principal_mersenne_quarter_lags.py
~~~
