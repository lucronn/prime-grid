# An exact parity test on the unrestricted divisor pairs

One extra edge statistic removes the repeated-factor ambiguity in the
[binary screen](proth_eta_binary.md). Group each proper factor pair
\(ab=n\) by how many low bits of \(a^2-1\) vanish. **A label is prime
exactly when every group has even size.** The proof applies to the
actual 5,429,606 eligible labels and needs no squarefreeness test.

A shared random 64-bit field element compresses the groups to one
word per label. Over this draw the chance of even one composite zero
in the full list is below **0.001956%**. With 25 output bits per label
and an extra random multiplier, the modeled chance of selecting a
prime still exceeds 53.35%. Generating the coefficients over the
full inverse graph remains open. [Proof checks and small replay](proth_eta_xor.py)

## The bit that detects a repeated factor

Let \(m=332192807,\ W=2^m,\ h=2+3t,\ 0\le t<2^{26}\) and
\(n=1+Wh\). Since \(n=17\bmod24\), it is nonsquare. Take every
unordered factor pair except \(\{1,n\}\) once. On an eligible input
both proper factors exceed \(2^{30}\) and are below \(W\), so the
orientation rule of the binary screen applies.

An odd number of edges already certifies compositeness. Otherwise
\(\tau(n)/2\) is odd. Factoring the divisor count shows that
\[
        n=p^{4a+1}u^2=pv^2,\quad p\nmid u,\quad v=p^{2a}u,
\]
where \(p\) is prime. Suppose \(n\) is composite. Then \(v>1\) and
\(j=\nu_2(p-1)<m\). Indeed if \(p=1\bmod W\), its cofactor is
also 1 modulo \(W\), yet smaller than \(W\), forcing it to be 1.
As \(v\) is odd, \(p=1\bmod8\) and \(j\ge3\).

Take the bitwise XOR of all divisors. Pair \(p^{2i}d\) with
\(p^{2i+1}d\) for \(0\le i\le2a,\ d\mid u^2\). The two odd
integers agree below bit \(j\) and differ there because
\(p=1+2^j\bmod2^{j+1}\). The pair count is odd. Removing 1 and
\(n\) leaves these bits unchanged, so bit \(j\) is the first
nonzero bit of the proper-divisor XOR.

## One valuation per edge

Set \(J=66438567\), with the bound \(j\le J\) proved below. Define
\[
 k(d)=\min(J+1,\nu_2(d^2-1)),\qquad
 H_n(X)=\sum_{\{a,b\}\ \mathrm{proper}} X^{k(a)-3}
                 \quad\text{in }\mathbf F_2[X].
\]
Both factors give the same value of \(k\) because \(ab=1\bmod W\).
For an odd number of edges \(H_n(1)=1\). In the even case above
the first nonzero coefficient is at degree \(j-3\).

To see this, include the pair \(\{1,n\}\) temporarily, with
\(\nu_2(0)=\infty\). For \(3\le r\le j+1\), count pairs with
\(d^2=1\bmod 2^r\). The condition is invariant under replacing a
divisor by its complement. It is also invariant under multiplying
by \(p\), since \(p^2=1\bmod 2^{j+1}\). Thus the count is
\((2a+1)\) times the number of \(d\mid u^2\) satisfying it.
Indeed each of these divisors supplies \(4a+2\) divisors of \(n\)
before dividing by two for the complementary pairs.

We have \(\nu_2(u^2-1)=j\), since \(u^2=p^{-(4a+1)}\bmod W\)
and the exponent is odd. Consequently \(u^4=1\bmod 2^{j+1}\),
so \(d\mapsto u^2/d\) preserves the condition. Its sole fixed point
\(u\) qualifies precisely for \(r\le j\). The count is therefore odd
through \(r=j\) and even at \(r=j+1\). Taking successive differences
gives odd parity at exactly \(j\) among the groups through \(j\).
Removing the endpoint pair affects only the last group \(J+1\).
This proves \(H_n=0\) exactly at primes.

The edge calculation only needs
\[
       \nu_2(d^2-1)=1+\max(\nu_2(d-1),\nu_2(d+1)).
\]
Choose the sign giving a multiple of 4 and count trailing zeros.
The low \(J\) bits suffice, or the entire shorter operand if its
bit length is smaller. In particular \(1<d<2^s\) gives
\(\nu_2(d^2-1)\le s+1\), useful on unbalanced edges. The
[independent divisor gap](proth_eta_rank.md) bounds this valuation
by 90,598,047 on every eligible edge. The smaller cutoff here only
needs to retain the first odd group on a composite parity zero.

Even two bits help. For \(n=pq^2\) with distinct primes, the two
proper pairs can be represented by \(q,q^2\). They have consecutive
valuations \(j,j+1\), so the parity of the sum of the valuations
rejects this entire class. More generally for \(n=pq^{2r}\) the
representatives \(q^i,\ 1\le i\le2r\), have untruncated valuations
\(\nu_2(q^2-1)+\nu_2(i)\) by repeated squaring. Their sum modulo two
is \(\nu_2((2r)!)\bmod2\), the parity of the number of one bits of
\(r\). This two-bit variant can still admit other composites.

## A bound using the short multiplier

Put \(s=j-1,\ T=2^s,\ M=m+28=332192835\). From \(pv^2=1\bmod W\)
we get \(\nu_2(v^2-1)=j\). Thus \(v=BT\pm1\) for a positive odd
\(B\). Already \(p>2T\) gives
\[
       T^3<2T(T-1)^2<n<2^M .
\]
Here \(T\ge4\), so \(s\le110730944\), or \(j\le110730945\).
This coarse bound alone justifies a 110,730,946-bit XOR.

Suppose \(s\ge J=M/5\). The actual multiplier range gives
\(n<3T^5/4\). Write \(x=\pm BT\) with \(v^2=(1+x)^2\).
As \(v\ge31BT/32\),
\[
       p B^2<\tfrac34(32/31)^2 T^3<\tfrac45 T^3 .
\]
In particular \(B<2T/3\). We have \(2s+3<m\) by the coarse bound.
Expanding the inverse of \((1+x)^2\) modulo \(8T^2\) gives
\[
       p=1-2x+cT^2,\qquad c=3B^2=3\bmod8 .
\]
Indeed the next term is a multiple of \(T^3\). Since
\(c>-4/3\), this forces \(c\ge3\), hence \(p>5T^2/3\).
Now \(n>T^4\), so \(4s<M\) and \(3s+2<m\).

The bound on \(pB^2\) gives \(B^2<T/2\), hence \(B<T/8\).
Substitution gives \(p>11T^2/4\), and then \(B^2<T/3\).
Also \(0<c<4T/5+1/4<T\). Expanding the same inverse modulo \(T^3\)
now gives \(c=3B^2\bmod T\), and both sides lie strictly between
0 and \(T\). They are equal as integers. It follows that
\[
            n-1=(1-2x+3x^2)(1+x)^2-1=x^3(4+3x).
\]
The valuation \(3s+2<m\) contradicts the input definition. Thus
\(s<J\), as required.

## Hash and cost

After fixing the list, sample uniform \(z\in\mathbf F_{2^{64}}\),
using the polynomial \(X^{64}+X^4+X^3+X+1\). Replace each edge
coefficient in the binary screen by \(z^{k(a)-3}\). Its label
isolation rule uses only addition, so its output is \(H_n(z)\).
For every composite the degree is at most \(D=J-2=66438565\).
The root bound gives a collision probability at most \(D/2^{64}\).
It holds for each fixed input, including arbitrary repeated factors.

For a shorter output draw an independent uniform field multiplier
\(y\) and retain the low \(b\) bits of \(yH_n(z)\). If \(H_n(z)\ne0\),
the product is uniform. An upper bound on the zero probability is
therefore \(\delta=D/2^{64}+2^{-b}\). At full width take \(y=1\)
and \(\delta=D/2^{64}\). The projection is binary linear and can be
applied per edge.

Write \(e=k(a)-3=8192i+r\) with \(0\le r<8192\). Two tables with
8,192 entries \(z^r\) and 8,111 entries \(yz^{8192i}\) require
**130,424 bytes** packed. Setup takes 16,302 field products including
the step power. Each edge uses two lookups and one field product
after its valuation is known. The cost of finding the edges is open.

For \(K\) labels the expected number of composite zeros and the
probability of any such zero are bounded by \(K\delta\). On a fixed
list containing a prime, put all zeros in a uniform random order.
Each composite zero has probability one half of preceding a chosen
prime. The first zero is prime with probability at least
\(1-K\delta/2\). Multiplying by the conservative modeled presence
floors 0.513785 and 0.580518 from the [two schedules](proth_eta_binary.md)
gives the following projections. The presence model and the time
needed for coefficient generation and final proofs still apply.

| Schedule | Output bits per label | Packed bytes | \(K\delta\) below | Modeled first-zero probability above |
|---|---:|---:|---:|---:|
| Compact | 27 | 15,210,825 | 0.033596 | 50.515% |
| Compact | 64 | 36,055,288 | 0.00001624 | 51.378% |
| Full | 25 | 16,967,519 | 0.161835 | 53.354% |
| Full | 64 | 43,436,848 | 0.00001956 | 58.051% |

## Checks

Direct divisor enumeration on \(m=3,5,\ldots,13\) and every
\(h=2\bmod3,\ 0<h<2^m\) gave 8,260 edges on 3,636 inputs.
Independent FLINT factorizations identified 676 primes and 94
composite parity zeros, including 86 of the form \(pq^2\).
Every first odd group matched the predicted \(j\). A fixed
demonstration seed gave the correct decisions on all these inputs.
The probability estimates use fresh uniform draws.

The replay checks 2,016 small inverse-square cases for the cutoff,
factors the binary modulus and compares packed field products with
independent polynomial powering at nine exponents. It used about
0.65 CPU seconds after imports on one low-priority process.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_xor.py
~~~
