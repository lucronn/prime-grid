# Collisions between products of genuine Lucas factors

The [shared Lucas test](principal_mersenne.md) would need only 114 bits
of the **output** gcd to decode at most two prime hits. Projecting the
Lucas factors themselves to that modulus loses information. With
the candidate product fixed, genuine seed-four Lucas products can
agree in every factor residue, in their bit length, in at least
694,297,125 low bits and in at least \(2^{335544234}-4\) leading
bits. One product has the prime-hit gcd, the other has gcd one.
Their gcds differ if the candidate set contains a hit.

All factors for that construction have indices in the original
window. It allows repetitions and auxiliary factors coprime to the
candidate product. An independent control computed three 99,224-bit
products and obtained gcds 1, 8,191 and 1 directly. This complements
the [binary projection bound](principal_mersenne_binary.md), whose
alternate input words need only satisfy a divisibility promise.

The collision is for a decoder receiving projections without the
exact factor indices. The particular contiguous product for a known
window, or an algorithm using the indices as additional data, remains
outside this obstruction. No reduction in discovery time follows.

[Standard-library replay](principal_lucas_shift.py)

## An exact period at the decoder modulus

Let \(L_0=4,\ L_{i+1}=L_i^2-2\) and
\(Q=10881549608581772083833628856201380\). The first repeated state
modulo each coprime factor gives the following exact data.

| Factor | Start of cycle | Length |
| ---: | ---: | ---: |
| 4 | 1 | 1 |
| 5 | 0 | 1 |
| 23 | 0 | 5 |
| 31 | 5 | 1 |
| 59 | 1 | 14 |
| 73 | 2 | 3 |
| 89 | 1 | 12 |
| 127 | 7 | 1 |
| 1103 | 0 | 252 |
| 8191 | 13 | 1 |
| 2298041 | 1 | 127668 |
| 754974721 | 23 | 4 |

Consequently
\[
 H=13405140,\qquad L_{i+H}=L_i\bmod Q\quad(i\ge23).
\]
Also \(v_2(L_i)=1\) for \(i\ge1\), and \(v_2(L_i-2)=2i+2\) for
\(i\ge2\). The second identity starts at \(L_2=194\) and follows by
\(L_{i+1}-2=(L_i-2)(L_i+2)\), with \(v_2(L_i+2)=2\) for \(i\ge2\).

For a first collision take \(a=335544235,\ t=500000000\),
\(I\) a set of prime exponents in this window, \(M_p=2^p-1\) and
\(P=\prod_{p\in I}M_p\). Shift the entire consecutive run
\(L_{a-2},\ldots,L_{t-2}\) up by \(13H=174266820>t-a\). Each factor
and the two endpoint traces used in the shared gcd ratio agree modulo
\(Q\) with their originals. The factors also agree in the bottom
\(2a-2\) bits. The shifted factors all have gcd one with \(P\).
An odd prime \(q\mid L_i\) requires \(2^{i+2}\mid q-1\) or
\(2^{i+2}\mid q+1\), by the order of \(2+\sqrt3\) in the quadratic
algebra over \(\mathbf F_q\). At the new indices \(2^{i+2}>2^t\).
This example shifts the window itself.

For a small check at the same 114-bit modulus, take \(P=M_{29}M_{31}\)
and \(L_{27}L_{28}L_{29}\). Direct modular recurrence gives gcd
\(2147483647\). Shifting by \(H\) gives gcd one. The replay verifies the
four prime factors of \(P\) by trial division, then evaluates both runs
using independent arithmetic with \(2+\sqrt3\). In each split or
nonsplit quadratic algebra at these primes, exponents may be reduced
modulo \(q^2-1\).

## Keeping the indices inside the admissible window

Write \(A_n=L_{n-2}\) and \(B_n=L_{n-3}^2=A_n+2\). Use only actual
trace factors \(L_{u-2}\) with \(a\le u\le t\). For a prime \(q\)
dividing such a trace we have \(q\equiv\pm1\bmod 2^u\). If \(q\)
properly divided any \(M_p\) in the window, its cofactor would have
the opposite sign modulo \(2^a\), forcing \(M_p\ge(2^a-1)^2\).
This contradicts \(t\le2a-2\). For prime \(M_p\), Lucas–Lehmer
gives \(M_p\mid A_p\), and the exact order \(2^p\) singles out that
index. Hence only \(A_p\) at a prime hit can contribute to the gcd.

Put \(r=a+1\), \(s=r+H\). Both are even, and \(r-1,s-1\) are multiples
of five. For each \(p\in I\), choose an odd \(j_p\) with
\[
 r+1\le j_p\le t,\qquad j_p\equiv p\bmod H,\qquad j_p\equiv0\bmod11 .
\]
Indeed \(11H=147456540\le t-r\), and \(11\nmid H\). The parity
follows from \(2\mid H\). Thus \(j_p\) is composite and \(p-1,j_p-1\)
are even. All the required trace indices are in range. Define
\[
 \begin{aligned}
 U&=\prod_{p\in I} A_p B_{j_p},&
 V&=\prod_{p\in I} A_{j_p} B_p,\\
 D_-&=A_r B_s,&D_+&=A_s B_r,\\
 W_-&=V D_-^2,& W_0&=U D_-D_+,&W_+&=V D_+^2.
 \end{aligned}
\]
The product \(W_0\) has the same gcd with \(P\) as the shared Lucas
test. Both alternatives have gcd one. The original candidate product
\(P\) is identical in the three cases.

Each block \(A_i B_j\) uses three factors in the order
\(L_{i-2},L_{j-3},L_{j-3}\). Swapping \(i,j\) leaves each of those
three residues modulo \(Q\) unchanged by periodicity. It also preserves
the sum of the formal growth exponents \(2^{i-2}+2^{j-2}\). For the
low bits, each block has valuation three, while
\[
 A_iB_j-A_jB_i=2(A_i-A_j)\equiv0\bmod 2^{2r-1}
 \quad(i,j\ge r).
\]
Replace blocks one at a time. The other \(|I|+1\) blocks supply three
more bits each, so all three products agree modulo
\(2^{2r-1+3(|I|+1)}\). The [remaining candidate list](principal_mersenne.md)
has \(|I|=7736217\), giving 694,297,125 bits.

## Controlling the leading bits

Write \(N=|I|\), \(A=A_r\). All \(p,j_p\) are at least \(r+1\).
By \(A_{r+1}=A^2-2\), swapping any of their blocks changes its size
by at most a factor \(1+2/(A^2-2)\) in either direction. As
\(A>8N\) and \(A>4\),
\[
 \max(U/V,V/U)\le (1+2/(A^2-2))^N
 \le\frac{1}{1-2N/(A^2-2)}<1+1/A.
\]
The second inequality follows by bounding each binomial coefficient
by \(N^j\) and summing a geometric series. Meanwhile \(A_s>2A+2\),
so
\[
 1+1/A < \frac{D_+}{D_-}
       =\frac{1+2/A}{1+2/A_s}<1+2/A .
\]
This brackets the hit product strictly between the two alternatives,
\(W_-<W_0<W_+\), and \(W_+/W_-<1+5/A\).

The expression \(L_i=(2+\sqrt3)^{2^i}+(2-\sqrt3)^{2^i}\) gives
\(A>2^{2^{r-2}}\). Put \(b=2^{r-2}-4\). The full interval has width
less than \(2^{-b}W_-\). Boundaries separating positive integers by
bit length and first b bits are spaced at least \(2^{e-b+1}\) on and
above the binade \(2^e\le W_-<2^{e+1}\). This exceeds \(2^{-b}W_-\).
There is at most one boundary in the interval, so at least one
alternative agrees with \(W_0\) in bit length and first b bits. This
argument covers a possible crossing of a power of two. It requires
no assumptions on the distribution of the trace digits.

## Direct integer replay

Use \(a=9,\ t=16,\ I=\{11,13\},\ j_{11}=j_{13}=15,\ r=10,\ s=16\).
Here \(Q_0=4\cdot5\cdot31\cdot127\) has period one for every index
used. The example uses the same block exchanges with these smaller
indices. Trial division checks the expected prime product, and integer
gcd checks all three actual products.

| Product | Bits | Residue mod 78,740 | Gcd | Shared leading bits with \(W_0\) | Shared trailing bits |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(W_-\) | 99,224 | 4,096 | 1 | 484 | 28 |
| \(W_0\) | 99,224 | 4,096 | 8,191 | All | All |
| \(W_+\) | 99,224 | 4,096 | 1 | 483 | 28 |

The replay also checks the numerical inequalities for the large
window. Its large-window statements are consequences of the identities,
without materializing any large Lucas terms or deciding the presence
of a winning prime. The low-priority local run took 0.04 user CPU seconds.

~~~sh
rtk proxy nice -n 19 python3 -B principal_lucas_shift.py
~~~
