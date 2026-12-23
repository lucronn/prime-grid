# A short ordinary polynomial circuit for the proper factor pairs

One polynomial over the four-element field gives an exact primality
decision for every [Proth candidate](proth_eta.md) in the family. It
uses ordinary addition and multiplication. A shared Frobenius recurrence
reduces the description of the factor products from a triangular array
of 55,176,039,978,765,030 binomials to a circuit of at most
**61,455,674,652 gates**, including the encoding. Each decision reads
one constant and one block of marked coefficients.

The expense lies in extracting those coefficients. The starting index
can have 9,965,785,109 bits. Even a sparse expansion of the prefix
contains at least \(2^{4\,982\,892\,510}\) terms. The [replay](proth_eta_pair_series.py)
checks the circuit and the decision independently at small sizes.

## Encoding agreement between copies of a divisor

Fix \(L\ge3,\ W=2^L,\ c=\lfloor\log_2 L\rfloor+1,\ R=2^c>L\).
Write \(b=\sum_{j<L}b_j 2^j\) with bits \(b_j\), and set
\[
 C(b)=\sum_{j<L}b_j R^j,\qquad K=L C(W-1).
\]
For \(L\) local copies \(v_i\in[0,W)\), the identity
\[
                 \sum_{i<L} C(v_i)=L C(b)
\]
holds exactly when every \(v_i=b\). There are no carries since the
sum in each digit is at most \(L\). A required sum of zero or \(L\)
therefore fixes every bit in that column.

Work over \(\mathbf F_4=\mathbf F_2[\omega]/(\omega^2+\omega+1)\).
For \(0\le i<L\), put
\[
 A=\prod_{j<L}(1+z^{R^j}),\qquad
 P_i=\prod_{j<L-i}(1+z^{R^j}x^{2^{i+j}}).
\]
Modulo \(x^W\), these equal \(\sum_{v<W} z^{C(v)}\) and
\(\sum_{v<W} z^{C(v)}x^{2^i v}\), respectively. Form
\[
 H=\omega\prod_{i<L}(A+\omega^{2^i}P_i)
       \prod_{j<L}\big(z^{L R^j}+x^{2^j}(1+Y^{L+j})\big).
\]
The last product chooses \(b\), giving tag exponent \(K-LC(b)\).
At exponent \(K\), all row copies consequently equal \(b\). Choosing
the second term in row \(i\) sets bit \(i\) of \(a-1\). The leading
\(\omega\) and the second product account for the added one. For
every \(0<n<W\),
\[
 [z^K x^n]H = \sum_{ab=n}\omega^a\prod_{j:b_j=1}(1+Y^{L+j}).
\]
The right side uses **all** positive divisors. No trial-division
assumption enters this identity.

## Two observations from the same coefficient

Take \(n=1+v2^M=17\bmod24\) with \(v\) odd and \(v<2^M\).
The number is nonsquare. In each unordered factor pair, one factor
is 1 modulo three and the other 2. Hence the two weights add to
\(\omega+\omega^2=1\) and the constant term in \(Y\) is
\(\tau(n)/2\bmod2\).

At degree \(L+j\), only a single mark can contribute. Taking the
field trace, which reads the \(\omega\) coordinate in this basis,
gives \(\bigoplus_{b\mid n} b_j\). In particular a prime gives one
for the constant and the bits of \(1\mathbin{\mathrm{xor}}n\) for
the marked block.

Conversely, if the constant is one then \(n=p^{4r+1}u^2\) with
\(p\) prime and \(p\nmid u\), by factoring \(\tau(n)\). At a composite,
\(j=\nu_2(p-1)<M\). Otherwise both \(p\) and its cofactor would be
at least \(1+2^M\). Pair every divisor \(p^{2i}d\) with \(p^{2i+1}d\)
for \(0\le i\le2r,\ d\mid u^2\). Each pair differs at bit \(j\)
and the pair count is odd. But 1 and \(n\) agree there. This is the
[repeated-factor argument](proth_eta_xor.md) applied directly to the
marked block. It makes the two observations together sufficient for
primality.

## Contracting the triangular array

The initial \(c-1\) rows suffice. For \(c-1\le i<L\),
\[
       P_i=(1+z x^{2^i})P_{i-c+1}^{\,R}\pmod{x^W}.
\]
Raising to \(R\) multiplies both exponents by \(R\) in characteristic
two. The old column \(j\) becomes column \(j+1\) of the new row.
Terms beyond the end have \(x\)-degree at least \(W\), and the
explicit factor puts back column zero. Thus only \(c\) squarings and
three further operations are needed per later row.

For ordinary univariate packing put
\[
 d=\operatorname{bitlength}(L(3L-1)/2),\quad D=2^d,\quad
 J=2^{cL+1},\qquad Y=s,\quad z=s^D,\quad x=s^{JD}.
\]
The mark degree is at most \(L(3L-1)/2<D\). Tag exponents are at
most \(2K<J\) in the original product. Terms added by using the
recurrence without truncation have \(x\)-degree at least \(W\),
so their packed indices exceed every requested window. The index
of the constant for label \(n\) is \(T=D(nJ+K)\), and the marks are
at \(T+L,\ldots,T+2L-1\).

At \(L=332\,192\,807+28\) the entire family fits. Then \(c=29,\ d=58\)
and the index length is at most \((c+1)L+1+d\). The following counts
bound formal additions and multiplications, including squarings.

| Construction | Upper bound |
|---|---:|
| \(z,x\), intervening powers of \(z\), and powers \(x^{2^j}\) | \(d+cL+1+L\) |
| Powers \(Y^{L+j},z^{LR^j}\) by binary powering and successive shifts | \(4c+L+cL\) |
| \(A\) and the marked product | \(6L\) |
| First \(c-1\) rows | \(3(c-1)L\) |
| Later rows | \((c+3)L\) |
| Weighted row sums and their product | \(3L+2\) |

The sum is \((6c+11)L+4c+d+3\). A gate on a formal polynomial can
have a very large evaluation cost.

## Why direct extraction still fails

At \(x=0\) the polynomial is
\(\omega z^K\prod_{i<L}(A+\omega^{2^i})\). Its leading power of
\(A\) is \(A^L\). In that term, fix the lowest radix digit of the
exponent before the shift by \(K\) to \(L\). No lower power of \(A\)
can contribute at those indices. In each remaining digit the
binomial coefficient is odd exactly on the submasks of \(L\).
This yields at least \(2^{\operatorname{popcount}(L)(L-1)}\) distinct
nonzero coefficients below the first positive \(x\) coordinate.
The chosen \(L\) has 15 set bits.

There is a second obstacle even for a single row. The matrix of
\(A+\omega P_0\) with rows \(x^b\) and columns \(z^{C(b')}\)
has diagonal \(1+\omega,\omega,\ldots,\omega\) and all off-diagonal
entries confined to row zero. Its rank is \(2^L\). Thus exact
separation into products of one-variable functions of \(x\) and
\(z\) needs at least \(2^L\) terms. These bounds concern explicit
prefixes and separated rows. An algorithm extracting isolated
coefficients while retaining the coupled circuit remains open.

## Small checks

The replay compares every compressed row with independent expansion
at widths 3 through 13. It multiplies the fully packed univariate
polynomial at widths 3 and 4. It also multiplies the row product
explicitly and projects against the marked factor for every
\(n=2\bmod3\) in each of four ranges. All results matched trial
division. One low-priority single-thread run gave the following times.

| Width | Inputs | CPU seconds for row expansion and projection |
|---:|---:|---:|
| 3 | 2 | 0.000043 |
| 4 | 5 | 0.000347 |
| 5 | 10 | 0.009551 |
| 6 | 21 | 0.236728 |

Reducing the radix from eight to four at width five corrupted all
ten answers, including the prime 17. In independent readout checks
on 339 Proth inputs, 97 primes passed, pair parity rejected 228
composites and the marked block rejected the remaining 14. For
example \(833=7^2\cdot17\) gives odd pair count and proper-divisor
XOR 80.

~~~sh
rtk proxy nice -n 19 python3 -B proth_eta_pair_series.py
~~~
