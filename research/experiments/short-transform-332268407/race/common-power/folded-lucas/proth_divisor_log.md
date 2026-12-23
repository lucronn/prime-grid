# Sharing the parity calculation across an entire bit length

A cyclic convolution can calculate all the [four-variable parities](proth_divisor_dilation.md)
for one bit length together. There are just 26 relevant lengths in the
full family. The [replay](proth_divisor_log.py) matched the divisor
formula on all 5,461 inputs tested. Reducing the modulus by one bit
missed 558 hits and added 1,383 spurious ones.

I tested whether applying the 52-bit output weights **before**
convolution permits a short recurrence or a small linear reader of
the index bits. For each length I found a central interval where
the combined weights require more than \(1-2^{-113}\) of the full
period as recurrence length. A linear digit reader needs width
above \(2^{41524075}\) in every bit order. Both results apply to
the array that would be paired with the other factor in a scalar
product. They leave joint evaluation of the scalar open.

## Exact convolution

Take \(M=2^L\), \(M\le n<2M\), \(n\equiv17\bmod24\) and \(L\ge4\).
The [marked factorization](proth_divisor_dilation.md) is
\(a u v^2 r^4=n\), with positive integers and \(a\equiv2\bmod3\).
Combine \(b=u v^2 r^4\). Its multiplicity has generating function
at each prime exponent
\[
 \frac{1}{(1-z)(1-z^2)(1-z^4)}
       =\frac{1+z}{1+z^8}\quad\text{over }\mathbb F_2.
\]
Thus keep \(b\) precisely when **every** prime exponent is 0 or 1
modulo 8. Also \(b\equiv1\bmod3\). The two factors are odd and
agree modulo 4 since \(n\equiv1\bmod4\). The term \(b=1\) always
contributes one. Otherwise \(a\ge5\) and \(b\ge7\).

Write \(i=\lfloor\log_2 a\rfloor\), \(j=\lfloor\log_2 b\rfloor\).
Keep \(i+j=L-1,L\). Every true product passes. Conversely require
only \(ab\equiv n\bmod M\) in these bands. The mod-3 condition
makes \(ab-n\) a multiple of \(3M\), and \(M/2\le ab<4M\)
forces that multiple to be zero.

The powers of 5 generate the residues 1 modulo 4, with period
\(P=2^{L-2}\), since \(v_2(5^{2^k}-1)=k+2\). For odd \(x\)
write \(x\equiv\sigma(x)5^{t(x)}\bmod M\), with
\(\sigma(x)=\pm1\) its sign modulo 4. In the cyclic algebra
\(\mathbb F_2[T]/(T^P-1)\) sum \(T^{t(a)}\) and \(T^{t(b)}\) over
the allowed factors in each band and sign, obtaining
\(A_{\sigma,i}\) and \(C_{\sigma,j}\), with \(b=1\) omitted. Then
\[
 W_8(n)=1+[T^{t(n)}]
 \sum_{\sigma,\ i+j\in\{L-1,L\}} A_{\sigma,i} C_{\sigma,j}.
\]
The same polynomial serves every such \(n\) in the interval.
For example, halving the modulus incorrectly retains \(119\cdot7
=833=449+3\cdot128\) at the prime 449. It would cancel the correct
term \(449\cdot1\).

## The large target indices need only short arithmetic

Use \(m=332192816,\ B=2^m\), the [26 multipliers](proth_divisor_order.md)
and \(D=2^{m-2}\). If the subset has size \(s\ge1\), its product
\(h\) has
\[
 2^{124s}\le h<2^{124s}(1+2^{-23}).
\]
Each multiplier divided by \(2^{124}\) exceeds one, and their
normalized full product satisfies the upper bound by direct
multiplication. Thus use \(d=124s,\ L=m+d,\ P=D2^d\). In a size
group all \(h\) are distinct modulo \(2^d\). The empty subset
has zero tag.

Set \(c_e=(5^{2^{e-2}}-1)/2^e\). Squaring gives
\(c_{e+1}=c_e+2^{e-1}c_e^2\). Consequently the odd value
\(c_{3226}\bmod2^{3224}\) suffices at the actual \(m\) for all
groups. Compute \(\kappa=c_{3226}^{-1}\bmod2^{3224}\) by modular
powering and inversion with at most 6,450 bits of modulus. Then
\[
                     t(1+Bh)=D(\kappa h\bmod 2^d).
\]
Indeed a power of \(1+Bc_m\) is linear in its exponent modulo
\(M\), since \(B^2\) is divisible by \(M\). The replay verified
78 cases by modular exponentiation at the reduced levels \(d+2\).

## How much precision the actual output weights need

Fix a group and any binary linear combination of the 52 tag bits.
Write \(\lambda_h\) for that bit of the label tag, requiring that
at least one label in this group has \(\lambda_h=1\). Define
\[
 H(T)=\sum_h\lambda_h T^{t(1+Bh)}.
\]
The order of vanishing at 1 is exactly \(D u\), where \(u\)
is that of \(\sum_h\lambda_h X^h\) truncated at order \(2^d\).
The substitution \(X=T^{D\kappa}\) multiplies the order by \(D\)
since \(\kappa\) is odd.

All possible extrema of \(u\) can be calculated by keeping only
\(h\bmod2048\). This residue suffices to calculate coefficients
through degree 2,047 in the expansion at 1 by the binary binomial
criterion. For each subset size and residue, aggregate the parity
of the count and the two field sums of \(x\) and \(x^3\), where
\(x\) is the 26-bit label as a field element. Including a new bit
\(b\) multiplies the residue by its multiplier prime and uses
\[
        (x+b)^3=x^3+b x^2+b^2 x+b^3.
\]
This is linear on the stored state because squaring is binary
linear. A second calculation tracks the span of **individual**
states without residue grouping. After projecting away the count
bit, the coefficient vectors from the first calculation already
span that entire tag space in every group. Hence later coefficients
cannot introduce another first nonzero position.

| Subset sizes | Tag dimension | Minimum \(u\) | Maximum \(u\) |
|---|---:|---:|---:|
| 1, 25 | 26 | 0 | 1,024 |
| 2, 18 | 51 | 0 | 1,026 |
| 3, 5, 7, 19, 21, 23 | 52 | 2 | 1,026 |
| 4, 6, 8, 20, 22, 24 | 51 | 2 | 1,026 |
| 9, 17 | 52 | 0 | 1,024 |
| 10 | 51 | 0 | 1,058 |
| 11, 13, 15 | 52 | 34 | 1,058 |
| 12, 14, 16 | 51 | 34 | 1,058 |
| 26 | 1 | 0 | 0 |

These extrema are the first and last degree at which the running
binary rank increases. A linear functional vanishing on the earlier
span can detect each new direction. All dimensions reach their
elementary upper bounds. At an even size the first 26 bits have
even parity, and at sizes 1, 25 and 26 the number of labels limits
the dimension. An independent program kept the count, single-bit
incidences and pair incidences, then used polynomial reduction and
the opposite pivot order. It reproduced every entry and the total
dimension 1,237. Direct enumeration also checked seven size groups.

### Applying all the weights to the left factor

Take \(i=m/2-2=166096406,\ N=2^i,\ j=L-1-i\). For the one
\(b\)-band \(j\), the two permissible \(a\)-bands together are
\([N,4N)\). Fix a sign and denote their sum by \(A\). Precompute
the coefficient array
\[
                  K(T)=H(T)A(T^{-1})\pmod{T^P-1}.
\]
The contribution to the weighted output is the binary scalar
product of \(K\) with \(C_{\sigma,j}\).

In either sign class, \(a\) is 5 or 11 modulo 12. Thus the
interval contains \(N/4\) consecutive members of a progression
of step 12. They run through their whole class modulo \(N\)
once, so their logs run through all residues modulo \(N/4\).
Consequently reducing \(A\) modulo \(T^{N/4}-1\) gives
\(1+T+\cdots+T^{N/4-1}=(T-1)^{N/4-1}\). Inversion of \(T\)
preserves the order at 1. Since \(T^P-1=(T-1)^P\), the cyclic
shift span of the coefficients of \(K\) has exact dimension
\[
                    P-Du-(N/4-1) > (1-2^{-113})P .
\]
Indeed the span is the ideal generated by \(K\) in the cyclic
algebra, and its dimension is \(P\) minus the order at 1. It is
also the shortest linear recurrence length for the periodic
sequence. Even before fixing \(A\), the bilinear pairing of two
arbitrary inputs to the weighted convolution has rank \(P-Du\)
by the same argument applied to \(H\).

## Reordering the binary digits of the index

A linear reader passes a vector from one index digit to the next,
using any matrix at each step depending on that bit. Its width
bounds the rank of the value array across every prefix/suffix cut.
For \(K\) above, **every** ordering has a cut of rank above
\(2^{41524075}\). This also holds for the coefficients in the
\(T-1\) basis. The binary Pascal transform between the two bases
is the tensor product of invertible two-by-two matrices by Lucas'
theorem, preserving all these ranks.

An occupied index of \(K\) is
\[
                 t(1+Bh)-t(a)\pmod P .
\]
Its low \(m-2\) bits identify \(a\) because \(a<B\) and the sign
is fixed. For fixed \(a\), the entire index identifies \(h\)
by the short-index formula. Thus no occupied entries cancel.

Choose one active label. There are more than \(R=2^{i-12}/i\)
entries for it with \(a=c p\), where \(c\) is a **common small
prime** and the \(p\)'s are distinct primes in \((N/1024,N/64]\).
To see this, set \(X=N/64=2^k\). There are at least \(X/(2k)\)
primes between \(X/16\) and \(X\). The central binomial coefficient
gives \(\pi(X)\ge(X-\log_2(X+1))/k>7X/(8k)\). Summing the
dyadic central binomial bounds gives
\(\sum_{p\le Y}\log_2 p\le2Y\) at dyadic \(Y\). Hence
\(\pi(X/16)\le\sqrt{X/16}+X/(4(k-4))<3X/(8k)\).

Partition those primes into \([N/C,2N/C)\) for
\(C=128,256,512,1024\), split each interval at \(3N/(2C)\)
and split again by residue modulo 12. One of 32 cells has more
than \(R\) entries. For the lower half take \(c\) in
\([C,4C/3)\), and for the upper half in \((2C/3,C)\).
Each of these eight intervals contains a prime in every unit
class modulo 12, as checked by the code. Choose the class giving
the desired \(cp\bmod12\). Then \(N\le cp<2N\).

Write \(r>R\) for the number selected. In the proposed digit
order, track just their low \(m-2\) bits. Assign each entry to
the first cut where its low prefix occurs at most \(\sqrt r\)
times. At any one cut there are at most \(2\sqrt r\) new prefixes,
since the parents each had more than \(\sqrt r\) members. Some
cut receives at least \(r/m\) assignments. Among these assignments
each low prefix occurs at most \(\sqrt r\) times, and each low
suffix at most \(2\sqrt r\) times by uniqueness of the low word.
Greedily select at least \(\sqrt r/(4m)\) entries having distinct
low prefixes and distinct low suffixes. Use the corresponding
full rows and columns, including any interleaved high bits.

In the resulting square submatrix \(V\) of the coefficient array,
the diagonal is one. Opposite off-diagonal entries cannot both be
one. A rectangle has equal sums of indices across the two diagonals.
Reducing modulo \(D\) and exponentiating by 5 would therefore give
\(a'a''\equiv c^2 p_1 p_2\bmod B\) for the opposite entries.
Both products are below \(B=(4N)^2\), so equality is exact.
As \(p_1p_2>4N\) and both primes are below \(N\), the only allowed
split between the two factors is \(cp_1,cp_2\). This contradicts
the mixed low prefixes and suffixes, even if the other entries
come from different labels.

Thus the entrywise product of \(V\) and \(V^\top\) is the identity.
Its rank is at most the product of the two ranks, by expanding
both matrices into rank-one summands. This gives rank at least
\(r^{1/4}/\sqrt{4m}>2^{41524075}\).

## Controls and cost

* Direct cyclic bitset products and polynomial convolution independently
  matched all 1,365 inputs at \(L=4,\ldots,14\). The polynomial replay
  continued through \(L=16\), giving 1,531 hits on 5,461 inputs.
  Six empty groups, 11 singletons and six pairs agreed with direct
  Proth tests on small subsets.
* For three shifts at \(m=28\), the sign classes of \(K\) had ranks
  1,023 and 1,021 at a contiguous cut and 1,937 and 1,956 at an
  alternating cut. All 6,144 entries were checked by direct powers
  of 5. The proof uses the large exponents and the exact tag ranks.
* A single dense cyclic vector would take at least \(2^{332192935}\)
  bytes even at one bit per position in the smallest nonempty
  size group. The calculation of target positions and rank bounds
  avoids building it. The final weighted scalar still has no
  practical evaluation method here.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_log.py
