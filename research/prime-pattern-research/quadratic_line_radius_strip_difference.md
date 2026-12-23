# Finite differences at the signed quadratic addresses

## Protocol · 2026-12-18

For the unscreened first query take \(j=a+bh+cv\bmod Q\),
\(0\le h<2^{21}\), \(v=0,1\). Use independent single
progressions of lengths \(2^{21},\ldots,2^{16}\) afterward.
Keep the [signed marker](quadratic_line_radius_strip_direct.md),
the common binary section and the actual wrap. Compare the
original odd \(Q\) and unrestricted step with a period divisible
by \(2^m\), \(m\ge22\), odd part free of primes through \(2^{22}\),
and an odd step. Use the same sampling and clipping charges as
for the corresponding search.

* Test extracting the scalar by a binomial change of basis
  at one. For the even period predict the exact initial zero
  length \(n/2-1+2^{v_2(j_0+n/2)}\), where \(n=2^r\) and
  \(j_0=((1+2a)/b-1)/2\bmod 2^{m-1}\). Use a lower bound
  when the centered argument is zero. Look for failures at
  the odd period and on omitting a wrap.
* Predict that every nonempty requested subset has at least
  \(2^{39000000}\) nonzero terms after this change of basis,
  with simultaneous failure probability below \(2^{-75}\).
  Charge the cost of listing these terms. Check the actual
  overlap with nonzero transformed section bits at toy sizes.
  Give separately any savings in generating the addresses.
* For \(m=3,\ldots,8\) use \(Q=3\cdot2^m\), all widths
  \(2^r\), \(1\le r<m\), all starts modulo \(2^{m-1}\),
  strides \(1,3,5,2^m-1\), and \(L=1,7\). Check the exact
  order through the precision allowed by the modulus. For
  actual positive-point markers take \(X=2^a\) at odd
  \(a=9,\ldots,17\), \(L=1\), odd and even periods closely
  above the signed radius, one and two progressions, and
  16 deterministic draws per case at widths 4 and 8.
  Check direct positive counts, transformed parity, wrap
  counterexamples, repeated sites and address recurrences.
  Use one low-priority offline thread with no target powers.

## A scalar in the binomial basis

Put \(X=2^{166096417}\), \(d=166096414\), \(J=2^d-1\),
and use the 755,450-bit wheel \(L\) and
\(Y=(X-1)/(L\sqrt X)\). At each sample take the representative
\(y=1+2j\bmod 2Q\) in \([-Q,Q)\), including either sign.
Use the [common section](quadratic_line_radius_strip_windows.md)
\[
 B(z)=\sum_{u=0}^J [q^{1+X(8u+5)}]\Delta^9(q)\,z^u,\qquad
 T(y)=((Ly)^2-1)/8 .
\]
For a requested set of slots \(I\), the mask
\(A(z)=\sum_{i\in I,\ |y_i|<Y} z^{T(y_i)}\) includes repetitions
with their XOR multiplicity. Positivity is equivalent to
\(T(y_i)\le J\). Since \(1+X(8(J-T(y))+5)=(X-1)^2-X(Ly)^2\),
the required answer is
\[
        [z^J]B(z)A(z)=[t^J]B(1+t)A(1+t).
\]
Indeed the product has degree at most \(2J\), and the only
\(k\) in that range with odd \(\binom kJ\) is \(J\), by
Lucas' theorem. Thus binomial cancellation can be applied
before the single scalar is taken. The question is how much
of the transformed mask it actually removes.

## Exact initial cancellation under an odd stride

Take \(n=2^r\), \(1\le r<m\), with \(2^m\mid Q\) and odd
\(b\). First include all \(n\) slots of one progression
before clipping. Write
\[
 C=2^{m-1},\quad
    j_0=\frac{((1+2a)b^{-1}\bmod 2^m)-1}{2},\quad
    u=(j_0+n/2)\bmod C .
\]
For the order at \(t=0\) of \(A(1+t)\), allowing infinite
order for the zero polynomial, the exact truncated formula is
\[
 \boxed{\quad\min(C,\operatorname{ord}_t A(1+t))=
 \begin{cases}
       n/2-1+2^{v_2(u)},&u\ne0,\\
       C,&u=0 .
 \end{cases}\quad}
\]
The sampling law therefore gives a zero prefix of length
exactly \(n/2\) at half the starts. The centered exception
has probability \(1/C\).

### Reduction to triangular numbers

Put \(w=1+t\), \(\tau(i)=i(i+1)/2\). Modulo \(t^C\) the
powers of \(w\) are periodic modulo \(C\), by Frobenius.
For the reduction one needs
\[
       y_h\equiv b(1+2j_0+2h)\pmod {2^{m+1}}
\]
to compare the two odd squares after dividing by eight.
Choose \(j_0\) initially using the inverse modulo \(2^{m+1}\),
so the congruence holds even after a signed wrap. Then
\[
 T(y_h)\equiv ((Lb)^2-1)/8+(Lb)^2\tau(j_0+h)\pmod C .
\]
Multiplication by an initial power of \(w\) and the
substitution \(t\mapsto (1+t)^{(Lb)^2}-1\) preserve the
truncated order because \(Lb\) is odd. It suffices to
analyze \(H_n(j)=\sum_{i=0}^{n-1}w^{\tau(j+i)}\).
The formula below depends only on \(j\bmod C\), which
explains why the shorter inverse in the statement suffices.

The numbers \(\tau(0),\ldots,\tau(2^s-1)\) permute the
residues modulo \(2^s\). For equality at \(i,j\), the even
one of \(i-j,i+j+1\) must be a multiple of \(2^{s+1}\),
forcing equality in that interval. Translating an aligned
block by \(2^s\) adds a fixed offset modulo \(2^s\), so
every such block is a permutation. In particular
\(H_n(0)\equiv t^{n-1}\bmod t^n\).

For \(s=v_2(j)<r-1\), slide the length-\(n\) interval
one place at a time. Since
\(\tau(i+n)-\tau(i)=(n/2)(2i+n+1)\),
\[
 H_n(j)+H_n(0)\equiv t^{n/2}\sum_{i=0}^{j-1}w^{\tau(i)}
                                                        \pmod{t^n}.
\]
There are an odd number of aligned blocks of length \(2^s\)
in the sum, giving order \(2^s-1\). This yields order
\(n/2+2^s-1<n-1\) for \(H_n(j)\) itself.

In the remaining case \(j\) is a multiple of \(n/2\).
Pair \(i\) with \(n-1-i\) for \(0\le i<n/2\). Their
triangular numbers differ by
\((n-1-2i)(j+n/2)\). If \(k=v_2(j+n/2)\), the pair equals
\(t^{2^k}w^{\tau(j+i)}\) modulo \(t^{2^{k+1}}\).
The aligned half-block has order \(n/2-1<2^k\), giving
total order \(2^k+n/2-1\). For \(k\ge m-1\) every pair
vanishes modulo \(t^C\). Together these calculations give
the claimed expression for either possible lift of \(j_0\).

The unscreened two-copy question has the sum of two such
masks. For unequal orders the smaller one survives. Equal
orders can cancel further. The next bound covers both
possibilities and the original odd period, where the
triangular prefix formula can fail.

## The remaining transformed support

There are \(M=8323072\) planned slots. For either sampling
law assume \(Q>2^{82292758}\) and \((Q-Y)/Q<2^{-150}\).
These follow for the original period. For the even version
at \(m=22\) one can take \(Q/2^m\) just above \(Y/2^m\)
congruent to one modulo the odd primorial through \(2^{22}\).
For arbitrary \(m\) the prefix identity needs only divisibility.

At a uniform signed slot every residue of \(T\bmod 2^w\)
has probability at most \(2^{-w}+2/Q\). Odd squares
give two root classes in the underlying index modulo
\(2^{w+1}\). This count also applies when \(Q\) is even.
For an odd \(Q\) every pair of distinct slots is independent
uniform. With an odd stride on the even period the
[ordered-pair estimate](quadratic_line_stride.md) suffices.
For each exact two-part \(h\) of the rank difference,
the difference of sites is uniform over \(Q/(2h)\)
possibilities, since the odd part of the period is coprime
to every nonzero rank difference here. The rank-pair count
is at most \(n^2/(2h)\). Thus in expectation each particular
ordered pair of different sites occurs at most \(n^2/Q^2\)
times. No site repeats within such a progression. The two
copies sharing \(b\) have independent uniform starts given
that stride, by the independent offset \(c\). Fresh arrays
are independent.

Consequently any collision among the low 128 bits of
the \(T_i\) costs at most \(M^2(2^{-128}+2/Q)/2\) in
probability. Clipping costs at most \(M2^{-149}\).
Consider also the next 80,000,000 address bits. For a
uniform binary string of this length the probability of
fewer than 39,000,000 ones is at most
\(\exp(-25000)<2^{-36000}\) by Hoeffding. Applying the
same residue count through bit 80,000,128 adds at most
\(2^{80000129}/Q\). A union bound over all slots brings
the total exceptional probability below \(2^{-82}\).
These are ideal draw probabilities, with bounded sampler
failures charged separately.

On this simultaneous event write \(T_i=l_i+2^{128}h_i\).
For any nonempty requested subset \(I\),
\[
 A(1+t)=\sum_{i\in I}(1+t)^{l_i}(1+t^{2^{128}})^{h_i}.
\]
At block index \(k\), the polynomial of degree below
\(2^{128}\) in that block is the sum of \((1+t)^{l_i}\)
over all \(i\) for which \(k\) is a binary submask of
\(h_i\). These polynomials are linearly independent since
their degrees are distinct. Thus every block selected
by even one input is nonempty. Each single \(h_i\) selects
at least \(2^{39000000}\) blocks by the weight bound.

This gives a simultaneous lower bound of \(2^{39000000}\)
nonzero transformed terms even after every possible mask
cancellation, including on adaptive subsets. Listing just
one bit per term at 320 decimal GB/s would take more than
\(2^{38999933}\) years. The proof prices explicitly
expanding the shifted mask. The actual dot product might
use sparse transformed section entries or a fused identity
that avoids listing those mask terms. The finite checks
below measure the overlap on actual small sections.

## Streaming the original addresses

There is a small exact simplification before the difficult
coefficient extraction. Choose \(0\le b<Q\),
\(s_0=b,\ s_1=b-Q\). At the current signed \(y\) maintain
\[
 T=T(y),\qquad D_i=L^2s_i(y+s_i)/2,\qquad
                    K_{ij}=L^2s_i s_j .
\]
The \(D_i\) are integers since \(y\) is odd. Set
\(j=[y\ge Q-2b]\). Then
\[
 y\gets y+2s_j,\quad T\gets T+D_j,\quad
 D_0\gets D_0+K_{0j},\quad D_1\gets D_1+K_{1j}.
\]
The old \(D_j\) is used in the second update. Expanding
the square proves all updates, including a wrap to \(-Q\)
when the period is odd. Use the same three \(K\) constants
on both copies, with separately initialized states. This
eliminates all wide multiplications after setup for each
progression. Three wide additions, a comparison and one
shorter addition produce the next address. The common
section lookup remains the costly operation.

With the stated size bounds, 20,762,053 bytes per wide
signed register and 10,286,596 bytes for the signed \(y\)
suffice. Reading and writing all four once per step would
move 145,145,510 bytes, about .454 ms at 320 decimal GB/s,
before reading constants, addressing and propagating
carries. This is a bandwidth illustration under that
traffic model. No large-register throughput was measured.

The specified lengths are \(2^{22},\ldots,2^{16}\) in
total slots per question. Including the ordinary halving
descent uses at most 23 replies and \(2^{23}-1\) separate
visits. An odd-period draw uses 15 independent blocks,
154,299,165 random bytes at the original precision. For
the even variant take each odd step as twice a uniform
residue modulo \(Q/2\) plus one. The same random budget
suffices. Abort on any incomplete final sampling block,
with probability less than \(15\cdot2^{-128}\). Include
wheel and period construction, initial multiplications,
selection, decoding and retries in the 75-day allowance.
With 1 ms per planned slot and two projected deterministic
T4 paths of 25.722–38.582 days for proof and independent
replay, the remaining budget is 799,158–895,782 seconds
per reply or 2.191–2.456 per visit. The address recurrence
and binomial identity supply no measured way to acquire
the scalar inside this ceiling.

## Arithmetic checks

The [replay](quadratic_line_radius_strip_difference.py)
checked 174,720 recurrence positions and all 12,288
predicted even-period orders. Exactly 6,144 attained the
minimum and 216 were centered at the cutoff. The odd
period gave 76 unclipped single-copy counterexamples to
the \(n/2\) prefix. For positive-point tests the odd
period was the first odd integer above the radius and the
even period the first multiple of 16 above it. Draw seed
230021 included a forced zero odd-period stride and a forced
repeated translate. All 640 answers on 5,760 slots agreed
with direct counting, including 272 positive parities.
There were 350 distinct positive labels checked, 220
queries with a repeated address and 220 incorrect answers
when the wrap was omitted.

The table gives total mask support across 128 queries per
height and the number of transformed terms whose complementary
transformed section bit was one. Each arithmetic path uses
the same signed slots and wheel.

| Exponent | Section before | Section after | Mask before | Mask after | Overlap |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 18 | 30 | 476 | 2,256 | 938 |
| 11 | 68 | 133 | 739 | 8,754 | 4,425 |
| 13 | 194 | 538 | 845 | 18,912 | 10,740 |
| 15 | 738 | 2,017 | 951 | 98,949 | 49,159 |
| 17 | 2,606 | 8,178 | 974 | 118,572 | 55,728 |

The measured total grew from 3,985 raw terms to 247,443
transformed terms and 120,990 remaining overlaps. These
small sections give no estimate of target prime density.
A further test would need an identity for the specific
transformed section reducing the dot product without
materializing its mask. No ranking, training, accelerator
or cloud work entered.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_difference.py
~~~

One M4 pass used .73 user and .07 system CPU seconds,
.95 wall seconds and 45,072,384 bytes peak RSS.
