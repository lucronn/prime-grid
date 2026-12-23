# Identifying one prime when several occur in the same sum

For the first 6,000,000 [surviving labels](proth_divisor_band.md),
the exact sum below would identify a prime with probability at least
**50.139%** in the shared-residue model. The corresponding bound
on the full 11,592,535 survivors is **71.823%**. The calculation
uses disjoint success cases for the two decoders. It applies
whenever the exact sum is supplied, and each selected candidate
still needs its Proth proof and independent verification.

The smaller prefix ends at label 34,728,356 inclusive. With a
27,022,998-second selection allowance, the target is 4.5038 seconds
per included label, including shared overhead. Computing the sum
within that budget is open. The decoder and checks in the
[replay](proth_divisor_peak.py) took about 0.41 low-priority CPU
seconds with the prime sets supplied for testing.

## Reading one large term

Use the [exact projection](proth_divisor_derivative.md) on a selected
subset with product \(P\). The low 3,225 bits of
\[
   2^m w\sum_{r\mid P,\ r\ {\rm prime}}\frac{1}{r-1}
\]
in 2-adic arithmetic give the ordinary integer
\[
          S=\sum_{j:\ n_j\ {\rm prime}}\frac{w}{h_j}.
\]
Here \(w=\prod_{i=0}^{25}p_i\). The term for label \(j\) is
the product of the factors whose bits are absent from \(j\).
Its level \(d\) is the number of such factors.

For \(A=2^{124}\) put \(L_i=\lfloor 2^{80}\log(p_i/A)\rfloor\)
using natural logarithms. The sum of the 26 integers is
130522738418330956. In particular every level-\(d\) term belongs
to \([A^d,(1+2^{-22})A^d)\). When \(S>0\) the maximum contributing
level is \(d=\lfloor\log_2(S)/124\rfloor\), since even \(2^{26}\)
terms cannot reach the next level. All levels below \(d\) together
contribute less than \(2^{-97}A^d\). Thus the highest level has
a unique term exactly when \(S<2A^d\).

In that case set \(u=\lfloor 2^{66}S/A^d\rfloor\) and
\(z=\lfloor 2^{80}\log(u/2^{66})\rfloor\). This uses just the bit
length and 67 leading bits of \(S\). If \(I\) is the subset
for that term, its sum of \(L_i\)'s belongs to
\[
                 [z-26,\ z+2^{14}].
\]
Indeed the floor errors of the log weights total less than 26.
The contamination from lower levels changes the scaled log by
less than \(2^{-17}\). Truncating the positive mantissa loses
less than \(2^{-66}\), and the natural log has derivative at most
one on \([1,\infty)\).

## Why a second label cannot fit the interval

I computed the following minimum over all nonzero signed vectors
on the actual multipliers.
\[
          \min_{\epsilon_i\in\{-1,0,1\}}
              \left|\sum_i \epsilon_i L_i\right|=24,077 .
\]
Split the weights into two halves. Each has \(3^{13}=1,594,323\)
signed sums. Sort them, check no repeats in either half and find
the closest opposite-half pair except the two empty sums.
Negating the right signs covers differences as well as sums.
The result exceeds the interval width of 16,410.

An independent split by even and odd index found the same minimum
and only the trivial equality. That calculation bounded the natural
log using the fourth and fifth alternating Taylor sums with rational
arithmetic. The replay uses Arb ball arithmetic. One minimizing
vector in index order is

    0 -1 -1 -1 1 1 -1 1 1 -1 -1 0 1 -1 0 0 -1 1 1 0 1 0 1 -1 1 -1

For decoding, two ordinary subset tables of 8,192 entries suffice.
Search the right table for a match to each left sum, recover the
unique complementary subset and invert its 26 bits. This works for
any number of hits if the winning term has the unique largest level.
For a tied largest level the earlier count modulo \(q\) and pair
decoder modulo \(q^3\) handle exactly two hits. A larger tie can
require another calculation on a subfamily.

## Conditional recovery probability

For each level \(d\), let \(c_d\) be its number of selected labels
and \(H_d=\sum_{e\ge d} c_e\). The [trial model](proth_divisor_band.md)
bounds the probability of simultaneous hits on each specified
\(k\)-set by \(l_k,u_k\). Define
\[
 D(j,b,t)=\sum_{i=0}^{t}(-1)^i\binom bi
 \begin{cases}
 l_{j+i}&i\text{ even},\\
 u_{j+i}&i\text{ odd}.
 \end{cases}
\]
For odd \(t\), this lower bounds the probability that \(j\)
specified labels are hits and \(b\) specified others are misses,
by inclusion-exclusion. Two disjoint ways to identify a prime give
the lower bound
\[
   \sum_{d:\,c_d>0} c_d D(1,H_d-1,11)
   +\sum_d\binom{c_d}2 D(2,n-2,9)
\]
for a subset of size \(n\). The first sum allows any number of hits
at lower levels. The second requires exactly two hits of equal level
in the entire subset.

| Subset | Unique maximum | Exactly two tied | Combined |
|---|---:|---:|---:|
| First 6,000,000 survivors | 0.4875842 | 0.0138072 | 0.5013914 |
| All 11,592,535 survivors | 0.6920426 | 0.0261912 | 0.7182338 |

The table rounds downward. Independent counts from the actual bitmap
agreed on both level histograms and bounds. The prefix has
2,014,235,594,991 tied pairs. The full list has 7,398,225,160,136.

In 448 planted sets drawn from the prefix, 349 had a unique maximum
and five were tied pairs. All 354 returned a true label. The remaining
94 larger ties correctly signaled ambiguity. These test frequencies
depend on the supplied set sizes, not the prime-density model.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_divisor_peak.py
