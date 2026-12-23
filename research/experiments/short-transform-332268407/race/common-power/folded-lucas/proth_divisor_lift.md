# A single polynomial whose root count locates primes

The [67,108,864 candidates](proth_divisor_order.md) give a univariate
equation with one unconditional root. An 82-bit residue of its number
of roots gives the number of prime labels and their positions when
there are up to two. The result is exact at depth 83,232,337. Under
the divisor model below the depth can be reduced to 96 with less
than \(4.411\cdot10^{-14}\) probability of any extra contributing
factor across the full list.

I checked the equation by direct enumeration at 330 small moduli,
tested the decision on 477 Proth inputs and checked the decoder
on 1,551 synthetic sets. At the prize exponent I also computed
the proposed input reduction modulo the 82-bit modulus. This loses
the information needed to recover the count. Fast counting remains
the missing operation. [Replay](proth_divisor_lift.py)

## Counting the lifts

Write \(m=332192816\), \(B=2^m\), \(n_j=1+B h_j\) as in the
[construction](proth_divisor_order.md), and \(P=\prod_j n_j\).
For \(s\ge1\) set \(K=2^{s-1}\). Let \(D_s\) count all residues
satisfying
\[
                  x(x^K+1)^2\equiv0\pmod{P^2}.
\]
For every odd \(P\), even with shared factors or multiplicity,
\[
              D_s=\prod_{\substack{r^a\parallel P\\
                               r\ {\rm prime},\ 2^s\mid r-1}}
                                (1+K r^a).                       \tag{1}
\]
Indeed if \(r\mid x\), then \(x^K+1\) is a unit and \(x\) must
vanish modulo \(r^{2a}\). For unit \(x\), it suffices and is
necessary that \(x^K=-1\bmod r^a\). The cyclic unit group gives
exactly \(K\) such roots if \(2^s\mid r-1\), and none otherwise.
Each gives \(r^a\) lifts modulo \(r^{2a}\). CRT proves (1).

Every prime label qualifies when \(s\le m\). It occurs only once
because a common prime divisor of two inputs divides the nonzero
difference of their multipliers, smaller than \(B\). At the exact
depth, the [divisor exclusion](suffix.md) rules out every proper
prime factor in this class. The [schedule](suffix.py) gives
\(s=83232337\) with 113 descent steps using the 3,225-bit bound
on the multipliers. Its possible cube exception requires
\(3\mid m\), whereas \(m\equiv2\bmod3\). Consequently
\[
                 D_s=\prod_{j:\ n_j\ \mathrm{prime}}(1+K n_j).
\]
The same equality holds at shorter depths whenever no composite
has a qualifying prime factor.

## Reading the count and positions

For \(q=134217773\), \(h_j\equiv(1+q)^j\bmod q^3\).
Let \(A=1+K(1+B)\). Modulo \(q\), the answer is \(A^r\) for
\(r\) prime labels. The following orders all exceed \(2^{26}\).

| Depth | \(A\bmod q\) | Order |
|---:|---:|---:|
| 64 | 73,795,347 | 67,108,886 |
| 96 | 35,177,977 | 134,217,772 |
| 83,232,337 | 128,526,343 | 67,108,886 |

The [decoder](proth_divisor_order.py) uses the factors of \(q-1\)
to recover \(r\) from a 28-bit residue. If \(r\le2\), divide the
answer by \((1+K)^r\) modulo \(q^3\) to get exactly the old
position problem with \(B\) scaled by \(K/(1+K)\). Both denominators
are units at all three depths. The usual quadratic recovers the
positions. For larger counts the equation can be applied to
subfamilies. Each returned candidate needs its Proth proof and an
independent verification.

## Conditional error at small depth

For each label model the unknown divisors \(1<d\le\sqrt n\)
with \(d\equiv1\bmod R,\ R=2^s\), by assuming
\(\Pr(d\mid n)\le1/\varphi(d)\) when \(\gcd(d,2310)=1\).
The wheel is fixed since every input is 1517 modulo 2310.
This is a prior on unknown large residues, before conditioning on
individual trial-factor outcomes. It is unproved for these inputs.
The calculation allows dependence across labels.

If a composite has a qualifying prime factor, its complementary
factor is also 1 modulo \(R\) since \(n\equiv1\bmod R\).
At least one is \(d=1+Rt\le\sqrt n\), with
\(1\le t<T=2^{166098021-s}\). Use a union bound on these \(d\).
For \(s=64,96\) the resulting bound for one label is
\[
 \sum_d\frac1{\varphi(d)}\le
 \frac{e^{1/12}\big(1+\log1155+\tfrac{480}{1155}(1+\log T)\big)
                        +432}{R}.                               \tag{2}
\]

To prove (2), expand \(d/\varphi(d)=\sum_{k\mid d}\mu^2(k)/\varphi(k)\)
and bound \(1/d<1/(Rt)\). For \(k\le t\), the condition \(k\mid d\)
puts \(t=a+jk\) in one progression with \(0\le a<k,\ j\ge1\).
Both \(R\) and \(k\) are coprime to 1155, so only 480 of every
1,155 consecutive \(j\) are admissible. Bound the first block
by \((1+\log1155)/k\) in the sum of \(1/t\), and each subsequent
block starting at \(1155i+1\) by \(480/(1155ik)\). The remaining
sum over \(k\) is at most
\[
 \prod_{p\ge13,\ p\ {\rm prime}}\left(1+\frac1{p(p-1)}\right)
    \le \exp\left(\sum_{j\ge13}\frac1{j(j-1)}\right)=e^{1/12}.
\]
For \(k>t\) bound the corresponding part of \(d/\varphi(d)\) by
\[
 t^{-1/4}\prod_{p\mid d}\left(1+\frac{p^{1/4}}{p-1}\right)
 \le t^{-1/4}d^{1/16}<68t^{-3/16}.
\]
Each factor on the left is at most \(7/6<13^{1/16}\), since
\(p\ge13\), and \(d<2^{97}t\). Summing after division by \(t\)
costs at most \(68(1+16/3)<432\). Multiplying (2) by \(2^{26}\)
gives less than 0.00019 at depth 64 and less than
\(4.411\cdot10^{-14}\) at depth 96.

## Why the short equation still needs a counting algorithm

Depth 96 needs 95 squarings to form \(x^K\) at a supplied \(x\).
Even storing \(P^2\) densely takes over 5.57 decimal PB. On a
single prime label \(p\), a uniform residue modulo \(p^2\) is a
root with probability \((1+Kp)/p^2<2^{-332192720}\).
Direct sampling cannot recover even the individual hit this way.

I computed the actual input residues without expanding the product.
For \(N=2^{26},\ Z=B/(1+B),\ S=\binom N2\), write
\(E=(S^2-(N-1)N(2N-1)/6)/2\). Expanding the tags gives
\[
 P\equiv (1+B)^N
 \left(1+qZS+q^2\left(Z\binom N3+Z^2 E\right)\right)
                                                  \pmod{q^3}.
\]
Direct products checked the first 512 prefixes. At the full size,
\(P\bmod q^3=1438356961670797181485014\) and
\(P^2\bmod q^3=1041330071094931860592551\).
The latter modulus is odd and smaller than \(2^{96}\), so every
nonzero local component would require an impossible prime
\(r\equiv1\bmod2^{96}\). Counting after that reduction gives one
regardless of the true prime positions.

There is also an explicit ambiguity even if we retain the wheel
and arbitrary low binary digits. For each chosen label \(j\) use
a distinct auxiliary prime \(r_j\) equal to 1 modulo \(2^{96}\)
and \(n_j\) modulo \(q^3\). Both residues are units, so Dirichlet's
theorem applies. Let \(V\) be their product. By CRT choose
\(0<u<4\cdot1155 q^3<2^{96}\) with \(uV=P\bmod 4\cdot1155 q^3\).
Every prime factor of \(u\) is too small to contribute. Put
\(g=1+4\cdot1155 q^3<2^{96}\). Since \(g\equiv5\bmod8\), its
powers attain every class 1 modulo 4 at each finite binary
precision. Thus \(uVg^t\) for a suitable \(t\) matches the
prescribed low digits of \(P\) while keeping the two odd residues.
By (1) the count on its square gives precisely the chosen tags
modulo \(q^3\). These are alternative integer inputs to the counting
problem. The argument leaves the special subset product structure
of the true \(P\) available for further work.

The replay constructed examples for zero, one and two labels.
For the highest two labels it obtained
\(956077517107114076254291\bmod q^3\). Independent enumeration
verified 324 small polynomial counts, including 54 cases with
repeated factors. An independent discrete logarithm and a
truncated-logarithm position formula agreed on 786 planted sets
and 114 counts. The full-size tests supply the hit sets.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_lift.py
