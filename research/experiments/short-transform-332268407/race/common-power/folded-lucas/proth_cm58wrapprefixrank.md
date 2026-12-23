# Recovering prime positions by extrapolating one binary sequence

One recurrence per group suffices to classify every
[remaining candidate](proth_cm58wrappartition.md). It learns
the contribution of all composites together before the first
prime can appear. The method recovered the exact prime sets on
six small groups. At prize size even the shortest sufficient
prefix in the construction below exceeds \(2^{332192833}\)
coefficients. The first 805,312,502 positive positions of the
previous full group were evaluated by the [factor scan](proth_cm58wrappartition.cpp).
[Replay](proth_cm58wrapprefixrank.py) · [Single degree variant](proth_cm58wrapgate.md)

## Derivation

Let \(H=\prod_i n_i\) for a group of pairwise coprime labels.
Each \(n_i\equiv2\bmod3\) and has all prime factors above \(b\).
Assume that a composite label has at least two distinct prime
factors. This is automatic on the [Proth list](proth_diffusion_fareypool.md).
Over the binary field define
\[
 a_m=[\gcd(m,H)\equiv2\bmod3], \qquad
 \sum_{m\ge0}a_m X^m=
 \sum_{\substack{p^e\parallel H\\p\equiv2\bmod3}}
                 \sum_{j=1}^e\frac1{1+X^{p^j}}.                 \tag{1}
\]
The GCD contributes the parity of the sum of its valuations at
these primes. At a root of unity of order \(p^j>1\) every summand
for \(p^k,\ k\ge j\) has the same simple principal part. Indeed
the derivative at a root \(z\) is \(z^{-1}\), since \(p\) is odd.
Different primes share only the root one. Thus for \(p^e\parallel H\)
with \(p\equiv2\bmod3\) the nontrivial contribution to the reduced
denominator degree is
\[
          r(p,e)=\sum_{j=e,e-2,\ldots>0}(p-1)p^{j-1}\le p^e-1.
\]

Replace \(H\) by the unknown product \(C\) of just the composite
labels. A composite \(n_i=AB\) can be split into two coprime
factors above \(b\). Since \((x-1)+(y-1)\le xy-1\) on positive
integers, the sum of all nontrivial contributions from that label
is at most \(A+B-2\le2(n_i-1)/b\). Including the possible root
one, the composite sequence has denominator degree at most
\[
                   R=1+\left\lfloor\frac2b\sum_i(n_i-1)\right\rfloor .
\]
If \(2R<\min_i n_i\), the first \(2R\) positive terms from \(H\)
are identical to those from \(C\). A prime label cannot divide
any of these indices.

Discard the constant term. Two rational series of numerator
and denominator degrees at most \(R\), with unit denominators
at zero, that match at positions 0 through \(2R\) are equal by
cross multiplication. Hence Berlekamp–Massey recovers the exact
sequence for \(C\) from these bits. For every label look up
coefficient \(n_i\) in the extrapolation. It is **zero for primes
and one for composites**, by pairwise coprimality and the residue
of each label modulo three. The replay extracts the coefficient
by repeated binary sections of \(P/Q=P Q/Q(X^2)\).

## Finite calculations

Use \(n=1+58(2s)^2,\ b=53\). The input to interpolation is the
product of the indicated numbers. There is no supplied factor
list. Independent FLINT primality tests agreed throughout.

| \(s\) in the group | Terms used | Learned degree | \(s\) classified prime |
|---|---:|---:|---|
| 5, 7, 11 | 3,416 | 419 | 5, 7 |
| 7, 11, 13 | 5,936 | 419 | 7, 13 |
| 11, 13, 17, 19 | 16,460 | 1,790 | 13, 17 |
| 5, 7, 13 | 4,256 | 0 | 5, 7, 13 |
| 11, 19 | 8,440 | 1,790 | None |
| 41 | 29,434 | 683 | None |

Additional checks on 45 admissible five-element groups and on
repeated factors including \(23^2\cdot41\) and \(47^2\cdot17\)
agreed. Each nonzero observed term for \(m<\min n_i\) already
exposes a divisor through the underlying integer GCD. Discarding
its value and extrapolating establishes an identity but adds work
to direct trial division.

At the previous cutoff \(B=402656251\), every survivor was
coprime to \(B!\). For \(1\le m\le2B\) only a prime \(m>B\)
can give a nontrivial GCD. Each such prime hits at most one label
since it exceeds the collision cutoff. Equation (1) has a one
at a hit exactly when \(m\equiv2\bmod3\). The first witness
at 402,656,867 has this residue. There were 197,946 nonzero
coefficients, the last at 805,310,489. The scan checks **both** residue
classes to exclude every proven composite. It supplied 395,386
witnesses for 388,863 distinct labels. This also evaluated the
[held-out index prediction](proth_cm58wrapwalsh.md).

For the new mask \(b=805312502\), write \(n_i=1+k_i2^M\) as in
the sieve. To certify the separation of the two sequences, the
replay checks \(4\sum k_i+2b<b\,k_{\rm low}\) by exact integer
arithmetic in each of five half-open index intervals. The last
column rounds the logarithm of the sufficient normalized length
upward.

| Lower index | Upper index | Labels | \(\sum k_i\) | Upper bound for \(\log_2(2R/2^M)\) |
|---:|---:|---:|---:|---:|
| 0 | 65,536 | 10,917 | 16582226785628121 | 26.296 |
| 65,536 | 1,048,576 | 165,224 | 67390873591667280808 | 38.285 |
| 1,048,576 | 8,388,608 | 1,233,776 | 34461375327775838863576 | 47.283 |
| 8,388,608 | 16,777,216 | 1,408,257 | 241430528058751805545965 | 50.091 |
| 16,777,216 | 67,108,864 | 8,457,675 | 17399049202669122868113855 | 56.263 |

The sufficient lengths describe a specific reconstruction.
A fast method would need to bypass the explicit prefix.
The six small replays took under 0.10 CPU seconds together.
The full run including the Walsh transform and second factor scan
used 10.18 seconds elapsed, single-threaded at low priority.
[Reproduction and mask hashes](proth_cm58wrappartition.md)
