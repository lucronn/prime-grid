# An exact exponent reduction for part of the inverse-theta sum

A large group of choices in the [path expansion](proth_eta_paths.md)
can be summed by replacing \(m\) with \(\lfloor m/2\rfloor+1\)
and XORing answers for smaller numbers. Repeating this particular
reduction loses every prime signal at the prize exponent within
seven steps. The omitted groups require a separate calculation.
[Replay](proth_eta_split.py)

Write \(F(q)=t(q)\sum_{a\ge1} t(q)^{4^a}\) and
\(R_m(h)=[q^{1+2^m h}]F(q)\) for \(h>0\), and zero otherwise.
The bit counts positive odd/even two-square representations modulo
two. Normalize any even \(h\) first by moving its powers of two into
\(m\). This leaves odd \(h\).

## Sum over the low choices

Take a cut at \(j\ge4\). Group all choices at \(i\ge j\) by
\[
 x=\sum_{i\ge j}2^{i-j}r_i,\qquad
 a=\sum_{i\ge j}4^{i-j}r_i.
\]
Their cost is \(4^{j-1}a-2^j x\). For a requested transformed
coefficient \(2^m u\), take those with \(4^{j-1}a=2^m u\).
The remaining cost, including the choice in \(S(t)=\sum t^{4^b}\)
for \(b\ge1\), must be \(N=2^j x\). The exact sum over **all**
lower choices with this boundary is
\[
 [t^N] S(t)\frac{t}{Y_{j-1}} A_{j-1}^{-2N}.
\]
Indeed the incoming inverse exponent on \(A_{j-1}^{2^{j-1}}\) is
\(1+4x\), giving the extra factor \(A_{j-1}^{-2N}\) relative to
\(t/Y_{j-1}\). Ignoring this factor changes the answer.

For \(x<2^{j-2}-1\), replace \(t/Y_{j-1}\) by \(t/q\) since the
first error has order \(4^{j-1}-2^j>N\). From the
[Lambert identity](../tower.md) for \(V_{j-3}=A_{j-1}^{-2}\),
\[
 A_{j-1}^{-2}=t(q)(q^{-1}+q)+O(q^{2^{j-1}-2}).
\]
Raising to \(N\) scales the accuracy by at least \(2^j\), sufficient
at the same cutoff. Since \(q\,dt/dq=t\), formal residue substitution
preserves the logarithmic differential. The low sum becomes
\[
 \operatorname{CT}_q \frac{F(q)}q(q^{-1}+q)^N
    =\bigoplus_{d\subseteq x} R_j(x-2d).                           \tag{1}
\]
The replay checks (1) against explicit low choices in 60 cases.

## Combining the upper choices

Let \(D_x(z)\) record the parity by leading power \(a\) at total \(x\).
Its finite recursion, by the Lucas condition at the lowest digit, is
\[
 D_0=1,\quad
 D_x(z)=\sum_{\substack{0\le r\le x,\ r=x\bmod2\\r\subseteq 2x+1}}
        z^r D_{(x-r)/2}(z^4).
\]
All exponents \(a\) satisfy \(a\ge x\) and \(a=x\bmod2\).
Also \(a\bmod4=r\bmod4\) cannot be 2. An even \(r\) makes \(x\)
even, so bit 1 of \(2x+1\) is zero.

Take \(j=\lfloor m/2\rfloor+1,\ \epsilon=m\bmod2\). The leading
match is \(a=2^\epsilon u\). Translating from the \(t\) coordinate
back to \(q\) gives the following part of the requested bit.
\[
 \bigoplus_{x=1}^{2^\epsilon h}
  [q^{2^\epsilon h}]D_x(t(q))\
   \left(\bigoplus_{d\subseteq x}R_j(x-2d)\right).
\]
This uses commutation of dyadic section with substitution of \(t(q)\).
The bound \(2^\epsilon h<2^{j-2}-1\) covers all terms.

For odd \(h\), an odd \(m\) requires \(a=2\bmod4\) because each
positive power \(t^a\) has only exponents of valuation \(\nu_2(a)\).
This entire part therefore vanishes. For even \(m\) the required
\(a\) and \(x\) are odd, so all retained lower labels are odd and
at most \(h\). Each even split halves \(m-2\). With the original
exponent \(332192807\) and \(0\le\nu_2(h)\le27\), the initial
normalized \(m-2\) is between 37 and 64 modulo 128. After at most
six even splits the next split is odd and returns zero. This kills
the calculation that recursively retains **only** matching powers.
A complete recurrence must retain the contributions with unequal
leading powers through the necessary levels.

## What happens when all the other groups are included?

The entire transfer has a two-variable identity. Write
\[
 f(z)=z/(1+z)^2,\quad
 X(Q,z)=f(z)+\sum_{l\ge1}\big(f(Q^{2l}z)+f(Q^{2l}/z)\big),\qquad
 \Theta(Q,z)=\sum_{i\in\mathbb Z}Q^{i^2}z^i.
\]
Then, as formal series in \(Q\) with Laurent polynomial coefficients,
\[
 \boxed{\displaystyle
 \sum_{x\ge0} D_x(t(Q)) X(Q,z)^{-x}=\Theta(Q,z).}                  \tag{2}
\]
The coefficient of degree zero in \(1/X\) is \(z+1/z\).
Indeed the inverse is the geometric series in the positive-degree
tail times this Laurent polynomial. Each \(D_x(t(Q))\) starts in
degree at least \(x\).

To prove (2), group the entire expansion of \(P\) at index \(j\),
including every leading weight. Retain the incoming exponent on
the lower product as in (1). With \(C=2^{j-2}\) and \(E=2^j\), this gives
\[
 \frac{Y_{j-1}(q)}q =
 \sum_{x\ge0} D_x(t(q)^{CE})
                  \big(t(q) A_{j-1}^{2}\big)^{-Ex}.
\]
The left side is \(\Theta(q^{CE},q^E)\) by the definition of
\(Y_{j-1}\). The [Lambert representation](../tower.md) gives
\(t(q)A_{j-1}^2=X(q^C,q)\). Taking the \(E\)-th root proves (2)
at \(Q=z^C\). This holds for arbitrarily large powers of two \(C\).
In degree \(a\) of \(Q\) the absolute Laurent exponents are at
most \(a\). In fact each term of the positive-degree tail of
\((z+1/z)X\) has absolute Laurent exponent at most its \(Q\)
degree, and \(X^{-x}\) adds at most \(x\) to the bound.
Thus a first differing coefficient would survive specialization
for all sufficiently large \(C\), proving the full identity.
The replay independently multiplies the bivariate polynomials
through \(Q^{32}\). Only the 11 expected terms remain.

In particular, let \(R_j(z)=\sum_{h\ge0}[q^{1+2^jh}]F(q)\,z^h\).
The contribution from all choices above the cut, after the
\(2^j\)-section, is exactly
\[
 \frac{R_j(z)}{\Theta(z^C,z)}
 \sum_{x\ge0} D_x(t(z^C))X(z^C,z)^{-x} = R_j(z).
\]
This is an identity for **arbitrary input** \(F\) of positive
order, since the lower factor before taking the section is
\(F(q)/Y_{j-1}(q)\). For the complete transfer all weights on
other coefficients cancel. The coefficient of the original
index remains one. Thus collecting all these shifted requests
as linear combinations by itself recovers the original task.
A successful use of the splitting would have to exploit extra
information specific to the arithmetic of \(F\).

## Accuracy on small labels

For \(18\le m\le35\) take every odd \(1\le h\le127\) with
\(1+2^m h=17\bmod24\). Construct the transfer matrix from \(D_x\)
and the odd-square series, then compare a single split with direct
factorizations. Entries below are counts of labels.

| Exponent | Correct zero | False hit | Missed hit | Correct hit |
|---|---:|---:|---:|---:|
| Even | 92 | 74 | 17 | 15 |
| Odd | 156 | 0 | 33 | 0 |

In the even case, selecting the 89 predicted hits keeps just 15 of
32 true raw hits. A single split is unsuitable as an exclusion test.
The comparison and Laurent check took about 0.17 CPU seconds on the Mac.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_split.py
~~~
