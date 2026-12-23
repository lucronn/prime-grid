# Square factors reduce the fifth window to 125 parity questions

For the [147-band formula](proth_diffusion_wide.md), keep its 101
prime witnesses and put \(L=166096401\). At \(j=5\), the 166 labels
left by the original tests reduce to **125**. They use the integers
\(1+C2^{166096402}\) for 61 values of \(C\) and
\(9+C2^{166096402}\) for 64 values. The replay prints both lists.
An exact bound below excludes further cancellation by any product
of distinct normalized labels being a square.
[Replay](proth_diffusion_squares.py)

## Primitive labels

Let \(R(N)\) denote the parity of positive odd/even two-square
representations of \(N\). For the [window labels](proth_diffusion_windows.md)
write \(E=L+6-j\), \(1\le a\le15\) odd, \(0<c<2^{E-4}\).
Put \(g=\gcd(a,c),\ A=a/g,\ C=c/g\). Then
\[
 R(a^2+ac\,2^E)=
 \begin{cases}
 R(A+C2^E),& A=1\ \text{or}\ 9,\\
 0,&\text{otherwise}.
 \end{cases}
\]

For nonsquare \(N\equiv1\bmod8\), the two-square divisor formula
gives \(R(N)=1\) precisely when there is a single prime \(p\)
of odd valuation, with \(p\equiv1\bmod8\) and
\(\nu_p(N)\equiv1\bmod4\). Indeed an odd valuation at a prime
congruent to three modulo four prevents any representation.
Otherwise the parity is that of
\(\frac12\prod_{p\equiv1\bmod4}(1+\nu_p(N))\).
The congruence modulo eight then follows because odd squares
are one modulo eight.

Here \(N=g^2 A B\), with \(B=A+C2^E\) coprime to \(A\).
If \(A\) is nonsquare, some prime at most 15 has odd valuation
in \(N\). Every such prime differs from one modulo eight, forcing
zero. Otherwise \(A=1\) or 9, and \(B\) is nonsquare. Indeed a
square root \(w\) would satisfy
\(w\equiv\pm\sqrt A\bmod 2^{E-1}\), by the valuations of
\(w-\sqrt A\) and \(w+\sqrt A\). The size bound gives
\(\sqrt A<w<2^{E-1}-\sqrt A\), impossible.
Now multiplying \(B\) by \((g\sqrt A)^2\) preserves all valuation
parities. The only prime whose exact valuation could matter for
an odd answer is one modulo eight, hence greater than 15 and
coprime to \(g\sqrt A\).

Use \((A,C)\) as the normalized key and XOR equal keys. For
example, \((1,37),(3,111),(5,185),(7,259),(11,407),(13,481)\)
all give the same integer after normalization and cancel.
The 166 labels map to 142 keys, of which 130 occur oddly.
Reapplying the original rules after removing the square factors
settles \(A=1,\ C=22,36,76,196\). The extra valuation rule also
settles \(C=406\), since five has valuation three in
\(1+406\cdot2^{166096402}\). All five use the existing prime list.

## Effect on the joint linear system

At cap 64 apply the normalization to each label's full binary
linear form before imposing the zero-coefficient equations.
Use the original 77 primes at \(j=3\) throughout.
The [fourth-window obstruction](proth_diffusion_limit4.md) with
those same 77 primes persists. With the additional 24 fourth-window
primes the simultaneous cancellation remains feasible.

| Split and witness count | Original pending | After normalization | With valuation test |
|---|---:|---:|---:|
| 3, 77 primes | 18 | 15 | 15 |
| 4, 77 primes | 155 | 110 | 109 |
| 4, 101 primes | 97 | 85 | 84 |

The rank after split three drops from 784 to 781. The joint
rank in all three calculations is 816 using the original list
and 815 using the expanded list. The replay checks inclusion
of row spaces by binary elimination. With equal dimensions this
proves equality of the full joint solution spaces.

## Independence modulo squares

This bound applies before any prime-witness tests. Choose \(r\)
distinct normalized pairs \((A_i,C_i)\), \(A_i\in\{1,9\}\),
\(\gcd(A_i,C_i)=1,\ 1\le C_i\le2^b,\ b\ge4\). For \(r\ge1\),
\[
 \boxed{E>(b+15)r+4\quad\Longrightarrow\quad
 \prod_{i=1}^r (A_i+C_i2^E)\ \text{is nonsquare}.}
\]
At \(j=5\) all possible labels through band cap 64 have
\(C\le2048\). The bound covers the entire set of
\(2\cdot2048-\lfloor2048/3\rfloor=3414\) primitive keys.
In fact the replay verifies the inequality for the full set at
each \(3\le j\le10\), using \(b=2j+1\) since
\(c\le64\cdot2^{2j-5}\). Thus even the product of a nonempty
subset of the remaining 125 integers cannot be a square.
This rules out square-ratio coincidences and more general
multiplicative dependencies modulo squares.

To prove the bound, take
\[
 P(z)=\prod_i(A_i+C_i z),\qquad
 m=\lfloor r/2\rfloor,\quad D=36^m,\quad
 Q(z)=D\,[\sqrt{P(z)}]_{\le m}.
\]
Choose the formal root with positive constant term. For \(h\ge1\),
\(\binom{1/2}{h}=(-1)^{h-1}\operatorname{Cat}_{h-1}/2^{2h-1}\).
Consequently each degree \(h\) term in
\((1+C_i z/A_i)^{1/2}\) has denominator dividing \(36^h\).
Thus \(Q\) has integer coefficients and
\(z^{m+1}\mid D^2P-Q^2\).

Let \(\|\cdot\|_1\) denote the sum of absolute coefficients.
There are \(\binom{r+m}{m}\le2^{r+m}\) tuples of degrees of
total at most \(m\). Since each binomial coefficient has
absolute value at most one,
\[
 \|Q\|_1\le D\,3^r\,2^{r+m}\,2^{bm}
       \le 2^{(b+13)r/2},\qquad
 D^2\|P\|_1\le2^{(b+7)r}.
\]
Suppose \(P(2^E)=y^2\). Then
\[
  2^{E(m+1)}\mid (Dy-Q(2^E))(Dy+Q(2^E)).
\]
Both \(Dy\) and \(Q(2^E)\) have valuation \(2m\), since
\(y,\sqrt{P(0)}\) are odd and \(E>2m\). If both factors
are nonzero the smaller valuation is \(2m+1\), so the other
is at least \(E(m+1)-2m-1\). But each absolute value is at most
\(2^{(b+13)r/2+Er/2+1}\), strictly below
\(2^{E(m+1)-2m-1}\) by hypothesis. One factor therefore vanishes.

Finally \(\|D^2P-Q^2\|_1\le2^{(b+13)r+1}<2^E\). An integer
polynomial with this bound that vanishes at \(2^E\) is the zero
polynomial, by reducing successively modulo \(2^E\) and dividing
by the variable. Thus \(D^2P=Q^2\), impossible because \(P\)
has distinct simple rational roots by coprimality.

## Scope of residue tests

Any fixed collection of coprime residue tests, including Jacobi
symbols with fixed odd denominators, admits both parities among
unrestricted positive integers. Combine their moduli with eight
into \(M\). For a surviving residue \(B\equiv1\bmod8\) coprime to
\(M\), Dirichlet's theorem gives distinct primes
\(p\equiv B,\ q\equiv1\bmod M\). Then \(p,pq\) agree on all tests
and give \(R(p)=1,\ R(pq)=0\). Tests exploiting the specific
coefficient and exponent structure or additional factors can
supply more information.

The low-priority single-thread replay used 0.9744 internal CPU
seconds, 2.01 elapsed seconds and 57,901,056 bytes peak resident
memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_squares.py
~~~
