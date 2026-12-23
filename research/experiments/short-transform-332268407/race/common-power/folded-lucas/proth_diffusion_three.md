# A common calculation through three copies at the full cutoff

The entire third contribution to the three target bits at
\(1+29\cdot2^{332192807}\) is **\((0,0,0)\)**. The first two
contributions are \((1,0,0)\) and \((0,1,0)\). A common calculation
for all three used 0.116 CPU seconds for setup and 0.352 CPU seconds
at the prize exponent. An [independent weight calculation](proth_diffusion_three_check.md)
agreed on the third contribution in all five rows below.
[Replay](proth_diffusion_three.py)

The two [matched controls](proth_diffusion_pairs.md) at 1175 and
1191 first differ at three copies. Taking the sum through three
would reject the known prime and retain the known composite.

| Exponent \(m\) | One copy | Two copies | Three copies | Combined XOR | Exact raw bit |
|---:|:---:|:---:|:---:|:---:|:---:|
| 27 | 000 | 000 | 000 | 0 | 1 |
| 93 | 001 | 001 | 101 | 0 | 1 |
| 1175 | 100 | 010 | 011 | 0 | 1 |
| 1191 | 100 | 010 | 010 | 1 | 0 |
| 332192807 | 100 | 010 | 000 | 0 | Open |

The bits are ordered by \(u=5,21,29\). The three prime controls
have base-three Proth proofs. At 1191 the prime 82,889 has
multiplicity one, since the cofactor is 35,547 modulo 82,889.
The cofactor is 2 modulo 5 and hence nonsquare. The candidate
itself is nonsquare since the prime factor occurs once. Its
[raw representation bit](proth_diffusion_sphere.md) must vanish.
Thus at all four controls the sum of the omitted terms has parity
one. The controls were chosen to challenge exactness.

## Euler parts

Write \(w(d)\) for the population count and let \(d\) run through
positive odd indices. Put \(e_d=d8^{w(d)-1}\), \(H(d)=L(d)/d\).
The target is
\[
 [x^{u2^{m-3}}]\,S(x)F(T,x),\quad
 S(x)=\sum_{s>0\ {\rm odd}}x^{2^s},\quad
 F(T,x)=\prod_d\mathcal E(Tx^{e_d})^{-H(d)} .
\]
One recovers the unrestricted bit by summing every tag degree
at the three positions. By the binary Euler product for the
[Artin–Hasse exponential](proth_diffusion_ghost.md),
\[
 \mathcal E(z)^{-H(d)}
   =\prod_{v>0\ {\rm odd}} (1+z^v)^{H(d)\mu(v)/v}
   =\prod_{\substack{v\ {\rm odd},\ r\ge0\\
                 \operatorname{bit}_r(H(d)\mu(v)/v)=1}}(1+z^{v2^r}) .
\]
The part \(j=v2^r\) is therefore available at most once per
\(d\). Every odd squarefree part is available since \(H(d)\) is
odd. In particular parts one and three are always allowed.
Part two requires bit one of \(H(d)\). By the
[scalar rule](proth_diffusion_digit_check.md) it equals the
parity of adjacent pairs of ones in \(d\) after deleting its low bit.

For a fixed partition of \(k\) into available part sizes \(j_i\)
we require
\[
            2^s+\sum_i j_i e_{d_i}=u2^{m-3}.
\]
Equal parts must use distinct \(d_i\). Order these by the first
differing bit of their \(e_{d_i}\), with a one preceding a zero
when read from the low end. The unique ordering counts each
selection once. Different part sizes may share an index.

## Turning all low columns into one rational function

A state stores which operands have started, which equal-part
neighbors are already separated, the last bit and parity for the
part-two condition, the carry, and one of three shift phases.
These phases mean an even position before the shift, an odd
position before the shift, or shift used. The desired output
bit determines whether the shift must be inserted. The transition
fails if the insertion would be illegal. The outgoing carry is
half the total rounded down after insertion.

Assign a variable \(Y_i\) to each operand. Each low zero preceding
its first one contributes \(Y_i\). Its first one has weight one
and every subsequent one contributes \(Y_i^{-3}\). Taking the
constant term in each \(Y_i\) enforces exactly
\(\nu_2(e_{d_i})=3(w(d_i)-1)\). All high bits must finish with
zero carry, every operand started, every required separation
observed, and the shift used.

Let \(M\) be the Laurent-polynomial matrix for a zero target
column and \(V_u\) the vector from the at most five remaining
bits of \(u\) and the final tests. Write \(X\) for a column
counter. For initial state \(s_0\) the answer for this partition is
\[
 [X^{m-3}Y_1^0\cdots Y_r^0]\,
             \mathbf e_{s_0}^{\mathsf T}(I+XM)^{-1}V_u .
\]
The implementation eliminates the strongly connected blocks of
the transition graph in reverse topological order. It computes each
inverse by a determinant and adjugate and keeps separate fractions
when their denominators differ. Over the binary field this needs
only symmetric difference and addition of exponent vectors.

For each denominator factor \(D\) with multiplicity \(a\), multiply
numerator and denominator by \(D^{a\bmod 2}\). The denominator is
now a square. Keep numerator monomials of even \(Y\) degrees and
the requested parity in \(X\), then floor-halve each degree.
Frobenius gives the next denominator exponent \(\lceil a/2\rceil\).
The replay matches parity classes before multiplying the numerators.
Every denominator starts with one at \(X=0\), so when the requested
index reaches zero only the numerator constant terms remain.

The integer encoding uses four signed base-1024 digits for \(X\)
and the \(Y_i\), with the output label stored above these digits.
Each term before sectioning uses at most 29 matrix entries on a
chain of disjoint blocks and five top digits. Each coordinate has
absolute value at most \(3(29+5)=102\). Each denominator product
has bound \(3\cdot29=87\). A section raises the intermediate bound
to at most 189 before halving. Adding 512 per coordinate before
testing parity and halving prevents any borrow between digits.

## Size and tests

| Parts | States | Fractions | Numerator monomials across labels |
|---|---:|---:|---:|
| 1 | 3 | 2 | 10 |
| 1, 1 | 11 | 10 | 466 |
| 2 | 8 | 2 | 6 |
| 1, 1, 1 | 29 | 46 | 47,036 |
| 1, 2 | 25 | 10 | 1,808 |
| 3 | 4 | 2 | 5 |

At the prize exponent the three partitions of three contribute
000, 100 and 100 respectively. All 126 comparisons with direct
tagged multiplication passed at \(m=5,\ldots,18\), including even
exponents. The independent method groups by matching weights and
used 72 additional direct checks of its component sums.

A [count of nonzero partitions](proth_diffusion_partitions.md)
rules out explicit partition enumeration for the full sum. A
[separate test of uniform recurrences](proth_diffusion_tag_edge.md)
checks the complete tagged rows at smaller sizes. The raw parity
still requires all contributions and a primality proof still
requires the primitive condition or a direct Proth verification.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_three.py
~~~

The complete run used one low-priority local CPU thread,
1.5796 CPU seconds in the script, 1.68 seconds elapsed and
66,519,040 bytes peak resident memory. GPU and Colab use was zero.
