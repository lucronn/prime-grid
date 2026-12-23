# What the logarithmic derivative saves on the mark-and-edge product

The [overlap calculation](proth_diffusion_overlap.md) keeps first
terms from the two- and three-bit factors. Allow every degree and
every overlap in that calculation, and work in characteristic two.
Write
\[
 G=x^3 D(x) H(x)^8,\quad
 D(x)=\prod_{i\ge1}(1+x^{1+2^i}),\quad
 H(x)=\prod_{1\le i<j}(1+x^{1+2^i+2^j}).
\]
The desired coefficients of this product are at \(u2^P\) for
\(P=332192801,\ 1\le u<2^{28}\). All the marks can be summed
before starting on the edges. The contribution using marks alone
is one at the first eligible multiplier, 29.

A separate bound concerns attempts to represent the **whole
prefix** by an algebraic series. No nonzero polynomial in \(x,G\)
of degree at most **16,777,216** in \(G\) and at most
**\(2^{16,777,150}\)** in \(x\) can vanish through degree
\(2^P-1\). The proof uses a finite matrix of sections of the
logarithmic derivative. The single progression \(u2^P\) has an
especially simple derivative section, so the matrix bound leaves
direct extraction on that progression open.
[Replay](proth_diffusion_logsection.py)

## Exact zero-residue identities

Let \(C\) keep the even powers of \(x\) and halve their exponents.
For \(d_i=2^i+1\) set
\[
 L=1+xG'/G=\sum_{i\ge1}\frac{x^{d_i}}{1+x^{d_i}}.
\]
The derivative of \(H^8\) vanishes and the initial \(x^3\)
contributes one to \(xG'/G\). As all \(d_i\) are odd,
\(C^P L=L\) for every \(P\). The exact first step for \(G\)
is \((CG)^2=G+xG'=GL\). The derivative alone loses all the
edges. Indeed replacing \(H\) by any other unit gives the same
\(L\). At \(u=5,21,29\), its three coefficients are \(1,1,0\).

For the product itself let \(w(n)\) count the one bits and
\(e_j(x)=\sum_{w(n)=j}x^n\). Mark subsets have unique binary
labels \(n\), giving \(D(x)=\sum_{n\ge0}x^{2n+w(n)}\).
Writing \(n=4v+r\) gives the four possible exponents
\(8v+w(v)+c\) in \(x^3 D\), with \(c=3,6,8,11\). Consequently
\[
 C^3G=H(x)\sum_{a\ge0}x^{a+1}
    \left(e_{8a}+e_{8a+2}+(1+x)e_{8a+5}\right).           \tag{1}
\]
Here every combination of marks and edges is allowed. The
multiplication by the [pair series](proth_diffusion_cyclic.md)
and the remaining sections still need evaluation.

When the empty edge set is used, an exact shortcut covers every
target. With \(r=w(n)\) the equation \(3+2n+r=u2^P\) requires
odd \(r\) and \(n=u2^{P-1}-(3+r)/2\). Since
\(r\le P+28\), complementing the low \(P-1\) bits gives
\[
             r+w((r+1)/2)=P-1+w(u-1).
\]
Conversely each such \(r\) in range gives precisely one \(n\).
The extra weight on the left is at most 29, leaving at most
30 consecutive values to inspect. The coefficient is the parity
of the number of solutions. It is one in the classes
\[
 w(u-1)\in\{1,4,5,8,10,12,13,15,17,20,21,24,26\}.
\]
For \(u=5,21,29\) the resulting bits are \(1,0,0\). These
are the three positions combined at multiplier 29 by the
[final theta substitution](proth_diffusion_overlap.md).

## Rank on a finite prefix

Write \(l(v)=[x^v]L\) for \(v>0\). It is the parity of the
number of \(d_j\) dividing \(v\). At stride \(Q=2^s\) form
rows \((l(Qn+r))_n\), using a common range of positive \(n\).
Allow signed offsets \(|r|<Q\). We use two sets of parameters.

| \(i\) | cutoff \(J\) | stride exponent \(s\) | input prefix length |
|---:|---:|---:|---:|
| 67,108,864 | 201,326,590 | 67,108,864 | \(2^{268435494}\) |
| 110,730,869 | 221,461,802 | 110,730,868 | \(2^{332192710}\) |

In the first row, **any** set of at most \(2^{33554430}\) offsets
distinct modulo \(2^i+1\) has independent rows. In the second,
the \(Q\) offsets \(0,\ldots,Q-1\) have rank greater than
\((1-2^{-31})2^{110730868}\). In particular any linear
representation that decodes all these section rows from a common
space of sequences needs at least that dimension. The ranks hold
over every field of characteristic two.

### Eliminating the shorter periods

Set \(B=2^i+1,\ g=J/2\). Pair \(j\) with \(J+1-j\) for
\(1\le j\le g\). For each pair let \(h_j\) be the product of
its two periods \(d_j,d_{J+1-j}\), omitting \(B\) wherever it
occurs. For the forward shift \(Ef(n)=f(n+1)\), apply
\[
                     A=\prod_{j=1}^{g}(1+E^{h_j})
\]
to every row. Each summand in \(l\) with index at most \(J\),
except \(i\), is killed by one factor. This operation uses the
same linear combination of columns in every row, so it cannot
increase the original rank. The largest shift is bounded by
\(\sum h_j<g2^{J+3}<2^{J+30}\).

The surviving term for an offset \(r\) was a single one per
\(B\)-block at \(n=-r/Q\bmod B\) before applying \(A\).
On \(B\)-periodic words the kernel of \(A\) consists of constant
words in the first case, and is contained in the 3-periodic words
in the second. To see this, \(X^B-1\) is squarefree, so every
frequency killed by \(A\) has order dividing some \(\gcd(B,h_j)\).

* For \(i=2^{26}\), if a nontrivial odd divisor of \(B\) also
  divides \(2^k+1\), then 2 has order \(2i\) modulo that divisor.
  Therefore \(k=i\bmod 2i\). The only such index through \(J<3i\)
  is \(i\) itself.
* The second \(i\) is an odd prime greater than three. For
  \(1\le k<3i,\ k\ne i,2i\), any common divisor of \(B,d_k\)
  forces the order of 2 to divide \(2\gcd(i,k)=2\), hence
  divides three. At \(k=2i\) there is no common factor. Also
  \(9\nmid B\) since \(i\ne3\bmod6\), so the paired products
  retain the same bound on the gcd.

A combination of the first set of unit words misses some
positions since the number of offsets is less than \(B\).
For the second set, permute positions by \(n\mapsto-Qn\bmod B\).
A 3-periodic word remains 3-periodic, while the combination is
supported on \([0,Q)\), leaving at least three consecutive
positions zero. Thus in either case the filtered unit words are
independent on **every** block of \(B\) consecutive positions.

### Bounding the effect of longer periods

Use \(T=B\,2^{J-i+36}\) samples starting at \(n=1\), including
the extra forward shifts in the input window. Every argument
is positive and below \(2^{s+J+40}\), the prefix length in the
table. At each translate a summand with \(k>J\) occurs at most
\(T/d_k+1\) times per row, since \(Q\) is invertible modulo
\(d_k\). There are fewer than \(P\) possible indices. Even if
every one of the \(2^g\) translates contributes, the number
of changed cells per row is at most
\(2^g(T2^{-J}+P)\). Averaging over the \(T/B\) blocks, this is
at most
\[
  2^{i-g}\left(1+2^{-i}+P\,2^{-36}\right)<2^{i-g+1}
                                                              \tag{2}
\]
per row per block.

For the first parameter set the right side is \(2^{-33554430}\).
The average across all chosen rows is less than one changed cell
per block, so an entire block is intact. For the second set the
average is less than \(Q2^{-31}\) cells per block. Some block
loses at most that many units of rank, since changing one matrix
entry costs at most one. This proves both finite claims.

## Polynomial recurrences on the derivative

Let \(k=\overline{\mathbf F}_2\). There is no nontrivial relation
\[
 p_*(x)+\sum_{j=0}^{s}p_j(x)L(x^{2^j})=0
                           \pmod{x^{2^{268435494}}},          \tag{3}
\]
where \(s=67108864\) and all polynomials over \(k\) have degree
less than \(2^{33554430}\). Here a nontrivial relation has at
least one nonzero \(p_j\).

Use the first parameter set. Read exponents \(Qn+r\) for
\(0\le r<Q\) on its common range of \(n\). The term \(p_*\)
drops out. For a monomial index \(v\) of the other polynomials,
the sequence multiplying its scalar coefficients is
\(l(Qn+r-v)\) whenever \(2^j\mid r-v\), by \(CL=L\).
Otherwise that monomial gives zero. Thus the multiplier of
this sequence in (3) is
\[
                 \sum_{0\le j\le s,\ 2^j\mid r-v}[x^v]p_j.
\]
The offsets \(r-v\) are distinct modulo \(B\) as \(v\) varies,
and the first rank bound makes every multiplier zero. Taking
\(r=v+2^a\bmod Q\) for \(0\le a<s\) gives each partial sum
through \(a\). Taking \(r=v\) gives the full sum. Subtraction
forces all coefficients of all \(p_j\) to vanish.

## Passing from \(G\) to its derivative without losing the prefix

Suppose a nonzero polynomial as in the opening bound vanishes
at \(G\) modulo \(x^{2^P}\). It has fewer than
\(2^{16777151}\) irreducible factors over \(k\), counted with
multiplicity, by the bound on total degree. One such factor
\(R(x,y)\) has
\[
   R(x,G)=0\bmod x^N,\qquad N=2^{315415650}.
\]
Let \(h=\deg_x R\le2^{16777150}\) and
\(d=\deg_y R\le2^{24}\). A factor depending just on \(x\)
cannot have such high order, and \(R=y\) has order three.

If \(R_y=0\), then \(R_x\ne0\) since \(k\) is perfect and \(R\)
is irreducible. Differentiating shows \(R_x(x,G)=0\bmod x^{N-1}\).
But the nonzero resultant in \(y\) of \(R,R_x\) has \(x\)-degree
at most \(2dh\). It is a polynomial combination of them, giving
a contradiction. We may thus set
\[
                V=yR_y,\qquad U=V+xR_x .
\]
Since \(R\) divides neither \(y\) nor \(R_y\), the same resultant
bound with \(V\) gives \(\operatorname{ord}_x V(x,G)\le2dh\).
The logarithmic derivative identity yields
\(V(x,G)L=U(x,G)\bmod x^N\), by applying \(x\,d/dx\) to the
original congruence.

To eliminate \(G\), set \(q_0=2^d\). Reduce the \(d+1\) polynomials
\[
     U^{2^j}V^{q_0-2^j},\qquad 0\le j\le d
\]
modulo \(R\) in \(y\), after multiplying them all by the same
power \(q_0d\) of the leading coefficient of \(R\) in \(y\).
Indeed the initial degrees are at most \(q_0h,q_0d\) in \(x,y\).
Each elimination of the highest \(y\) term needs one leading
coefficient factor and increases the \(x\)-degree by at most \(h\).
Pad unused steps with that same multiplication. The \(d\) remaining
coefficient rows have \(x\)-degree at most \((d+1)q_0h\).
Taking minors of a maximal independent set of columns and one
more gives a nonzero dependence with polynomial coefficients
of degree at most \(d(d+1)q_0h\). The common multiplier can be
cancelled modulo \(R\) since \(R\) is irreducible and \(d>0\).

Evaluate at \(G\). The dependence gives
\[
 V(x,G)^{q_0}\sum_{j=0}^d p_j(x)L^{2^j}=0\bmod x^N .
\]
The coefficients of \(L\) are binary, so
\(L^{2^j}=L(x^{2^j})\). Removing the power of \(V\) loses at
most \(2dhq_0\le2^{33554391}\) places. The coefficient degrees
are less than \(2^{33554415}\), and the remaining precision exceeds
\(2^{268435494}\). This contradicts (3) and proves the stated
finite polynomial bound.

The rank argument also proves transcendence for the infinite
series. In the first parameter set let \(i\) run through
sufficiently large powers of two with \(J=3i-2,\ s=i\).
Use \(T=B2^{J-i+c}\) for \(c=8+\operatorname{bitlength}(i)\).
The largest shift is still below \(T\), the argument lengths
are at most \(s+J+c+4<8i\) bits, and in (2) the term
\(P2^{-36}\) can be replaced by \(8i\,2^{-c}\). Thus the
allowed recurrence orders and coefficient degrees in (3) both
grow without bound. An algebraic \(L\) would give a dependence
among sufficiently many Frobenius powers over \(k(x)\).
An algebraic \(G\) would give one by the same elimination above.
This also excludes fixed finite binary automata for the entire
coefficient sequences, since a finite set of section sequences
gives a polynomial system \(f_i=f_{a(i)}^2+x f_{b(i)}^2\)
with identity Jacobian, hence algebraic coordinates.

The result applies to polynomial contact in the ordinary \(x\)
coordinate and to the specified joint section tables. In
particular the unrestricted leading product \(G\) still omits
the [higher terms and other factors](proth_diffusion_ghost.md)
of the full prime test.

## Checks

The replay verifies the derivative identity through degree
8,191 and (1) through degree 1,023, plus 247 mark-only coefficients
by direct expansion. For \(i=4,J=6\) and \(i=5,J=12\) it
constructs all shifted period words and applies every forward
difference. The selected period alone gives full rank on each
of 128 blocks in each test. The full filtered arrays retained
ranks 8 and 16 across the sampled ranges, with 1,917 and 1,015
cells changed by the respective tails. At the two large sizes
the replay checks the integer bounds and verifies primality of
110,730,869 by trial division. The large ranks follow from the
argument above. One low-priority M4 thread used 0.0129 CPU seconds
inside the script, 0.65 seconds elapsed, and 35,307,520 bytes peak
resident memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_logsection.py
~~~
