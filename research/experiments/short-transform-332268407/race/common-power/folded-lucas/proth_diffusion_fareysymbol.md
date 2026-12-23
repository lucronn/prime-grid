# A modular symbol for doubling the square orientation

In the [short-vector calculation](proth_diffusion_fareyshort.md) let
\[
       F(w,t)=\Phi_1(w,16t),\qquad
       F(w,t)\mathbin{\oplus}F(w,2t)=\delta(w,t)\,\mathtt{ff}
\]
for odd \(w>0\) and \(\gcd(w,t)=1\). The difference is always
either the zero mask or the all-ones mask. For \(w>1\) it obeys
\[
 \boxed{\quad F(w,t)=F(w,(16t)^{-1}),\qquad
          \delta(w,t)=\delta(w,(32t)^{-1})\quad}                 \tag{1}
\]
where the inverses are modulo \(w\). If \(32t^2\equiv\pm1\bmod w\)
then \(\delta(w,t)=0\).

The symbol \(\delta\) is additive on \(\Gamma_0(32)\). A single
Euclidean traversal with 48 states computes it. On the paired short
slopes, rounding to cancel whole intervals of first coordinates leaves
at most \(31\pi/400+o(1)\), about 24.35%, of the orientation pairs
to evaluate. Inversion cancels further pairs. The moving interval
with zero second coefficient in the strict count is a separate
contribution. [Replay](proth_diffusion_fareysymbol.py)

## The level 16 character

Write \(G_n=\Gamma_0(n)\) for the integral determinant-one matrices
whose bottom left entry is divisible by \(n\). For
\(A=\left(\begin{smallmatrix}a&b\\16t&d\end{smallmatrix}\right)
\in G_{16}\) put \(F(A)=F(|a|,t)\). The orientation is invariant
under either coordinate sign, by reflecting the off-diagonal entry
of its quadratic form. It uses \(t\) only modulo \(a\) by the
[shear identity](proth_diffusion_fareyshort.md).

Let \(R_s\) multiply the odd residue labels of a mask by \(s\)
up to sign. For \(A,B\in G_{16}\) one has
\[
                 F(AB)=F(A)\oplus R_{d^2} F(B).                 \tag{2}
\]
Indeed transform the path to the first column of \(B\) by \(A\).
In the short-vector edge rule the half-second coordinates \(c,f\)
of consecutive columns become \(dc+8t,df+8t\bmod16\) because
their first coordinates are odd. The common shift leaves the four
edge terms unchanged. At \(p=1\) each term is the absolute residue
bit of \(o^2-e^2\), so the multiplication by \(d\) rescales all
labels by \(d^2\). Add the path to the first column of \(A\)
to obtain (2).

Use the two bits
\[
 \chi(a)=[a\equiv\pm3\bmod8],\qquad
 \pi(a)=[a\equiv\pm5,\pm7\bmod16].
\]
They are the low two bits of the exponent of 3 modulo 16 up to sign.
In particular
\(\pi(ab)=\pi(a)+\pi(b)+\chi(a)\chi(b)\) modulo two.
For odd \(a\), \(R_{a^2}\mathtt{3c}=\mathtt{3c}\oplus
\chi(a)\mathtt{ff}\), and \(\chi(d)=\chi(a)\) in (2).
There is a binary additive character \(\alpha\) of \(G_{16}\) with
\[
 F(A)=\chi(a)\mathtt{3c}
             \oplus\big(\pi(a)+\alpha(A)\big)\mathtt{ff}.       \tag{3}
\]

Here is a finite verification with the generation argument.
Use \(S=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\),
\(T=\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)\).
For \(n=16,32\) use the following representatives of
\(G_n\backslash\mathrm{SL}_2(\mathbb Z)\):
\[
 R_c=\begin{pmatrix}1&0\\c&1\end{pmatrix}\quad(0\le c<n),
 \qquad Q_d=\begin{pmatrix}0&-1\\1&d\end{pmatrix}
                  \quad(0\le d<n,\ 2\mid d).
\]
Two matrices have the same coset exactly when their bottom rows
are proportional by a unit modulo \(n\), as is seen by multiplying
by the inverse of one matrix. Normalize the last entry to one
when odd, otherwise the first. For each representative \(R\)
and letter \(L=S,T\), let \(R'\) represent \(RL\).
The elements \(H=RL(R')^{-1}\) generate \(G_n\). Indeed any
word in \(S,T\) and their inverses representing an element of
\(G_n\) starts and ends at the identity representative. The
intermediate representatives telescope, and reversed steps give
inverse generators. The Euclidean algorithm gives such a word.

At \(n=16\) there are 34 distinct generators. For each
\(H=(a,b;16t,d)\) the replay checks
\[
 F(H)\oplus\chi(a)\mathtt{3c}\in\{\mathtt{00},\mathtt{ff}\},
 \qquad F(|a|,t)=F(|a|,b).
\]
An independent check enumerates the forms of determinant minus
one directly. Orient the first coefficient \(I>0\) odd and
write \(e=16|t|\). A sign reversal is equivalent to
\[
      s^2\equiv1\bmod I,\qquad \bigl|I\cdot|a|+se\bigr|<e .
\]
The negative odd value at the endpoint
implies \(I\le e^2\), and equality is impossible. At \(e=0\)
there is no reversal. This gives a finite check for both \(t,b\).

The first generator check extends by (2), including inverses.
Substitution of the carry rule for \(\pi\) gives (3) with
\(\alpha(AB)=\alpha(A)+\alpha(B)\). The map
\[
        J(a,b;16t,d)=(a,t;16b,d)
\]
reverses multiplication. It is inversion conjugated by
\(\left(\begin{smallmatrix}0&-1\\16&0\end{smallmatrix}\right)\).
The second generator check gives \(\alpha(JH)=\alpha(H)\), which
extends by additivity to every \(A\). Since \(16tb\equiv-1\bmod a\),
sign invariance gives the first identity in (1). Applying it at
\(t\) and \(2t\) gives the second and also the fixed-class vanishing.

## One traversal for the difference

On \(G_{32}\), the two maps
\[
 (a,b;32t,d)\longmapsto(a,b;32t,d),\quad(a,2b;16t,d)
\]
are homomorphisms into \(G_{16}\). The \(\chi,\pi\) terms in
(3) cancel. The sum of the two pulled-back characters is
\(\delta(|a|,t)\).

At \(n=32\) write
\(\mathcal E=\{4,6,8,12,18,22,24,26\}\) and
\(\mathcal O=\{v+1:v\in\mathcal E\}\).
The following entries are the bit of \(RL(R')^{-1}\), verified
by substituting into the orientation formula for all 96 cases.

| Current state | \(L=T\) | \(L=S\) |
|---|---|---|
| \(R_c\) | \(c\in\mathcal E\cup\mathcal O\) | \(c\in\mathcal O\) |
| \(Q_d\) | \(d\in\mathcal E\) | 0 |

Start at \(R_0\). Decompose the first column \((a,c)=(w,32t)\)
by stripping \(T^qS\) on the left, which changes it to
\((c,qc-a)\). Choose \(q\) nearest to \(a/c\) until the bottom
entry vanishes. The residual upper triangular matrix contributes
zero. Each block of 32 copies of \(T\) returns to the same state
and has zero XOR, as verified on all states. Thus evaluate
\(T^{q\bmod32}S\) for each quotient, including negative quotients.

## Summing over first coordinates

In the paired family, fix odd \(j\) and \(w\), set \(X=\sqrt{P/\sqrt7}\),
and put \(A_j=2^{j+1},\ U=\sqrt{X^2-A_j^2 w^2}\).
For every eligible odd \(0<u<U\) coprime to \(w\) the two
orientations use \(2t,t\) where
\[
                         t=2^{h-j-4}/u\bmod w .
\]
For \(j\ge3\) the norms agree modulo 32 so the selected orientation
bit changes by \(\delta(w,t)\). For \(j=1\), \(u\equiv\pm1\bmod8\)
and the norms are respectively \(5,21\) and \(17,1\bmod32\).
All four absolute inverse labels lie outside \(\mathtt{3c}\),
so the same conclusion follows from (3).

For \(w>1\), in each interval \(mw<u<(m+1)w\) the odd \(u\)
coprime to \(w\) represent each unit up to sign once. On these
classes the map to \(t\) is a permutation, as is multiplication
by two. Thus the XOR of \(F(w,t)\oplus F(w,2t)\) is zero.
For \(j=1\) use intervals of width \(4w\). In \(0<u<8w\),
the two allowed residues modulo eight give four representatives
of each sign class by the Chinese remainder theorem. Reflection
at \(4w\) divides these equally. Both halves and all their
translates by \(8w\) therefore cancel. For \(w=1\) the orientation
vanishes individually.

Round the cutoff to the nearest such block boundary. The residual
number of candidates before gcd filtering is at most \(w/4+1\)
for \(j\ge3\) and \(w/2+2\) for \(j=1\). Sum over odd
\(w<X/A_j\) using the sum of the first \(r\) odd integers, \(r^2\).
The bound is
\[
 \frac{X^2}{128}+
 \frac{X^2}{16}\sum_{j=3,5,\ldots}4^{-(j+1)}+O(X+\log X)
 =\frac{31X^2}{3840}+O(X+\log X).
\]
The [paired count](proth_diffusion_fareyshort.md) has
\(5X^2/(48\pi)\) pairs to leading order. The ratio bound follows.
In the residual set cancel duplicate sign classes and any two
related by the involution \(t\mapsto(32t)^{-1}\), including each
fixed class by (1). On \(u\) the involution is
\(u\mapsto2^{2h-2j-3}/u\bmod w\).

## Limits of endpoint residue and Jacobi tests

For every fixed modulus \(M\), even the two residues \(w,t\bmod M\)
and both ordinary Jacobi symbols of \(w,t\) together fail to
determine \(\delta\). Choose a prime \(s>\max(M,7)\) and put
\[
                w=(2^{2s}+2^s+1)/7,\qquad N=(w+1)/8 .
\]
The division is exact since 2 has order three modulo seven.
The numerator has a single factor of seven by expanding
\(8^s-1\) and removing \(2^s-1\). Every prime dividing \(w\)
has order of two equal to \(3s\). An order dividing \(s\)
would force the prime to divide three, and order three would
force seven. Thus \(w\) is coprime to \(M\), \(2^{3s}=1\bmod w\),
and \(w=7\bmod16\).

The matrix \(V=(-7,2;-32,9)\) has \(\delta(V)=1\) by direct
evaluation. Since \((V-I)^2=0\), the first column of \(V^N\)
is \((-w,-32N)\). The odd \(N\) gives \(\delta(w,N)=1\).
The \(3s\) differences on the doubling orbit of \(N\) telescope
to zero, so at least one, say at \(2^bN\), is zero. Choose
positive \(t,t'\) congruent respectively to \(N,2^bN\bmod w\)
and both one modulo \(4M\). The symbols with denominator \(w\)
agree because \((2/w)=1\), and reciprocity gives the other equality.

At the actual height take \(j=3,\ w=7,\ B=41\,524\,096\)
and \(u=1+4\cdot2^B,\ u'=1+5\cdot2^B\).
Both larger norms are below \(2^{2B+7}<2^{h-1}<P/\sqrt7\).
The \(u\)'s agree in all \(B\) low bits and reduce to 2 and 4
modulo seven. Both Jacobi symbols agree in each direction.
Their orientation arguments are \(1,4\bmod7\), giving bits
one and zero. This witnesses the limitation for the orientation
component at this height.

## Checks and cost

The scalar traversal and both inversion relations agreed with
the original paths on 1,850 unit inputs. The rounded intervals
and involution matched the original selected bits for every
\((j,w)\) in the following direct checks.

| \(h\) | Pairs | Rounded candidates after gcd | After inversion | XOR |
|---:|---:|---:|---:|---:|
| 7 | 2 | 0 | 0 | 0 |
| 10 | 27 | 1 | 0 | 0 |
| 13 | 208 | 25 | 7 | 1 |
| 16 | 1,635 | 170 | 74 | 0 |

The low-priority single-thread replay used 0.0376 internal CPU
seconds, 0.34 seconds elapsed and 40,976,384 bytes peak resident
memory. Pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareysymbol.py
~~~
