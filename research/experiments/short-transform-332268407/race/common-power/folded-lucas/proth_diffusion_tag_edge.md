# Uniform tag recurrences with every factor included

At \(m=13\) the actual label-29 output has **14,820 nonzero
tag coefficients**, up to degree 29,688. Across four small
exponents the simultaneous binary inputs \((m,k)\) already
require at least **1,840 states** reading the most significant
bits first, **5,158 states** reading the least significant bits
first, or **359 dimensions** for a linear representation over
the binary field in either direction.

Replacing binary \(m\) by the binary scale \(2^{m-3}\) rules
out finite automata entirely. The two-copy contribution suffices
to prove this. For binary \(m\), an asymptotic exclusion at
the three fixed labels remains conditional on a column rank
criterion below. All calculations keep the original weights
and all factors switched on. [Replay](proth_diffusion_tag_edge.py)

## What the bits encode

Use the [tagged product](proth_diffusion_alias.md), with
\(e_d=d\,8^{w(d)-1}\), \(H(d)=L(d)/d\) and \(d\) odd. Write
\[
 \begin{aligned}
 S(x)&=\sum_{s\ge1\ {\rm odd}}x^{2^s},\\
 P_u(m,T)&=[x^{u2^{m-3}}]\,S(x)
              \prod_{d\ {\rm odd}}\mathcal E(Tx^{e_d})^{-H(d)},\\
 a_U(m,k)&=[T^k]\sum_{u\in U}P_u(m,T).
 \end{aligned}
\]
The sets \(U\) are the three singletons \(5,21,29\), or all
three together for the terminal XOR. Each row is a polynomial
of degree at most \(\max(U)2^{m-3}-2\). For binary parallel
inputs, pad the shorter input with leading zeros to the length
of the longer. A linear representation of dimension \(b\) uses
one fixed \(b\times b\) binary matrix per input symbol and a
fixed linear readout.

## The scale input already fails at two copies

For fixed \(k\), a finite automaton reading
\((2^{m-3},k)\) would give eventually periodic answers in \(m\).
After a fixed first and last part the input simply repeats the
symbol \((0,0)\). The same argument covers one transition per
unit increase of \(m\) and a fixed label.

Take \(k=2\). The [two-copy interval calculation](proth_diffusion_pair_check.md)
makes the following table valid for every \(n\ge12\) divisible
by four, with \(D=2^n\). The lower interval is
\([D+128,5D/4-128]\) and the upper interval is
\([5D/4+128,2D-128]\). Entries give \(5,21,29\) and their XOR.
The replay calculates representatives at \(m=4320+r,5280+r\).

| \(r=m\bmod120\) | Lower | Upper |
|---:|---|---|
| 1 | 1,1,0,0 | 0,0,0,0 |
| 5 | 1,0,1,0 | 0,0,0,0 |
| 9 | 0,1,1,0 | 1,1,1,1 |

If an eventual period \(p\) existed, choose \(n\) so both
intervals are beyond the transient and longer than
\(\operatorname{lcm}(120,p)\). Each then contains a point
congruent to \(r\) modulo this common multiple. The answers
would have to agree. Every output column differs for at least
one of the three residues. All witnesses use odd \(m\).
This argument also excludes linear representations over any
fixed finite field, since they have finitely many states.
The [fixed-copy result](proth_diffusion_pairs.md) uses binary
\(m\) itself, where these growing intervals are compatible with
automaticity.

## The first factor along the upper edge

Write \(\psi(t)=\mathcal E(t)^{-L(1)}=\sum_j\psi_j t^j\).
The coefficient at the very last possible tag is
\[
             [T^{N-2}x^N]\, S(x)\prod_d
              \mathcal E(Tx^{e_d})^{-H(d)}=\psi_{N-2}.
\]
Indeed \(x^2\) is mandatory and every copy must have \(e_d=1\).
For fixed \(m\ge4\) and all odd labels \(u=2v+1\), taking
\(N=u2^{m-3}\) reads a complete dyadic section of \(\psi\).
This rules out a uniform binary automaton on \((u,k)\) at
that fixed \(m\) when all odd labels are allowed.

Here is the proof. Over \(K=\overline{\mathbf F}_2(t)\) the
[single-factor Witt action](proth_diffusion_template.md) gives
\[
 B_{q,r}(t)=\frac{\displaystyle\sum_{j\equiv r\bmod q}
                                   \psi_j t^j}{\psi(t)}
       \qquad (q=2^b)
\]
in a cyclic separable extension of degree \(q\). Translations
shift the indices by all residues, since \(-L(1)\) is odd.
The \(B_{q,r}\) sum to one, hence each is nonzero by conjugacy.
They are distinct by disjoint numerator supports. Each therefore
has exact degree \(q\).

If \(\psi\) were algebraic, choose \(s\) so \(g=\psi^{2^s}\)
is separable algebraic. All coefficients of \(g(t(1+y))\)
would lie in \(K(g)\), by solving its defining polynomial
successively in \(y\) using the nonzero derivative at \(g\).
The basis \((1+y)^r\) modulo \(y^{2^s q}\) then puts every
normalized residue of \(g\) at period \(2^s q\) in this one
field. These include \(B_{q,r}^{2^s}\), of degree \(q\) by
separability, a contradiction for unbounded \(q\). Consequently
\(\psi\) and every unnormalized residue numerator are
transcendental. So is every decimated residue series
\(\sum_{j\ge0}\psi_{qj+r} t^j\), by substitution. Christol's
theorem excludes automaticity. At the edge above the period
is \(2^{m-2}\) and the residue is \(2^{m-3}-2\). A simultaneous
automaton on the odd labels and \(k\) would restrict to an
automatic sequence on \(v\) by the fixed binary shift and
suffix in each input.

## An explicit criterion at the three fixed labels

Suppose the binary table \(a_U(m,k)\) is automatic. Since each
row has finite support, there must be a constant \(C\) with
\(k\le Cm\) for every nonzero entry. Otherwise an accepted input has
more leading zero bits in \(m\) than there are states, plus
one. A loop in those positions after the leading bit of \(k\)
can be repeated with \(m\) fixed, giving infinitely many
accepted tags in one row. Least-significant-first readers give
the same conclusion by reversing a regular language.

We now give a sufficient rank condition for a contradiction.
Put \(X=x^8,\ h=2^{m-6},\ n=h\max(U),\ N=8n\). For \(m\ge6\)
define
\[
 \begin{aligned}
 G_i(T)&=[X^i]\prod_{d>1\ {\rm odd}}
                \mathcal E(TX^{e_d/8})^{-H(d)},\\
 L_i(T)&=\sum_{\ell\ge0} G_{i-4^\ell}(T),\\
 A_i(T)&=\sum_{u\in U} L_{i-(n-uh)}(T),\qquad
 B_i(T)=\sum_{u\in U} G_{i-(n-uh)}(T).
 \end{aligned}
\]
Use zero at negative indices. Since \(S\) has \(x^2\) and all
its other terms are \(X^{4^\ell}\), the exact tagged row is
\[
 \sum_{i=0}^n \psi_{8(n-i)} T^{8(n-i)} A_i(T)
 +\sum_{i=0}^{n-1} \psi_{8(n-i)-2} T^{8(n-i)-2} B_i(T).        \tag{1}
\]
Use the polynomials multiplying the \(\psi_j\)'s as columns
over the binary field. Delete all entries of tag degree
\(k<\lfloor N/16\rfloor\).

**Criterion.** Suppose at unbounded odd \(m\) the nonzero
remaining columns are linearly independent and both columns
survive for \(33\le i<15n/16\). Then \(a_U(m,k)\) is not
automatic on binary \((m,k)\). In fact some tag of degree
at least \(\lfloor N/16\rfloor\) survives at each sufficiently
large such \(m\).

To prove this, suppose the retained part of (1) vanishes.
Independence would force \(\psi_{8j}=\psi_{8j-2}=0\) for
\(\lfloor n/16\rfloor<j\le n-33\). Therefore the two series
\[
   f(t)=\sum_{j\ge0}\psi_{8j}t^j,\qquad
   g(t)=\sum_{j\ge0}\psi_{8j+6}t^j
\]
agree with their prefixes \(f_*,g_*\) of degree at most
\(\lfloor n/16\rfloor\) modulo \(t^{n-33}\).
Since \(f(0)=1\), the rational function \(g_*^8/f_*^8\)
agrees modulo \(t^{8(n-33)}\) with
\[
                R(t)=\frac{g(t)^8}{f(t)^8}
                   =t^{-6}\frac{B_{8,6}(t)}{B_{8,0}(t)} .
\]
Here the \(B_{8,r}\) are the normalized first-factor residues.
This \(R\) has degree at most eight over \(K\) and is irrational.
Indeed a rational ratio \(B_{8,6}/B_{8,0}\) would be the same
ratio at every simultaneous translate. Taking four steps of
size six would make its fourth power one, forcing equality
of the two distinct residues.

Clear denominators of the minimal polynomial of \(R\), giving
a polynomial \(P(t,Y)\) of \(Y\)-degree at most eight and
fixed \(t\)-degree \(D\). Substituting \(g_*^8/f_*^8\) and
clearing its denominator gives a nonzero polynomial of degree
at most \(D+64\lfloor n/16\rfloor\). Its order at zero is at
least \(8(n-33)\), impossible for large \(n\). This proves
the criterion. Proving its two hypotheses at unbounded scales
is open.

## Unconditional finite bounds for binary m

For \(m\in\{7,9,11,13\}\), \(4\le\ell\le14\) and
\(0\le r<2^\ell\), construct the matrix
\[
      M_{(m,\ell,r),j}=a_U(m,2^\ell j+r),\qquad 1\le j\le2048 .
\]
In most-significant-first order the prefix reads the positive
high word \(j\) with zeros in the other input. The suffix reads
the padded pair \((m,r)\) in \(\ell\) positions. Distinct
columns already at \(\ell=4\) force distinct prefix states.
In reverse order, distinct rows force distinct prefix states.
A linear representation in either order factors this matrix
through its state space and hence has dimension at least its
binary rank.

| Output | MSB states | LSB states | Linear dimension |
|---|---:|---:|---:|
| 5 | 318 | 972 | 127 |
| 21 | 1,334 | 3,483 | 295 |
| 29 | 1,836 | 5,161 | 359 |
| XOR | 1,840 | 5,158 | 359 |

The column criterion was checked separately by binary
elimination. Every nonzero column after the cutoff was
independent, and all columns in the required middle range
survived. The counts are as follows.

| \(m\) | 5 | 21 | 29 | XOR |
|---:|---:|---:|---:|---:|
| 7 | 10 | 62 | 93 | 97 |
| 9 | 58 | 308 | 433 | 433 |
| 11 | 294 | 1,296 | 1,795 | 1,795 |
| 13 | 1,232 | 5,239 | 7,243 | 7,243 |

## Cancellations between partitions

For the [three-part family](proth_diffusion_partitions.md), take
\(N=29\cdot2^{m-3}\), \(N/128<t<N/96\), \(t=5\bmod8\),
\(q=N-3-24t\), and require \(t,q\) squarefree. Each eligible
partition \(\{1,t,q\}\) contributes one at \(k=1+t+q\).
At \(m=11\) two of the three tagged coefficients survive in the
full row. At \(m=13\) six of eight survive. These are exactly
the cancellations in the two checks.

| \(m\) | \(t\) | \(q\) | \(k\) |
|---:|---:|---:|---:|
| 11 | 77 | 5,573 | 5,651 |
| 13 | 269 | 23,237 | 23,507 |
| 13 | 277 | 23,045 | 23,323 |

The replay also checks (1) by direct bivariate multiplication
in \(x,T\) at \(m=7,9\). One low-priority thread used 0.4231 CPU
seconds in the script, 0.71 seconds elapsed and 52,871,168 bytes
peak resident memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_tag_edge.py
~~~
