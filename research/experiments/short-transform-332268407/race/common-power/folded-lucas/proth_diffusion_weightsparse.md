# Sharp term count after allowing square-supported corrections

Write \(T=\Delta(q)=\sum_{y>0,\ y\ {\rm odd}} q^{y^2}\) and
\(S=\sum_{j\ge0}T^{4^j}\) over the binary field. At \(N=1\bmod8\),
\([q^N]TS^{16}\) counts positive odd/even square representations
modulo two. A 100-million-digit Proth prime in the selected progression
would have to pass this screen.

**Finite theorem.** For every \(K\ge0\), suppose an ordinary
binary polynomial \(Q(T)\) agrees with \(TS^{16}\) at every
\(q\)-degree
\[
                  N=17\bmod24,\qquad 0<N\le 1+16\cdot4^K.
\]
Then \(Q\) has at least \(K+1\) monomials. Equality is attained by
\[
                  \sum_{j=0}^{K}T^{1+16\cdot4^j}.                 \tag{1}
\]

Consequently **83,048,202** powers are necessary and sufficient to
preserve this filtered prefix through \(2^{166096407}\) or
\(2^{166096408}\). This applies to all [merged weight formulas](proth_diffusion_weightmerge.md)
whose additional terms below the cutoff have support only on squares.
It allows arbitrary choices of such square coefficients, including
arbitrary many bands. It bounds the support of a polynomial after
expansion. A compact expression, or a calculation just at one selected
index, can be much smaller. [Certificate and direct checks](proth_diffusion_weightsparse.py)

## Moving the filter into a second series

Use the [theta parameter](proth_eta_field.md)
\[
 W=\sum_{x>0,\ 3\nmid x}q^{x^2},\qquad
 U=W+W^4,\quad D=1+W,\quad T=UD^8 .
\]
Thus \(U\) contains precisely the positive odd squares prime to three.
Its degrees are all one modulo 24. As series in \(U\),
\(W=\sum_{j\ge0}U^{4^j}\) and \(D=D^4+U\).

At \(N=17\bmod24\), both coordinates must be prime to three, and
the even one must be divisible by four. Hence on these coefficients
the raw series agrees with \(UW^{16}\). Since every exponent of
\(T\) is one modulo eight, only the monomials \(T^{1+8s}\) in \(Q\)
can affect the question. Each is \(U H_s^8\) where
\[
                        H_s=U^sD^{8s+1}=D T^s .
\]
The series \(U^{1+8r}\) starts at \(q^{1+8r}\) with coefficient
one and stays in that class modulo 24. Triangularity therefore
gives the exact conditions
\[
       [U^r]\sum_{s:\ T^{1+8s}\ {\rm selected}}H_s
         =[U^r]W^2,\qquad r=2\bmod3,\quad 0\le r\le2\cdot4^K.    \tag{2}
\]
The right side has a one at each \(2\cdot4^j\) through that limit.

## Disjoint tests

Set \(P=4^k\), and let \(A_k\) consist of integers with \(k+1\)
base-four digits from \(\{0,1\}\), leading zeros allowed and no
adjacent ones. Define the binary linear functional
\[
                   \lambda_k(f)=\sum_{v\in A_k}[U^{2P+3v}] f.
\]
Every index is two modulo three and lies in
\([2P,26P/5)\), since \(v\le P+P/16+\cdots<16P/15\).
Exactly one exponent of \(W^2\) lies in this set, namely \(2P\).
The five-state calculation below proves
\[
 \lambda_k(H_s)=0\quad(s<2P),\qquad \lambda_k(H_{2P})=1.         \tag{3}
\]
At \(s\ge26P/5\) the valuation alone gives zero.

For \(k<K\), the test fits inside (2), because \(26P/5<8P\).
Each of these \(K\) tests requires a term in its own interval
\([2P,26P/5)\) of possible \(s\), and the intervals are disjoint.
If there were at most \(K\) terms, there would be exactly one in
each interval and none elsewhere. At \(r=2\) the first of these
terms must have \(s=2\), since \(H_s\) starts at \(U^s\).
Inductively, after removing the earlier canonical terms from both
sides, \(r=2\cdot4^j\) forces \(s=2\cdot4^j\) in block \(j<K\).
Here one can use (1) for the right side of (2), since omitted
terms start beyond its precision. The coefficient at \(2\cdot4^K\)
would then be missing, a contradiction. For \(K=0\) that last
coefficient alone requires one term. Truncating \(TS^{16}\)
as in (1) proves sharpness.

## A five-state calculation valid at arbitrary depth

Let \(\Lambda_b\) take the base-four section at digit \(b\) in
\(U\), dropping that digit. Start with \((x,y)=(D,0)\).
Read \(k\) low base-four digits \(c\) of \(s\), least significant
first, updating
\[
        (x,y)\ \longmapsto\
        \big(\Lambda_0((x+y)T^c),\ \Lambda_3(xT^c)\big).
\]
The two components distinguish whether the previous digit of \(v\)
was zero or one. Multiplication by three sends a digit one to three
without a carry. An adjacent one is forbidden. The remaining
\(T^{4u}\) becomes \(T^u\) under either section. At the end put
\(c=\lfloor s/P\rfloor\). The high digit of \(v\) leaves the answer
\[
                  [U^2](x+y)T^c+[U^5]xT^c .
\]
This last formula also covers the carry from \(2+3=5\).

| State | \((x,y)\) | Next states for \(c=0,1,2,3\) | Final bits for \(c=0,1,2,3,4,5\) |
|---:|---|---|---|
| 0 | \((D,0)\) | 0, 1, 2, 3 | 001011 |
| 1 | \((0,0)\) | 1, 1, 1, 1 | 000000 |
| 2 | \((0,D^4)\) | 0, 1, 1, 1 | 001000 |
| 3 | \((UD^6,D^7)\) | 4, 1, 3, 1 | 000010 |
| 4 | \((D^4,D)\) | 1, 1, 1, 3 | 000001 |

To reproduce a transition, multiply \(U^aD^b\) by \(T^c\).
Write \(b+8c=4t+e,\ 0\le e<4\), then expand
\(U^{a+c}D^{4t}(D^4+U)^e\).
For each binary submask \(j\) of \(e\), select on
\(a+c+j\bmod4\) and return
\(U^{\lfloor(a+c+j)/4\rfloor}D^{t+e-j}\).
The final bits need only \(D=1+U+U^4\bmod U^6\).
Every final column for \(c=0,1\) vanishes. Zero digits keep state
zero fixed and the final bit at \(c=2\) there is one. This proves (3).

## Scope at the prize exponent

For \(B=2^n\), a sum of terms \(Y_a G_a^B\) with \(Y_a\)
supported on positive squares and every \(G_a\) regular at zero
has only square terms through \(q^B\). Squares cannot be two modulo
three. The theorem therefore applies to any polynomial obtained
from the raw series by such corrections through that precision.
With \(K=\lfloor(n-5)/2\rfloor\), the last included exponent in
(1) lies below \(B\) and the next is above it. Both \(n=166096407\)
and \(n=166096408\) give \(K=83048201\). The target-only
[exclusions](proth_diffusion_swap.md) use information specific to
the single much larger degree and can omit more terms there.

## Uniqueness on an unbounded dyadic progression

There is a different statement for all positive \(N=1\bmod2^b\)
with \(b\ge3\), with or without the condition \(N=2\bmod3\).
Restrict polynomials to powers \(e=1\bmod8\).
Without the extra condition, projection is injective. Indeed the
[theta action](proth_eta_field.md) carries the projection at one
to every projection at an odd square class, by splitting each
factor \(T\) into its square residues. These classes cover all
degrees one modulo eight. Summing recovers the whole polynomial.

With the extra condition the kernel is exactly the span of \(T\).
The same action over the field of \(W\) commutes with the rotation
\(q\mapsto\omega q\) for a cube root of unity, so summing recovers
the whole projection at two modulo three. Expand \(T^e\) as
\(U^e(1+W^8)^e\). A retained term
\(U^e W^{8(e-j)}\) requires \(j\) a binary submask of \(e\)
equal to two modulo three. At \(e=1\) there is none. Otherwise
the least such \(j\) is
\(j_e=2^v+[v\ {\rm even}]\), \(v=\nu_2(e-1)\ge3\).
It gives leading \(W\)-degree \(12e-8j_e\).
These degrees are distinct. A tie would require
\(3(e-e')=2(j_e-j_{e'})\). Different parities of \(v,v'\)
give unequal valuations, as do distinct \(v,v'\) of the same
parity, where the right side has one extra power of two.
Equal valuations give the same \(j\) and force \(e=e'\).

In particular neither the 240-term inverse polynomial nor the
37-term prefix polynomial from the [merged trace](proth_diffusion_weightmerge.md)
can lose another monomial while retaining all coefficients
at \(N=1\bmod8192,\ N=2\bmod3\). Neither contains \(T\).
This argument uses an infinite progression, distinct from the
finite theorem and from the isolated prize coefficient.

## Independent checks

The replay generates the table from symbolic sections and compares
1,776 individual outputs with direct series multiplication for
\(0\le k\le4\). At \(K=4\) it separately enumerates square
representations at all 171 filtered degrees through 4,097.
There are 513 relevant powers of \(T\) and 117,194 distinct
sums of at most two columns. No two such sums give the requested
vector together. The five canonical powers reproduce it.
This replay took 0.0369 internal CPU seconds on one M4 thread.
[Combined measurements](proth_diffusion_weightmerge.md)

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_weightsparse.py
~~~
