# One shared series for the upper Proth window labels

In the [147-band formula](proth_diffusion_wide.md), the columns for
1,399 of the 2,429 surviving formal labels at split five can be
generated together. The calculation also gives an obstruction at
split eleven. Returning each contribution to one label after applying
the band weights takes **at least 481 binary linear states** in either
monotone bit order. Thus the 342 states that evaluate the weight
alone cannot also absorb the path coefficient in this model.

The lower bound concerns individual weighted entries. A calculation
that sums over costs or over several labels directly can bypass it.
The arithmetic parities attached to the labels and the complementary
range of paths still enter the prime screen. [Replay](proth_diffusion_reflect.py)

## A column that repeats across scales

Use the [digit polynomials](proth_eta_split.md) over the binary field
\[
 D_0(T)=1,\qquad
 D_u(T)=\sum_{\substack{0\le d\le u,\ d\equiv u\bmod 2\\d\subseteq 2u+1}}
           T^d D_{(u-d)/2}(T^4),\qquad
 E_c(T)=[z^c]\sum_{u\ge0}D_u(T)(z+z^{-1})^u.
\]
Here \(\subseteq\) denotes inclusion of set bits. Each cost in
\(D_u\) is at least u. Fix a power of two \(B\ge4\) and an integer
\(1\le t\le B/2\). Write \(Z=T^2\), and form
\[
 H(Z,w)=\sum_{x\ge0}Z^{-x}D_x(Z^2)(1+w)^x,\qquad
 R_n(Z)=[w^n](1+w)^{\lfloor n/2\rfloor}H(Z,w).
\]
Define the same series for every block size,
\[
 F_t(Z)=\sum_{\substack{n+2d=t-1\\n,d\ge0,\ n\mathbin{\&}d=0}}
 Z^d R_n(Z).
\]
Then
\[
 \boxed{E_{B-t}(T)=T^{B-t} F_t(T^2)\pmod {T^{5B-t-6}}.}       \tag{1}
\]
At the first omitted degree the difference is one exactly for
\(t\le3\) in the specified range.

For \(K=2^{2j-5}\), a cap-64 window reads through cost \(64K\).
Taking \(B=16K,32K,64K\) covers **every** \(8K\le c<64K\)
at full cost precision since \(72K-6>64K\). The possible endpoint
\(c=64K\) gives zero through that precision. Only \(u=c\) with
lowest digit c could contribute and it fails the submask test.
This coverage is independent of the particular band selection.

## Proof at a shorter cutoff

First work below cost \(2B-1\). For \(u=B+h<2B-1\) the lowest
digit satisfies \(d\le 2h+1\) since \(d<2B\). Its cost with the
remaining digits is at least \(2u-d\ge2B-1\). This leaves
\(u=B-g\) for \(1\le g\le t\). The Laurent coefficient requires
\(d'=(t-g)/2\) integral and disjoint from \(g-1\), since the
bits of u complement those of \(g-1\) below B.

Write \(x=(u-d)/2\). The lowest digit \(d=B-g-2x\) passes
the subset test precisely when
\[
   2g-2\subseteq g+2x-1
   \quad\Longleftrightarrow\quad
   g-1\subseteq x+\lfloor(g-1)/2\rfloor .
\]
The first equivalence with the original test uses complementation
below B, valid because \(2g-2<B\). We can now include all
\(x\ge0\). If \(d<0\) and the new test passes then
\(g+2x-1\ge B+2g-2\), so \(B-g+2x\ge2B-1\).
The added terms vanish at the stated precision. Lucas' binomial
rule gives the second test as the coefficient of \(w^{g-1}\) in
\((1+w)^{x+\lfloor(g-1)/2\rfloor}\). Factoring out \(T^{B-t}\)
leaves \(Z^{d'-x}D_x(Z^2)\), proving (1) at this shorter cutoff.

## Why the longer precision is valid

Use \(T=\Delta(q)=\sum_{i>0,\ i\ {\rm odd}}q^{i^2}\), and the
[Laurent change of coordinate and pole expansions](proth_diffusion_coretheta.md).
Write
\[
 \Theta(q,w)=\sum_{n\in\mathbb Z}q^{n^2}w^n,\qquad
 R(q,w)=\Theta(q^2,w/q)/\Theta(q^2,qw),\qquad
 G(n)=[w^n]\Theta(q,w)R(q,w)^{2t}.
\]
Inverting w in the constant term for \(E_{B-t}\) gives
\[
 E_{B-t}(T)=[w^{t-B}]\Theta(q,w)R(q,w)^{2t}R(q,w)^{-2B}.
\]
At \(w=qv\), expand \(R=(v/(1+v))L(q,v)\) at infinity.
At \(w=q^{-3}v\), use \(R=q^{-2}(v/(1+v))L(q,v)\) at zero.
The common L has Laurent polynomial coefficients and constant
term one in q. Also
\(\Theta(q,q^{-3}v)=q^{-2}v^2\Theta(q,qv)\) by shifting the index.
Consequently
\[
 \operatorname{ord}_q G(n)\ge\max(-n,3n-4t-2).
\]

Let \(n=t-B\). Adding the two expansions of the coefficient of
\(v^n\) in \(\Theta(q,qv)L(q,v)^{2t}(v/(1+v))^{2t}\) gives
\[
 q^n G(n)+q^{4t-4-3n}G(n+2)=P_t(q).
\]
Indeed each numerator monomial \(v^i\) gives the generalized
binomial \(\binom{2t-1-n+i}{2t-1}\) modulo two. Expanding at
infinity gives it for \(n\le i\), expansion at zero gives it for
\(n\ge i+2t\), and the intervening coefficients vanish.
Since \(2t-1<B\), the extra B in the top argument disappears
modulo two by \((1+y)^B=1+y^B\). Hence \(P_t\) is independent
of B. Solving gives
\[
 G(t-B)=q^{B-t}P_t(q)+q^{4B-4}G(t-B+2).
\]
The second term has order at least \(5B-t-6\).

The coefficient of \(w^l\) in \(R^{-1}\) has order at least
\(|l|\), by expanding its theta quotient. Its constant Laurent
coefficient is \(1+O(q^2)\). Frobenius therefore gives the extra
cost \(2B|l|\) for the shift \(G(t-B-2Bl)\) when \(l\ne0\).
The preceding order bound gives total cost at least \(5B-t-2\)
for negative l and \(5B-t\) for positive l. The correction at
\(l=0\) starts at \(5B-t\).

The short-cutoff identity for arbitrarily large powers B now
identifies \(q^{-t}P_t=T^{-t}F_t(T^2)\), since \((T/q)^B=1+O(q^{8B})\).
The same estimate at each finite B proves (1). At the first
possible error the outer expansion at \(q=0\) is
\((1+v^{-1})^{1-2t}\). Its coefficient at \(v^{t-B+2}\) is
\(\binom{B+t-4}{2t-2}\) modulo two, equal to one precisely when
\(2t-2\subseteq t+1\). This gives the stated sharp endpoints.

## Combining the columns

Put \(C(V)=1+VC(V)^2\), with constant term one, and set
\[
 V_0=Z(1+w),\qquad C_i=C(V_i),\qquad
 V_{i+1}=Z^{4^{i+1}}(C_i+1)^2.
\]
Then \(H(Z,w)=\prod_{i\ge0} C_i\). To see this, weight the
digit polynomials \(D_u(A)\) by \(U^u\). For a fixed child x
the first digit sum is \(C(AU)^{4x+1}\) by the
[Catalan coefficient formula](proth_eta_paths.md). The remaining
arguments become \(A^4,U^2 C(AU)^4\). Starting from
\(A=Z^2,\ U=Z^{-1}(1+w)\) gives exactly the displayed recurrence.
The orders of \(V_i\) are \(2\cdot4^i-2^i\).

The w dependence of \(C_i\) starts at degree at least \(2^i\).
For a width \(W=2^s\) all columns with \(t\le W\) use just
\[
 H(Z,w)=H(Z,0)\prod_{i<s}\frac{C_i(Z,w)}{C_i(Z,0)}
                    \pmod {w^W}.
\]
Two transformations suffice after computing this product.

* For \(f_i=[w^i]H\), define \(L_f(r)=\bigoplus_{i\subseteq r} f_{r+i}\).
  The even and odd entries of R are \(L_f\) and \(L_{f_{\cdot+1}}\).
  To evaluate L, its even subsequence uses \(f_{2i}\) and its
  odd subsequence uses \(f_{2i+1}+f_{2i+2}\).
* Write \(R(y)=\sum_{n<W}R_n y^n\). The series of \(F_t\) at
  \(y^{t-1}\) is \(R(y/(1+Zy^2))/(1+Zy^2)\) modulo \(y^W\)
  by Lucas' rule. With the denominator raised to W it becomes one
  at this precision. Merge two halves of length m by multiplying
  the lower numerator by \(1+Z^m y^{2m}\) and shifting the upper
  numerator by \(y^m\).

Each transformation takes \(O(W\log W)\) shifts and XORs on
truncated Z-series. At split five the replay uses \(W=1024\)
and 481 coefficients in Z. Both dimensions of this dense method
still grow exponentially with j.

## A bound for the weighted calculation at split eleven

Fix the [cap-64 system](proth_diffusion_width.md) and a projected
offset a. Consider the individual binary contribution
\[
             [T^v]E_c(T)\ C_{a,v}^{k}
\]
where \(C_{a,v}^{k}\) is the [projected band weight](proth_diffusion_windows.md).
Take \(j=11,\ k=17,\ K=2^{17},\ B=8K,\ c=B-1\).
For \(h\) in \(14,15,16,17,19,20,22,25,27,31,32,33,35,37\) use
\[
 v=hK+1+2(l+1024r),\qquad 0\le l<1024,\quad 0\le r<64.
\]
The last digit is one. Among the other 16 digits below K, count
the zeros in the ten low bits of l and the six bits of r.
The replay propagates the eight selectors through the two word
matrices, merging identical row tuples with identical zero counts.
For all eight offsets and all fourteen heads the weight is zero above
six zeros and one at exactly six.

Here even the largest cost is at most \(38K-1<40K-7\).
At six zeros, (1) makes the entry exactly the coefficient of
\(Z^{(h-8)2^{16}+1024r+l+1}\) in \(F_1=H(Z,0)\).
The maximum index is 1,966,080. Form a matrix with rows l and
columns \((r,h)\). Group rows by increasing zero count and columns
by decreasing zero count. The blocks below the diagonal vanish.
With row zero counts from zero through six, the seven diagonal
block ranks over the binary field are
\[
                0,\ 9,\ 45,\ 120,\ 209,\ 84,\ 14 .
\]
Selecting a nonsingular minor in each diagonal block gives rank at
least **481**. Across the cut after the low eleven bits, a one-pass
binary linear scan of width d factors the matrix through dimension
d. Transposition gives the same bound for the reverse order. This
also covers position-dependent transitions. The proof uses one c
and one a, with the actual weights already applied.

The same calculation for \(B=16K\) on the ten listed heads from
16 through 33 gives ranks \(0,10,45,120,150,60,10\) and a lower
bound of 395. An independent implementation reproduced both rank
lists. It computed \(h_i=V_i+h_i^2,\ C_i=1/(1+h_i)\) in the
variable \(Z^{2^i}\) at layer i. The replay instead computes
\(C_i=1+V_i C_i^2\) directly in Z.

## A limit on fixed automata before weighting

The common factor has
\[
 H(\Delta(q),0)=\sum_{n\ge0}q^{n(n+1)/2},\qquad
 H(\Delta(q),0)^8=\Delta(q)/q
\]
by the [inverse expansion](proth_eta_paths.md). Hence \(H(Z,0)\)
is transcendental over the binary rational function field.
Otherwise the inverse of \(\Delta\) would be algebraic, making
\(\Delta\) algebraic by swapping variables. By Christol's theorem
the binary words for odd squares would form a regular language.
In the word for \((2^m+1)^2\) take m larger than the number of
states plus two. Repeating a loop of length d in the first run
of zeros after the leading one twice extra gives \(2^{2(m+d)}+2^{m+1}+1\), strictly
between consecutive squares.

Each fixed \(F_t\) is \(H(Z,0)\) times an algebraic series by
the finite product formula. Thus every nonzero fixed finite
combination over algebraic weights is transcendental as well.
In particular a fixed binary automaton cannot read the coefficients
of the first unweighted column at all depths. Weighting and summing
can change this conclusion.

## Replay

All **51,051** coefficient bits through the strict cutoff matched
across 126 columns, with 17 first omitted bits equal to one.
The smaller-width calculations agreed with prefixes of the
64-column calculation.

| Split | Highest active cost | Compared projected bits | Surviving labels in range | All surviving labels |
|---:|---:|---:|---:|---:|
| 3 | 76 | 488 | 79 | 147 |
| 4 | 304 | 1,928 | 327 | 583 |
| 5 | 1,216 | 7,688 | 1,399 | 2,429 |

One low-priority run used 111.72 ms to build the shared series
and transform it at split five, versus 23.78 ms for the direct
path expansion. The intervals of work differ. The direct run
built all columns, while the shared run produced a reusable table
and checked the inverse identity. The entire replay, including
the 1,966,081-coefficient rank calculation, used 2.93 CPU seconds
on one Mac thread. No GPU or cloud work was used.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_reflect.py
~~~
