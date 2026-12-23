# Iterating the single base-four section

Let \(F\) be the [primitive series](grid_inspector_mersenne_packet.md#a-primitive-version-of-the-smaller-coefficient)
for \(96n+31\), and let \(T\) retain coefficients at \(4n+1\).
Define \(c_k=[z^0]T^kF\). This bit is one exactly when
\(2^{2k+5}-1\) is prime. On the [verified list](https://www.mersenne.org/primes/)
through exponent 82,589,933, an autonomous binary linear recurrence
producing these bits, or all their prefix XORs, requires at least
**11,358,317 coordinates**. This bound uses only the special
indices visited by T.

A second bound uses just the fact that a hit must have prime exponent.
It applies directly to the [22-query interval](grid_inspector_mersenne_packet.md#which-groups-to-ask-about).
On its 58,881,133 odd slots, a fixed linear recurrence with at most
**1,591,381 binary coordinates** can generate a masked hit stream
only if every hit in the mask occurs before exponent 335,420,445.
With an invertible update it must have no hits. The same statements
hold for its prefix XORs starting at the empty prefix.

The model here is a single state update \(v\mapsto A v\) and a
fixed linear output at every step. It permits arbitrary initialization
and singular matrices. These bounds leave open direct evaluation of
selected group sums, inputs supplied during iteration, transitions
depending on position and nonlinear arithmetic. A large dimension
alone gives no timing lower bound.
[Replay](grid_inspector_mersenne_repeat.py)

## What a single traversal supplies

Write \(m_k=(4^k-1)/3\), so \(m_{k+1}=4m_k+1\). Then
\[
 [z^n]T^k F=[z^{4^k n+m_k}] F
  = [\,2^{2k+5}(3n+1)-1\text{ is a prime power}\,].
\]
For any fixed zero-one mask \(w\), update
\[
 R_0=F,\quad R_{k+1}=T R_k,\qquad
 B_0=0,\quad B_{k+1}=B_k+w_k[z^0]R_k.
\]
With the mask indicating the selected candidates, every consecutive
group in the adaptive tree has parity \(B_b+B_a\) for its slot
interval \([a,b)\), including the smaller-half queries. One traversal
therefore supplies every query if each update and readout can be
made cheap. Extracting \(B_{k+1}+B_k\) from a binary linear model
for B uses the same dimension, replacing output row u by \(u(A+I)\).

As whole series the iterates \(T^kF\) are linearly independent
even after dropping any finite number of coefficients. So are the
iterates of the [unrestricted product](grid_inspector_mersenne_prefix.md)
\(E H_3\). To see this, write \(L_k(n)=2^{2k+5}(3n+1)-1\).
For any finite collection choose i to survive. For each other k
choose a different prime \(r_k>3\), two modulo three, avoiding
the finitely many nonzero determinants of these linear forms.
Impose \(L_k(n)=r_k\bmod r_k^2\). On the resulting progression
\(L_i\) remains a primitive linear form, since its original slope
and intercept are coprime and the determinant condition prevents
a new common prime. Dirichlet's theorem gives arbitrarily large
n with \(L_i(n)\) prime. Every other form has a proper prime
divisor to valuation exactly one. That also prevents an Eisenstein
norm because \(r_k\) is inert. Only row i survives for either
series. This whole-series argument allows arbitrary residual n.
The next two bounds take only the scalar output.

## A gap on the verified subsequence

The saved GIMPS list marks the 51st rank verified and the 52nd
provisional. Among the first 51 exponents, the last one congruent
to three modulo four is 37,156,667. Taking every second output,
this gives a one at slot \((37156667-5)/2=18,578,331\) followed
by exactly 11,358,316 verified zeros in that decimation.

If the dimension were at most the gap length, the state at this
one would already belong to the stable image of A. On that space
\(A^2\) is invertible. By Cayley–Hamilton the decimated sequence
has a recurrence of degree at most the gap length with nonzero
constant coefficient. Running it backwards forces the one to be
zero. This proves the first bound for the primitive stream. The
argument works over any field for the indicator sequence.

## A bound within an interval of unknown outputs

Suppose \(s_n\), for \(0\le n<N\), can be nonzero only if
\(p_n=p_0+2n\) is prime. This allows arbitrary deletions of
prime slots. Choose an odd prime r and an integer \(h\ge0\)
with \(p_h>r\). Put
\[
 D=\lfloor(N-h)/r\rfloor,\qquad
 \mathcal R=\{\ell:3\le\ell\le r,\ \ell\ \text{prime}\}.
\]
For any decomposition \(\mathcal R=\mathcal A\sqcup\mathcal B\)
write
\[
 L=\operatorname{lcm}_{\ell\in\mathcal A}
      \operatorname{ord}_{\ell}(2).
\]
If \(L\,2^{|\mathcal B|}>D\), any autonomous binary linear
generator of dimension at most D has \(s_n=0\) for \(n\ge D\).
For an invertible update all its outputs are zero.

**Extending the forced zeros.** Separate A into its nilpotent and
invertible parts of dimensions a and b, with \(a+b\le D\). For
\(n\ge a\) only the invertible part matters. Its outputs extend
to all integer n. If it contributes any nonzero value, \(b\ge1\).
After skipping \(\max(a,h)\) positions, at least \(rb\) remain
since \(N-h-a\ge rD-a\ge rb\). For every \(\ell\in\mathcal R\)
there are at least b consecutive samples with \(\ell\mid p_n\)
in that stride. All are zero because \(p_n>\ell\). Cayley–Hamilton
for the invertible block raised to \(\ell\) gives zero in that
residue class in the two-sided extension.

**Counting the required eigenvalues.** Choose a power of two
\(M\ge b\). Over an algebraic closure the Mth power of the
invertible block is diagonalizable, since the nilpotent parts of
all Jordan blocks vanish. On some residue \(n=j+Mt\) where
the extension is nonzero it therefore reads
\[
                 \sum_{\lambda\in S} a_\lambda\lambda^t
\]
with S nonempty, all bases distinct and nonzero, all coefficients
nonzero and \(|S|\le b\). The output is binary. Squaring it and
using uniqueness by Vandermonde gives \(S^2=S\) under elementwise
squaring. Each \(\ell\) forces zero for one entire residue of t
modulo \(\ell\), since M is invertible there. Substitute
\(t=t_0+\ell j'\) and apply Vandermonde again. Every
\(\lambda\in S\) must have a distinct partner in S with the same
\(\ell\)th power. Their quotient has order \(\ell\).

Move to such a partner whenever a prime in \(\mathcal A\)
is missing from the order of the current element. This adds
that prime while retaining all previously acquired prime divisors.
For \(B=\prod_{\ell\in\mathcal B}\ell\), the resulting
\(\lambda^B\) has order divisible by every prime in \(\mathcal A\).
Its orbit under squaring thus has at least L distinct values,
all in the image of \(S\to S^B\).
Within each fiber, take the two options of staying or moving to a
partner for each prime in \(\mathcal B\) in turn. These choices
give \(2^{|\mathcal B|}\) distinct elements. At the first differing
choice the quotient acquires a prime-order component that later
choices at other primes cannot change. This gives
\(b\ge |S|\ge L\,2^{|\mathcal B|}\), a contradiction.

Take \(\mathcal A=\{17,19,23,29,31\}\). The five orders are
\(8,18,11,28,5\), giving \(L=27,720\).

| Odd exponents inclusive | N | h | r | D | Required eigenvalues if the stable part contributes |
|---|---:|---:|---:|---:|---:|
| 5 to 449,999,947 | 224,999,972 | 20 | 43 | 5,232,557 | 7,096,320 |
| 332,237,683 to 449,999,947 | 58,881,133 | 0 | 37 | 1,591,381 | 1,774,080 |

The first row uses only the [known one at 136,279,841](https://www.mersenne.org/primes/?press=M136279841)
to exclude dimensions through 5,232,557 for the full stream.
It also applies to the unrestricted parity because
[composite odd exponents have even parity](grid_inspector_mersenne_sections.md#why-a-composite-odd-exponent-always-gives-even-total-parity).
In the second row, the exceptional initial D positions occupy
about 2.70% of the slots. Running the same argument on descending
exponents uses the same D. A nonempty masked stream cannot have
two such small generators, one for each direction.

## Checks

The replay used 513,366 coefficients and 399 square dilations.
For the first eight iterates, 32 residual columns distinguished
all 256 XORs for each input series. At the 11 special slots from
p=5 through 25, direct iteration on both series gave five ones and
agreed with Lucas–Lehmer at the prime exponents. Every prefix of
each of 2,048 masks agreed with direct summation.

The shortest binary linear recurrence fitted to each verified
sample by Berlekamp–Massey had the following degrees. The prefix
sample includes the initial zero.

| Slots | Hits | Degree | Prefix degree |
|---:|---:|---:|---:|
| 512 | 12 | 257 | 258 |
| 4,096 | 18 | 2,049 | 2,049 |
| 32,768 | 25 | 16,386 | 16,386 |

A separate periodic control attains the eigenvalue bound for
\(\mathcal R=\{3,5,7\}\), \(\mathcal A=\{5,7\}\).
At \(p_n=11+2n\) it gives one when p is coprime to 15 and
\(p\bmod7\in\{1,2,3,5\}\). Its first 161 slots already have degree
24, equal to \(12\cdot2\). The same degree holds through two
periods of length 105. The offline checks took 0.113 CPU seconds
on one low-priority M4 thread, excluding imports.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_repeat.py
~~~
