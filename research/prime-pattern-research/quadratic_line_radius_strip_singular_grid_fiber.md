# Which sign selections keep whole labels?

## Protocol · 2026-12-19

In the [signed descent](quadratic_line_radius_strip_singular_grid_tree.md)
ask whether parity predicates on branch bits can
select a short list without taking just one of
several representations of the same label.

On all \(k=9,\ldots,12\), then fresh 13 through
15, test degree one through three over the binary
field. Measure the rank of their evaluations on
all paths, then the rank of the differences for
pairs with equal \(w\) up to sign. Do this both
without trial screening and after removing labels
divisible by any prime through 31. Give every
method the same sieve information. Count functions
on the admitted paths only. The predicted dimension
of the invariant space at degree \(d\) is \(d+1\),
spanned by the constant and the first \(d\) binomial
moments. Require the moment rank explicitly, check
every column against the degree bound and compare
with the full kernel. A mismatch rejects that
prediction for the given population. Include a
deliberately incomplete collision set using only
pairs from the first two occurrences. No large
integers, model fitting or accelerator.

The first replay rejected every \(d+1\) prediction.
The stable dimensions were 3, 5, 7, respectively.
Before the second replay, test the parity \(J\)
of the odd-numbered choices, starting at one.
Predict it is fixed by \(w\bmod12\) up to sign.
Predict the \(2d+1\) functions formed from the
moments through degree \(d\) and their products
with \(J\) through degree \(d-1\) attain full
dimension for all measured cases except the
two undersampled cubic cases. Compare with
observed ranks on all 14 pools, test every sign
at heights 1 through 15 and fresh 16, and
predict both leading coefficients of the
restricted parity series. Include a deliberately
wrong sign and require explicit failures.

## Rank on actual labels

For each path let \(v(u)\) evaluate all Boolean
monomials through degree \(d\). If two paths have
the same absolute \(w\), differences of their
vectors must annihilate every admissible filter.
One reference vector per label suffices. If \(E\)
is the evaluation matrix and \(B\) the resulting
differences, the dimension of distinct filters
on the admitted paths that are constant at each
label is \(\operatorname{rank} E-\operatorname{rank} B\).
This subtracts filters vanishing on every admitted
input. All ranks are exact over the binary field.

| \(k\) | Raw paths | Raw labels | Screened paths | Screened labels | Raw dimensions \(d=1,2,3\) | Screened dimensions |
| ---: | ---: | ---: | ---: | ---: | --- | --- |
| 9 | 512 | 284 | 228 | 179 | 3, 5, 7 | 3, 5, 80 |
| 10 | 1,024 | 549 | 480 | 354 | 3, 5, 7 | 3, 5, 50 |
| 11 | 2,048 | 1,048 | 940 | 665 | 3, 5, 7 | 3, 5, 7 |
| 12 | 4,096 | 2,034 | 1,958 | 1,329 | 3, 5, 7 | 3, 5, 7 |
| 13 | 8,192 | 3,917 | 3,753 | 2,506 | 3, 5, 7 | 3, 5, 7 |
| 14 | 16,384 | 7,569 | 7,630 | 4,880 | 3, 5, 7 | 3, 5, 7 |
| 15 | 32,768 | 14,728 | 15,188 | 9,513 | 3, 5, 7 | 3, 5, 7 |

With just one collision per repeated label, the
two exceptional cubic dimensions rise to 82 and
56. The small screened samples have at most 49
and 126 independent constraints respectively,
and attain those bounds. There is no inference
from these dimensions to a universal upper bound
for arbitrary whole-label filters.

## The missing invariant

Number the path bits \(u_1,\ldots,u_k\) in
chronological order, including the terminal sign.
Let \(h=\lceil k/2\rceil,\ J=\sum_{i\text{ odd}}u_i\bmod2\).
Write \(\chi(w)=1\) at \(\pm1\bmod12\) and
\(-1\) at \(\pm5\bmod12\). Then
\[
                   \chi(w)=(-1)^{h+J+k+1}.
\]
Indeed the internal step modulo three takes
\((a,b)\) to \((-b,\delta_i a)\), starting
at \((2,0)\). Thus the terminal signed \(w\)
is \((-1)^{h+J}\bmod3\). Modulo four all signs
give the same update since \(a=2\bmod4\). Before
step \(i\) the odd coordinate \(b=(-1)^i\bmod4\),
so \(w=(-1)^{k+1}\bmod4\). Multiplying these
two signs is unchanged by taking absolute values.
This is an invariant on whole labels and it is
available before any primality test.

For \(T=(w^2-1)/8\) put \(M_j=\binom Tj\bmod2\).
The [subcube proof](quadratic_line_radius_strip_singular_grid_tree.md)
shows \(M_j\) has degree \(j\) with coefficient
one on every degree-\(j\) monomial for \(j\le k\).
The degree-\(d\) part of \(JM_{d-1}\) is one on
exactly those \(d\)-subsets containing an odd
number of odd indices. For \(1\le d<k\) both
parities occur, by exchanging one odd and one
even index. Thus
\[
                M_0,\ldots,M_d,\quad JM_0,\ldots,JM_{d-1}
\]
are independent. The replay checked that they also
retain full rank after the trial screens. These
functions explain all measured dimensions except
the two short screened cubic cases.

For a universal statement restrict to filters
that factor through \(J\) and \(T\bmod R\) with
\(R=2^b<k\). The \(M_j\) for \(0\le j<R\) are
a triangular basis on the low \(b\) bits by
Lucas. Their products with \(J\) give the second
half of the basis on the two signs. The leading
parts above remain independent through degree
\(R-1\), and \(JM_{R-1}\) alone has degree \(R\).
Consequently the displayed list spans **all**
degree-at-most-\(d\) filters of this type for
\(0\le d<R\). This result is independent of the
finite rank observations on arbitrary labels.

## Signed parity at the boundary

Let \(G_k(z)=\sum_{u}J(u)(1+z)^{T(u)}\) over
the whole sign cube. The first two possible
coefficients are
\[
   [z^{k-1}]G_k=h,\qquad [z^k]G_k=k(h+1)\pmod2 .
\]
To see this, sum the restricted series with
\(u_i=1\) for odd \(i\). Each has order \(k-1\)
and leading coefficient one. Let
\(\lambda_i=T(e_i)-T(0)\) for the original cube.
At the next degree the full coefficient \(k\bmod2\)
changes by \(1+[\lambda_i=3\bmod4]\) on fixing
\(u_i=1\). The constant exponent changes by the
odd \(\lambda_i\), the corresponding singleton
factor is omitted, and every pair coefficient
is divisible by four.

An independent prime-researcher checked the
formula and the following short evaluation. In
coordinates \((a/2,b,c)\) let \(M\) be the
positive-branch matrix and \(v=(2,1,0)\) the
terminal row. Then \(vM+v=(4,3,3)\) vanishes
modulo four on vectors with \(b+c=0\bmod4\).
The matrix preserves this condition. The change
at an internal flip, divided by four, enters
as \((a/2)(0,-1,1)\) using the current \(a\).
Along the positive path \(a/2=(-1)^{i-1}\bmod4\)
before sign \(i\). Hence the change \(d_i\) in
the terminal signed \(w\), divided by four, is
\((-1)^{k-1}\bmod4\) for internal flips and
\((-1)^k\bmod4\) for the terminal flip.
Since \(\lambda_i=w(0)d_i+2d_i^2\), these give
three and one respectively modulo four. Summing
over the odd indices proves both coefficients.

Thus at \(k=R-1,\ R=2^{s-3}\ge4\) every compatible
square class is odd on **\(J=1\)** and even on
\(J=0\). Equivalently the odd half has
\(w=\pm5\bmod12\). At \(k\ge R\) both sign
tables vanish, since \(h=R/2\) is even at \(k=R\).

### Applying the split to the exact-order pair

For odd \(d\ge3\) and odd \(r\), the lift from
norm \(2^d\) multiplies \(\chi\) by
\(\rho(r)=(-1)^{\lfloor r/4\rfloor}\). Indeed
the trace is unchanged modulo four. At three
the two conjugate roots have order eight, are
interchanged by cubing and negated by the fifth
power. This gives the indicated pattern at
\(r=1,3,5,7\bmod8\).

On the [31-bit pair](quadratic_line_radius_strip_singular_grid_tree.md)
use the normalized sign \(\rho(d)\chi(w)\) at
height \(dq\) for \(d=59,61\). This makes the
two lifts from \(q\) agree. The common lift
from height one also agrees by first lifting it
to \(q\). Both raw rows vanish separately by sign
at these heights. Of the five small positions
only \(W=1\) at 59 is marked. Thus the odd pair
has normalized sign \(\rho(59)\rho(q)=\rho(q)\).
The two physical signs in base order 59, 61 are
\((-1,1),(-1,1),(1,-1)\) on the three \(q\)'s.
The other sign pair is even at each \(q\).
The earlier size proof still removes at most two
pairs. This cuts the admissible positions roughly
in half while retaining an odd exact-order pair
above the threshold. For each side the two
opposite root classes modulo \(2^{30}\) with
the required sign at three still give more than
\(2^{332195366}\) above-threshold positions after
proper lifts. The proof-residue gap remains.

## Why the next ternary digit costs more in sign degree

A prime-researcher derived the following obstruction.
Any Boolean function of signed \(w\bmod9\) that
varies on at least one of the two unit classes
modulo three has degree at least
\(\lfloor k/2\rfloor-1\) on the path bits.
This includes nonconstant functions of \(w^2\bmod9\).
The signed representative is intrinsic to the label
because the residue modulo four is fixed.

Write \(\ell=\lfloor k/2\rfloor\). After \(2j\)
internal steps put \((a,b,c)=(A_j,3B_j,C_j)\).
Temporarily treat an even terminal sign as a full
step. For \(\epsilon=\delta_{2j+1},\ \eta=\delta_{2j+2}\),
\[
 \begin{aligned}
 A_{j+1}&=2\epsilon A_j+6C_j\bmod9,\\
 C_{j+1}&=C_j-\epsilon A_j\bmod3,\\
 B_{j+1}&=C_{j+1}-\eta B_j\bmod3.
 \end{aligned}
\]
Fix all odd signs positive except the last odd
one, chosen to attain either signed residue
modulo three. Then \(C_j=(-1)^j,\ A_j=-C_j\bmod3\)
up to \(j<\ell\), and
\[
 B_\ell=C_\ell+(-1)^\ell\sum_{t=0}^{\ell-1}
                          \prod_{j=t+1}^\ell\delta_{2j}\pmod3 .
\]
For odd \(k\), the output is \(3B_\ell+\delta_k A_\ell\).
For even \(k\) it is \(3B_\ell+4\delta_{k-1}A_{\ell-1}\)
modulo nine. Only \(B_\ell\) varies with the even
signs. Their suffix XORs are an invertible binary
linear change of variables. The product sum modulo
three is a constant plus their Hamming weight,
since \(-2=1\bmod3\). The restricted function
is nonconstant and three-periodic in that weight.
Its degree-\(j\) coefficients are the \(j\)-th
forward difference at zero. For \(j\ge1\) they
cycle through \(f_0+f_1,f_0+f_2,f_1+f_2\) over
the binary field. No adjacent pair can both vanish.
This proves the bound. At the smallest 59-height
it is 166,097,698, independent of the cost of
computing a residue on a single known input.

## Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_fiber.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_fiber.py)
checked 131,070 signed representations with 65,535
failures of the shifted mask, 28 odd boundary cells,
42 observed ranks, 704 transports, 6,128 restricted
words and 102 mod-nine indicator degrees. The rank,
sign and mod-nine runs used 1.63, .23 and .09 M4
CPU seconds, 2.07 summed wall seconds and peak
44,171,264 bytes. No production inputs or accelerator.
Proof prices and independent replay are as in the
tree note. A confirmed sign split gives one extra
bit of address information. It has no observed
prime enrichment. The [direct comparison](quadratic_line_deep.md)
stays at 252,934–253,125 T4-years for half odds.
The next test is to use the exact three-periodic
weight formula as a small-state sum instead of
expanding its polynomial in the sign bits.

## Extension to higher powers of three

The same reviewer found a second restriction.
For \(m\ge2\) put \(K_m=8\cdot3^{m-1}-7\),
\(K_1=1\), and \(b_m=8\cdot3^{m-2}\). Every unit
residue of signed \(w\) modulo \(3^m\) occurs at
each \(k\ge K_m\). A Boolean function distinguishing
two of the three lifts of a fixed unit modulo
\(3^{m-1}\) has degree at least
\[
         \left\lfloor (k-K_{m-1})/b_m\right\rfloor-1.
\]
The preceding suffix bound is stronger at nine.

Use two eight-step blocks with all odd signs
positive. At the four even signs choose either
\((+,+,+,+)\) or \((-,+,-,+)\). On \((a,b,c)\)
both matrices are identity modulo three. In
four pairs, the successive multipliers of \(b\)
modulo three are the running products \(e_j\)
of the negated even signs. They are respectively
\((-,+,-,+)\) and \((+,-,-,+)\), with sum zero
and last entry one. The \(a\) coordinate flips
each pair, and \(c\) loses the old \(a\) and the
new \(b\) modulo three. Thus \(c\) also returns.

Starting at \(b=3B\), the pair formulas show
that both final \(a\)'s agree modulo nine,
whereas \(B_4=B+\sum_{j=1}^4e_j C_j\bmod3\)
is respectively \(B+2a\) and \(B\). Here the
\(C_j\)'s alternate \(c-a,c\). Repeat the same
eight-step word \(3^{m-2}\) times. The identity
\[
       (I+3X)^{3^{m-2}}=I+3^{m-1}X\bmod3^m
\]
follows by cubing inductively. The repeated
blocks differ in the top digit of \(b\) by a
unit at the root, with the same top digit of
\(a\). Concatenating any number of these blocks
adds their top-digit effects. A fixed suffix
permutes the two input coordinates with signs
modulo three, so the terminal \(w\) still sees
a unit change. Each choice between the two
blocks is an affine restriction on the signs.

For the supply claim, prepend two such blocks
to a suffix reaching the desired lower residue.
Their three possible weights reach all three
lifts. The base at three follows from \(J\).
For the degree bound prepend the stated floor
number of blocks and use the same three-periodic
Hamming-weight argument. The reviewer checked
24 lifted block cases at \(m=2,\ldots,9\) and
8,190 paths with 49,152 weighted coefficients
in an additional 54 ms V8 wall time. The explicit
block calculation is reproducible by composing
the signed update in the tree note.
