# How much can changing the radix save in a shared squaring loop?

A single [paired calculation](grid_parallel_pelldiskmiddenserectsignsamplerotate.md) can serve both
signs at a cell. I tested whether we could write much smaller fractions
in place of the large integer residues. With the dense storage rules
below, writing these fractions for the powers of two scanned from
low to high takes **over 1.87 T4-years** on the modeled 50% prefix,
even allowing the second sign free. The high-to-low calculation
has a separate statistical check. Twelve random cells passed its
expensive-window threshold. Under the one-year hypothesis in this
model that outcome had probability below **0.000615**.

These are costs of explicitly writing a state at each step and
charging cells separately. They allow variable-width coefficients and
changing roots of unity. Fused updates, sparse formulas, arithmetic
kept entirely on chip or sharing one write across many cells require
separate analysis. The test count comes from the
[probability model](grid_parallel_pelldiskmiddenserectsignsampleaudit.md). The window sample concerns
the actual exponents in that prefix, independently of primality.

[Replay](grid_parallel_pelldiskmiddenserectsignsampleheight.py) ·
[Prior rational calculation](grid_parallel_quotient.md#how-rapidly-a-shared-fraction-grows)

## The representation

Write \(N=U^2+U+1,\ U=(\epsilon B)^D,\ D=3^{14}\). Let
\(m=332197094\) so \(N>2^m\). At each step allow the rationals or
any of the nested fields \(K_j=\mathbf Q(\zeta_{3^j}),\ 1\le j\le15\).
The primitive roots are compatible under cubing and specialize to
\((\epsilon B)^{3^{15-j}}\bmod N\). The cyclotomic polynomial vanishes
there because its value is \(U^2+U+1\). The field degree d is 1 or
\(2\cdot3^{j-1}\).

Store a quotient \(\alpha=A/C\) whose denominator is a unit on
specialization. A and C have integer coefficients in the power basis
of degree below d. If the largest absolute coefficient needs b bits
with \(b\ge1\), charge only \(c=db\) bits, counting a single dense
vector at the larger width. Successive degrees can differ by a factor
up to 27 either way. For a cell with both signs, follow the minus
component only. For a single sign follow its own component. The
charge applies to an explicit representation on that component,
including one which simultaneously works on both.

## One unequal transition

For a step \(x'\equiv 2^a x^2\bmod N,\ a=0,1\), consider the
algebraic discrepancy
\[
             A'C^2-2^a A^2 C'
\]
in the larger field of degree \(d_*=\max(d,d')\).
If nonzero, its absolute norm is a positive multiple of N. Indeed
specialization gives a surjection from the integers of the larger
cyclotomic field to \(\mathbf Z/N\mathbf Z\), and the principal
ideal of the discrepancy is in the kernel.

Write h for absolute logarithmic height in bits. The mean over
embeddings of \(\log_2\max(|A|,|C|)\) is at most
\(b+\tfrac12\log_2(3d)< b+12.5\). By orthogonality over all
\(3^j\) roots, the mean square over the primitive ones is at most
\(3/2\) times the sum of the coefficient squares for each polynomial.
Use the sum of both mean squares and concavity of log. The rational
case also satisfies the inequality. This bound also applies to
\(h(\alpha)\), since the finite-place terms for integral coordinates
are nonpositive. The norm bound gives
\[
      m<d_*(2b+b'+40)\le54(c+c').
\]
For the last step the slopes in b and b' are sufficient by the degree
ratio, and \(43d_*\le54(d+d')\) at \(b=b'=1\).
The replay checks all 100 ordered degree pairs. Thus an unequal step
charges at least \(C_0=\lfloor m/54\rfloor=6151798\) bits.

## Exact windows, high to low

Consider 32 consecutive states and the intervening 31 bits of the
ordinary exponent \(e=(N-1)/P\). On the paired path these are the
ordinary bits of the minus exponent. On a single sign they are the
ordinary bits of that sign. If every transition is an algebraic
equality, then \(\alpha_{31}=2^k\alpha_0^{2^{31}}\) for k represented
by those 31 bits.

Two is inert and unramified in every allowed field. Indeed two has
order \(2\cdot3^{14}\) modulo \(3^{15}\), checked by the replay,
which implies maximal order at each lower level. The valuation
normalized by \(v(2)=1\) is integral and has weight one in absolute
height. Hence
\[
       h(\alpha_{31})\ge |2^{31}v(\alpha_0)+k|.
\]
If the first eight bits are mixed, then
\(2^{23}\le k<2^{31}-2^{23}\). This forces the final coefficient
width above \(C_0\). Thus every mixed window, exact or otherwise,
charges at least \(C_0\) in total.

## Exact windows, low to high

Here the squared state is \(2^{2^i}\bmod N\). Every window charges
at least \(C_0\). If an initial state uses \(K_{15}\) its degree
already exceeds \(C_0\). Otherwise the represented number cannot
be a root of unity. The cubic character of two at \(-1+U\omega\)
is nontrivial by the [reciprocity calculation](grid_parallel_pelldiskmiddenserectsignsample.md#the-forced-cubic-value).
For a composite the same residue symbol is a product over prime
ideals with their multiplicities, since \(-1+U\omega\) is primary
and prime to six. At least one rational prime divisor p of N must
therefore have two a noncube. Every p dividing N satisfies
\(3^{15}\mid p-1\), so the order of \(2^{2^i}\) modulo that p
is divisible by \(3^{15}\). Roots of unity of \(K_j\) have order
dividing \(2\cdot3^j\).

For completeness, a nonzero nontorsion \(\alpha\) in any of these
fields has \(h(\alpha)>1/6\). Let \(\sigma\) send the roots of
unity of odd order to their fifth powers. The discrepancy between
\(\alpha^5\) and \(\sigma\alpha\) is nonzero, since iterating an
equality would make \(\alpha\) torsion. Its homogeneous numerator
\(A^5\sigma C-C^5\sigma A\) is divisible as an ideal by
\(5(A,C)^5\sigma(A,C)\). Away from five the common factors suffice.
Above five divide out the common local power of five first, using
that five is unramified and \(\sigma\) acts by Frobenius on each
residue field. Taking norms and bounding the sum of two terms at
each embedding gives \(6h(\alpha)+1\ge\log_2(5)\).
Along 31 exact squarings the height therefore exceeds \(2^{31}/6\),
forcing width greater than \(C_0\).

## Counting the writes

The selected 2,977,921 labels occupy 2,366,467 cells. There are at
least 332,197,036 windows per cell since \(P<2^{28}\). Each state
is charged at most 32 times. Divide the resulting bit total by
\(8\cdot320\cdot10^9\cdot31557600\) for the low-to-high bound.
For high-to-low scanning, if every cell has at least 99% mixed
windows, the bound is 1.85199 years. To fit one year, at most
53.996% of the cells could meet that threshold.

I drew 12 independent uniform indices with replacement using the
operating system random source, before counting any of these windows.
The replay fixes the drawn indices and tests the same threshold.
One bitwise comparison counts transitions in the binary expansion.
The OR of seven adjacent transition bits detects the mixed windows.
A direct string scan checks the indexing on 4,095 controls.

| Draw | All windows | Mixed windows |
|---:|---:|---:|
| 0 | 337,467,128 | 334,827,913 |
| 1 | 338,528,704 | 335,883,486 |
| 2 | 337,871,965 | 335,230,919 |
| 3 | 337,170,512 | 334,542,469 |
| 4 | 336,641,883 | 334,009,972 |
| 5 | 335,365,833 | 332,746,795 |
| 6 | 334,312,912 | 331,699,992 |
| 7 | 339,247,706 | 336,594,007 |
| 8 | 338,306,448 | 335,657,513 |
| 9 | 336,145,281 | 333,514,969 |
| 10 | 336,634,684 | 334,005,270 |
| 11 | 338,313,703 | 335,670,852 |

All twelve exceeded 99%. Under the one-year hypothesis the chance
of this event is at most \(0.53996^{12}<0.000615\). This is a
sampling test, with no assumption of randomly distributed exponent
bits. The low-to-high bound uses no sampling. Run the replay with
`--pair 0` through `--pair 5` separately to regenerate all rows on one
low-priority thread. Only the exponents are required for this check.
