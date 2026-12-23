# Can short formulas share the Proth prefix powers?

A rational polynomial in the shift \(X_j=2^{32j}\) collapses to a
single rational number across a row of the [shift grid](grid_affine_word_shifts.md).
Even allowing a free correction of one in either direction for
each candidate, a degree-1,024 formula with coefficients as large
as \(2^{2^{35}}\) cannot cover 99% of every row at every prefix
step on the 8,924,558 survivors. An independent formula is allowed at
each step of each row.

For four reduced candidates, optimizing a common fraction over 31
denominators and all 81 correction patterns cut the median size
from 3,076 to 3,066 bits. [Replay](grid_affine_word_compress.py)

## Which states are represented?

Write \(D=2^{24},\ b=2^h u\) with u odd. There are 81 rows.
The odd columns have already been eliminated. Renumber the even
columns by \(k=2j,\ 1\le j\le M=2^{18}\). Then
\[
 n_j=1+b^D X_j>2^N,\qquad N=332204005,\qquad b<2^{20}.
\]
For any subset J within a row, the [difference bound](grid_affine_word_shifts.md#can-one-exponent-screen-the-entire-grid)
gives
\[
 \log_2\operatorname{lcm}_{j\in J} n_j \ge |J|N-\Lambda,
 \qquad \Lambda=16M(M-1).
\]
This includes subsets with common factors.

All individual Proth exponents in a row start with the binary digits
of \(u^D\), followed by varying numbers of zeros. The least common
multiple of the full grid's exponents starts with the digits of
\(V^D\), where \(V=\operatorname{lcm}_b u\). We consider both
schedules. Having absorbed a prefix e of the relevant exponent,
the state is \(3^e\bmod n_j\). A new bit t takes a residue z to
\(3^t z^2\bmod n_j\). Three is a unit at every position.

At each state i, a represented position satisfies
\[
 3^{e_i}\equiv P_i(X_j)/Q_i(X_j)+\delta_{ij}\pmod{n_j},
 \qquad \delta_{ij}\in\{-1,0,1\}.
\]
Both polynomials have integral coefficients of magnitude at most
\(2^w\) and degree at most \(d\le1024\). The denominator must be
invertible wherever it is used. The choice of represented positions
and corrections is free and can change between steps.

Every \(X_j\) equals \(-b^{-D}\) modulo its own \(n_j\).
Substitute that rational into both polynomials and multiply each by
\(b^{Dd}\). The resulting integers \(A_i,C_i\) give one common
fraction \(R_i=A_i/C_i\) for that row at that step. Since b is
invertible, so is \(C_i\) on represented positions. Any state used
in this argument has at least one represented position. The corrected
value \(x_i=R_i+\delta_{ij}\) is nonzero. Both \(|C_i|\) and
\(|A_i+\delta_{ij} C_i|\) are bounded by \(2^H\) with
\[
 H=w+20Dd+16.
\]
The slack covers two polynomials with at most \(d+1\) terms each.
We call the base-two log of the larger absolute component of a
reduced fraction its height.

## Why local corrections cannot follow a long path

Number 47 consecutive states from 0 to 46, with edge i processing bit
\(t_i\) from state \(i-1\) to i. Use windows where bits 2 through 7
contain both values. Call an edge exact on a position represented at
both ends if \(x_i=3^{t_i}x_{i-1}^2\) as rationals.
This extends the [exact-edge argument](grid_axis_prefix.md#bound-for-one-path)
to fractions with independent corrections.

Suppose every triple of consecutive edges has some position
represented on all four states and exact throughout. The position
may differ from triple to triple. On two consecutive exact edges,
the middle value is positive and has even 2-adic valuation because
it is a square times one or three. If two paths give distinct middle
values x and \(x+m\), then m is a positive integer. The next values
differ by
\[
 3^{t_{i+1}}m(2x+m)>m^2 .
\]
That difference is an integer at most two because both next values
are unit corrections of the same fraction. This forces \(m=1\),
\(t_{i+1}=0\), and \(x=1/2\), violating the even valuation.
Thus the middle value is unique.

Two adjacent triples share two edges, so their middle values there
agree. The forward update is deterministic. Starting with the first
triple and appending the last edge of each successive triple therefore
gives an exact path from state 1 to state 46. Its endpoint is
\(3^a x_1^{2^{45}}\) with a encoded by the 45 bits \(t_2,\ldots,t_{46}\).
The first six are mixed, hence \(\min(a,2^{45}-a)\ge2^{39}\).
If \(x_1=\pm3^r\) with r integral, the absolute exponent of three
at the endpoint is at least \(2^{39}\). Otherwise some prime other
than three survives with multiplicity at least \(2^{45}\) in the
reduced numerator or denominator. Both cases contradict \(H<2^{39}\).

Consequently some triple has no such exact path. For each position
represented on all four of its states, at least one of the following
integers is nonzero and divisible by \(n_j\):
\[
 3^{t_i}(A_{i-1}+\delta C_{i-1})^2 C_i
 -(A_i+\delta' C_i)C_{i-1}^2 .
\]
There are at most 27 choices, three edges times nine correction pairs.
Each magnitude is at most \(2^{3H+2}\). The product of the nonzero
integers is a multiple of the LCM of all these positions. Applying
the difference bound once, their count is at most
\[
 C=\left\lfloor\frac{27(3H+2)+\Lambda}{N}\right\rfloor.
\]

## Coverage bounds

If each state represents at least 99% of a row containing m selected
positions, at least \(0.96m\) occur on all four states of every
triple by the union bound. At least one row has \(m\ge\lceil L/81\rceil\)
for L selected positions. Both cases below violate \(0.96m\le C\)
with \(w=2^{35}\).

| Selected L | Minimum busiest row | Degree d | H | C |
|---:|---:|---:|---:|---:|
| 8,924,558 | 110,180 | 1,024 | 377,957,122,064 | 95,465 |
| 5,620,572 | 69,390 | 640 | 249,108,103,184 | 64,048 |

The second size comes from the [half-chance model](grid_affine_word_shifts.md#what-the-odds-assume).
The coverage proof holds for any selection of at least that size,
independent of the prime-density heuristic.

We can also allow a pooled omission budget across all sampled
state-position pairs. Each disjoint mixed window in row r forces at
least \(\max(0,m_r-C)\) omissions in that row. The replay takes the
first and last 65,536 bits of each \(u^D\), and the first and last
262,144 bits of \(V^D\). Windows within each block are aligned at
its low end and use only complete groups. Each row has at least
2,676 mixed windows of length 47, totaling 218,751. The common
exponent has 10,796. The respective lower bounds on the fraction
of pairs omitted are
\[
 \frac{2676L-218751 C}{2\cdot65536L},\qquad
 \frac{10796(L-81 C)}{2\cdot262144L}.
\]
With \(w=2^{32}\), these figures exceed a 1% pooled budget.

| Selected L | Degree d | C | Row exponents | Common exponent |
|---:|---:|---:|---:|---:|
| 8,924,558 | 512 | 46,245 | 1.17682% | 1.19489% |
| 5,620,572 | 256 | 25,301 | 1.29035% | 1.30835% |

The percentages are rounded down. They apply to the sampled blocks.

## Formulas in the ordinary column index

For a different approach, compute each numerator and denominator by
at most j linear updates on at most \(2^{20}\) coordinates, followed
by a linear readout. Allow integer entries of magnitude at most
\(2^{256}\) in the initial vector, update matrices and readout.
Each matrix step grows the magnitude bound by at most \(2^{256+20}\).
Even a free integer correction of magnitude \(2^{32000000}\) gives
a height bound
\[
 H=256+(2^{18}+1)(256+20)+32000001=104352277.
\]
For ordinary polynomials in j of degree at most \(2^{20}\) and
coefficients of magnitude at most \(2^{2^{25}}\), the same
correction gives \(H=2^{25}+18\cdot2^{20}+21+32000001=84428822\).

Both satisfy \(3H+2<N\). A nonzero cleared edge difference divisible
by even one modulus is now too large. Every continuously represented
position must therefore follow an exact rational path. For 34 states,
the 33 edge bits with the first six mixed force endpoint height at
least \(2^{27}\) by the same exponent argument. This exceeds both
bounds. Each position must miss at least one state in each such
window. The row samples have at least 3,694 windows each, totaling
302,270. The common sample has 14,960. Both require over 2.81%
omissions among the sampled pairs.

## Checks and scope

The replay encloses the leading bits of each odd power by 24 rounds
of integer squaring with outward rounding and 80 guard bits. Both
endpoints give the same bit length and requested high bits. Modular
powers give the low bits. The shared odd power has 8,901,022,856 bits.
For \(u=7\) the replay also computes the complete 47,099,600-bit
exponent, confirms both end blocks, and counts 970,598 mixed windows
of length 47 and 1,341,866 of length 34.

On a reduced row \(n_i=1+56^{128}4^i\), screening \(1\le i\le32\)
through 127 and retaining pairwise coprime entries gives indices
4, 8, 12 and 28. Their product has 3,078 bits. For each of the 360
prefixes of \(7^{128}\), the Chinese remainder theorem gives the
combined residue z and all 81 possible correction residues c.
For each \(1\le q\le31\), take the two circular neighbors of
\(qz\) among the sorted \(qc\) modulo the product. Centering their
differences gives the smallest possible \(|p|\) for that q. Minimize
\(\max(|p|,q)\) across q and verify the selected fraction separately
against every modulus. After excluding the first 16 states, the
centered integer had median length 3,076 bits. The optimized fraction
had median 3,066 bits and minimum 3,056 bits.

This experiment optimizes direct fractions with small denominators.
The coverage bounds concern the stated representations of intermediate
binary powers. Algorithms that skip these states, use other encodings
or compute a final aggregate directly remain open. These results
give no runtime estimate for such algorithms.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_compress.py
~~~
