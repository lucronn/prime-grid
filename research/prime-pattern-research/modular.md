# Can a repeated rule generate a modular witness?

## Protocol · 2026-12-16

Use the [same Proth candidates and notation](jacobi.md). The
Frobenius proof needs only \(FF^*=0\bmod N\) and
\(T=[X^0]F^*\tau F\) coprime to \(N\). Try an exact witness with
two states per index digit. Test whether one state is impossible
and whether a time-independent or periodic sequence of small matrices
could generate a witness cheaply. Repeating one rule would permit
evaluating the associated sums by powering a fixed transition matrix.
Allow a different proposed rule for each input.

1. For \(m=5,\ldots,10\), use all odd \(d\le k<D\), with labels by
   exact trial division. On primes put \(g=a^k\) for the least
   quadratic nonresidue \(a\) and \(f_i=g^{-i}+(-g)^i\bmod N\).
   Predict \(FF^*=0,\ T=2d\bmod N\) and two states at the first
   cut. Try the same formula with the first small Jacobi nonresidue
   on composites, using a divisor as a direct rejection if encountered.
   Any false certificate rejects the criterion. Compare the digit
   transfer for every shift to direct convolution on both prime and
   composite inputs.
2. For a width-\(r\) matrix product with a repeated cell of one or
   more digits, try to prove a bound on repetitions by increasing
   the index length while preserving the congruences at the original
   prime. Use the linear space of all two-copy carry matrices of a
   cell, of dimension at most \(K^2\) for \(K=2r^2\). Test both
   invertible linear combinations and singular spaces. Check by
   enumeration every subspace of dimension at most two of the 2 by 2
   matrices over the field of five elements. Include the zero space.
   Compare the beginning of periodicity to the proposed limit.
3. For the singular case use irreducible diagonal constituents,
   a homogeneous central polynomial and finite-field projections.
   Check the central polynomial at dimensions 1–3 on a cyclic
   permutation with simple diagonal spectrum and on 32 matrix
   pairs per dimension over the field of 101 elements, seed 20261216.
   Require a second mathematical review. Give thresholds for widths
   2, 3 and 80. A bound leaving larger or aperiodic rules open
   cannot settle the cost of arbitrary formulas.

This is an exact representation test. No prime-density discount
will be inferred from constructing witnesses for already labeled
small primes. Keep the earlier confirmation blocks reserved.

### Follow-up after the first controls

The two-state witnesses passed on all 79 primes. The initial
universal proof gave a transient bound \(K^4(K^2+K)+K\), covering
widths through three. Independent review suggested using any
homogeneous product with nonzero trace on an irreducible component.
Test the resulting period threshold \(4r^3(2K^2+K+1)+K\) and check
the two proofs at the specified widths. The central polynomial
controls remain a check of the first route.

For aperiodic rules of width two, test whether every long interval of
cores must contain large coefficients even if the entries are chosen
separately for each prime. Use the number of pairs of inverse fibers
on which both polynomials are nonzero, a determinant of neighboring
zero positions and the height of a lifted primitive root. Test the
predictions of at most seven such pairs at every interior cut with
at least four low settings, and a determinant root following a common
power chain in every two sites above the first few. Check generalized
rank-two examples with extra spectral values and exhaustive small
support sets before inferring a target cost. Charge literal entries
only, with a separate assessment for implicit descriptions and
unsuccessful attempts.

## Two states suffice in the modular version

Let \(L=m-1,\ d=2^L,\ D=2d\). If \(p=N\) is prime, take a
quadratic nonresidue \(a\) and \(g=a^k\bmod p\), so \(g^d=-1\).
For \(u^d=-1\) put \(P_u=\sum_{i<d}u^{-i}X^i\). Its value at
every root of \(X^d+1\) is zero except at \(u\), where it is \(d\).
Set

\[
 F=P_g+P_{-g^{-1}},\qquad f_i=g^{-i}+(-g)^i\bmod p .
\]

The two selected roots are disjoint from their inverses.
Thus \(FF^*=0\) in the modular ring. Also \(F^*=\tau F\) and
\(T=[X^0](F^*)^2=2d\). These two conditions already imply primality
by the [Frobenius proof](jacobi.md). They avoid the large **integer**
coefficient ranks of the character formula.

Read the \(L\) binary digits of \(i\) from least to most significant.
Use row and column boundaries of ones, with a 2 by 2 identity at
each zero bit and
\(\mathrm{diag}(g^{-2^j},(-g)^{2^j})\) at a one in position \(j\).
Multiplying gives \(f_i\) with two states. The [aperiodic bound](two_state.md)
proves that one state is impossible. This construction still requires
the powers of \(g\) all the way to \(2^{L-1}\). Starting from a small
witness and checking the final square is the original Proth chain.

## The exact carry calculation

Allow arbitrary matrices \(M_{j,b}\) between row and column boundaries,
including rectangular bonds. At each digit abbreviate \(P=M_{j,0}\)
and \(Q=M_{j,1}\). Define \(S=P\otimes P+Q\otimes Q\),
\(B=Q\otimes P,\ C=P\otimes Q\). The two digit transitions for
the coefficient of \(X^t\) in \(FF^*\) are

\[
 A_0=\begin{pmatrix}S&0\\ B&C\end{pmatrix},\qquad
 A_1=\begin{pmatrix}B&C\\ 0&S\end{pmatrix}.
\]

Use the tensor squares of the two boundaries, start in carry 0
and subtract the final carry-1 state from carry 0. Indeed adding
\(t\) to an index gives the other index, and every wrap negates
the product by \(X^d=-1\). For \(T\) use \(S\) with the minus sign
between terms at the first bit only. A repeated cell of any number
of digits with width \(r\) on its boundaries thus gives square
matrices of size \(K=2r^2\) for each possible shift word in a cell,
and a single \(r^2\)-square transition for \(T\) outside the first bit.

## Why a long repeated segment is impossible

Suppose a certificate is valid at a prime \(p\). Take a segment of
identical cells above the least significant bit. If needed leave
the first cell fixed. Denote by \(\mathcal A\) the span of the cell
transitions for the product. Let \(W_t=\mathcal A^t\) denote the
linear span of words of length exactly \(t\), with \(W_0\) the
span of the identity. The following finite-field result is proved
in [matrix_period.md](matrix_period.md).

* For every \(t\ge 4r^3(2K^2+K+1)+K\), there is a positive \(Q\)
  with \(W_{t+Q}\subseteq W_t\), also valid for multiples of \(Q\).
* If \(\mathcal A\) contains an invertible matrix over the algebraic
  closure, \(t\ge K^2\) suffices.

For every fixed prefix and suffix of the digits of the shift, all
the scalar evaluations on \(W_t\) vanish. Therefore they vanish
on \(W_{t+Q}\) too. Choose a multiple of \(Q\) preserving \(T\)
as well. This is possible because powers of its \(r^2\)-square
matrix over the finite field are periodic after at most \(r^2\)
steps, by the decomposition into nilpotent and invertible parts.

Now the new index length \(L'\) is at least \(m\), with the **same**
prime \(p\). Since \(v_2(p-1)=m\) and \(p=1\bmod4\), successive
squarings increase this valuation by exactly one. Hence

\[
 p^{\,2^{L'-m}}\equiv 1+2^{L'}\pmod {2^{L'+1}} .
\]

In the new ring Frobenius realizes \(X\mapsto-X\).
As in the original proof \(FF^*=0\) then forces \(T=0\bmod p\),
contradicting its preserved nonzero value. This argument uses the
extended digits solely for a contradiction. The rule may depend
on the chosen input and need only repeat inside the segment.

## Limits and checks

Each number in the middle columns is a forbidden count of consecutive
repetitions **after** setting aside a cell containing the first bit.
The last column is the largest cell length in bits excluded when
the full target sequence repeats from its start, allowing a final
partial cell, without the invertibility assumption.

| Width | General | Invertible span | Cell length |
| ---: | ---: | ---: | ---: |
| 2 | 4,392 | 64 | 37,809 |
| 3 | 72,054 | 324 | 2,305 |
| 4 | 532,768 | 1,024 | 311 |
| 9 | 153,530,478 | 26,244 | 1 |
| 10 | 320,804,200 | 40,000 | 0 |
| 80 | 671,114,856,460,800 | 163,840,000 | 0 |

The stronger conditional bound covers a single repeated digit
through width 80. It does not imply the existence of a witness at
width 81. The unconditional result excludes such rules through
width nine. An independently reviewed refinement made the initial
central-polynomial bound unnecessary.

Run [python3 -B modular.py](modular.py). All 79 primes had the
predicted two-state certificates. The initial search for a Jacobi
nonresidue found 215 small divisors on the 425 composites. All 210
remaining composites failed the product equality. The transfer
agreed with direct convolution at 100,416 shifts on candidate
inputs and on 32 further noncommuting matrix controls. These are
small interval checks, with no common sieve applied before labeling.

The 963 spaces tested in \(M_2(\mathbb F_5)\) had eventual periods
1 through 6, beginning by step two in singular spaces and three
in spaces containing a unit. All 99 tests of the original central
polynomial agreed with scalarity, with a nonzero cyclic example
at each dimension. Apple M4, Python 3.14.6, NumPy 2.5.1, 0.32 s
wall, 0.28 s CPU, 29.6 MiB peak RSS. The two-state witness is a
representation improvement. Generating and independently checking
it gives no measured discount to the [same candidate, sieve and
proof budget](jacobi.md).
