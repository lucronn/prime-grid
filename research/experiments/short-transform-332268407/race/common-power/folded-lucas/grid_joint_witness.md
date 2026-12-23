# Joint checks on the first doubled-grid scalar

The [subsequent two-diagonal pass](grid_joint_diagonals.md) uses these
605 exclusions, then resolves a further 30,892 terms of the original read.

Two archived divisor lists and a set of individual witnesses give **607
new verified prime divisors on 605 distinct labels** in the first
[doubled-grid read](grid_scalar_double.md). These prove zero input
parity on 569 even and 36 odd labels. They leave **285,564 unresolved
inputs** to that read.

A separate filter changes the read by canceling 27,218 terms with a
known square divisor. It needs exactly 300 additional squarefree
dilations when their prime divisors are at most 217,733. The resulting
coefficient has 258,346 unresolved terms. Evaluating either coefficient
at prize size remains open.

[Replay](grid_joint_witness.py) · [Cached first mask](grid_joint_witness.bits.z)

## Transferring the factor records

Use \(B=2^{332192806}\), \(N_u=1+B(3u+1)\), \(Z=2^{28}\), and
\(n=6,989,131\). The original input is \(b(N_u)=\tau(N_u)/2\bmod 2\).
All \(N_u\) are 17 modulo 24. For \(q>Z\) the only possible multiplier
at a relevant label is
\[
                3u+1=(-B^{-1})\bmod q,
\]
as \(3n+1<Z\).

* A record at index \(j\) in the [paired archive](paired_band.py)
  already supplies \(-1/(2B)\) modulo \(q\). For the Riesel progression
  it is \(-2(2^{30}+1+6j)\). On the Proth progression it is
  \(5^{24}(1+6j)2^{-55}\). Double the residue, reduce it modulo \(q\)
  and check the resulting label against the earlier unresolved mask.
  This gives 485 distinct pairs.
* The historical [Mersenne records](proth_cm58wraplogarchive.py)
  supply another 122 pairs. At each retained record the replay
  checks \(2^p=1\bmod q\) at the archived prime exponent \(p\).
  It computes the new negative inverse power by modular halving.
  Two pairs occur in both archives.
* The individual [earlier runs](proth_cm58wraplogarchive.py) supply
  \((1931393,17180267969)\) and \((6844027,42901973599)\).
  The only other new witness above \(2^{34}\) is the Mersenne
  transfer \((5745576,81079376767)\).

For each pair the replay independently checks that \(q\) is prime and
\(q\parallel N_u\) by positive powering modulo \(q^2\). A parity one
would require \(N_u/q\) square, forcing \(q=17\bmod24\).
In all 86 such cases a nonresidue of \(qN_u\) at a prime through 19
rules out a square. Two labels, 323,506 and 5,469,832, have two
different new divisors apiece.

| Inputs to the first read | Ordinary trial survivors | Square small-prime part greater than 1 | Total |
|---|---:|---:|---:|
| After the original 28-bit screen | 281,718 | 27,305 | 309,023 |
| After the prior odd-label witnesses | 258,872 | 27,297 | 286,169 |
| After these additional witnesses | 258,346 | 27,218 | 285,564 |

The ordinary count includes proper-power exceptions that the decoder
sets aside when selecting a prime. These later witnesses lie outside
the original conditional probability calculation.

## One filtered theta coefficient

Put \(W(q)=\sum_{a>0,3\nmid a} q^{a^2}=qR(q^3)\),
\(S(z)=R(z^3)\), \(P=W^{17}(1+W^3)\), and \(v=1375\).
For a set \(D\) of squarefree integers greater than one and coprime
to six, let
\[
 P_D(q)=P(q)+\sum_{d\in D}P(q^{d^2}),\qquad
 T(q)=W(q)^B W(q^3)^{vB}.
\]
At \(M=1+B(3n+2+3v)=1+5\cdot2^{332192828}\),
\[
 [q^M]P_D(q)T(q)
 =\sum_{u=0}^n [q^{N_u}]P_D(q)\,[z^{n-u}]R(z)S(z)^v .
\]
Indeed \(T=q^{B(1+3v)}R(q^{3B})S(q^{3B})^v\). The empty choice of
\(D\) gives the original first scalar. Thus every dilation uses the
same set of shifts, and a single choice of \(D\) acts on all the
weighted positions together.

For the constructed \(D\) the new input is exactly
\[
      b(N_u)\left(1+\sum_{d\in D}[d^2\mid N_u]\right)\pmod 2.
\]
In fact removing a square keeps every prime-exponent parity fixed.
With two or more odd exponents, all contributions are zero. With
just one odd exponent, changing it could affect the answer only for
a selected prime \(p=17\bmod24\) with \(p^3\mid N_u\). Then \(pN_u\)
would have to be square. The replay checks all 1,543 such cube
incidences in the entire prefix and finds a local nonsquare witness
for each. This also preserves all zeros certified before filtering.

The changed scalar differs from the original by the unknown XOR over
the canceled square positions. The 29-read model applies to the
original questions.

## Minimum size of the filter

For each remaining label compute \(r_u\), the product of the primes
\(5\le p\le217733\) whose squares divide \(N_u\). The progression
of these labels is
\[
       u\equiv(-B^{-1}-1)3^{-1}\pmod{p^2}.
\]
The replay checks \(r_u=1\) against the original trial flag on every
remaining label. The 27,218 other labels have 303 distinct profiles
\(r>1\). All their nonunit divisors together form a set of 308 columns.

Write \(x_d=[d\in D]\). For every observed profile \(r\) we need
\(\sum_{1<d\mid r}x_d=1\) in the binary field. The only columns
absent from the observed profiles are 391, 731, 1,699, 2,537 and 11,069.
Fix their five bits. Processing the profiles in increasing order
then forces \(x_r\) from the values on proper divisors of \(r\).
These are all the solutions within the stated prime bound.

| Added dilations | 300 | 302 | 304 | 306 | 308 |
|---|---:|---:|---:|---:|---:|
| Solutions | 3 | 10 | 12 | 6 | 1 |

A further lower bound allows any larger prime factors in the square
selectors. Since \(217733^2>n\), a selector containing such a prime
can reach at most one label. Grant arbitrary one-label corrections
at unit cost. If profile \(r\) occurs \(m_r\) times, leaving its
equation unsatisfied costs \(m_r\). Put \(m_r=0\) for each free column.

Start with every column selected. All profile equations then hold,
because a nonunit squarefree integer has an odd number of nonunit
divisors. For any column \(r\), toggling all columns divisible by
\(r\) changes only its own equation. Indeed a multiple \(s\) of \(r\)
has exactly \(2^{\omega(s/r)}\) divisors divisible by \(r\).
These operations form a basis. If the toggle costs at most \(m_r\)
bits, a solution can enforce the equation without increasing cost.
Only 16 toggles remain. The replay exhausts their 65,536 subsets.
Even with arbitrary one-label corrections the minimum is **289**,
attained with 277 low-prime selectors and 12 corrections. This
bounds indicator filters that cancel each marked position individually.

After dividing out the complete smooth square parts through \(Z\),
the residual cofactors are nonsquare and pairwise coprime. A shared
prime would divide \(3B(u-u')\) while exceeding \(Z>n\).
Consequently two different remaining labels cannot cancel merely
by having the same squarefree kernel.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_joint_witness.py
~~~

The normal replay regenerates the first support and checks the
factor projections, selectors and lower bound. At three smaller
scales it compares the theta products with independent divisor
counts on 1,188 inputs to the original and changed reads, including
29 changed bits.

The zlib cache contains 873,642 low-bit-first bytes of first-read
support intersected with the parity mask, followed by the ordinary
trial flags packed in increasing order of the 309,023 set labels.
The optional `--verify-cache` argument regenerates both original
28-bit masks and compares the complete cache. The Python function
`unresolved()` returns the 285,564 sorted labels. For a further
subset, `square_filter(labels)` returns the retained labels and
the tuple of extra dilations.
