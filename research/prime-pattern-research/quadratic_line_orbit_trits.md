# Character orbits of three ideal factors

## Protocol · 2026-12-18

On the [screened line](quadratic_line_character.md), write
\(G=(A+d\sqrt2)\), with the nonzero trit \(s=L(G)\).
Count factorizations \(IJK=G\) according to the three trits
\((L(I),L(J),L(K))\). Compare unrestricted, common-gcd-one
and pairwise coprime triples. A nonzero total trit excludes
a fixed cyclic rotation of the trit labels. Test whether choosing
a representative before reduction modulo three gives the desired
prime count, and whether the full unrestricted histogram rescues
a failed scalar.

1. Multiply a single prime of trit 1 or 2 by \(q^e\), using
   all three trits for \(q\) and \(0\le e\le27\).
   Predict that a zero-trit cube preserves the complete
   unrestricted histogram modulo nine. Test period nine
   modulo three even at nonzero trits by a generating series.
   Seek the exact residue classes at which the histogram of
   a prime is reproduced. Include a negative control using
   exact counts. Distinguish a local algebraic identity from
   an assertion of existence on the finite target line.
2. Compare literal allocations of two distinct primes, each
   with exponent zero through six, against the character
   generating series, the ordinary and primitive local counts
   and a separate unitary double split. Use all trit assignments
   and compare only nonzero-total cases when orienting orbits.
   Check that removing the final gcd test can give a wrong answer.
3. Use the actual two-prime character on split ideals through
   4096 and a concrete pair of prime ideals for the invisible
   cube collision. Check the discriminating power of additional
   finite additive trits. Compare with the same small line
   \(k=33,\ j=7\), both signs and all odd parameters in range,
   keeping inputs passing both gcds. Check the counts against
   direct primality. Any disagreement rejects the corresponding
   exact formula. Include skipped inputs and cost the unresolved
   universal support. No full-size arithmetic, new prediction
   set, target search, GPU or Colab.

### Refinement before the complete replay

The first few unrestricted spectra for one orientation suggest
that the visible collisions require \(9\mid e\) modulo three and
\(27\mid e\) modulo nine. Test both directions over the full
period. Try all linear weights on the three representatives at
total trit one, using a prime, a semiprime and a cube multiple.
Check simultaneous trits with two-dimensional labels and three
equal local cubes on distinct prime factors.

For the constructive alternative, group at \(U=IJ\) and keep
only the count and second moment of \(L(I)-L(J)\). Compare
individual rows with literal triples under all three gcd rules.
Test a lower bound of \(2^{98}\) distinct nonempty squarefree
rows after the deep sieve by pairing fully split primes in
\((2^{59},2^{60}]\) having the same vanishing status for \(L\).
Use the existing [sieve endpoint bound](quadratic_line_three.md)
and rigorous logs for the count of primes.

### Refinement after the pair test

The moment's count-only term sums to a multiple of three on
every nonunit. Test deleting it and restricting the remaining
sum to squarefree \(U\), comparing with the pairwise answer.
The active/inactive pairing argument can lose its guarantee
after deleting that term. Use the fixed active prime from the
[character test](quadratic_line_character.md) to toggle the
weight of a split prime in \((2^{82},2^{83}]\), and require
more than \(2^{74}\) nonempty norms for any constant shift.

## Exact orbit count

Write \(t=\sqrt2\) and \(L=L_7-L_P\) as in the
[character construction](quadratic_line_character.md).
On this line the two gcds select a unique oriented prime
ideal above each rational factor. The norm therefore
identifies the divisor lattices of \(G\) and \(N\).
The surviving \(s=L(G)\) is nonzero. A triple of trits
with sum \(s\) has exactly two equal entries, since
three distinct or three equal trits sum to zero. Each
cyclic orbit has exactly one representative with
\(L(I)=L(J)\). Its labels are \((r,r,r+s)\). Write
\(H_r\) for that cell's count. Rotation determines all
other cells, and \(\sum_r H_r\) divides the number of
ordered triples by three **over the integers**.

For \(\mathfrak p^g\parallel G\) the three unrestricted
exponents form a weak composition of \(g\) into three parts.
There are \(\binom{g+2}2\) choices. Requiring the minimum
to vanish leaves \(3g\) choices. Pairwise coprimality
allows exactly three choices. After multiplication over
the primes and division by three, the last two answers
are zero modulo three for two or more prime factors.
At a single prime power they give \(g\) and 1 respectively.
The [target power exclusion](quadratic_line_middle.md)
makes either a prime flag on the screened line.

The unrestricted answer is nonzero modulo three exactly
when one exponent belongs to \(1,2,4,5\bmod9\) and every
other exponent is divisible by three. Indeed, the local
counts modulo nine, from residue zero to eight, are
\[
                  1,3,6,1,6,3,1,0,0 .
\]
The nonzero total trit ensures at least one exponent
outside \(0\bmod3\). The four exceptional residues give
normalized trits \(1,2,2,1\) respectively. This includes
the unwanted \(p^a d^3\) terms with coprime \(p,d\).

## Can individual character cells remove the cubes?

For distinct prime ideals \(\mathfrak p,\mathfrak q\),
with \(L(\mathfrak p)\ne0,\ L(\mathfrak q)=0\), multiplication
of \(\mathfrak p\) by \(\mathfrak q^e\) scales **every**
ordinary histogram cell by \(\binom{e+2}2\). At \(e=3\)
the multiplier is 10. Any function of all 27 cells
modulo nine has identical inputs on the prime and this
composite. Exact integer totals separate them. For a
concrete pair use \((-1+3t)\) and \((-1+7t)\) of absolute
norm 17 and 97 with trits one and zero. This establishes
an algebraic collision. Whether a particular factorization
occurs on the finite target line is a separate question.

For any tuple of additive trits of \(\mathfrak q\) let
\(x_i\) translate the labels in slot \(i\) by that tuple.
In the group algebra \(x_i^3=1\). The ordinary kernel at
exponent \(e\) is the coefficient of \(u^e\) in
\[
 \prod_{i=1}^3(1-x_i u)^{-1}
 =\frac{\prod_{i=1}^3(1+x_i u+x_i^2u^2)}{(1-u^3)^3}.
\]
For \(e=3m+a,\ 0\le a<3\), a numerator term of degree
\(3j+a\) contributes multiplicity \(\binom{m-j+2}{2}\),
where \(j=0,1,2\). The same quadratic gives zero for
\(m<j\). Since two is invertible at three, shifting
\(e\) by \(3^{k+1}\) preserves every cell modulo \(3^k\).
Thus any collection of such trits misses a ninth power
modulo three and a 27th power modulo nine, even at a
visible prime. Also, the cube of the kernel for \(e=3\)
is the identity modulo three by Frobenius. All translations
cube to the identity and the multiplicities sum to 10.
Consequently three distinct prime cubes of the same vector
are invisible together modulo three.

The full-period replay at a **single** trit gave the
following necessary and sufficient conditions for equality
with the prime's ordinary histogram, for either prime trit
one or two.

| Character of the extra prime | Modulo three | Modulo nine |
|---|---:|---:|
| Zero | \(3\mid e\) | \(3\mid e\) |
| Nonzero | \(9\mid e\) | \(27\mid e\) |

Even if all individual prime trits are nonzero, a linear
weight on the three cells fails on a small example.
For total trit one the spectra \((H_0,H_1,H_2)\bmod3\)
for a trit-one prime, two distinct trit-two primes, and
a trit-one prime times a different trit-one prime cubed are
\[
            (1,0,0),\quad (1,0,2),\quad (2,0,2).
\]
The last is the sum of the first two, ruling out outputs
\(1,0,0\). The replay exhausted all 27 linear maps.

## Two moments implement the primitive correction

Group first by \(U=IJ\mid G\), so \(K=G/U\). At each
\(\mathfrak p^e\parallel U\) let \(i\) be the exponent
in \(I\) and \(v=L(\mathfrak p)\). If \(\mathfrak p\nmid K\),
every \(i=0,\ldots,e\) is admissible. Otherwise the primitive
condition allows only \(i=0,e\). The two lists can differ
only when \(\mathfrak p^2\mid U,\ \mathfrak p\mid K\).
Let \(A_{\mathfrak p}\) count the choices and
\(B_{\mathfrak p}=\sum_i((2i-e)v)^2\). The two cases give
\[
 (A_{\mathfrak p},B_{\mathfrak p})=
 \begin{cases}
 (e+1,e(e+1)(e+2)v^2/3)&\mathfrak p\nmid K,\\
 (2,2e^2v^2)&\mathfrak p\mid K .
 \end{cases}
\]
Divide by three in the integers first. The first moment
vanishes by reflection. Summing the selector
\(1-(L(I)-L(J))^2\) over all splits kills all cross terms,
leaving the following contribution modulo three.
\[
 M(U)=\prod_{\mathfrak p} A_{\mathfrak p}
 -\sum_{\mathfrak p} B_{\mathfrak p}
                       \prod_{\mathfrak r\ne\mathfrak p} A_{\mathfrak r}.
\]
It takes two trit accumulators per supplied row. Always
using the first list gives the ordinary count. For pairwise
triples take only unitary \(U\) and always use endpoints.

The first product in \(M\) sums to zero modulo three over
all \(U\mid G\) for nonunit \(G\). Its local sum at exponent
\(g>0\) in \(G\) is \(1+2(g-1)+(g+1)=3g\).
For squarefree \(U\), put \(T(U)=\sum_{\mathfrak p\mid U}v^2\),
the number of factors with nonzero trit modulo three.
Both lists agree and \(M(U)=\mu(U)(1-T(U))\).
In fact, for **every** constant \(h\in\mathbb F_3\) the
squarefree sum alone gives the pairwise flag when \(s\ne0\).
\[
 \sum_{U\mid G}\mu(U)(h-T(U))
     =[\omega(G)=1]\pmod3 .
\]
To see this, sum each factor's \(v^2\) over subsets of
the other factors. Only the singleton support can survive,
and then \(s\ne0\) forces \(v^2=1\). This also explains
why the simplified sum gives 1 at an off-line square of
a single visible prime while the primitive answer gives 2.
Conjugation preserves \(v^2\), so each supplied rational
squarefree norm now has one coefficient across its roots.
Replacing \(T\) by \(\omega\) gives the familiar ordinary
Möbius derivative. All these versions still need the
signed divisor sum.

## Nonempty support after the deep wheel and both gcds

Each fully split rational prime away from \(AD\) admits
four roots in \(c\), with both orientations of the quadratic
ideal. For \(y=2^b,\ z=2^{b+1}\), the number of such primes
in \((y,z]\) is at least
\[
 2\left\lfloor
   \frac{(z-y)/8-(z/\log z+y/\log y)/160}{\log z}
 \right\rfloor-\left\lfloor\frac{4k+4}{b}\right\rfloor .
\]
Apply the two endpoint theta bounds separately in the
classes \(1,15\bmod16\), then discard all possible factors
of \(AD\). Here \(k=83048208\).
[Root proof](quadratic_line_start.md) ·
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

* For \(h=1\), the bound at \(b=59\) gives at least
  3,452,668,965,524,761 primes. At least half have the
  same vanishing status. Pairing distinct primes within
  this group gives \(T=0\) or 2, hence at least
  1,490,115,373,187,227,907,845,013,013,390 distinct
  nonzero norms below \(2^{120}\).
* For **any** fixed \(h\), take \(b=82\). For each such
  prime \(p\), use \(p\) if \(T(p)\ne h\), otherwise use
  \(p q_0\) with \(q_0=184683593729\). This [certified
  prime](quadratic_line_character.md) exceeds \(2^{36}\),
  avoids \(AD\) and has \(T(q_0)=1\). This produces at
  least 20,958,378,465,528,551,525,776 distinct nonzero
  norms below \(2^{121}\).

Each root progression of these norms leaves at least
\(2^{132}\) and \(2^{131}\) raw positions per sign
respectively. The moduli are coprime to the remaining
wheel and gcd tests. The [two-group sieve](quadratic_line_three.md)
at orders \(9,8,5,2\) gives respective surviving fractions
above .02222203 and .02101257. In particular, every one
of these norms has incidence somewhere after all filters.
The bit cost for a universal table, even charging a
single bit per distinct norm at 320 decimal GB/s, exceeds
18.45 billion years for the first case and 259.60 years
for the second. This lower bound applies to explicit
universal row passes. The contributions can cancel, and
an implicit evaluator or a single short scan can have
different costs.

## Replay and decision

Run [quadratic_line_orbit_trits.py](quadratic_line_orbit_trits.py)
using the [one-thread command](quadratic_line_supply.md).
The unrestricted generating series matched exact allocations
and the two-trit controls passed 324 period checks and nine
triple-cube checks. Among 136 fully split primes through
4096, 87 were visible. Of 441 synthetic cases, 240 had
nonzero total character. The ordinary scalar disagreed with
the primitive answer 120 times, including 96 false marks on
two-prime support. The moments matched all 21,168 synthetic
row checks and 750 small-line row checks. Of 16 raw labels
at \(k=33,j=7\), four failed the gcds. The 12 retained
labels contained one prime and gave no false marks even
for the ordinary count. The squarefree variant passed all
240 synthetic and 12 small-line nonzero-total checks.

These are finite identity checks with supplied factorizations.
They give no estimate of the incidence of undetected cubes at
target size. The M4 replay used 0.66 CPU seconds, 0.68 wall
seconds and 69,697,536 bytes peak RSS. The first pass used
0.63 CPU seconds. No training, prediction holdout or accelerator
work was needed. The [direct model](quadratic_line_deep.md)
still costs 252,934–253,125 T4-years for 50% including proof
and independent replay. A decisive further test needs a way
to obtain an aggregate without explicit divisor acquisition,
or a bound on the erroneous ordinary counts in an actual
search schedule, including the contribution of large cubes.
