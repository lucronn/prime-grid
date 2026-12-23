# Can another line give the same square answers?

**One line has two composites and matches all 53,235 product
answers.** Its first term is **34,784,342,346,367** and its
step is **30,030**, exactly the spacing of the original
thirteen primes. Rows 7 and 11 are composite.

[Switch lines and multiply columns](prime_thirteen_copies.html)
· [The original square comparisons](prime_thirteen_residues.md)
· [Which seven names recover the line?](prime_thirteen_missing.md)

Number the rows and columns 1 to 13. A cell asks whether
the column value is congruent to a square modulo the row
value. The diagonal is omitted. The original progression
begins at 14,933,623. It gives **87 yes and 69 no** answers.

## The one cell you cannot erase

At the original spacing, those 87 yes answers alone locate
the original line in the grid. This checks all **536,477,785**
positive starts with last term at most 536,838,145, including
even numbers, repeated prime factors and shared divisors.

Only one other line matches at least 155 of the 156 answers.
It starts at **139,300,327**. The only change is **row 2,
column 9**. Its row value is \(139,330,357=83\cdot1,678,679\).
The column value 139,540,567 leaves remainder 54 modulo 83,
a nonsquare. Both prime factors reject the column, so their
two minus signs multiply to a misleading positive Jacobi sign.
Row 13 is also composite and passes all its single-column tests.

Erasing just that cell admits the rival. Erasing any other
single positive cell still identifies the original from the
remaining 86 yes answers. The [shortest identifying list](prime_thirteen_clues.md)
uses **18** of the 87 cells. [Hide one and see a rival](prime_thirteen_clues.html).

## The first exact repeat fails a two-column test

The first different match starts at **2,962,129,213,783**.
Twelve terms are prime. Row 9 equals

\[
  2,962,129,454,023=31^2\cdot3,082,340,743.
\]

Choose columns 3 and 4. For either line, their remainders in
row 9 are \(-6D\) and \(-5D\), where \(D=30,030\). Each is a
nonsquare. On the original line their product is a square.

\[
  7,895,593^2\equiv30D^2\pmod{15,173,863}.
\]

On the repeat, reduce the product modulo 31. Since
\(30\equiv-1\bmod31\) and \(31\equiv3\bmod4\), it is a
nonsquare times \(D^2\). This rules out a root modulo the
whole ninth number. Precisely five pairs expose the composite.
They pair column 4 with 3, 6, 10, 11 or 13.

## The repeat that survives every product

Choose any nonempty subset of the other twelve columns in a
row. Multiply them and ask the same square question. This gives
\(13(2^{12}-1)=53,235\) questions including the original 156.
Taking higher powers adds no information for the pairwise
coprime lines here, since even powers are unit squares.

For the line beginning at 34,784,342,346,367, the following
table lists the columns giving nonsquares at **each** prime
divisor of both composite rows.

| Row | Prime divisor | Nonsquare columns |
| ---: | ---: | :--- |
| 7 | 67 | 1, 3, 6, 9, 10, 12 |
| 7 | 8,923 | 1, 3, 6, 9, 10, 12 |
| 7 | 58,183,267 | 1, 3, 6, 9, 10, 12 |
| 11 | 1,009 | None |
| 11 | 34,474,075,963 | 1, 2, 4, 5, 7, 10, 13 |

At each prime divisor, the product is a square precisely when
the selection contains an even number of entries in its list.
Row 7 repeats the original list three times. Row 11 has one
empty list and one copy of the original. Both rows give the
original answer to every question. The other eleven rows are
prime and agree individually, which suffices for their products.

This is also a general test. All original square columns must be
squares at every prime divisor of the row. Every pair of original
nonsquares must have the same sign at each such divisor, since
their product must be square. Hence every local list must be
empty or identical to the original, with at least one full copy
when the original list is nonempty. These conditions suffice by
the same parity argument. This explains why comparing pairs is
enough to certify agreement for every product on these lines.

## All matches through 100 trillion

The two searches agreed on these eight starts. The cutoff
applies to the **last** term. Every line has step 30,030.
The last column counts individual selections of columns,
including selections of more than two. Windows count separately.

| First term | Composite rows | Changed product answers |
| ---: | :--- | ---: |
| 14,933,623 | None | 0 |
| 2,962,129,213,783 | 9 | 1,024 |
| 11,686,073,023,663 | None | 0 |
| 29,794,365,582,463 | 11, 13 | 1,024 |
| 34,784,342,346,367 | 7, 11 | 0 |
| 53,830,659,978,703 | None | 0 |
| 62,564,000,187,727 | 9 | 1,024 |
| 92,527,701,877,183 | 5, 9 | 2,048 |

Each exposed row here has two independent local parity checks.
Of 4,096 selections including the empty one, 2,048 pass the
original parity check and 1,024 pass both. The difference is
1,024. The line beginning at 20,699,383 from the
[earlier Jacobi control](prime_thirteen_residues.md#checks-and-limits)
agrees on all signs but misses 50 actual square answers.

## One progression can display all 8,192 prime and composite arrangements

**Allow the step to vary. The shortest possible length is
32,777 terms.** There exists one increasing arithmetic progression
of pairwise coprime positive integers of that length in which
every fourth start, beginning at the first, gives a thirteen-term
window matching all 53,235 answers. Among these 8,192 windows,
each possible choice of which entries are prime occurs exactly
once. Each composite can have exactly two distinct prime factors.
Every term can avoid every prime up to any fixed finite bound.

This is an existence proof. The eight explicit matches above
use the fixed step 30,030. The construction below supplies no
practical upper bound on its larger step or first term.

### Why four positions are necessary

In the original, the twelve answers immediately above the
diagonal are **no, no, yes, yes** repeated three times.
Two windows starting one, two or three positions apart would
disagree on an answer between entries they share. This applies
regardless of which entries are prime. Thus 8,192 such windows
need at least \(13+4(8192-1)=32,777\) terms.

### Arrange the windows before choosing any numbers

Write 1 for prime and 0 for composite. Give each nine-bit word
a vertex. Each thirteen-bit word is a directed edge from its
first nine bits to its last nine bits. Each vertex has 16 edges
in and 16 out. Appending three groups of four bits can end at
any vertex, so the graph is strongly connected. An Euler circuit
uses all 8,192 edges once. Write the initial nine bits, then
append the four new bits of each edge. This gives exactly the
required length. The [replay](prime_thirteen_copies_check.py)
checks every window of this binary construction at stride four.

### Realize the bits while keeping the same comparisons

Use zero-based indices for this proof. Put \(L=120,120=4D\)
and \(A=14,933,623\). Start with two unknown positive integers
\(a,d\) congruent to \(A,D\) modulo L respectively. Use the
terms \(a+id\) at the following two disjoint sets of indices.

\[
  i=s(40,000+j),\quad s\in\{1,5\},\quad 0\le j<32,777.
\]

Request the same binary word on both lists. For each 0 choose
a distinct prime \(q_i\equiv1\bmod L\), greater than both
363,880 and the chosen sieve bound. There are arbitrarily large
such primes by Dirichlet's theorem. Also require

\[
 d\equiv1\bmod q_i^2,\qquad a\equiv q_i-i\bmod q_i^2.
\]

By the Chinese remainder theorem combine these conditions into
\(a=a_0+Mx,\ d=d_0+My\) with \(M=L\prod_i q_i^2\), the product
over zero positions. For each requested 0 take the affine form
\((a+id)/q_i\). For each 1 take \(a+id\).

All coefficients are integers and the linear parts are pairwise
nonproportional since the indices differ. To verify local
admissibility at every prime, consider three cases.

* At primes dividing L all numerators are units, as A is coprime to D.
* At a private \(q_i\) the divided form is 1 modulo \(q_i\).
  Every other numerator is congruent to the nonzero index
  difference, whose absolute value is less than \(q_i\).
* At any other prime choose x and y so that \(a=1,\ d=0\) in
  that field. Then all forms are units.

The finite-complexity theorem for linear forms in primes now
gives simultaneous primes in sufficiently large positive boxes
for x and y. Take all these primes larger than every private
prime and the sieve bound. Each 0 has precisely two distinct
prime factors. The all-ones window at stride one contains
consecutive terms that are distinct primes, so \(\gcd(a,d)=1\).
A common divisor of two selected terms would divide their
index difference. All prime factors exceed the largest such
difference, giving pairwise coprimality.
[Linear equations in primes](https://arxiv.org/abs/math/0606088)
· [Möbius orthogonality](https://arxiv.org/abs/0807.1736)
· [Inverse theorem](https://arxiv.org/abs/1009.3998)

### Choose the stride and check the true squares

Both possible steps \(sd\) equal D modulo L. The Jacobi sign
\((5/a)=(a/5)=-1\), since \(a\equiv3\bmod5\). Choose the
stride s that makes \((sd/a)=(D/A)=-1\). All other initial
signs at \(-1,2,3,5,7,11\) agree by the selected congruences.
The [gap formulas](prime_thirteen_residues.md#why-exactly-512-patterns-exist)
use only reciprocity, multiplicativity and the supplements.
They therefore apply to Jacobi symbols on these coprime odd
terms as well. In particular the sign of the step is periodic
with period four, as are the other small signs. Moving forward
40,000 positions, then four at a time, reproduces the original
Jacobi table in every requested window.

At a private prime \(q_i\), any other column of that window
reduces to a signed gap \(s h d\) with \(1\le |h|\le12\).
Here d is 1 modulo \(q_i\), and \(-1,2,3,5,7,11\) are all
squares by reciprocity and \(q_i\equiv1\bmod L\). Thus the
private prime sees every other column as a square. The remaining
prime factor has precisely the Jacobi signs of the whole row.
The same holds directly at a prime row. This proves agreement
of the actual square answers for every product and attains the
lower bound.

The theorem permits every prime and composite arrangement after
any **fixed** small-prime cut. It precludes a universal rule
for rejecting one of those arrangements from these comparisons.
It makes no assertion about their relative frequencies.

## Why the finite search is exhaustive

Write row \(i\) as \(N_i=a+iD\), starting at zero. If a prime
p divides both a and D, the squarefree step ensures
\(p^2\mid N_i\) on one row class modulo p. All columns outside
that class have valuation one there, so they cannot be squares.
For p equal to 2, 3, 5, 7, 11 or 13, the minimum losses among
the 87 required yes cells are 21, 18, 10, 6, 5 and 5. This
excludes every shared-step case even for a one-cell miss.

Otherwise all terms are odd and pairwise coprime. A common
prime would divide a difference of indices at most twelve,
and those primes all divide D. Every cell reduces to testing
the signed gap \((j-i)D\) modulo \(N_i\). Its Jacobi sign is
periodic in a modulo 120,120 by reciprocity. Among 23,040 unit
classes, exactly 180 give positive signs for all 87 required
yes answers. These classes force the remaining 69 signs to be
negative. Every other class loses at least two positive answers.

For admitted starts, all 69 negative answers are already
certified. At a required yes cell test the gap at each prime
divisor of the row. A root modulo an odd prime lifts to all its
powers because the gap is a unit. The Chinese remainder theorem
then joins the roots. A prime divisor above the square root of
the row occurs at most once, and if present its sign is forced
by the Jacobi sign and the smaller factors. This also covers
the unit modulus, where every congruence holds.

On the original grid 803,912 starts reached this stage. Besides
the original, exactly three lost positives in at most one row.
The starts 1,216,543 and 23,148,823 lose four and three answers
respectively in row 13. The other loses the single cell above.

### Reproduce the counts

Use the [offline Python environment](prime_thirteen_residues.md#checks-and-limits),
Clang C++17 and assertions. Both scripts build in temporary
directories. Set numerical libraries to one thread.

~~~sh
nice -n 19 python -B prime_thirteen_copies.py 100000000000000
nice -n 19 python -B prime_thirteen_copies_check.py
~~~

The [first search](prime_thirteen_copies.py) used direct Jacobi
symbols, Euler powers, a [packed sieve](prime_thirteen_copies.cpp)
over 17, 19 and 23, then primes through 2,039 and FLINT checks
of survivors. The [independent replay](prime_thirteen_copies_check.py)
used explicit tiny residue tables, a [different enumeration](prime_thirteen_copies_check.cpp)
with 29 included in the initial wheel and a prime-divisor
sieve through the square root. The wheels left 4,841,033,226
and 2,670,914,899 starts respectively. Both reached 117,687
survivors through 2,039. Trial division checked every reported
term. Actual roots and obstructing primes checked all individual
answers. The first search tested pairs, the second every product.

The final low-priority Apple M4 runs used 4.01 and 3.59 CPU
seconds, 4.22 and 3.63 seconds elapsed, with peak resident
sizes of 112,902,144 and 116,834,304 bytes. Chromium checked
nine examples at nine widths from 320 to 1,280 pixels, row
and column changes, keyboard selection and the displayed
counts in 1.89 CPU seconds. Pilots and earlier runs were
additional. No GPU, Colab or prize labels were used. The
proof and the ordinary-prime census establish no savings in
the 100-million-digit search.

## Plan after a pilot on the original grid · December 23, 2026

Take the thirteen integers \(A+30{,}030i\), \(0\le i\le12\).
For each of the 87 positive [square comparisons](prime_thirteen_residues.md)
of the original, require the column value to be an actual square
modulo the row value. Include composite terms, shared factors,
repeated prime factors, and starts down to one. First test every
start ending by 536,838,145. Record any one-cell misses, check
all 156 answers on them, and identify which individual clues are
indispensable. A pilot using prime divisors suggested a single
match and a single near miss. Check that result independently.

Extend the exact-match search to the first trillion by last term.
If needed, extend by factors of ten through \(10^{14}\) or a short
CPU budget. Look for the earliest different match and the earliest
one with at least one composite. Use a periodic small-prime sieve
and two different traversals with independent arithmetic checks.
For positive answers supply genuine roots and for negative ones
a local obstruction. Compare the older Jacobi-only example as a
control. These are exhaustive finite searches, with no inference
of randomness or independent sampling.

For variable step, investigate whether the entire table can be
repeated with arbitrary prime and composite positions, even
after screening out all divisors below any fixed bound. Require
pairwise coprimality. Test simultaneous overlapping windows and
distinguish existence from finding an example at fixed spacing.
Use one low-priority CPU thread and no new prize labels.

## Extension after the first search

The first repeat, beginning at 2,962,129,213,783, passes the
single-column tests. In row 9 the product of columns 3 and 4
distinguishes the two lines. Search for a repeat that survives
**every** product of other columns in each row, through \(10^{14}\)
by last term. Report the first match and how many of its members
are composite. Keep prime-only matches as controls. Check all
solutions independently. If none survive, give the observed bound.
