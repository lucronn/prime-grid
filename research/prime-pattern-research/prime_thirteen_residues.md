# The 156 square tests on a line of thirteen primes

**Hide the thirteen prime values and shuffle their names.
The first three can put the entire line back in order, up to
reversal. So can the last three.** This works for 16 of the
596 progressions in the original grid, including the one
starting at 14,933,623 with step 30,030.

[Shuffle the primes and try it](prime_thirteen_residues.html)
· [One verified line for every possible pattern](prime_thirteen_residues.csv)
· [How the order survives four errors](prime_thirteen_distance.md)
· [Recover the whole pattern from seven visible primes](prime_thirteen_missing.html)
· [Two composites that agree on every product](prime_thirteen_copies.html)
· [Slide across the two closest rival orders](prime_thirteen_distance.html)

## What a cell means

Take the prime in a column. Can it leave the same remainder as a
perfect square when divided by the prime in the row? For example,
in row 1 and column 12 both 15,263,953 and \(2,281,904^2\) give
remainder 330,330 upon division by 14,933,623. Write 0 for a
square, 1 for a nonsquare. Swapping the two primes can change
the answer. We skip the thirteen diagonal cells.

On the original line there are **87 squares and 69 nonsquares**.
Among the 596 increasing progressions ending by 536,838,145, only
this one gives its exact pattern. The reversal never occurs as an
increasing progression in that grid. Three lines agree on 152 of
156 answers, starting at 6,847,783, 101,720,863 and 277,912,543.
Their steps are 22,372,350, 18,288,270 and 14,804,790 respectively.
Each differs only on pairs 1 and 12, and 2 and 13, in both
directions. Those are the only pairs separated by eleven steps.

## Recovering the order

Choose three names and disclose just the two directions between
each chosen name and each of the ten others. The decoder knows
which names were chosen. It has to infer their positions too.
The only promise is that the thirteen numbers are distinct primes
in arithmetic progression. A row and the corresponding column
carry the same name. Selecting the first three for this demonstration
uses the known source order.

Each other name receives six bits. Here the first bit in each
pair uses the chosen name as the row. The position column gives
the answer key for the original orientation.

| Position | With 1 | With 2 | With 3 |
| ---: | :---: | :---: | :---: |
| 4  | 00 | 00 | 00 |
| 5  | 10 | 11 | 10 |
| 6  | 00 | 11 | 11 |
| 7  | 01 | 00 | 01 |
| 8  | 11 | 00 | 11 |
| 9  | 10 | 00 | 01 |
| 10 | 11 | 00 | 00 |
| 11 | 01 | 11 | 10 |
| 12 | 00 | 11 | 00 |
| 13 | 01 | 11 | 01 |

Every row differs. Try every ordered placement of the three
chosen names in every possible pattern, \(512\cdot13\cdot12\cdot11
=878,592\) placements. Each remaining label specifies at most one
name, so we can compare sets of ten labels instead of permuting ten
names. Only the original order and its reversal fit. Repeat with the
last three to get the same result. Of all 286 triples in this line,
**only these two** determine both the order and the pattern up to
reversal from those 60 answers alone.

Two chosen names always fall short in this model. For a fixed
placement, the forward answers to an outsider have four possibilities.
Quadratic reciprocity makes both reverse answers depend only on those
two bits and the outsider's residue modulo 4. At most eight labels
are available for eleven outsiders. Two equal labels can be exchanged
freely, even if the answers between the chosen names are known.

A shorter demonstration uses **37 answers**. Read rows 2, 7, 10
and 13 against the other nine columns. Those 36 cells fit ten
different orders across sixteen combinations of order and pattern.
Reading row 2, column 13 as well leaves precisely two combinations,
the original and its reverse. Thirteen other extra cells each fix the
order up to reversal while leaving a choice between two patterns in
each direction. The 37-cell construction gives an upper bound on the
number of individually chosen clues needed.

## A four-test rule and a 16-prime example

**For any increasing 13-prime progression with first term A
and step D, both endpoint triples work independently exactly when
D is 2 modulo 4 and 14 is the only square among 5, 6, 14, 22
modulo A.** On the original line these four Euler powers give
\(-1,-1,+1,-1\) respectively. The rule assumes the line is prime.

Of 512 possible patterns, 28 work with the first triple, 28
with the last and 16 with both. Of the 596 grid windows, 16
work with both. These counts use two different populations.
The windows include overlaps. They give a descriptive count.

Slide thirteen positions along any longer prime progression.
The test for success at **both** ends either always fails, or
cycles through two successes and two failures in some rotation.
The four 16-term runs on the original grid all take the first case.
A targeted search produced the other case with **sixteen primes
starting at 294,721,663 and spaced by 681,530,850**. They end at
10,517,684,413. The preceding number is negative and the next is
\(11,199,215,263=467\cdot23,981,189\).

| Positions in the 16 | First prime | Pattern code | Repeated labels with first three | With last three |
| --- | ---: | ---: | --- | --- |
| 1–13 | 294,721,663 | 275 | None | None |
| 2–14 | 976,252,513 | 359 | 8 and 14 | 2 and 8 |
| 3–15 | 1,657,783,363 | 430 | 7 and 13 | 5 and 11 |
| 4–16 | 2,339,314,213 | 474 | None | None |

For example, anchor the second window on its first three.
Swapping 5,065,437,613 with 9,154,622,713 preserves every one
of the 60 answers. Select **Slide through 16** to compare the
four windows and both ends.

## Why exactly 512 patterns exist

Use zero-based indices for the proof and code. Write
\(P_i=A+iD\), and let \(\chi_i(x)\) be 0 for a nonzero square
and 1 for a nonsquare modulo \(P_i\). Every prime \(r<13\)
divides D. Indeed \(A\ge13\), since otherwise \(P_A=A(1+D)\)
would be composite. If \(r\nmid D\) one of the first r terms
would be a multiple of r larger than r.

Set \(H=D/2\). The following nine quantities are bits, after
performing the indicated divisions over the integers.

\[
 a=(A-1)/2,\quad t=H,\quad b=H(A+H)/2,\quad c=\chi_0(D),
 \qquad v_\ell=\chi_0(\ell),\quad\ell=2,3,5,7,11.
\]

All following equalities of bits use arithmetic modulo 2. Let
\(e_i=a+it\). Factoring the signed gap \(P_j-P_i\) gives

\[
 C_{ij}=\chi_i(P_j)=c_i+[j<i]e_i+
 \sum_{\ell}\nu_\ell(|j-i|)\chi_i(\ell).
\]

The largest gap is 12, so the five small primes suffice. For odd
\(\ell\), reciprocity and \(P_i\equiv A\bmod\ell\) give
\(\chi_i(\ell)=v_\ell+it(\ell-1)/2\).
Expanding \((P_i^2-1)/8\) gives
\(\chi_i(2)=v_2+ib+t\binom i2\).
Finally reciprocity between adjacent entries gives
\(c_{i+1}+c_i=e_{i+1}(1+e_i)=t(1+e_i)\), where \(c_i=\chi_i(D)\).
Thus \(c_i=c+t(ia+\binom{i+1}2)\). These formulas prove the upper bound.

Read the entries in this order to get the CSV code, first bit
least significant.

~~~text
(0,1) (0,2) (0,3) (0,5) (0,7) (0,11) (2,0) (2,3) (1,3)
~~~

The first six yield c and the five small signs. Reciprocity on
(0,2) gives \(a=C_{02}+C_{20}\). Then \(t=C_{23}+c\) and
\(b=C_{13}+v_2+c+t(a+1)\). For a known step, t and b are
already determined by D modulo 8 and a. Seven reads suffice.
For unknown spacing, the witness file realizes **every** code
from 0 to 511, so nine binary answers are necessary in general.
Examples at the extremes are 518,319,481 with step 539,098,560
(all squares) and 179,655,169 with step 16,816,800 (all nonsquares).

When the order is given, the nine reads can even be confined to
five positions. The following choice works on every pattern.

~~~text
(0,1) (0,2) (0,7) (0,11) (2,0) (2,11) (2,7) (1,11) (1,7)
~~~

The first five give \(c,v_2,v_7,v_{11},a\). Gap 9 is a square,
so \(C_{2,11}=c+t\). Gap 5 then supplies \(v_5\), gap 10 gives b
and gap 6 gives \(v_3\). Exactly 88 five-position choices suffice
when all entries inside each choice can be read. Four positions
give at most six forward bits and the two bits a,t needed for all
reversals, at most 256 patterns. All 130,816 pairs of full tables
differ in at least four cells. Exactly 256 pairs attain four
differences, each time at gap 11 alone.

## Proof of the four-test rule

The exhaustive placement test counts possible **orders** separately
from the possible ordered patterns. A repeated label gives a
transposition. For distinct labels the verifier counts all matching
placements and checks how many realize the given order or its reverse.
The intersection of the two successful endpoint sets is precisely

\[
 t=v_5=1,\qquad v_7=v_2,\qquad v_3=v_{11}=1+v_2.
\]

This finite equivalence is checked on all \(2^9\) parameter choices
against the independent direct-power computation. Multiplication of
square signs gives the tests at 5, 14, 6 and 22 above. Advancing
one row changes the parameters as follows.

\[
 (a,t,b,c)\mapsto(a+t,t,b+t,c+t(a+1)), \quad
 v_2\mapsto v_2+b,\quad v_5\mapsto v_5,\quad
 (v_3,v_7,v_{11})\mapsto(v_3+t,v_7+t,v_{11}+t).
\]

If \(t=v_5=1\) and \(v_3=v_{11}\ne v_7\), these conditions persist
and only \(v_2=v_7\) remains to check. Their difference changes
by \(b+1\), with b alternating each time. This gives exactly two
adjacent passes in a four-cycle. If any persistent condition fails,
no shift works. All statements about successive windows apply only
where the prime progression continues.

## Checks and limits

At the **same spacing**, a search over all positive starts
ending by 100 trillion found eight exact matches to all 156
square answers. One line with two composites matches every
product as well. [Census and overlap proof](prime_thirteen_copies.md)

A copy made entirely of composites has the original square
pattern. Multiply all thirteen numbers by 13. Each \(P_i\equiv3
\equiv4^2\bmod13\), so 13 is a square modulo every \(P_i\) by
reciprocity. For \(x^2\equiv13P_j\bmod13P_i\) require \(x=0\bmod13\)
and a solution modulo \(P_i\). The latter exists exactly when
\(P_j\) is a square there. The Chinese remainder theorem combines
the two. A second control at the original spacing keeps the terms
pairwise coprime and reproduces all the Jacobi signs. These
relationships alone cannot establish primality or a saving in
the 100-million-digit search.

The [generator](prime_thirteen_residues.py) and
[packed column sieve](prime_thirteen_residues.cpp) kept 345
patterns from the original grid and filled the other 167 from
61,505 sieve survivors, 372 of which gave prime lines. The
largest retained endpoint is 8,329,516,847. Each row in the
CSV gives one witness. Its SHA-256 is
`83d00ed7a69ac50608887d0bb6b988192439b638481e15f0036a99f9f34000f7`.

The [direct check](prime_thirteen_residues_check.py) tested all
79,872 directed pairs on the witnesses and 92,976 on the census
windows using Euler powers and FLINT primality. The independent
[full permutation classification](prime_thirteen_residues_orders.py)
finds 316 classes under arbitrary simultaneous relabelling.
For 410 of the 512 patterns only two orders fit the full table.
The original and its reverse have codes 19 and 236. Even the
sorted counts of nonsquares in their rows pick out this pair
among the 512.

The [placement search](prime_thirteen_residues_rows.py) uses
[ordered tuples](prime_thirteen_residues_rows.cpp). Its
[independent check](prime_thirteen_residues_rows_check.py)
compares label sets for triples and filters quadruples by row
totals. The [sliding check](prime_thirteen_residues_cycle.py)
recreates the endpoint criterion and searches for a 16-term
example. It exhausted 180 batches at 16,384 rows, then found
a witness in batch 55 at 32,768. FLINT and trial division
checked all sixteen primes. The example illustrates the rule
without claiming a record.

Run the six Python scripts from this directory in the order
below. The two scanners build in temporary directories with
Clang C++17. Use Python 3.12, gmpy2 2.3.2, python-flint 0.9.0
and NumPy 2.5.5 with one thread and assertions enabled.

~~~text
python -B prime_thirteen_residues.py
python -B prime_thirteen_residues_check.py
python -B prime_thirteen_residues_orders.py
python -B prime_thirteen_residues_rows.py
python -B prime_thirteen_residues_rows_check.py
python -B prime_thirteen_residues_cycle.py
~~~

The six final low-priority M4 replays used 10.29 CPU seconds
in total, at most 114,049,024 bytes resident for an individual
run. Development, earlier trials and browser checks were additional.
No GPU or Colab allocation. Chromium checked the embedded data,
39,936 square witnesses, shuffled reconstructions, eight window
and anchor choices, and four views at fourteen widths.

## Plan before extending the witness search · December 23, 2026

For increasing primes \(P_i=A+iD\), read row i as the modulus and
column j as the number being tested. A 1 means **nonsquare**, a
0 means square, and we skip the diagonal. Use indices 0 through 12.

The 596 existing windows have 345 distinct matrices. Reciprocity and
the supplement for 2 give a ceiling of 512, with a nine-answer
description. Check whether every possibility has a prime example.
Keep one real progression per pattern, preferring the original
grid whenever available. Fill gaps by a witness search with steps
divisible by 510,510. Group starts by their small odd residue
symbols. Drop finished groups and verify survivors separately.
The choice of representative has no minimality requirement. Use
one low-priority CPU, no new prize-candidate data. Start with
16,384 packed rows per column and extend only missing groups if
needed. An independent implementation must verify primality and
all 156 direct powers for each saved witness, including the code
assignment. Accept the count as exact only if both bounds agree.

Additional questions. How few row and column indices can retain
all 512 patterns? What is the minimum number of changed answers
between patterns? Can we reconstruct the order of the original
thirteen if all numbers and row labels are erased but the matching
between row and column labels is preserved? Check against arbitrary
permutations as well as reversals. Construct composite controls to
test whether matching the square pattern establishes primality.
These are exact mathematical and finite classification questions.

### Extension after finding all 512 and checking the full table

An unlabelled table of the original line has only two orders,
related by reversal. The direct local checks leave 64 possible
sets of four rows for which the other nine columns all differ,
and 28 sets of three rows when also reading their transposes.
For each such observation count every compatible ordered
embedding in the 512 actual patterns. A successful observation
must leave exactly two. Check whether hiding the answers among
the selected indices still permits this, and if needed, find
the smallest extra subset of those answers that suffices.
All choices in this retrospective reconstruction can depend on
the original pattern. No numerical prime values or position
labels may contribute to matching.

### Extension after the anonymous reconstruction

The 16 tables recoverable from either endpoint triple have
a common criterion. D is 2 modulo 4, and modulo A only 14
among 5, 6, 14, 22 is a square. Advancing a window through
a longer prime progression predicts four failures or a
rotation of two passes followed by two failures. Verify by
enumeration and by a shift identity. Look for a real progression
of sixteen primes illustrating the second possibility. The four
already known 16-term runs on the original grid all have four
failures. Use the existing column sieve at 16,384 rows,
then at most 32,768 and 65,536 if needed. Restrict to odd
multiples of 510,510 and the eligible signs at 3, 5, 7 and 11.
Verify every term of a witness independently, plus the labels
in all four consecutive windows. Stop at a witness or this cap.
