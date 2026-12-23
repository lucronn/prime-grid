# Twelve matches at every shift

**Any other set of thirteen distinct primes matching the first
four power sums of the original line must have exactly twelve
ordered pairs at each of the thirteen shifts modulo 13.** The
original line puts all 156 ordered pairs at shift zero.
[Try all twelve possible patterns in the interactive grid](prime_thirteen_columns.html)

The original primes start at **14,933,623** and end at
**15,293,983** in steps of **30,030**. They all leave remainder
3 modulo 13. The four sums here mean the sums of the numbers
themselves, their squares, their cubes and their fourth powers,
computed separately. All four totals are in the viewer.

## What this means on the grid

Take a set of thirteen distinct primes anywhere with those four
totals. **Three entries in any single column of a grid of width
2,730 prove that the set is the original.** This also works at
width 30,030 or just 13. At width 2,310, five entries in one
column suffice. The entries need not be neighbors. Their actual
values and the column number can all be hidden.

The test uses the four sums. Applied to other prime lines,
three entries in a column by themselves give no such conclusion.
The [completed search](prime_thirteen_single.md) rules out every
remaining pattern below. These counts describe the spacing a
different set would have to exhibit before testing the exact totals.

| Among all 78 unordered pairs | Distance 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original line | 78 | 0 | 0 | 0 | 0 | 0 | 0 |
| Every possible alternative | 6 | 12 | 12 | 12 | 12 | 12 | 12 |

The distance is the shorter way around a circle numbered 0
through 12 using the two prime remainders. The viewer also
lets you count the two directions separately. For remainders
12 and 3 the directed shifts are 4 and 9. A pair sharing a
remainder contributes twice to shift zero. The diagonal excludes
comparisons of an entry with itself. The counts describe all
pairs, including pairs far apart in the sorted list.

## One pattern determines all twelve

In each possible alternative exactly one remainder \(t\) occurs
once. Six remainders occur twice. The other six are empty.
The singleton can have any of twelve nonzero values at this
stage of the test. Multiply this list by \(t\) modulo 13.

~~~text
1    3 3    6 6    7 7    8 8    9 9    12 12
~~~

For example, with \(t=1\), the twelve ordered matches at shift
4 are the four pairs from 3 to 7, four from 8 to 12 and four
from 12 to 3. The two entries at each occupied end give
\(2\times2=4\) pairs. The same count works at every other
nonzero shift. Changing \(t\) permutes the shifts.

**Proof of the shape.** The column computations below leave
only histograms with six doubles and a single. Write the
doubled remainders as \(t(1+a_i)\). Each \(a_i\) is nonzero,
and \(-1\) is forbidden since each prime exceeds 13. Translate
by \(t\) and divide by \(t\) in the field of thirteen elements.
The original gives thirteen copies of the same element, so
the sums of powers 1 through 4 vanish. The singleton now gives
zero and the six others contribute twice each. Dividing by two
and applying Newton's identities gives

\[
\prod_{i=1}^6 (X-a_i)=X^6+AX+B.
\]

Every root satisfies \(X^{12}=1\). Hence \((AX+B)^2-1\)
vanishes on six distinct elements. Its degree is at most two,
so \(A=0\) and \(B^2=1\). The six roots of \(X^6=1\) include
\(-1\), so the roots must instead satisfy \(X^6=-1\). They
are the six quadratic nonresidues \(2,5,6,7,8,11\), giving
the displayed list after adding one.

**Proof of the overlaps.** Let \(\chi\) be the quadratic character
modulo 13, equal to 0 at zero, 1 on nonzero squares and −1
elsewhere. The count in class \(r\) is
\(h(r)=1-\chi((r-t)/t)\). For a nonzero shift \(d\),

\[
\sum_r h(r)h(r+d)=13+\sum_z\chi(z)\chi(z+d)=12.
\]

The last sum is −1 because \(z/(z+d)\) takes each value except
1 once when \(z\ne-d\), and the omitted term contributes zero.
At shift zero, remove the thirteen self-pairs from
\(1^2+6\cdot2^2=25\). This also gives twelve. Two independent
programs counted all 156 ordered and 78 unordered pairs directly
on all twelve patterns.

### Two short checks

Write \(P_j\) for the sum of the jth powers of the primes.
With the first four totals given, either extra condition below
identifies the original without disclosing any entry.

* \(P_5\equiv2\pmod{11}\). The 27 remaining histograms modulo
  11 give only 1, 3, 5 or 10. The direct test for this
  particular residue only needs the single-column search.
* \(P_6\equiv0\pmod{13}\). Every alternative has
  \(P_6\equiv t^6=\pm1\). In contrast \(P_5\equiv0\pmod{13}\)
  holds on every remaining pattern and on the original.

The same list gives \(P_7\equiv7tP_6\) and the product of
the thirteen primes is congruent to \(4t\) modulo 13.
These identities follow by substituting the twelve possible
multipliers or by summing the powers of the six roots.

## Exhaustive column checks

The [earlier argument](prime_thirteen_pairs.md#why-two-original-entries-and-four-sums-suffice)
forces every candidate to have the form
\(15,113,803+210y\), \(|y|\le1,011\). There are **543 prime
positions**. Their required sums in y units are
\(0,182\cdot143^2,0,4550\cdot143^4\). Each column of width
\(210p\) is one residue of y modulo p. Multiplying by 210
and translating permutes the residues modulo 11 and 13.

The four modular sums, the forbidden composite class and the
stationary-polynomial checks leave 38 possible histograms at
11 and 109 at 13. The maximum count at 11 can be 2, 3, 4, 6,
8 or 13. At 13 it can be 2, 5, 7 or 13. In particular, any
triple at 13 forces at least five entries together somewhere.
The searches cover all columns, including those away from
the original line. They allow every number of shared entries.

| Modulus | Maximum | Histograms | First search half selections | Modular matches | Passing moment bounds | Other complete sets |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 8 | 1 | 148,680 | 274 | 188 | 0 |
| 11 | 6 | 9 | 22,353,310 | 2,091,597 | 1,069,809 | 0 |
| 13 | 7 | 12 | 2,197,332 | 22,141 | 12,990 | 0 |
| 13 | 5 | 84 | 218,931,996 | 23,817,356 | 8,317,876 | 0 |

For each histogram take a largest column r. Its entries have
\(y-r=pw\). Translate the four target sums by r as well. The
off-column positions must supply the translated kth total modulo
\(p^k\). The [first search](prime_thirteen_columns.cpp) divides
those positions into two groups of at most four and joins on
these congruences. The histogram fixes the low digit of each
power sum modulo p. Thus six further digits suffice, one from
squares, two from cubes and three from fourth powers. Divide
the missing totals by \(p^k\) to obtain exact sums for w.
Reject impossible moments using the positive semidefinite
Gram matrix of \(1,w,w^2\). For the rest choose all but
the four greatest on-column w values and look up those four
by all exact sums, retaining every collision.

The [independent search](prime_thirteen_columns_check.cpp)
enumerates the residue counts directly and tests primality
by trial division. It singles out three different nonzero
residues after translation. The first lifts of sums 2 through
4 have coefficient matrix \(j a_i^{j-1}\), invertible because
the residues are distinct and nonzero. The remaining digits
distinguish actual triples. It tests the other off-column
assignments against this lookup. Its on-column search joins
on the sum and sum of squares and checks all four powers
directly. Both methods agree on every aggregate in the final
three columns of the table.

For a full column the only allowed residue is y equal to
zero modulo p. The [Python driver](prime_thirteen_columns.py)
restricts the opposite residue histogram and joins exact
power sums. The two searches are as follows.

| p | Positions | Fillable opposite histograms | Full subsets before the join | First search halves | Independent nine-point selections | Solutions |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 11 | 54 | 32 | 41,986,711 | 45,555 | 191,044 | Original |
| 13 | 52 | 18 | 103,814,401 | 51,877 | 229,754 | Original |

Admitting the two composites 15,118,423 and 15,275,503 recovered
the [six-entry exchange](prime_thirteen_powers.md#a-swap-you-can-check-by-hand)
in the full-column test at 11 and the height-seven test at 13. Both
numbers are divisible by 17. The driver ran the control first
in a separate process, reversing the proposed order. The
prime-only enumeration uses fresh state. The first run checked all
the column results and stopped on a final assertion that included
fifth residues from already eliminated patterns. Restricting
the expected set to the 27 survivors and rerunning passed.

## Remaining cases and a restriction modulo seven

An alternative can have at most four entries in any width-2,310
column and at most two in any width-2,730 column. At least
**seven** therefore miss both original columns. If one original
is retained, at least eight miss both. The [two-entry theorem](prime_thirteen_pairs.md)
already rules out retaining two originals.

The 27 and 12 remaining histograms at the two moduli give
**202,068,090** joint histograms with zero shared entries and
**26,891,190** with one. These counts precede capacity checks
on the prime positions and the full power tests. They count
possible assignments of residues, with no assertion that they
can be filled. One method distributes labeled column counts
one row at a time. The other tracks the numbers of columns
having residual capacity one and two. Both fix the joint
zero cell first, since the thirteen original primes are exactly
the candidates with y divisible by 143.

Modulo seven, the original y counts are \((1,2,2,2,2,2,2)\).
The four sums allow only this histogram or one copy of every
nonzero residue and seven further copies of a single residue.
For the proof, subtract the original counts. The five moment
rows of degrees zero through four have null space \(A+Br\)
over the field of seven elements. If B is nonzero, adding the
original counts gives least residues summing to at least
\(21-1=20\). If B vanishes, the six nonzero counts are all k
modulo seven and the zero count is \(k-1\). Length thirteen
allows only k = 0, 1 or 2. At k = 0 all entries are zero or
exactly seven are in one nonzero class a. The target fourth
sum is 21 modulo 49, ruling out all zero. The polynomial
\(4ay^3-3y^4\) is stationary at 0 and a. Seven copies of a
would require \(7a^4\equiv-3\cdot21\pmod{49}\), hence
\(a^4\equiv5\pmod7\), impossible.

Next test a joint search that represents each of the six
doubled classes by the sum and product of its two entries.
The singleton fixes the other six classes, and four power sums
determine four equations in these pair coordinates. Test the
work required on the one-original case before expanding.
These ordinary-prime results carry zero measured prize-search
speedup.

## Reproduction

Use the project's [pinned Python environment](gfn_discovery_survival.md#reproduction-and-resources),
C++17 with assertions enabled, and an empty temporary output
folder named by the variable work.

~~~sh
clang++ -std=c++17 -O3 -Wall -Wextra -Werror prime_thirteen_columns.cpp -o "$work/columns"
clang++ -std=c++17 -O3 -Wall -Wextra -Werror prime_thirteen_columns_check.cpp -o "$work/cols-check"
nice -n 19 python -B prime_thirteen_columns.py "$work/columns"
nice -n 19 "$work/cols-check" all
~~~

The low-priority Apple M4 primary run used 19.20 CPU seconds,
19.58 elapsed, 180,633,600 peak resident bytes. The independent
search used 18.36 CPU seconds, 18.75 elapsed, 77,545,472 peak
bytes, plus 0.03 CPU seconds for its final structure checks.
The first primary run took 22.04 CPU seconds. Compilation,
pilots and additional checks were separate. Chromium 145 checked
all 156 combinations of pattern and shift, both original-line
cases, crosshairs, keyboard selection, all four sums and widths
from 320 to 1,280 pixels. The final browser run took 1.16 CPU
seconds and 212,140,032 peak bytes. No Colab or GPU search.

## Protocol · 23 December 2026

Start with any thirteen distinct primes having the four power sums
of 14,933,623 + 30,030i, for i = 0 through 12. Use the
[divisibility and projection proof](prime_thirteen_pairs.md) to
write them as 15,113,803 + 210y with |y| ≤ 1,011. Place them on
two grids with widths 2,310 and 2,730. Each original prime is in
the column of the center on both grids. Can a rival keep half the
primes in either column, even if no original value is given?

* Let p = 11 or 13. Classify y modulo p by the four powers, then
  reject all but admissible multiplicities by a lift modulo p².
  Check the additional restriction on y modulo seven. Determine
  which ordinary fifth sums modulo 11 can occur, and whether an
  elementary count of primes in a residue class suffices to pin
  down this line. Test the case where every y is divisible by
  either 11 or 13, allowing different choices for different y.
* Include all shared-entry counts. Test the near-column patterns
  first. Split the entries outside the column and match their
  powers modulo p, p², p³ and p⁴. Try filling the remainder
  by exact sums. Also test the single-column patterns separately.
  Check implications independently with a second search. Include
  an actual changed-set control, using the two known composites
  in the six-entry exchange. Quantify what survives.
* Only use known ordinary primes. No saved prize-search outcomes,
  GPU runs or Colab. Keep local checks to a low-priority thread.
  Use explicit finite bounds. No speedup credit for this test.

## Wider test after enumerating residue histograms

For p = 11 the maximum column height above four is 6, 8 or
13. For p = 13 it is 5, 7 or 13. Test every histogram with
a column of height ≥6 anywhere. Also check height five in
the center column at p = 13. Translate the four required
totals to the coordinate of the occupied column before
joining outside positions. Use exact completion by the four
remaining powers. Check true primes first, then the planted
nontrivial exchange. For the latter include the p = 13
histogram with seven entries in the central column when it
applies. Verify the full solution lists by a separate algorithm.
Consider all remaining p = 13 columns if the timings warrant it.

## Last height-five cases

The independent pilot took 0.52 CPU seconds at height five in
the center. Treat all 84 such histograms on the same footing.
If all fail, the only possible alternative at p = 13 occupies
six columns twice and one once. Test whether centering on the
single entry forces those six columns to be exactly the nonzero
squares or their complement, and whether the missing composite
column determines which. Check for every column. Estimate the
remaining work before trying a full search.
