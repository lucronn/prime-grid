# How many of the high costs can actually occur?

The [59-band formula](proth_diffusion_minproject.md) for
\(J_1(29)\) gives an exact new starting point. With
\[
 m=332192807,\quad n=m-4=4t+3,\quad t=83048200,\quad
 L=2t+1,\quad R=2^L,\quad Z=R/4+2^{t-2},
\]
the requested screening bit is exactly
\[
 \boxed{J_1(29)=\bigoplus_{\substack{x\ge Z\\x\le A\le29\cdot 2^n/48}}
      [z^A]D_x(z)\, f_{59}(x,A).}
\]
Here \(f_{59}\) is the [two-digit response](proth_diffusion_compose.md)
for this list of bands. One term below \(Z\) cancels the constant.
The result concerns \(1+29\cdot2^m\). It is still necessary to
evaluate the sum. [Replay](proth_diffusion_contract.py) ·
[Independent boundary check](proth_diffusion_quadraticcheck.md)

For \(x<R\), write \(A=Rh+a,\ 0\le a<R\). Let \(v_h\) be the
terminal column after reading the high \(L+1\) positions in reverse
with \(x\)-bits zero. Count a word \(h\) if both tests hold.

* Some \(x,a<R\) have response one against \(v_h\).
* Some \(x,a<R\) have \([z^{Rh+a}]D_x(z)=1\).

These tests allow different witnesses. Exactly **13,794,007,129,528,223**
words pass, with 13 different nonzero responses spanning eight dimensions.
Thus a sharper bound using only which high words are attainable
cannot shorten this list. Requiring a common witness can. For example,
\(h=0\) passes both tests yet contributes zero.

## First contributing pair

The [digit weights](proth_diffusion_bands.md) are
\(x=\sum_j2^j d_j,\ A=\sum_j4^j d_j\). Each digit must be a
binary submask of \(2x_j+1\), where \(x_j=d_j+2x_{j+1}\).
Write \(B(y)=\sum_j4^j\operatorname{bit}_j(y)\).
Carrying a pair of binary units strictly increases \(A\), so \(B(y)\)
is the unique maximum at weight \(y\).

For \(A<3R^2/64\), the first seven high bits are 0, 1 or 2 as an
integer. From these three columns apply all \(L-6\) remaining
high bits. The resulting span has dimension one. For the bottom
\(L\) bits carry the comparison \(x>A\) and the flag \(A\ge4\).
The 141-dimensional span with \(x\le A,\ A\ge4\) pairs to zero
with the high column. There are no small hits through \(A=3\).
The exact-length [span recurrence](proth_diffusion_boundary.md)
checks equality at lengths 13 and 15.

If \(x<Z\) then \(d_{L-2}\le1\) and no higher digit occurs.
With \(d_{L-2}=0\) each unit of \(x\) contributes at most
\(R/8\) to \(A\), so \(A<3R^2/64\). Otherwise write
\(x=R/4+y,\ A=R^2/16+b\). Then \(y\le b\le B(y)<R/96\),
since \(y<2^{t-2}\). Use the fixed upper positions and
\(0\le y\le b<R/32\). The span for \(b\ge4\) now has dimension
137 and pairs to zero. The smaller hits are \((1,1),(2,2)\).
Equality of the two weights requires the bottom digit alone.
Digit two fails the subset test. Digit one passes, and the sole
contribution at \((R/4+1,R^2/16+1)\) cancels the one in the formula.

## Witnesses without an adjacent 23

Write the high word, after its leading zero, as \(t\) radix-four
digits and a bit \(\beta\). The [six-digit bound](proth_diffusion_minproject.md)
is the upper count given above. The following constructions attain it.

Let \(r_j\) be the ordinary radix-four digits of \(A\). Any
representation by nonnegative digits has carries \(c_j\ge0\)
from position \(j\) to \(j+1\), with \(c_{-1}=0\), and
\[
 d_j=r_j+4c_j-c_{j-1},\qquad
 x=\sum_j2^j r_j+\sum_j2^{j+1}c_j .
\]
A digit congruent to two modulo four cannot be a submask of
\(2x_j+1\). Thus \(r_j=2\) forces \(c_{j-1}\ge1\).
Select \(c_{j-1}=1\) exactly at these digits and zero elsewhere.
Complete the word with \(r_t=2\beta\) followed by zeros. If there
is no adjacent 23, the resulting digits are legal. Without
an incoming carry from the higher digit they are 0, 1 or 3.
With one, they are 4 or 5, and \(x_{j+1}\) is odd, making bit
two of \(2x_j+1\) available. This realizes the unique minimum
\(x\) for that \(A\), giving an odd coefficient.

Track the unused binary capacity \(s\) after each prefix, starting
at one, and a flag \(p\) for a preceding two. Reading \(r\)
updates \(s\) to \(2s-r+[r=2]-4p\). Keep positive capacity,
saturating at seven since no selected digit exceeds seven.
The final bit requires \(2s>3\beta+4p\) after allowing for the
next zero. Pair this rule with the reverse column transitions.

The graph has 82 states. Projecting onto the exact length-\(L\)
low row space gives 13 nonzero outputs of rank eight. With the
low space fixed, the number of admissible words is
\[
 191+29\binom{t-10}{1}+2\binom{t-10}{2}
   =6\,897\,004\,187\,625\,611 .
\]
The replay verifies a zero third difference followed by 82
vanishing fourth differences from step ten. The differences
obey the same matrix recurrence as the counts,
which proves the extrapolation by Cayley–Hamilton. It checks
stability of the set of reachable states as well. For the 53-band
identity involving the unresolved \(J_7(5)\), the same construction
already reaches the upper count of 13 words, five responses of rank
four. The corresponding graph has 39 states.

For the [original 33 bands](proth_diffusion_actualrank.md), just
three leading digits reduce the earlier 31 responses of rank 11 to
21 of rank eight. The 102-state witness graph already attains all
21 and therefore proves the rank loss exactly. Its count is
\(572\,783\,772\,829\,260\,702\,186\,343\), a lower bound in this case.

## The remaining words

Write repeated digits by superscripts. Take
\(011\,3^i\,2\,3^j\) with \(i\ge0,\ j\ge1,\ i+j\le t-4\).
Pad with zeros to \(t\) digits and set \(\beta=0\). If there is
room, one may instead put another two before the padding. If
there is no room, one may instead take \(\beta=1\). These disjoint
choices give \((t-4)(t-3)=6\,897\,002\,941\,902\,612\) words,
all containing 23. In the reverse graph the columns after 011
and after 01123 each loop on 3. The latter accepts final bit
one. It and its successor on 2 form a set closed on zero, both
accepting final bit zero.

Append ordinary digit \(3\beta\) and then zeros. For the first
23 use the following blocks. If \(j=1\) with no room left, the
extra digit and the low zeros supply the end of 233 or 2300.

| Ordinary block | Legal replacement in descending order | Binary weight | Excess |
|---|---|---:|---:|
| 233 | 0, 11, 3 | 25 | 8 |
| 2300 | 1, 4, 11, 4 | 50 | 22 |
| 2320 | 1, 5, 5, 20 | 58 | 26 |

All values use the last place of the block as the unit. To check
parity, include the preceding ordinary digit 1 or 3 and start with
any higher weight modulo 64. A carry into that preceding digit
from below is included. A carry into a yet higher place costs at
least 16 or 32 respectively, exceeding the budget. At each digit
enumerate the possible carries from below within the excess budget.
Combine by XOR at equal accumulated excess, remaining carry and
binary weight. These data determine all subsequent tests. Every
tested digit is at most 55 since a carry passed to a lower place
is at most 13. Thus the 64 residues suffice.

In all 384 checks exactly one state survives through the stated
budget. It has the listed weight and excess and zero carry. For
233 the remaining threes are legal. A possible later 20 is
replaced by 1, 4 at its forced minimum, adding less than one unit
of block excess. This leaves the integer budget for the block
unchanged. The other two blocks have only zeros below.
Capacity before the block is \(3+2^{i+1}\ge5\). The remaining
capacity is at least 15, 30 or 22 respectively, sufficient for
all suffixes. This proves odd support for each word. Adding both
families gives the upper count exactly.

## Cost of grouping columns

For each low pair define the vector
\[
 U(x,a)=\bigoplus_h [z^{Rh+a}]D_x(z)\,v_h .
\]
Take columns modulo their common kernel against the low rows.
In any basis, stack the component matrices vertically, or concatenate
them horizontally. Both binary ranks are at least \(2^{83048201}\)
for the 59-band and 53-band formulas. In the first case all columns
for \(h<R/16\) span
dimension three, increasing to four at \(R/16\). Take a linear
functional killing the first three dimensions and equal to one
on the new vector. Use rows \(x=R/4+y\) for \(0\le y<2^{t+1}\)
and columns \(a=B(y)\), which increase strictly and stay below
\(R\). The maximum cost in each row is \(R^2/16+B(y)\) with
coefficient one. The functional therefore gives a triangular
minor with unit diagonal. In the second case the rank on arbitrary
high words increases from seven to eight at \(h=R/4\). The same
minor uses \(x=R/2+y\) and maximum cost \(R^2/4+B(y)\). The
separating functional still works after restricting to the 13
attainable words with nonzero responses. This argument concerns the unpaired
array. The low response can annihilate entries of that array, as
the starting-point calculation demonstrates.

| Formula | \(L\) | High words on actual support | Stacked rank | Concatenated rank |
|---|---:|---:|---:|---:|
| 33 bands | 7, 8, 9 | 28, 52, 85 | 96, 192, 384 | 128, 255, 510 |
| 59 bands | 7, 8, 9 | 23, 34, 43 | 96, 192, 384 | 127, 251, 507 |
| 53 bands | 7, 8, 9 | 10, 13, 13 | 94, 188, 381 | 80, 158, 318 |

At \(L=3,4,5\), direct evaluation of the machine on every
surviving coefficient agreed with the grouped XOR in all nine
tests. The values concern \(x<R\) only. The low-priority replay
used 1.8246 internal M4 CPU seconds, 1.99 elapsed seconds and
50,216,960 bytes peak resident memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_contract.py
~~~
