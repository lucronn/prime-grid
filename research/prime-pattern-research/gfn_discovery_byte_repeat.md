# Repeating an accumulator within one inverse output

## Protocol · December 23, 2026

Test whether the four weights \((1,B,W,BW)\), \(B=256\), can
reuse a raw byte sum twice in a single staged inverse output,
including sign reversal. Permit an arbitrary field weight W for
each output and the relaxed integer byte range \([-128,128]\).
A constant bias is free. Use the six mandatory fields, the
[physical inverse matrix](gfn_discovery_byte_shared.md#the-remaining-inverse-pairs)
and every input word at all four byte shifts. This tests all
six repeated pairs and both signs. If none works, a decoder
using these weights must use four distinct sums in each row.
The [forward result](gfn_discovery_byte_projection.md#result)
already excludes three sums there.

A repeated pair gives three weights. Seek the short projection
from the previous three-sum test, retaining the actual weight
of at least one purely low digit. The two remaining coefficients
either form a base-B progression with a known translation or
leave a single free high coordinate. Enumerate every short
projection of these shapes. Check that all projected target
coefficients are exact signed integer combinations with the
same three weights. Recover the original W for every survivor.
Compare full weight sets on reduced positive and negative
controls with all four positions enumerated directly under the
specified equality or sign reversal. Verify the integer solver
independently by tabulating all small bounded combinations.

Run offline at low priority, one CPU thread, fixed public
transform parameters, no GPU, campaign data or new candidate
tests. This is an arithmetic feasibility check. It cannot
establish timing or campaign savings.

### Extension before the zero-slot check

To distinguish four different sums from four different
nonzero sums, include omission of any single slot. Test
all four possibilities on the same direct controls and
add both missing templates for a zero low slot.

## Result

**Each staged inverse output needs four nonzero raw sums
distinct up to sign** in the proposed decoder, even with
arbitrary W in its field. All six fields reject every one
of the nine normalized templates on all four profiles.
Two outputs of this form fitting within five raw sums
would therefore have to share at least three sums. This
conclusion concerns repeated, negated or omitted inputs
to the packed slots. Additional field multipliers on
individual slots require a different analysis.

| Field q | R | Anchors | Triples | Pass largest target | W surviving |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | 1,940,580 | 3,842 | 4,538,646 | 41,899 | 0 |
| 1,102,053,377 | 1,938,736 | 3,941 | 4,490,531 | 40,443 | 0 |
| 1,099,431,937 | 1,935,661 | 3,664 | 4,366,202 | 38,277 | 0 |
| 1,095,761,921 | 1,931,351 | 3,769 | 4,363,236 | 39,842 | 0 |
| 1,092,616,193 | 1,927,652 | 3,923 | 4,705,282 | 44,885 | 0 |
| 1,091,043,329 | 1,925,802 | 3,864 | 4,737,380 | 47,245 | 0 |

Anchors count positive u passing the initial target bound
for each template and profile. The special high template
also bounds u by its fixed first two weights. Triples
count the 27,201,277 choices passing both norm bounds,
using only nonnegative w for the special high template.
Of these, 252,591 passed the largest projected target.
Every one failed a later target.

## Reduction to nine templates

The [checker](gfn_discovery_byte_repeat.cpp) uses the staged
inverse in its fixed physical scaling. Write \(\rho\) for the
sixteenth root generated from the first quadratic nonresidue.
Fold signs by \(\rho^8=-1\). Applying the final joins to the
two lanes gives the following distinct powers on each row,
listed modulo eight.

| Zero-based inverse rows | Exponents |
| --- | --- |
| 0, 6 | 0, 5, 6 |
| 1, 7 | 1, 2, 4 |
| 2, 4 | 0, 3, 6, 7 |
| 3, 5 | 2, 3, 4, 7 |

For example, the first lane on row 0 contributes
\((1,1,-\rho^5,\rho^5)\). The other lane contributes
\((\rho^6,\rho^6,\rho^{13},-\rho^{13})\). Row 1 takes a
difference and multiplies both parts by \(\rho^{-4}\).
For each exponent e the targets are
\(z=B^j\rho^e\bmod q\) for \(0\le j<4\). Independent
signs on the integer byte coefficients absorb all target
signs. Repeated target values can use identical coefficients.

If the two high slots are the same raw sum up to sign,
the three weights are \((1,B,U)\), where \(U=(1\pm B)W\)
ranges over the entire field. In every other case the
weights can be written
\[
       (p,\ a+U,\ b+BU).
\]

* Repeating the two low slots gives \(p=B+1\) or \(B-1\)
  after absorbing a sign, and \(a=b=0,\ U=W\).
* If the repeated slot combines \(A\in\{1,B\}\) with
  \(\pm W\), take \(p=B/A,\ a=A,\ b=0\).
  For \(\pm BW\), take \(p=B/A,\ a=0,\ b=A\).
  In either case \(U=\pm W\) and the remaining high
  coefficient can absorb the same sign.
* Omitting a low slot leaves \(p=1\) or \(p=B\) with
  \(a=b=0,\ U=W\). Omitting a high slot gives the
  special case \((1,B,U)\) because either remaining
  high weight is free.

Further repeats are covered by permitting the other
coefficients to be independent.

## Exact enumeration

Let d be the three normalized weights. The lattice of
integer triples congruent to \(\lambda d\bmod q\) for
some field element \(\lambda\) has index \(q^2\). The
[short projection bound](gfn_discovery_byte_projection.md)
therefore gives a nonzero triple \((u,v,w)\) of L1 norm
at most \(R=\lfloor(6q^2)^{1/3}\rfloor\). As \(R<q\)
and the first weight p is invertible, u cannot vanish.
Choose the sign making \(1\le u\le R\). It fixes
\(\lambda=u/p\bmod q\).

All fields and controls obey \(2(B+1)R<q\). Thus
\[
   w-Bv=\operatorname{center}_q((b-Ba)\lambda)
\]
as an integer equality in the general template. Enumerate
the interval of v satisfying \(|v|,|Bv+\text{offset}|\le R-u\)
and check the exact norm. In the special high repetition,
\(v=Bu\) holds over the integers, so enumerate only
\(u\le R/(B+1)\) and \(|w|\le R-(B+1)u\). Both signs
of w give the same feasible targets.

For every target z, the integer dot product with the raw
byte coefficients has absolute value at most \(128R<q/2\).
Consequently \(t=|\operatorname{center}_q(\lambda z)|\)
must have an exact representation by the three absolute
weights and three digits in \([-128,128]\). First reject
any t above the norm times 128, then test the largest t
before the other targets. If they all pass, multiplying the
result by the inverse of \(\lambda\) recovers the desired
field congruences. In the general case
\(U=v/\lambda-a\) and in the high repetition
\(U=w/\lambda\). Thus this enumeration is sufficient as
well as necessary under the independent signed-digit
relaxation.

For the integer test, reorder the absolute weights as
\(A\ge C\ge B'\ge0\). Subtracting each signed digit from
128 turns the equation into
\[
  A x+B'y+C z=128(A+B'+C)-t,\qquad 0\le x,y,z\le256.
\]
With \(g=\gcd(B',C)\), x occupies one residue class modulo
\(g/\gcd(g,A)\), if any. For each x, solve for y modulo
\(C/g\), then test the smallest y in that class that also
makes \(z\le256\). Check \(y\le256\) and \(z\ge0\)
directly. The case \(C=0\) is a single multiplication.
The program uses the same computation at base four with
digits through two for its reduced controls.

## Verification

At q = 12,289 and base four, enumerate all W and all
125 assignments of the three free digits for each original
pair and sign or omitted slot. Compare complete sets of W
with the projection method, including planted examples.
All 32 nonempty and 16 empty sets agreed. An independent
table of small signed sums also agreed with all 31,484
single-target tests, including zero weights.

~~~sh
nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra gfn_discovery_byte_repeat.cpp -o /tmp/check-repeat
nice -n 19 /tmp/check-repeat
~~~

The final M4 check used 3.46 CPU seconds, 3.48 elapsed
and 3,014,656 bytes peak resident. The earlier run for
repeats alone took 2.66 CPU seconds. No GPU use.
