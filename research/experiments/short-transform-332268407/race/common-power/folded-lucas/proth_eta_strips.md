# Counting the large pairs on lines

For the [twelve parity tables](proth_eta_histogram.md), the large
divisors can be processed in **\(2^{110730944}\) residue classes**
with a polynomial amount of work in the bit length per class.
The previous [paired columns](proth_eta_columns.md) require
\(2^{166096401}\) seeds. The new algorithm accounts for every
candidate in each class at once. Even one operation per class
would exceed the one-year budget by an enormous margin.

The [replay](proth_eta_strips.py) computes the full tail at small
sizes, compares complete residue classes against two implementations,
and tests a [symbolically solved subfamily](proth_eta_quartic.md).
The improvement is over enumerating possible divisors in this
particular graph. Direct probable-prime tests still give the more
practical discovery estimate.

## Fix one low part of the smaller divisor

Set \(W=2^m,\ T=2^k,\ H=3T\), with \(m=332192807,\ k=26\).
We need all pairs
\[
 H<a<b,\qquad ab=1+Wh,\qquad 0<h<H,\quad h=2\bmod3.
\]
Ordering the factors gives the same unordered pairs as the residue
orientation. Define
\[
 u=\lceil(m+k+2)/3\rceil,\quad B=2^u,\quad R=W/B^2 .
\]
At prize size \(u=110730945,\ R=2^{110730917}\) and \(HR=3B/4\).
In general \(HR\le3B/4\). This split is for \(B>H,\ R\ge2\).

Take odd \(0<x<B,\ z=x^{-1}\bmod B\), with least positive
representatives. Use
\[
 a=x+Bj,\qquad b=z+By .
\]
At \(j=0\) and \(x>H\) there is at most one possible \(h\), the
least positive residue of \(-W^{-1}\bmod x\). For \(j\ge1\)
the congruence modulo \(B^2\) is the line
\[
 y=c+d j\bmod B,\quad c=-z(xz-1)/B\bmod B,\quad d=-z^2\bmod B .
\]
In a strip \(J\le j<2J\), \(J\) a power of two, use
\(j\le\lfloor(\sqrt{HW-1}-x)/B\rfloor\) and
\(0\le y\le Y=\lfloor(HR-1)/J\rfloor\).
Thus \(JY< B\). All lattice points in this rectangle are collinear.
Otherwise twice the area of their triangle would be a positive
multiple of \(B\) by the congruence and at most the rectangle area,
which is less than \(B\).

## Finding the line without scanning the strip

Use the last convergent \(r/s\) of \(d/B\) with \(s\le J\).
The final denominator is \(B>J\) because \(d\) is odd. For
\(w=sd-rB\) we have \(0<|w|\le B/(J+1)\), by the next denominator.
All pairs satisfy
\[
                 sy-wj=sc+Bi .
\]
Here the integer \(i\) is a line index. The left side varies by at most
\(sY+|w|(J-1)<2B\). Checking its two extreme corners therefore
gives at most two possible line indices. A point on a line satisfies
the original congruence precisely for \(rj=i\bmod s\). This gives
one progression of step \((s,w)\). Intersect its parameter interval
with the rectangle and the linear inequality \(b>a\). One pass
through the continued fraction supplies the directions for all strips.

## The exact remaining congruence

On a retained segment write
\(a=a_0+Bs t,\ b=b_0+Bw t\). Then
\[
 P(t)=\frac{ab-1}{B^2}=At^2+Ct+E,\quad
 A=sw,\quad C=(a_0w+b_0s)/B,\quad E=(a_0b_0-1)/B^2.
\]
All coefficients are integral. If \(s\) is even so is \(w\), and
\(C=s(a_0d+b_0)/B-a_0r\) is odd because \(a_0d+b_0=0\bmod B\)
and \(r\) is odd. Otherwise \(A\) is odd.
Enforce \(P(t)<HR\) by completing the square, giving at most two
parameter intervals. The rest is \(P(t)=0\bmod R\).

* If \(C\) is odd, start with the at most two roots modulo two.
  Each has odd derivative and lifts uniquely by Newton iteration.
* Otherwise \(A\) is odd. Solve
  \((At+C/2)^2=(C/2)^2-AE\bmod R\). A zero right side gives
  a single progression modulo \(2^{\lceil\log_2(R)/2\rceil}\).
  A nonzero right side with odd valuation gives none. At valuation
  \(2v\), divide out \(2^{2v}\) and solve the odd square modulo
  \(2^e=R/2^{2v}\). For \(e\le2\) test the single odd class.
  For \(e\ge3\) the odd part \(D\) must be 1 modulo 8, and
  \(u^2+u=(D-1)/4\bmod 2^{e-2}\) has two simple roots.
  The two signs of \(1+2u\bmod 2^{e-1}\) give both progressions.
  Scale back and invert \(A\) to obtain the parameters.

Thus even a singular root set costs at most two progressions per
interval. For each start \(t_0\) and stride \(\lambda\) so obtained,
the coefficients of \(P(t_0+\lambda n)\) are divisible by \(R\),
directly from the strides. Split \(n\bmod3\) to select \(h=2\bmod3\).
The label \((h-2)/3\) on each resulting progression is an integer
quadratic in a new index. Modulo a table modulus \(q\) it repeats
every \(q\) steps, so at most \(q\) terms determine that row by
canceling even numbers of complete periods. No loop over labels
or over the length of a long line is required.

## Cost and measured controls

At prize size a class can intersect 55,365,473 strips. Each has
at most two line indices and at most a constant number of
root progressions. Arithmetic uses integers with \(O(m+k)\)
bits. This gives a polynomial cost per class, including the
continued fraction. The total factor \(2^{110730944}\) dominates.
The exact ratio of seed counts to the paired-column method is
\(2^{55365457}\), with different costs per seed.

The replay verified 5,824 small quadratic congruences by enumeration,
including both signs of the leading coefficient. It also tested a root
set with \(2^{250}\) members stored as one progression. Five complete
graphs with 472 labels and 788 tail pairs agreed with individual
inversions and FLINT factorizations. A separate test ran through
560 complete classes at \(m=599,1199\) with all 26 label bits.

CPU seconds on a low-priority Python 3.12 Mac run, with \(T=2^{26}\).
Each row compares the same possible smaller divisors. The fast
times average 50 repetitions for direct comparisons and 100 for
paired comparisons.

| \(m\) | Reference | Number of reference checks or seeds | Actual pairs | Reference seconds | Line seconds |
|---:|---|---:|---:|---:|---:|
| 65 | Direct inversions, 12 seeded random classes | 321,058 | 7 | 0.56239 | 0.000551 |
| 83 | Direct inversions, planted factor | 214,040 | 1 | 0.42965 | 0.0000494 |
| 143 | Paired seeds, random reflected classes | 16,384 | 0 | 0.37298 | 0.000224 |
| 155 | Paired seeds, planted factor | 65,536 | 1 | 1.66628 | 0.000298 |

The planted cases use \(v=67\cdot2^{(m+1)/4}\) and the pair
\(2v^2\pm2v+1\). These are short examples for timing and verification.
A full prime search also has to process all the other classes.
Elapsed and CPU times depend on load and arithmetic implementation.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_strips.py
~~~
