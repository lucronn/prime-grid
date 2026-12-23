# A 55-read scalar schedule

The [adaptive decoder](grid_run_locator.md) needs at most 592 individual inverse
coefficients. The [new decoder](grid_scalar_schedule.py) needs **55**, a
10.76-fold reduction in the worst-case read count. Its conditional lower
estimate is **50.080679%**, down from 51.979% under the same 28-bit model.
Both schedules allow one final Proth test. The cost of computing each
prize-size coefficient is still open.

## Sparse indices and a shorter code

Use the same notation \(B=2^{332192807}\), \(0\le t<2^{26}\),
\(n_t=1+B(3t+2)\), and \(a_t=\tau(n_t)/2\bmod2\) as in the original
locator. A scalar read is
\[
 X_j=[w^{Bk-16}]\,w/v(w)
   =\sum_{t\le j}a_t[z^{j-t}]R(z)^{-k},\qquad k=3j+2.
\]
Use blocks of length \(L=2^{15}\), numbering them 0 through 2,047.
For \(i=0,\ldots,44\), set
\[
 p_i=\min\left(\left\lfloor\frac{2027(i+1)}{33}\right\rfloor-1,
                         1982+i\right),
 \quad u_i=(10914,21790,10874,10855)_{i\bmod4}.
\]
Read \(X_{(p_i+1)L-1-u_i}\) until the first one. The regular spacing
covers the interval. The last 13 probes visit consecutive blocks to catch
starts near the right edge. Return no proposal if all 45 reads are zero.

On a trigger at \(i\), retain its offset and set
\[
 d_i=\min(31,54-i),\qquad h_i=p_i+\min(d_i,21).
\]
Form the \(d_i+1\) bit code at blocks \(h_i-d_i\) through \(h_i\)
with the fixed offset \(u_i\). The trigger supplies one of those bits,
so this path takes at most \(i+1+d_i\le55\) reads. Earlier triggers can
afford longer codes. The fixed offset keeps the probes on the same
residue classes of possible hits. The number of distinguishable codes
is measured directly.

For a query in block \(q\), \(k=3(q+1)L-(3u_i+1)\). Its low 15 bits
are respectively 25, 165, 145 and 202. The first query uses \(k=5963801\).
The 45 triggers together use 459 binary ones in their \(k\) values,
an average of 10.2, versus 7,748 over 504 earlier triggers, an average
of 15.37. Any one path through the new schedule costs at most 595 such
ones. These are counts of binary digits. A cost proportional to this
count would need a separate algorithmic justification.

## Exact branch counts

For a single raw hit at \(t=bL+r\), write
\[
 A_{e,r,u}=[z^{(e+1)L-1-u-r}]R(z)^{3u+1}.
\]
Its contribution to the read in block \(q\) is zero for \(q<b\),
and otherwise
\[
 \sum_{s=0}^{q-b} A_{q-b-s,r,u}\,[z^s]R(z)^{-3(q+1)}.
\]
This follows from \(R(z)^L=R(z^L)\). For each trigger, consider starts
with \(b\ge p_i-739\). Throughout that branch the largest relevant age
is \(739+21=760\). The [packed kernel](grid_scalar_schedule.cpp) stores
768 ages and computes the displayed dot product over the binary field.
The mixing coefficients depend only on \(q\bmod1024\).

Process the original 6,389,977 possible raw hits in increasing order
of trigger index. At trigger \(i\) take the labels in the age range
through \(h_i\) which never fired an earlier probe. For each, compute
the entire response code. Mark every label with its trigger bit set as
having fired, including labels outside the clean set. Among the newly
fired clean labels, store the least label for each distinct code. On
observing a code, propose its stored label or return no proposal if absent.
A code shared by several labels certifies exactly one representative.

For the success bound, include every possible label through \(h_i\)
in a forbidden set \(D_i\), except labels in the considered age range
with no earlier trigger and an all-zero response code. This deliberately
includes all older labels even if they would be invisible. Every label
outside \(D_i\) has zero contribution to the probes through \(i\)
and to its response code. This includes later labels by triangularity.
The deterministic success event for a representative \(t\) is a prime
at \(t\) with no other raw hit in \(D_i\). Further hits outside \(D_i\)
cannot change the returned label.

The events are disjoint. Two representatives of the same branch
exclude each other. A later branch excludes every earlier representative
because the earlier label fired an earlier probe or aged out of the
range. This removes the need to exclude all other hits in a numerical
prefix. Under the same model, excluding the entire prefix through
\(h_i\) would give only about 47.57%.

## Conditional comparison and checks

Use the [original 28-bit assumptions](grid_run_locator.md#conditional-one-year-budget),
including the common upper bound for prime-cofactor events on all possible
labels. Write \(C_i\) for the number of stored representatives on
branch \(i\) and \(U_i=|D_i|\). The original inclusion-exclusion error
bound applies to arbitrary forbidden sets of this form. Each designated
label occurs at most once, and each ignored higher-order term can be
bounded using all 6,389,977 possible events. The unsieved square
allowance is global as before.

| Full 28-bit replay | Result |
|---|---:|
| Clean labels with an in-window first trigger | 5,541,330 |
| Clean representatives | 5,428,078 |
| Independent positive-power mixing checks | 1,012 blocks |
| Planted representatives decoded through the scalar API | 135 |
| Maximum observed reads | 55 |

For \(\ell=149\cdot10^{-9}\), \(h=151\cdot10^{-9}\), the comparison is
\[
 \sum_i C_i\ell(1-h)^{U_i-1}=0.5042074435749546\ldots.
\]
Subtracting \(7.7167035\cdot10^{-9}\) for truncation and dependence
and \(0.003400645617927824\) for unsieved squares leaves
\(0.5008067902403233\ldots\). The replay checks the complete ordered
table of 45 \((C_i,U_i)\) pairs by SHA-256. It compares the first two
blocks of each packed impulse to the original independent shift code,
checks every queried mixing row by positive-power expansion, and plants
three representatives on every branch using scalar mixing. It also
tests an empty signal.

The [one-year projection](proth_interval_budget.md) allows
\(28714999/55=522090.89\) seconds per read. The local replay counts
responses to supplied hits. Computing the actual \(X_j\) at prize size
remains the missing operation. Verify any returned \(n_t\) with the
exact Proth condition \(3^{(n_t-1)/2}=-1\bmod n_t\).

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scalar_schedule.py
~~~
