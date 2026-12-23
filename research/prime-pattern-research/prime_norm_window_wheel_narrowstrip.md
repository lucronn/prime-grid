# Two narrow endpoint corrections for dyadic norm rows

## Protocol · December 20, 2026

Use the second [high-row construction](prime_norm_window_wheel_highrows.md).
Write \(M=2^{332192789}\), \(J=M-\delta\),
\(2^{-48}<\delta/M<2^{-44}\), \(l=2^{19}\) and
\(N_i=N_0+iJ=(l+i)M+e_i\), \(0<e_i<M/2^{16}\).
Test if an exact sum on any raw interval can use just one
ordinary dyadic quotient window and two separable corrections
whose widths total \((K+1)\delta\) for length \(K\).

* Keep the modular match modulo \(J\) exact. Work with
  \(x^2+2y^2\), positive coordinates and clipped inputs.
  Test a centered split of the two correction widths as
  well as directing the entire correction to either one.
  Move half a dyadic row between operands. Price all changed
  coordinates and at least one literal central list after
  restricting it to the narrow strip. Check if advancing
  to adjacent blocks can update only a small part of a row.
* Test skipping both corrections when an adjacent label
  provably has no representation. Separately consider a
  random phase for avoiding aliases, using the expectation
  of the ordinary positive count on the actual progression.
  Allow adaptive queries only with a union over all possible
  boundary events. Keep exact and error-debited claims separate.
* Use \(M=2048,\ J=2016\) and eight ranks on two disjoint
  starts near \(4M\) and \(20M\), with passing classes
  \(17\bmod72\). Exhaust all subintervals, both carries,
  integral endpoints and corrections with a zero width.
  Check direct positive counts, a modular pair list, implicit
  floors, the two endpoint tests and the frequency over all
  phases. Require negative examples for dropping either
  endpoint, using only one low coordinate, and rounding the
  quotient with no shift. Use symbolic physical exponents
  and less than a CPU second on one low-priority local thread.
  No production inputs, GPU, cloud or training.

### Refinement before the replay

Instead of using one common row for both endpoints, compute
two left quotient rows from the same coordinate. Predict one
window on the right rows with a **fixed** correction width
\(\delta\) at either end. Test all cuts, the left shift by
one integer, correction only on the matching row and guard
intervals of length zero. For random omission use one shared
64-bit shift, sharpen \(\delta/M\) from the actual slope
constant, and use the existing finite product for the mean
representation count. Require the all-boundary debit to fit
the margin on the ordered raw-only width 325,199. Check a
phase subset and also every phase on selected cross-boundary
witnesses.

### Independent parity tag before the replay

Alternatively predict that the raw rank of every clipped modular
match equals the sum of two fixed dyadic rows plus the XOR of
one local bit from each operand. Use a floor and a ceiling at
the dyadic valuation of \(J\) to avoid computing a carry.
Require a counterexample for two floors and for losing the
tag. Test the common row phase at half a row when its range
condition holds and also at nine sixteenths on the small
instances so that exterior ranks are included.

For both low remainders below \(\delta\), their sum is at
most \(2\delta-2\). On the clipped modular matches this may
force the adjacent exterior rank already. Test omission of
the correction's row constraint within the clip, with an
explicit exterior example beyond the clip.

The first miniature run rejected the one-sided setting with
one width zero. In that limit the outer test can also discard
an inside endpoint. Keep the failure and test one additional
inside strip at the missed end. Require the original two-corner
formula on every integral split with both widths at least
\(\delta\), and the extra correction on the two extreme splits.

## Result

On a pair that passes the modular match, the exact raw rank is
**the sum of two fixed dyadic row numbers plus the XOR of two
local bits**. Alternatively, a single moving row window needs
two corrections supported on strips of relative width below
\(38\cdot2^{-50}\), independent of the length requested.
One shared random shift allows those corrections to be omitted
on the raw-only schedule at a debit below .000000175613,
leaving a conditional floor above .50000011847. The inner
modular matches remain unpriced.

### Setup and a fixed integral tag

Let \(X=T^2,\ T=2^{166096404}\) and \(M=X/l\). Throughout
this note \(\delta=M-J\) is an integer. The
[50-bit construction](prime_norm_window_wheel_highrows.md)
gives
\[
    2^{-48}<\delta/M<38\cdot2^{-50},\qquad
    N_i=N_0+iJ,\quad X<N_i<2X \quad (0\le i<l).
\]
Use positive \(x,y\) with \(A=x^2,\ B=2y^2\), each at most
the largest label. We always require the exact modular match
\(A+B=N_0\bmod J\). This can be the reduced match in the
[triangular coordinates](prime_norm_window_wheel_cantorpilot.md),
since their classes already give \(A+B=17\bmod72\).
For a match write \(A+B=N_0+tJ\); exterior ranks are possible.
The clips give \(|t|<6l\) and thus \(|t|\delta<M/2\).

Put \(D_2=2^{\nu_2(J)}\) and use the following fixed rows and
bits, with floors even for negative numerators:
\[
 \begin{aligned}
 q&=\lfloor(A-N_0+M/2)/M\rfloor,&
 \alpha&=(q+\lfloor(A-N_0)/D_2\rfloor)\bmod2,\\
 p&=\lfloor B/M\rfloor,&
 \beta&=(p+\lceil B/D_2\rceil)\bmod2 .
 \end{aligned}
\]
Then
\[
                       t=q+p+(\alpha\oplus\beta).
\]
Indeed \((A-N_0+M/2)+B=tM+M/2-t\delta\), so \(q+p\)
is \(t\) or \(t-1\). The low floor plus ceiling adds to
\(tJ/D_2\) exactly, as the unrounded sum is integral.
Since \(J/D_2\) is odd, the XOR supplies the missing bit.
This uses shifts, additions and a bit test on each operand
separately.

For any half-open block \([a,b)\), first use
\(a\le q+p<b\). Toggle the answer on the diagonals
\(q+p=a-1,b-1\) with weight \(\alpha\oplus\beta\).
For an empty block the toggles cancel. Each correction is
the sum of the left-tagged by untagged and untagged by
right-tagged inner products over the binary field. For
each modular residue in each row one can store a count
parity and a tagged count parity. The row coordinates
and tags are common to every query. The bit reduces rank
assignment to local arithmetic once modular matches can
be counted.

### Exact corrections of width independent of the block

For a second construction choose a phase \(0\le h<M\).
At a cut \(s\), split
\[
  A-N_s-1+h=q_sM+u_s,\qquad B-h=p'M+v,
       \qquad 0\le u_s,v<M .
\]
The true threshold bit at that cut is exactly
\[
  [t\ge s]=[q_s+p'\ge-1]\ \oplus\ [u_s<\delta][v<\delta].
                                                               \tag{1}
\]
To prove this put \(j=t-s\). The sum before division is
\(jJ-1\). For \(j=0\), it is \(-1\), and the two remainders
must sum to \(M-1\), hence \(q_s+p'=-1\). For \(j>0\)
the broad threshold always holds. For \(j\le-2\) it always
fails since \(2J>M\). At \(j=-1\) it holds exactly when
the remainders sum to \(\delta-1\). This is equivalent
to both being below \(\delta\), even if the row condition
is dropped. In fact \(u_s+v\equiv-j\delta-1\bmod M\),
and the only \(j\) in the clip permitting a sum between
zero and \(2\delta-2\) is \(-1\). Here
\(|j|\delta< M/2\) even with \(0\le s\le l\).

XOR (1) at \(s=a,b\). The broad test is a **single interval**
\(-1-q_a\le p'<-1-q_b\), since \(q_b\le q_a\). Each
endpoint needs a product of two unary filters of width
\(\delta\), with the right filter common to all endpoints.
A witnessed inert prime of odd valuation at \(N_{s-1}\)
rules out its correction. The same holds if the adjacent
label lies wholly outside the coordinate clips.
An ordinary early strike alone is insufficient.

For \(b=a+K\), \(q_b=q_a-K+[u_a\ge M-K\delta]\)
and \(u_b=(u_a+K\delta)\bmod M\). Thus before accounting
for the global integer shift, only entries in a strip
of width \(K\delta\) change rows. Over a full monotone
sweep the accumulated shift is below \(l\delta<M/2^{25}\).

### Comparison with a single common left row

Alternatively take \(m+n=(K+1)\delta\), \(m,n\ge\delta\).
Write \(A-N_a+m-\delta-1+h=q'M+u\) and leave \(p',v\)
as in (1). Use \(-1\le q'+p'\le K-2\), deleting
\[
  (q'+p'=-1,\ u,v<m),\qquad
  (q'+p'=K-2,\ u,v\ge M-n).
\]
For relative rank \(j=t-a\) the total is
\(jJ+m-\delta-1\). From \(j=0\) to \(K-1\) this runs
from at least \(-1\) to at most \((K-1)M-1\).
Further exterior ranks miss the window except at \(-1,K\),
where the admitted remainder sums are \(m-1\) and
\(2M-n-1\). Those are exactly the two deletions.
No interior sum enters the deleted corners, as
\((K+1)\delta<M/2\). Equalizing \(m,n\) minimizes the
larger width.

The proposed one-sided simplification failed. For \(m=0\)
add back \(q'+p'=-2,\ u,v\ge M-\delta\), which is the
discarded part of \(j=0\). For \(n=0\) add back
\(q'+p'=K-1,\ u,v<\delta\) from \(j=K-1\). The totals
at the two inside endpoints give these strips directly.

### Paying for the narrow operands

For (1) at \(h=M/2\) both affected power intervals are
centered near half a row. For \(A\) the low endpoint is
\(M/2+e_s+1\), and for \(B\) it is \(M/2\).
For the used cuts \(0\le s\le325977\) both are in
\([M/4,3M/4)\), also for the wider update strips. For
\(\lambda=1,2\) the number of positive integers with
\(\lambda n^2<2X\) in a strip of width \(w\) is at most
\[
  2l+\frac{w}{2\sqrt{\lambda M}}
            \sum_{j=0}^{2l-1}(j+1/4)^{-1/2}
  < 2l+\frac{w}{\sqrt{\lambda M}}(\sqrt{2l}+1/2).
\]
Use one rounding per row and integrate the decreasing
derivative of the square root. At \(w=\delta\) each side
has fewer than \(2^{-43}T\) candidate entries. They can be
listed by two integer square roots per row plus the actual
visits. Conversely even the first complete strip has length
at least \(\delta/(2\sqrt{2M})>T/2^{59}\) in the input
coordinate. Keeping one allowed class modulo 18 or six
still leaves more than \(2^{166096340}\) candidate visits
before further filters. This is a count for a literal
strip sweep. The broad inner product still has the
[full residue cost](prime_norm_window_wheel_highrows.md).

### Omitting the strips at a controlled loss

For the raw-only plan use a single independent 64-bit uniform
\(U\) and set \(h=MU/2^{64}\) for every panel and every
possible cut. For each fixed representation of \(N_{s-1}\)
the correction is present iff \(v=(B-h)\bmod M<\delta\).
Its probability is at most \(\lceil 2^{64}\delta/M\rceil/2^{64}
\le38/2^{50}\). No independence of corrections is needed.

The expected number of positive representations at any such
label is below one. To check this on the shifted family,
condition on the offsets and slope and average over the
uniform intercept \(v_0<V=2^{173058884}\). Include rank
\(-1\), for which \(X/2<N_{-1}<2X\) still holds and the
wheel and residue class persist. Write \(\chi=\chi_{-8}\).
These nonsquares have \(\chi(N)=1\), so
\[
 C(N)=(1*\chi)(N)/2=\sum_{d\mid N,\ d\le\sqrt N}\chi(d).
\]
For each \(d\le\sqrt{2X}\) coprime to \(6P\), the condition
\(d^2\le N\) is an interval of possible intercepts, and
divisibility fixes one class modulo \(d\). Other \(d\)
never divide a wheel label. Thus the expected value agrees
within \(\sqrt{2X}/V\) with the expectation of
\(\sum_{d\le\sqrt N,(d,6P)=1}\chi(d)/d\). Expand the unit
condition by inclusion-exclusion. Bounded partial sums of
\(\chi\) give error at most
\(8\cdot2^{2063689}/T\) in extending the sum to infinity.
The result is
\[
 L(1,\chi)(1-1/3)\prod_{p\mid P}(1-\chi(p)/p)
 =\frac{\pi}{\sqrt{18}}\prod_{p\mid P}(1-\chi(p)/p)
 <.999984703
\]
by the [existing wheel enclosure](prime_norm_window_wheel_conditional.md).
The bound counts even the representations that cancel.

Union over **all** \(16(H+1)\) possible boundaries, including
every adaptive cut and every earlier failure. At \(H=325199\)
the total debit is below .000000175613. Starting from the
[shifted raw floor](prime_norm_window_wheel_highrows.md)
rounded down to .500000294086 gives **.50000011847** or
better. This is a conditional discovery bound for the
uncorrected broad window. A particular parity may be wrong.
Exact replies use (1) with its corrections or the fixed tag.

Keep the 16-panel, 5,627-reply, 5,204,207-raw-visit calendar
with 75 reserve days, the shifted setup, guarded base-3
primary and independent base-6 replay, all original failure
and false-mark debits and Dirichlet GRH. Add eight tape bytes
at 1 GB/s and their transfer at 320 GB/s for random omission.
The existing allowance is still about 3.826500 s per raw
position, including phase handling, row updates, membership
tests, inner products, misses and any retries. There is no
measured end-to-end saving.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_narrowstrip.py
~~~

The [replay](prime_norm_window_wheel_narrowstrip.py) checked
1,728 interval and phase combinations against direct positive
counts, 172,544 common-row cases including 7,232 integral
split checks, and 336 rank-tag evaluations. It counted all
2,048 phases for 16 adjacent witnesses. Omitting the tag
changed 101 results and using two floors changed 170. Dropping
the lower or upper corner changed 530 and 331 tests, and
the one-sided rule missed 152 inside points. One low residue
alone failed 128 tests, and omitting the shift by one failed
16. Beyond the permitted clip \(45^2+2\cdot250^2=17+63J\)
has both remainders below \(\delta\) at phase 72, despite
being on the wrong row. Three M4 runs including the failed
control used .34 CPU and .38 wall seconds, peak RSS
19,087,360 bytes. No production labels, GPU, cloud or fitting.
