# How much order suffices for the reciprocal proof?

## Protocol · December 20, 2026

Let \(L=2^r,\ A=2^s,\ F=L/A,\ C=F/A,\ N=L^2+uL+1\)
with \(u=3\bmod6\) signed. A congruence forcing every prime
divisor to be one modulo \(F\) would rule out compositeness if
no split \((1+xF)(1+yF)=N\) is possible. The earlier
[signed proof](prime_norm_window_wheel_signedfold.md) uses
\(F=L\). The prime-researcher agent supplied a direct size
argument with \(F\) a little above \(L^{2/3}\). Test whether
a binary quadratic descent reaches close to \(L^{1/2}\).
The potential saving in the ladder is then almost 25% if a
suitable starting element comes at no cost.

1. Require an exact theorem for both signs at even integral
   \(C>|u|\). On the positive side test the stronger condition
   \(A\ge32,\ 23C>u\). Verify the obstruction to a negative
   descent parameter by exhaustion modulo 32 and three.
   Check the exceptional trace three separately. Attempt to
   exhibit splits or actual passing composites outside the
   range, including \(A=32,\ x=3,\ y=349,\ u=11+23C\) for
   \(C=2,8,32,128,512\). Require independent prime checks for
   the two factors before claiming the full divisor condition
   has failed. A formal two-factor split alone has weaker force.
2. At \(1\le s\le12\), \(C=2,4,\ldots,256\) in powers of two,
   check all signed multipliers of magnitude at most 453.
   Search for splits by trying the smaller factor index through
   the exact square-root cutoff, then independently by scanning
   the quadratic discriminants on a smaller grid. Check Vieta
   descent on constructed orbits and enumerate small positive
   norm solutions for odd traces \(3\) through 51. Require
   the explicit failures at trace three outside the family.
3. At \(5\le r\le12\) and both signs through magnitude 27
   with \(|u|<C\), compare direct trial labels with Euler
   endpoints at bases three and six. Check that the naively
   shortened endpoint rejects every prime, and that restoring
   the missing squares restores the old pass exactly.
   On prime labels count shortened passes over all bases for
   small moduli and compare to cyclic group counts. Preserve
   the [ranking confirmation partition](prime_norm_window_wheel_signedrank.md).
4. Compute the attainable order bound, test and replay costs
   and probability implications on the [direct panel](prime_norm_window_queueprice.md).
   Charge construction of any proposed witness. Never count a
   weaker sufficient condition as a faster test by itself.
   Use only one low-priority M4 thread with small integers,
   no production powers, training, GPU or cloud.

### Pre-run extension

The agent supplied a finite descent at negative norm for
even \(r\). If \(xy=A^2+d\), the surviving small \(d\)
start at 23 and 47. Check the first by the agent's orbit
argument. For the actual direct width, try even
\(\log_2 C=2074,2072,2070,2068,2066,2064\).
At each width remove the impossible \(d\)'s by residues
modulo 192, bound the remaining traces by descent and
try to exclude every discriminant by nonsquareness at
the odd primes through 251. Recheck all rejections with
explicit square tables and independent modular powers.
Do not infer a split from an inconclusive test. Report
the last certified width in this grid. The practical
question is whether any of these orders can actually
be reached at lower end-to-end cost.

### Boundary follow-up

None of the five displayed pairs had both factors prime.
Test all splits on the existing grid with \(N>1\) and both
factors within the trial limit, and build a genuine short
endpoint when both are prime. Prefer a positive example with
\(u<L\). For the shared origin use the agent's test
\(b_0>d_0+2\) with \(d_0=\lfloor(u-3)/C\rfloor\),
\(b_0=u-d_0 C\). Check every small-grid split with \(u>0\),
the exact exceptional-origin count on small copies and the
upper bound at \(C=2^{1110}\). Charge fallback to the proven
larger order on any failed origin.

## Result

A two-factor descent reduces the sufficient order from
\(2^{166096404}\) to **\(2^{83049234}\)** across the entire
positive direct panel. An inexpensive additional check on
the random origin gives **\(2^{83048757}\)** except on at most
a \(2^{-142}\) fraction of origins. These are sufficient lower
bounds on the two-part of the order forced at each prime
divisor. The existing two bases fail at the shorter endpoint
on every prime. A low-cost construction of a suitable element
is still missing.

### Sufficient order

Suppose \(s\ge1\) and \(C=2^{r-2s}\) is even. An endpoint
\[
          b^{FZ/2}=-1\bmod N,\qquad Z\text{ odd}
\]
forces every prime divisor to be one modulo \(F\). Indeed,
the multiplicative order divides \(FZ\) but not \(FZ/2\).
Thus a composite would split as
\[
 N=(1+xF)(1+yF),\quad 1\le x\le y,\quad
 k=A^2-xy,\quad x+y=A B,\quad B=u+kC.
\]
In particular \(B\) is positive and odd. When \(k=0\),
\(xy=A^2\) makes \(x,y\) powers of two. Unequal powers give
a sum of two-adic valuation below \(s\). Equal ones give
\(u=2\). Both cases contradict the hypotheses.

**Positive \(k\).** For \(u>0\) we have \(B\ge5\) and \(k<B\).
For \(u<0,\ C>|u|\), we still have \(k\le B\). In that
case \(B=1\) would require \(k=1\) and \(xy=A^2-1\)
at \(x+y=A\), impossible for \(A\ge2\). When \(k>0\),
\(x<A\). The split gives the positive norm equation
\[
                 A^2-B A x+x^2=k .
\]
For any solution \(X\ge Y>0\) replace \(X\) by
\(X'=BY-X\). Then \(XX'=Y^2-k\), so if positive the
new entry is strictly below \(Y\). If negative, write
\(X=BY+h\), \(h\ge1\), giving \(k=Y^2+hX\ge B+2\).
Consequently the descent ends at a zero when \(k\le B+1\).
Then \(k=h^2\), and reversing the steps gives
\[
 (A,x)=h(U_n,U_{n-1}),\quad n\ge2,\qquad
 U_0=0,\ U_1=1,\ U_{j+1}=B U_j-U_{j-1}.
\]
Both \(h\) and \(U_n>1\) must be powers of two. For odd
\(B\ge3\) the parity cycle forces \(3\mid n\), and
\(U_3=B^2-1\) divides \(U_n\). This follows directly from
the recurrence since \(U_{j+3}\equiv-BU_j\bmod U_3\).
The two even integers \(B-1,B+1\) can both be powers of
two only for \(B=3\). In that case \(kC=3-u\) must be
divisible by three, impossible for \(k=h^2\) and dyadic
\(h,C\). Dropping the multiplier restriction genuinely
allows \(A=8,\ x=3,\ y=21,\ u=3-C\).

**Negative \(k=-d\).** Here \(B=u-dC>0\), requiring
\(u>C\). This completes the common theorem for both signs
when \(|u|<C\). For a wider positive interval, \(N=2\bmod3\)
forces exactly one split factor to be one modulo three.
Thus \(3\mid xy\) and \(d=2\bmod3\). Also
\(-d=x^2\bmod A\), since \(x+y=AB\). For \(32\mid A\),
the first possible \(d\) is 23, proving sufficiency for
\(u<23C\). The split at \(A=32,x=3,y=349\) gives
\(d=23,\ u=11+23C\) for any \(C\) with odd binary exponent.
In all five controls at least one displayed factor was
composite. The split bounds this argument's range.

The negative norm equation is \(X^2-BXY+Y^2=-d\), so
\(B\ge3\). Reduce with the same substitution while
\(X>(B-1)Y\) after ordering \(X\ge Y>0\). The replacement
\((Y^2+d)/X\) is positive and less than \(Y\). On reaching
\(Y\le X\le(B-1)Y\), concavity gives
\[
           d=X(BY-X)-Y^2\ge(B-2)Y^2 .
\]
In particular **\(B\le d+2\)** for every such split.
The prime-researcher agent independently checked the
descent and supplied the following even-exponent and
origin refinements.

When \(r\) is even, \(C=1\bmod3\), so \(B=1\bmod6\).
For \(d=23\) this leaves \(B=7,13,19,25\) at the reduced
pair. Only \((B,X,Y)=(25,1,1),(25,24,1)\) satisfy the
equation. Their joint orbit starts with 1, 1 and follows
\(W_{j+1}=25W_j-W_{j-1}\) in both directions. Modulo 24
the cycle is \(1,1,0,-1,-1,0\), so every even term is
divisible by three. None equals \(A\). At \(64\mid A\)
the next possible \(d\) is 47, proving the even case
for \(u<47C\).

### Direct panel

For \(r=166096404,\ u=3+6(o+2^{2048}i)\), uniform
\(0\le o<2^{2048}\) and \(0\le i<2^{27}\), the maximum
\(u\) is \(6\cdot2^{2075}-3\). At each listed exponent
of \(C\), enumerate \(d\le\lfloor u_{\max}/C\rfloor\)
passing the two residue conditions modulo three and 64.
Enumerate \(7\le B\le d+2,\ B=1\bmod6\). The discriminant
\((B^2-4)A^2-4d\) must be square. For every pair an odd
prime through 251 excludes this. Direct square tables and
Euler tests using independently reduced powers agreed.

| \(\log_2 C\) | Max \(d\) | Eligible \(d\) | Traces excluded | \(\log_2 F\) |
|---:|---:|---:|---:|---:|
| 2074 | 11 | 0 | 0 | 83,049,239 |
| 2072 | 47 | 2 | 12 | 83,049,238 |
| 2070 | 191 | 12 | 240 | 83,049,237 |
| 2068 | 767 | 48 | 3,264 | 83,049,236 |
| 2066 | 3,071 | 192 | 49,920 | 83,049,235 |
| 2064 | 12,287 | 768 | 789,504 | 83,049,234 |

For \(C=2^{1110}\), write
\(d_0=\lfloor(u-3)/C\rfloor,\ b_0=u-d_0 C\).
A split requires \(d\le d_0,\ B\ge b_0\) and \(B\le d+2\).
So \(b_0>d_0+2\) suffices. Across the entire panel,
\(d_0<2^{968}\) and \(b_0=3+(6o\bmod C)\) is constant.
The latter residue is uniform over the even classes, so
the probability that \(b_0\le 2^{968}+2\) is \(2^{-142}\).
This test requires one origin reduction. Fall back to
\(C=2^{2064}\) on failure. No positions are dropped and
no independence between the origin and prime flags is used.

### Falsification and price

The [replay](prime_norm_window_wheel_vieta.py) checked 2,691
constructed orbits and 129 enumerated solutions. On 13,908
positive integers there were 115 splits. The discriminant
enumeration independently reproduced all splits at 2,238
positions. None appeared inside the 2,040 common, 3,352
extended positive or 1,813 even-exponent controls, which
overlap. All 103 positive-multiplier splits failed the
origin test as required. All 35 miniature origin counts
matched. There were 29 genuine passing composites beyond
the applicable conditions, including
\[
  A=4,\ C=4,\ u=51,\ F=16,\quad
  N=7361=17\cdot433,\qquad 5001^8=-1\bmod7361 .
\]
The prime factors were checked by trial division. A second
positive example was \(1346561=193\cdot6977\), at \(A=16\),
\(C=4,\ u=291\), with witness 715576. Both have \(u<L\).

With \(M=L+u,\ Z=M\), at a prime the two old nonresidues
have full two-part \(L\) in their orders. The shortened
endpoint has exact order \(2A\), hence is never minus one
for \(s>0\). All 320 restored powers agreed with ordinary
Euler powers on 160 cases including 36 prime cases.
On 11 small prime cases, 26,752 out of 117,152 nonzero
bases passed, exactly \((N-1)/(2A)\) per prime by cyclicity.
A uniform random starting value therefore costs \(2A\)
attempts on average even at a prime. Explicitly raising
3 or 6 to \(A\) spends the missing \(s\) ordinary squarings.

At the unconditional certified width the binary path could
drop from 332,192,807 to 249,145,637 squares **if** a suitable
base and equally cheap corrections were available. At the
old .0066899224 seconds per square, with 2,078 products at
two or three .001 s operations and a one-second handoff,
the primary and replay cost 25.72163 and 25.72166 T4-days.
The hypothetical values are 19.29132 and 19.29135. Giving
the entire final TF cutoff \(1448\cdot2^{57}\) list at
time zero, independent rate \(3.61904624\cdot10^{-7}\),
.002002 loss, one independent replay and 75 reserve days
requires 1,926,362 trials and 135,659 years, or 101,744
under the unachieved shortcut. These idealized numbers
omit the staggered release and finite-supply charges.
The actual [modeled comparison](prime_norm_window_queueprice.md)
retains the full CPU sieve, at least 4,828,308 expected
survivors at the last cutoff, and about 138,000 years on
one T4 plus one M4 thread. The order theorem by itself
has zero demonstrated calendar saving.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_vieta.py
~~~

Initial and extended replays used 3.33 CPU and 3.41 wall
seconds on one M4 thread, peak 21,725,184 bytes. No GPU,
cloud or production labels.
