# Two independent coded rows for GFN verification

## Result · 2026-12-21

Five direct rows and two independent coded rows retain both
[five-error guarantees](gfn_coded_rows.md) at **every even spacing
\(B\ge6\)**. Each interior sample after the first now costs 22
squares and 11 general products across all checks. The single-code
design costs 25 squares and 11 products. Both use eleven independent
accumulators. The saving comes from replacing the accumulator
at \(k=5\) with another copy at \(k=2\).

At matched spacing 2,372 the projected verification time falls from
90,540.76 to 86,985.55 seconds per power. The split-spacing example
below projects **83,533.79 seconds** with the same 318 intervals.
This is a preliminary price using the earlier T4 operation timings.
The coded pair has only been checked on the CPU.

## Equations and independence

Use the [same stream and trust assumptions](gfn_stream.md).
An interval has \(T=n+1\) transitions with \(n\ge1\), first
width \(1\le a\le B\), remaining widths B and intended chunks
\(c_1,\ldots,c_T\). For row \(k\) define

\[
 J_k=\prod_{j=1}^n X_j^{2^{k(n-j)}},\qquad
 E_k=\sum_{j=1}^{T} c_j 2^{k(T-j)},\qquad h_k=a+kn.
\]

Use five direct comparisons, \(k=0,\ldots,4\),

\[
 X_T=J_k^{2^B-2^k}X_0^{2^{h_k}}3^{E_k}.
\]

For the first code build fresh \(K_0,K_2,K_4\) and \(C_0,C_2,C_4\)
by the same recurrences as \(J,E\). For the second build fresh
\(H_1,H_2,H_3\) and \(D_1,D_2,D_3\). These three computations of
index two must be independent. Require both equalities

\[
\begin{aligned}
 X_T^4 K_0 K_2^8 K_4^{16}
  &=(K_0 K_2^2 K_4)^{2^B}
  X_0^{2^{h_0}+2^{h_2+1}+2^{h_4}} 3^{C_0+2C_2+C_4},\\
 X_T^3 H_1^2 H_2^4 H_3^8
  &=(H_1 H_2 H_3)^{2^B}
  X_0^{2^{h_1}+2^{h_2}+2^{h_3}} 3^{D_1+D_2+D_3}.
\end{aligned}
\]

Publish only after seven passes and the separate zero check. As
before, protect the schedule, immutable samples, control flow,
boundary identity and acceptance decision. A damaged row may
return either result. Count each broken transition equation
or damaged row separately. Arbitrary shared faults in the inputs
are outside this model.

### Why simply reusing a streamed accumulator can fail

Take the earlier six geometric rows and one code at \(B=2372\).
In additive \(\mathbb Z/59\), use the [hole-2 witness](gfn_coded_rows.md)
with distances \((0,1,2,15,23)\) and errors \((10,20,58,41,48)\).
The six ideal row discrepancies are \((0,0,1,0,0,0)\) and the
endpoint discrepancy is 56. The seventh discrepancy is 2.
Since \(2^{2372}=12\bmod59\), an additive change of 37 to the
shared \(J_2\) changes row 2 by \((4-12)37=-1\bmod59\) and
the code by twice that. All checks would pass. A single physical
fault would have damaged two logical rows. Reusing this same
corrupted accumulator for all three instances of index two also
defeats the coded pair.

## Proof

Let f be the count of broken transition equations and e the count
of bad rows. Assume either \(f\le5,e\le1\) or \(f+e\le5\).
With a unit endpoint and \(f>0\), an intact direct comparison
forces the seed and every interior sample to be units because
every exponent on its right is positive. When \(f=0\) the updates
already give the correct endpoint and propagate units backward.
The base must be a unit. This reasoning applies to a minus-one
terminal, or a nonzero terminal under the hypothesis that the
candidate is prime.

Work in any abelian group, using additive notation. At position
\(j_i\) let \(x_i\) be the actual sample divided by the result of
the intended transition from its observed predecessor. Put
\(u_i=2^{T-j_i}\) and \(A_k=\sum_i u_i^k x_i\). Expansion gives
the endpoint discrepancy \(A_B\), the direct discrepancies
\(A_0,\ldots,A_4\), and the coded discrepancies

\[
 U=A_0+2A_2+A_4,\qquad V=A_1+A_2+A_3.
\]

Passing forces each intact discrepancy to vanish. The polynomial
\(\prod_i(z-u_i)=z^f-\sum_{j=1}^f d_j z^{f-j}\) gives the recurrence
\(A_{s+f}=\sum_{j=1}^f d_j A_{s+f-j}\).
Thus f consecutive zeros force every later term to be zero.
Since at most one \(u_i\) is odd, \(d_j\) is even for \(j\ge2\).
All the arguments below use integer identities in the group.

### At most one bad row

If all five direct rows pass intact, the recurrence suffices.
A single direct hole at 0 or 4 is recovered by U, and a hole
at 1, 2 or 3 by V. The relevant coefficient is always one.
This handles up to five transition errors, including every
case with \(f=4,5\) in the combined budget.

### Three broken transitions

Allow two damaged rows. If both codes are lost, all direct
checks are intact. If one code is lost, four direct checks
remain. Either three consecutive ones survive, or the sole
hole is 2. The remaining code then gives \(2A_2=0\) or
\(A_2=0\). Since \(d_3\) is even, \(A_5=d_3A_2=0\).
Now \(A_3,A_4,A_5\) all vanish.

With both codes intact there can be two direct holes.

* One hole in \(\{0,4\}\) and one in \(\{1,3\}\) are recovered
  separately by U and V. Holes 0,4 leave three consecutive zeros.
* With holes 2 and either 0 or 4, V recovers \(A_2\), then U
  recovers the other hole.
* With holes 2 and either 1 or 3, U gives \(2A_2=0\) and V
  makes the other error \(-A_2\). Starting with \(A_4=0\),
  the recurrence has only even multipliers on older terms,
  so every later term vanishes.
* For holes 1,3 let \(x=A_1\). Then \(A_3=-x=d_2x\) and
  \(0=A_4=-d_1x+d_3x\). The sequence \(0,x,0,-x\) repeated
  satisfies the recurrence and agrees at the first three
  indices. Thus the even endpoint index gives zero.

### Two broken transitions

Allow three bad rows. Losing both codes leaves four direct
zeros, including an adjacent pair. Losing one code leaves at
least three direct zeros. The only triple without adjacent
indices is 0,2,4. The even subsequence satisfies an order-two
recurrence with roots \(u_1^2,u_2^2\), so two consecutive
zeros in it suffice.

With both codes intact, choose any two intact direct indices.
Adjacent pairs and pairs 0,2 or 2,4 already suffice. The four
other cases are as follows.

* **1,3.** V gives \(A_2=0\).
* **0,4.** U gives \(2A_2=0\). The recurrence on the even
  subsequence gives \(A_6=-d_2^2 A_2=0\), since
  \(d_2=-u_1u_2\) is even. Now \(A_4=A_6=0\).
* **0,3.** Write \(x=A_1\). V gives \(A_2=-x=d_1x\).
  From \(A_3=0\) we get \(d_2x=-x\), so \(A_4=x\).
  Then \(U=-x=0\).
* **1,4.** Write \(x=A_2\). V gives \(A_3=-x=d_1x\).
  From \(A_4=0\) we get \(d_2x=-x\). U gives \(A_0=-2x\).
  Hence \(x=A_2=d_2 A_0=2x\), forcing \(x=0\).

With a single broken transition, at most four rows can be
damaged. An intact direct check gives \(u^k x=0\) with \(k<B\),
which implies \(u^B x=0\).

**Odd spacing fails.** In additive \(\mathbb Z/3\), take errors
\(1,-1\) at distances 0,1. The rows \(A_0,\ldots,A_4,U,V\)
are \(0,2,0,2,0,0,1\). Three damaged rows can hide them,
yet \(A_B=2\) at every odd B.

## Work and controls

For each interior update after the first, the direct rows cost
10 squares and 5 products, U and V each cost 6 squares and 3
products. Finish the two coded left sides as

\[
 ((K_4^2 K_2)^2 X_T)^4 K_0,\qquad
 ((H_3^2 H_2)^2 H_1 X_T)^2 X_T .
\]

Including the two packed products inside the right sides, this
costs 8 squares and 11 products. Price the five direct right
sides by the [joint correction scan](gfn_joint_rows.py). For
each code separately use the same ordinary scan with packed
shift B, the highest of its three seed shifts and its own
correction. Add two products for the additional seed insertions.
A leading correction bit can consume the initial copy slot.
Use the maximum correction for every chunk in a mixed interval.

The [checker](gfn_coded_pair.py) uses the [T4 primitive
prices](gfn_product.md), eight comparisons, one spare product,
\(n+2\) widenings and ten seconds per interval. It prices 317
full intervals of \(2^{20}\) steps and a 794,245-step final
interval. The first 106 use the mixed spacing and the last
212 use the plain spacing. The example spacings came from
comparing even choices between 1,600 and 4,050 at the full
interval length. The table gives discrete proposals.

| Mixed / plain B | Squares | Products | Widenings | Seconds |
|---|---:|---:|---:|---:|
| 2,372 / 2,372 | 9,634,164 | 1,573,456 | 141,084 | 86,985.546 |
| 2,606 / 2,606 | 9,554,254 | 1,446,317 | 128,374 | 85,022.524 |
| 2,842 / 2,444 | 9,292,443 | 1,474,623 | 130,487 | 83,533.786 |

The split uses \(n=368,a=2720\) on full mixed intervals,
\(n=429,a=100\) on full plain intervals and \(n=324,a=2389\)
at the end. It saves 7.739% against the 90,540.76-second
single-code joint estimate, and checking takes 4.173% of
the [revised primary](gfn_tail.md). The unchanged 10% provision
can absorb that difference as retry capacity. If the whole
7,006.98-second difference were released from the provision,
1,632,901 original capped jobs would save 362.57 T4-years,
0.268% of the modeled 135,331.34-year search.

For comparison, the entire extra stream work of the earlier
single code at 2,372 cost 140,130 updates of ten squares and
five products each, or 17,369.96 seconds. Removing that work
for free would save at most 0.664% of the same search if fully
credited. The shared-accumulator witness above blocks direct
reuse under the stated fault guarantees.

The offline checker enumerated 107,934 patterns over cyclic
orders 3, 4, 5, 7 and 8 at two five-position supports. The
68,692 with a wrong endpoint for at least one tested spacing
all failed enough checks for both fault budgets. It also
verified 384 grouped products against ordinary expressions
and checked the joint insertion costs, odd-spacing failure
and shared-accumulator witness. The final one-thread M4 run
used 0.69 CPU seconds, 0.81 wall seconds and 55,803,904 bytes
peak RSS. A production device test would need separate row
buffers, fault controls and timings at the selected spacings.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_coded_pair.py
~~~

## Full exponent control

At fixed spacings 2,842 then 2,444 replay the same 318
intervals on the two scalar moduli. Require independent
endpoints for every interval and the original reference
values at intervals 106 and 318. Mutate each of the three
copies of the index-two accumulator and each corresponding
correction separately at both boundaries. Each mutation
must set exactly the affected row's bit. Exercise one to
five erroneous transitions and all allowed erasure masks.
Charge no discovery credit from this scalar replay.

The [full replay](gfn_coded_pair.py) passed. All 318
intervals matched the separate scalar powers on both
moduli. The terminals were 764,453,115 and 358,850,229.
Transition 280 of interval 106 contained 1,450 mixed
bits and 1,392 plain bits. The final interval had
\(a=2389,n=324\). At each boundary all six isolated
mutations gave exactly the expected bit on each modulus,
and 416 comparisons with lost rows passed. The full
offline run including the short tests took 6.20 CPU
seconds and 6.41 wall seconds with 332,808,192 bytes peak
RSS. The [single-code replay](gfn_coded_rows.py) also
passed after sharing the sample reader and fault controls.
Independent review reproduced the proof and all three
prices. Its alternative argument for holes 1 and 3 uses
the order-three recurrence on the even subsequence
starting with \(A_0=A_2=A_4=0\).

The [common retry calculation](gfn_coded_live.md#matched-cost-results)
uses an envelope of 83,635.78 s for base three. The second
code saves about 385 modeled T4-years beyond the first
on the mixed schedule, including a change in spacing.
