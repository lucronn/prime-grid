# Opening the first GPU batch without provisional tests

## Two existing calls suffice

Use the [combined peak queue](prime_norm_window_wheel_quarticwordbounds.py) with TF54 on
4,096 exponents and TF55 on the next 4,096. Shift the last 768
exponents of pass one into the **beginning of pass two**.
Keep the TF54 eligibility of the moved positions. Scan 3,328
positions in the first sweep. In the second sweep use 4,864
positions for primes below \(2^{54}\), then the usual 4,096.
For the moved suffix use the original quota, exponent prices and
priority order. Use the last 768 positions of bin one followed by
bin two in each enlarged call. Both starts are even and all lengths
are multiples of 16. Remap the local exponent index before applying
eligibility. One comparison per prime selects the window, with
a pessimistic extra 100 ns per prime in the second sweep below.

Repeating TF54 setup and generation independently would consume
159.981284 years even if the two smaller scans together cost just
the original scan. The next critical cut has only 170.2517 years
of slack. The possible gain of 10.2704 years would miss the
shared reference by 1.25 years. With the handoff each prime and
position pair is processed exactly once, with the same number
of setups and generated primes.

## Exact bound on the deferred tests

At most **84,910** candidates from the last 768 positions survive
even the primes below 16,384, ignoring width and witness filters.
Two independent in-memory computations agreed. One iterated
\(2^a,4^a,4^{-a}\) and directly marked the signed v slots after
the mod-three selection. The other evaluated the quartic's
constant term and inverted its quadratic coefficient at each
odd prime including three. At cutoff 8,192 the first bound was
91,258. Here is the second calculation, runnable in JavaScript
using integer-valued numbers below the exact precision limit.

~~~js
const count = (length=768,B=16384)=>{
let del=new Uint8Array(B),kill=new Uint8Array(length*958),head=83048202+4096-length;
for(let p=2;p<B;p++){
 if(del[p])continue;
 for(let u=p*p;u<B;u+=p)del[u]=1;
 if(p<=2)continue;
 let inv=new Uint32Array(p);inv[1]=1;
 for(let j=2;j<p;j++) inv[j]=p-(Math.floor(p/j)*inv[p%j])%p;
 let x=1;for(const bit of head.toString(2)) x=(x*x*(1+Number(bit)))%p;
 for(let j=0;j<length;j++){
   const sq=x*x%p, cu=sq*x%p, fourth=sq*sq%p;
   for(let m=0;m<2;m++){
      const val=(fourth+(2*m-1)*cu+1+2*p)%p;
      for(let idx=(239+(p-val)*inv[sq])%p;idx<479;idx+=p)
        kill[j*958+m*479+idx]=1;
   }
   x=x*2%p;
 }
}
let valid=0;for(let i=0;i<kill.length;i++){if(!kill[i]&&![-3,-2,-1,0,2].includes(i%479-239))valid++}
return valid;
};
console.log(count());
~~~

Write \(Q=97100,D=84910\). As soon as the short prefix is ready,
start up to \(Q-D=12190\) of its survivors in the original
fixed priority order. Inserting all deferred labels can move
a rank by at most D. These early tests are guaranteed to be in
the original first Q. If fewer are available, all prefix
survivors qualify and at most D remain in the suffix. At the
second release merge lists under the original order, skip
completed jobs and finish the first quota before serving bin two.
On every realized survivor set the same candidates are used,
including under a shortage. This assumes fixed priorities
independent of the missing suffix, as can be arranged with
a permutation at initialization. It requires no random mixing
of survivors within a bin. All three score calculations carry over.

## Clock and falsifiable timing gate

The [eight recorded cuts](prime_norm_window_wheel_quarticlaunch.py) have first maximum
269042.561566 years with second slack 11334.84358 years and
minimum later slack 170.25170 years at cut six. Each moved
proof costs at most .12314411278549 years of primary work.
Retain all fixed charges including the independent proof.
Thus even moving D proofs into the second cut leaves
878.67696 years of slack there before the CPU time change.
The third and subsequent cuts change only by CPU time.

Let \(P_k=\lceil2^k/(k\log2-1.1)\rceil/(10^6\cdot31557600)\).
Then \(P_{54}=15.71270748\) years per microsecond.
For new 3,328 and 4,864 scan prices u and v in µs versus old
9 and 10, the first cut saves \(A=(9-u)P_{54}\).
Every subsequent CPU prefix grows by at most
\(B=(u+v-19)P_{54}+.1P_{55}\), retaining every old setup.
Thus the guaranteed clock improvement in this model is at least
\(\min(A,878.67696-B,170.25169-B)\). Charge a further day of
serial overhead for the split and merge.

Freeze u=8 and v=18 for a future paired check with the 4,096
control. These hypothetical prices would save about 15.71 years
and cost about 269026.85 years. They still increase total CPU
time. For neutral scan work require \(B\le0\). Compare every
ordered hit and early quota to unsplit calls. Test both sides
of the depth transition, small positive controls, mixed priority
orders and induced shortages. Do not apply any projected saving
until the actual timings are available. GPU work, full proof
and supply assumptions are those of the matched queue.

## Physical check · plan before timing

Use 64 primes below TF54 from its upper half and 32 between
TF54 and TF55, seed 20261221324, plus the last and first primes
around the boundary. Include both small positive controls.
Run the [word and byte tests](prime_norm_window_wheel_quarticword.py) and compare to
scalar on every case, balance the lead order and reverse the
ordering of the windows on alternate primes. Reconstruct ordered
global strike codes by different partitions on the small
controls and near both sides of the depth boundary. Check a
deliberately omitted offset. Test binary eligibility and the
fixed-order merge exhaustively on up to six positions and also
at full list size with adversarial suffix orderings.

Keep the original 8 and 18 µs budgets. Test the charge for
a strict CPU-neutral rearrangement against the observed 4,096
controls, including the dispatch charge on all second-sweep
primes. Compare both sample means and peaks on the two
screens using identical cutoffs. Check the assumed first and
second prices after retaining the higher of prior and new
4,096 peaks. Report the cost of the previous schedule and
the adjusted cuts using its original GPU rate and on the
[new bridge](prime_norm_window_wheel_quarticshears.md). The latter must include
the higher 12 µs peak on the first window and the fresh
fourth-window peak. Require a smaller maximum critical cut
for an elapsed gain. A faster first cut alone is insufficient.
No additional GPU assignment.

## Result on the charged Mac

The [physical comparison](prime_norm_window_wheel_quartichandoff.py) matched
all 293 ordered list comparisons using 98 high primes.
The closest primes below and above the transition were
18,014,398,509,481,951 and 18,014,398,509,482,143.
The two small controls yielded 16+17 and 21+21 hits,
which repartitioned into 10+23 and 18+24. Both missing-offset
controls failed as required. The independent Python merge
passed 92,091 exhaustive small cases and 30 larger cases,
including the full first population, suffix-first and suffix-last
orders, and shortages. The large cases are synthetic membership
lists. There is no TF54 census.

| Word scan | Visits | Mean µs | Peak µs |
|---|---:|---:|---:|
| 3,328 | 130 | 2.1385 | 4 |
| 4,096 first | 130 | 2.3231 | 4 |
| 4,864 | 130 | 2.5154 | 4 |
| 4,096 second below boundary | 130 | 2.2769 | 4 |
| 4,096 above boundary | 66 | 2.4697 | 4 |

Every new window met the frozen allowances. At the same-session
means, moving the boundary saves 2.901 first-cut years and adds
3.930 CPU years. At the same-session peaks it saves zero and
adds 3.084 CPU years. The byte controls have mean values of
6.285 years saved up front and 2.721 CPU years added, or
15.713 and 3.084 years at the peaks. These all fail the CPU
neutrality test.

Using the specified 8 and 18 µs assumptions against the original
9 and 10 reproduces the 15.710-year modeled saving, with
113.073 extra CPU years. On the [joint bridge timing](prime_norm_window_wheel_quarticshears.md#four-way-result)
the sixth cut binds. The projection rises from 264,807.53 to
264,873.46 years, including the 65.935 additional CPU years.
Retire this handoff. Keep the matched shared-queue projection
of 263,653.84 years. The local check consumed 1.04 CPU seconds,
1.13 elapsed and peak 92,291,072 bytes.

~~~sh
rtk proxy nice -n 19 python -B prime_norm_window_wheel_quartichandoff.py
~~~
