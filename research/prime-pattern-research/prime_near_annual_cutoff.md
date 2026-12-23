# Annual publications at the launch deadlines

## Protocol · 2026-12-19

Price the remaining fraction of the next band after TF50
on the one-year [snapshot schedule](prime_near_snapshots.md).
Use the same \(2^{20}\) near-square labels, uniform 2,040-bit
start, paid work through every actual publication, single
M4 thread and T4, deterministic primary, independent replay,
75-day reserve and zero prior exclusions. Use the earlier
.57958984 µs per active entry through TF50. Above TF50
use the more expensive [TF64 pilot price](prime_near_full.md)
of 1.03027344 µs. Compare the
[other high-depth pilot](prime_near_depth.md) at .70019531 µs
as a sensitivity. Retain the 10 ns per odd generation model.

At each linear price compare the following by the modeled
lower probability given successful execution.

1. Reproduce the 64-publications-per-doubling TF50 reference
   under its own historical final-list model. Then fix a
   single hidden TF51 population across all alternatives,
   including the reference. Deeper hidden information is
   unavailable to the selector. Check that TF51 itself
   cannot be published in time.
2. Keep that public TF50 schedule and add **one** publication
   at the latest possible time. Test every possible first
   use of the extra list. Include the case of no improvement.
3. Allow at most one publication per primary, with endpoints
   at complete segments on both streams, starting at TF43.
   Optimize the fixed timing without seeing any strike
   identities. Compare a separate publication for every
   launch against all possible contiguous groups that
   reuse a list. Check that a smaller number of primaries
   cannot attain the best bound even with the free final
   list. Price a TF50 cap on these flexible publications
   as a further control.

Check the next aligned endpoint after every price-limited
choice, the exact number of tests available and the
independent secant bound. Keep the finite supply charges.
Report both the conditional chance and what survives the
absolute execution loss. These tests use cost and probability
formulas alone, without prime searches or production integers.

## Endpoint and probability

Publish one snapshot per launch. Under these prices the
last aligned cutoff is \(1,294,136,149,803,008\) at zero
linear cost and \(1,262,889,105,096,704\) at 1 ms. These
are approximately TF50.200911 and TF50.165649. They give
the largest modeled lower bounds among the fixed schedules
specified here.

| Annual policy | Conditional percent at 0 ms | Conditional percent at 1 ms |
|---|---:|---:|
| Original TF50 publications, historical TF50 flags | .000261211042% | .000210110093% |
| Original TF50 publications, fixed TF51 flags | .000261189975% | .000210090291% |
| Original public lists plus one later publication | .000261296904% | .000210178301% |
| Deadline publications capped at TF50 | .000261258395% | .000210128442% |
| Deadline publications with later cutoffs | **.000261408668%** | **.000210228801%** |
| Independent secant check, same cutoffs | .000261408655% | .000210228794% |
| Deadline publications, .70019531 µs sensitivity | .000261449595% | .000210256569% |

Rows two through seven share the same hypothetical prime
flags on distinct TF51 survivors, independently with
\(p=e^\gamma 51/332192808\). The gain against the second
row is .0837% and .0659% **relative**. The original annual
calculation assigned flags at TF50 itself. The change in
its lower bound on the common model includes the cost of
bounding unknown survival from TF50 through TF51.
The TF51 list appears only in the probability model.
Neither the CPU nor the selection policy receives any of
its unpublished information. Even one actual TF51
publication would miss the last deadline. All annual
lower bounds are zero after the absolute .002002 execution
debit. No change to the long-run TF66 price follows from
the short-horizon pilot assumption.

## Charged work

Write \(S=2^{20}\), \(B_0=2^{50}\). An endpoint \(B\)
is a multiple of \(2^{23}\), so each residue stream ends
exactly on a full segment. For the two streams take the
[active count bounds](prime_near_snapshots.md)
\(\pi_-(B),\pi_+(B)\). Let \(q_0,q_1\) be the root
prices in seconds below and above \(B_0\), respectively.
Charge two possible strikes at 50 ns each per active
entry. With \(\tilde q_i=q_i+10^{-7}\), the cumulative
root and strike bill is at most
\[
 J(B)=
 \begin{cases}
   \tilde q_0\min(\pi_+(B),\pi_+(B_0)),& B\le B_0,\\
   \tilde q_1\pi_+(B)-(q_1-q_0)\pi_-(B_0),& B>B_0.
 \end{cases}
\]
The upper branch follows by adding the actual disjoint
interval counts first, then bounding the signed coefficients.
The minimum below \(B_0\) also covers the transition to the
tighter count estimate at \(B_0\). Both branches are
increasing, with a possible upward jump immediately after
that endpoint. Indeed \(B(\sum_{i=1}^4 a_i/\log^i B)\)
increases for positive coefficients on this range.

The elapsed M4 upper time to release number \(j\) is
\[
 C(B,j)=1000+16+.001S+5\cdot10^{-9} B+
               J(B)+j(60+6S\cdot50\cdot10^{-9}).
\]
The terms charge base generation and activation, CPU
handoffs, all raw positions, enumeration at 10 ns per
odd, arithmetic and strikes, then range overhead, bitmap
transfer and rank indexing at each publication. The same
two paused streams progress monotonically from their
previous endpoints. There is no restarted band or saved
stack of historical lists. The previous sub-4-GiB CPU
allocation suffices. T4 arithmetic and replay storage
remain separately priced in the common model.

Use the [same step and replay prices](prime_near_snapshots.md)
\(P,R\), including a one-second handoff each. Set
\(T=290\cdot86400-R,\ M=\lfloor T/P\rfloor\).
At both prices the first publication fits before
\(T-MP\). The two cases have \(M=10,8\). Every schedule
of \(M\) primaries can move them to deadlines
\[
                   t_i=T-(M+1-i)P,\qquad 1\le i\le M
\]
without reducing the available CPU work. The first
and last launch deadlines, rounded down in seconds,
are 609,752 and 20,611,227 at zero linear price,
2,064,705 and 19,946,815 at 1 ms. The last list in
the one-additional-publication control uses
\(B/2^{23}=154124202,150398667\) respectively.

## Why it suffices to check partitions

As in the [nested policy](prime_near_nested.md), draw
uniformly from the latest released list without replacement,
with fresh coins independent of the prime flags. The
dates and counts are fixed before the trial. There is
no adaptive cancellation of a primary. A release without
a launch can be omitted. Each remaining release serves a
contiguous block of launches. For a new block starting
at \(i\), choose the largest aligned \(B\) satisfying
\(C(B,j)\le t_i\). At all tested partitions these choices
strictly increase from block to block. The price at the
next release depends only on its endpoint and the number
of earlier releases. The count of all possible partitions
is \(2^{M-1}\).

For fixed \(M\), increasing an endpoint increases the
specific probability lower bound, including its finite
variance corrections. Here are details because improved
coverage also reduces the mean survivor count. Use the
[common-product bounds](prime_near_snapshots.md) and write
\(r(s)\) for the lower ratio at \(s=\log B\), \(m(s)\)
for the lower mean, \(V=S+1.62\cdot10^{-10}S^2\).
Differentiating the displayed expressions there gives
\[
    .028<r'(s)<.03,\qquad |m'(s)|/m(s)<.034 .
\]
In fact the interval error \(E(s)\) has magnitude below
.0001 and derivative bounded by .0000061, while the
mean's product error has magnitude below .0005 and
derivative below .000029. Use
\(43\log2\le s\le51\log2\), \(m>60000\),
\(V<1050000,\ p<3\cdot10^{-7}\).

In equation (3) of the nested bound all launches here
are earlier than the hidden final list. Increasing one
\(s\) improves the product contribution to success by
at least \(.028p(1-p)^9\) per unit change, before the
derivatives of the correction terms. The derivative of
that slot's \(pV/[m^2(1-pr)]\) has magnitude below
\(.000021p\). The derivative of
\(Vp^2(\sum_i 2/m_i)^2/2\) is bounded by
\(Vp^2(20/60000)(.068/60000)<.0004p^2\).
Both losses together are smaller than the product gain.
The final-list shortfall and sampling allowances depend
only on \(M\). The secant check also improves since
\(1-r+V/m^2\) decreases. This justifies taking the
largest affordable endpoint in each block.

The [replay](prime_near_annual_cutoff.py) checks the
512 and 128 partitions at both upper-band pilot prices,
the next aligned point at each deadline, and the
historical TF50 control. Even \(M-1\) free final-list
launches give \(1-(1-p)^{M-1}\) below the best secant
bound. Thus fewer launches cannot improve the comparison.
This is an optimum of the specified analytical cost model.
The next aligned point at the two final central cutoffs
misses by only .00282 and .14582 seconds respectively,
well below the uncertainty of full-scale timing.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_annual_cutoff.py
~~~

The M4 replay took .24 CPU seconds, .30 wall seconds,
32,473,088 bytes peak RSS. No physical label, GPU or cloud
computation was used.

