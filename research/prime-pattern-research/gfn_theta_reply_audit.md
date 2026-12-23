# An upper bound from the branches off a single transcript

## Protocol · December 21, 2026

Independently challenge the proposed 22-reply obstruction
on the [shift-44 information set](gfn_theta_rectangle_arms.md).
Use equal independent prime marginals at the stipulated
rate for the comparison, then allow fresh signed columns
and the square-debit law. The query class is any adaptive
binary affine parity of the marks, with one final nomination.
Grant perfect execution and proof of any genuine nomination.
Require the success ceiling to fall below .5 at both rates.

Strengthen the root-only singleton and doubleton count by
using disjoint sets along a full transcript. Include all
even support sizes. Compare against optimized depth-two
trees with four coordinates and rate 1/8, enumerating every
root query and leaf assignment and independently optimizing
each second query. Require the corresponding OR comparison
to violate the parity bound. Test a total variation estimate
using exhaustive Boolean events on three rows and cyclic
shared-strike models of orders three through eight. Verify
that the linear remainder vanishes for a single strike and
reject dropping the remainder if there is any discrepancy.
Use exact small controls and outward integer arithmetic at
physical sizes. No new primality labels, device or cloud work.

After the primary computation, add two sensitivity checks.
Use a common marginal cap \(1.2/M\), allowing unequal
independent rates via random thinning of a common rate.
Also evaluate a feasible unrestricted parity tree that tests
the first half of each remaining list and descends on its
oddness. Require a gap below .002 between the independent
upper bound and this construction at both primary rates.

## The transcript with no marked output

Let \(N=2^{22}\), \(K=N/2\), \(M=6664809\). Freeze the
random seed of a reader using at most 22 adaptive parity
queries and naming at most one row. Pad its tree to full
depth by repeating nominations and asking null queries.
Let n be the size of the union of its possible survivor
outputs, so \(n\le N\). In the independent model freeze
all bits outside this union. These values enter the queries
as arbitrary offsets. Follow the transcript for zeros in the
union. The siblings off this path are disjoint subtrees of
leaf capacities \(s=K,K/2,\ldots,1\).

For a particular sibling at least
\[
                 u_s=(n-N+s)_+
\]
outputs occur only there, since only \(N-s\) positions
remain outside it. Pick exactly that many exclusive outputs.
For support entirely on those outputs, any earlier
divergence from the path forces failure. Reaching the
sibling requires its query to differ from the zero-support
answer. On this input the difference equals a parity of
some \(b\le u_s\) of the selected bits, independently of
the frozen offset. Thus an even result forces failure
regardless of whether the input follows the path that far.

With iid mark rate p, write \(q=1-p,\ w=p/q\) and
\(E_j=(1+(1-2p)^j)/2\). Since \(p<1/2\), \(E_b\ge E_{u_s}\).
The nonempty supports being charged are disjoint across
siblings. Include the empty support once. The miss probability
is at least
\[
 q^n+\sum_s q^{n-u_s}(E_{u_s}-q^{u_s})
   =q^n\left(1+\sum_s F(u_s)\right),\qquad
 F(u)=\frac{(1+w)^u+(1-w)^u}{2}-1.
\]
The root-only bound in the question follows by retaining
just the root sibling and \(F(u)\ge\binom u2 w^2\).
Equivalently its lost singleton and pair weights are
\((u-b)w+\binom b2 w^2\), at least \(\binom u2w^2\)
when \((u-1)w\le1\).

To minimize the displayed miss bound, take \(n=N\).
Indeed when n rises by one the parenthesis increases by
at most
\[
 \sum_s w\sinh(u_s w)\le w\sinh(Nw)<w .
\]
The first step uses the odd binomial terms in the difference
\(F(u+1)-F(u)\). The second uses \(\sum_s s=N-1\) and
superadditivity on nonnegative arguments. All rates tested
satisfy \(Nw<4/5\), and the positive series at \(4/5\)
is bounded by \((4/5)/(1-(4/5)^2/6)<1\). Multiplication
by \(q=1/(1+w)\) therefore decreases the bound. Averaging
over the seed and exterior bits preserves it.

## Cost of changing the gate law

Use the [signed column model](gfn_theta_rectangle_arms_audit.md#joint-any-and-odd-probabilities)
with independent terminal thinning. Replace one column at
a time by independent strikes with the same marginals.
Condition on the set R of survivors of every other column
and terminal decision. For an arbitrary Boolean event
of the final marks let \(f(S)\) be its value when \(S\)
is the set struck inside R by this column. Complement
the event if needed to make \(f(\varnothing)=0\), and
put \(a_i=f(\{i\})\). The remainder satisfies
\[
 -\sum_{i<j\in S}(a_i+a_j)
 \le f(S)-\sum_{i\in S}a_i
 \le\sum_{i<j\in S}(1-a_i)(1-a_j).
\]
For at most one strike both sides are zero. Otherwise
the lower charge covers all active singleton terms and
positive remainder requires that every singleton term
vanish. The linear expectations cancel. In either direction
of comparison the two pair coefficients have disjoint
support. Since either law strikes a pair with probability
at most \(2/k^2\), each pair costs at most \(4/k^2\).

At the other columns the pair survival ratio is at most
\(1+1/(k-1)^2\). With \(U=.000154190\) bounding the sum
of the excesses, the chance that i and j both reach this
column is at most \(\pi_i\pi_j(1-1/k)^{-2}/(1-U)\),
where \(\pi_i\) are final marginals. Summing over all
columns and pairs gives total variation at most
\[
           2T^2 U/(1-U),\qquad T=\sum_i\pi_i\le1.2.
\]
This also validates the proposed looser
\(3(1.2)^2 U/(1-2U)\). An ordinary bit may differ from
a prime label on a composite with a square divisor. Charge
all such events by \(M\cdot1.919270195\,10^{-11}\) under
the [marginal square law](gfn_theta_strip.md#conditional-risk-and-price).
On their complement triangle comparison applies to the
entire decision rule, even if all later questions depend
on the first answer.

## Prices and scope

Here \(p=1.781072417990197\cdot32\rho/333192839\)
in the first two rows. Upper bounds add the respective
gate and square charges. Grant the reader free flawless
queries, execution, deterministic proof and independent
replay. No execution loss is subtracted from an upper bound.

| Comparison | Root only, original charges | All siblings, independent | All siblings, adjusted |
| --- | ---: | ---: | ---: |
| Nominal | .481403682734631 | .469782547905202 | .470311330669947 |
| .99 density | .478293215873777 | .466818243067036 | .467339048577047 |
| Common cap \(1.2/M\) | .497370711257963 | .484983367204380 | .485555418578351 |

The third row applies also to arbitrary independent rates
up to the cap. Simulate lower rates by independently
masking marks at the common cap with retention
\(\pi_i M/1.2\). With the retention set fixed every
masked query is still linear and any genuine nomination
is a hit in the larger population. For rates above the
cap, couple the independent comparison to clipped rates
and add at most \(\sum_i(\pi_i-1.2/M)_+\) to the ceiling.
Thus at \(T\le1.2\) a 50% hit requires excess mass at least
.014444581421649 under these assumptions. A total mean
bound by itself permits much greater concentration.

For an unrestricted independent lower comparison, take N
outputs and ask the parity of the first half. If odd,
locate a mark by ordinary binary descent. Otherwise
continue recursively on the second half. Failure requires
an empty last singleton and even parity on each disjoint
preceding half. By the difference-of-squares identity
the success probability is
\[
  1-q\prod_{j=0}^{21}E_{2^j}
    =1-q\frac{1-(1-2p)^N}{2Np}.
\]
The nominal and .99 probabilities are at least .469052390610007
and .466112036147278. The independent upper gaps are below
.000731. This construction allows arbitrary subsets of the
survivors. A full rectangle restriction can only lower its
class optimum.

The result rules out 22 replies as a uniform guarantee
in the specified model, including any restriction to
Cartesian masks. It leaves open nonlinear responses,
multiple proof attempts and stronger predictive information.
No aggregate cost improvement is credited against the
[matched rectangle model](gfn_rectangle.md#matched-cost-results)
of 124,636.58 T4-years. The next question is how much extra
information a feasible nonlinear aggregate can supply.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_theta_reply_audit.py
~~~

The [checker](gfn_theta_reply_audit.py) optimized both
second-level masks for each of 4,096 root and leaf assignments.
The maxima by union size one to four were 512, 960, 1,352
and 1,646 over 4,096. The four-output parity bound is
sharp here. Two OR replies can locate a mark whenever
one exists and give \(1695/4096\). Of 6,144 signed versus
independent event comparisons 4,872 had nonzero discrepancy.
All passed, as did 1,024 pointwise remainder checks. The
physical calculation uses rational charges and outward
fixed-point powers at 35 decimal places. Both timed M4
runs together used .06 CPU and .08 elapsed seconds, peak
17,170,432 bytes. No new labels, GPU or cloud use.
