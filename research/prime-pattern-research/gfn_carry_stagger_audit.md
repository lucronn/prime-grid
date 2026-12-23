# Four fewer plain folds in the last five forward depths

## Scope and result · December 21, 2026

Keep the centered schedule through depth 12. At depths 13–17
fold **8, 4, 0, 8, 0** plain operands per lane. The depth-14 folds
use registers 0, 1, 10 and 11. The [integer audit](gfn_carry_stagger_audit.py)
certifies all eleven fields. Its largest forward magnitude bound is
**2,147,393,389**, leaving 90,259 below \(2^{31}\). The octet fold
needs a wider input certificate because depth 17 now exceeds the
old three-bin bound. No device timing enters this result.

### Matching lower bound

Model a split as one vertex with edges to later splits taking its
outputs as their plain operands. Require at least one fold on each
edge. This is a sufficient scheduling restriction to investigate.
It would need a separate argument to impose it on all valid arithmetic.
Call a vertex active if either output is used as a plain operand.

In a four-layer run, sites have group g and offset t within a
half-group. Both outputs of every active site feed plain operands.
The first three layers have the following active sites.

* Local depth 0 has \(t<4\).
* Local depth 1 has \(g=0,\ t<2\) or \(g=1,\ t\ge2\).
* Local depth 2 has \(t=g\bmod 2\).

With all eight first-layer folds fixed and the last layer free,
match each of the four active depth-1 sites to its inactive child,
and each of the four active depth-2 sites to either child. These
eight disjoint edges force another eight folds. Alternating layers
attains 16. Thus a gain inside an isolated four-layer run is excluded
under the rule.

Across the three seams between complete runs, old register r goes
to new register \(p=t\mathbin{\mathrm{xor}}4(r\bmod 4)
\mathbin{\mathrm{xor}}B\), where t is the old lane digit.
The [wing transpose](gfn_skip_wings_address.py) adds \(B=8\)
on its upper branch. Elsewhere \(B=0\). For outputs \(2g,2g+1\)
the two p values differ by bit 2. Thus they are both plain or both
weighted. In the plain case precisely one has \(p<4\), hence one
active and one inactive child. Adjacent g values in each pair
\(2h,2h+1\) exchange the plain and weighted roles because bit 3
of p flips. The last transpose into depth 17 uses
\(p=t\mathbin{\mathrm{xor}}4(r\mathbin{\mathrm{and}}2)\).
Again four sites are active. Their children are all terminal.

With only the initial eight folds fixed, match every active vertex
at depths 2 through 16 to an inactive child. Each child has one
plain predecessor, and hence cannot occur twice. This gives
\(8+15\cdot4=68\) as a lower bound per lane on average. The six
full folded layers through depth 12 and the proposed 20 remaining
folds attain it with a lane-independent mask. Stopping instead at
depth 16 gives \(8+14\cdot4=64\), attained by the original schedule.

### Ancestry and magnitude

Use the [natural odd-exponent convention](gfn_carry_mid_audit.md)
with \(R=2^{32}, K=R/4, P=K/2+2|q-K|\). Write
\(D_d(M)=\lfloor(qR/2+M E_d)/R\rfloor\) for the rounded
product bound at a node with root error \(E_d\). At depth 14 the
four folded sites produce all the plain inputs of depth 15, since
groups 2 and 3 swap the operand roles. The other four supply all
its weighted inputs. For a depth-12 cap M, use the following path.

\[
\begin{aligned}
A &= P+D_{13}(M),\\
L &= P+D_{14}(A),\qquad H=A+D_{14}(A),\\
B &= L+D_{15}(H),\\
C &= P+D_{16}(B),\\
F &= C+D_{17}(C).
\end{aligned}
\]

For the two largest fields the audit fixes the physical orientations
through depth 15, then allows either reciprocal independently at
depths 16 and 17. In the other nine fields it uses \(q/2\) rounded
down at every depth. Both padded transpose checks enumerate all
4,096 slots. The depth-13 reader gets old register
\(\lfloor\mathrm{lane}/16\rfloor\) throughout its lane, and
the depth-17 reader gets \(\mathrm{lane}\bmod 16\). Thus the
physical child group halved is the correct parent group at both
seams. Equivalently, natural child labels reduce modulo the parent
group count.

On \(q=1,103,626,241\), replacing all depth-12 inputs by the
maximum 2,121,272,106 fails at ten depth-14 and four depth-17 nodes.
Even using a separate maximum per row leaves two depth-17 bounds
at 2,147,487,507 in rows 65 and 446. These are failed bounds.
Keep one bit on the **depth-12 group** in the proof. Its physical
label is eight times the row number plus the register pair index.
The following fourteen ancestors of failing nodes all fit the
common cap 2,054,238,419. Use the global maximum elsewhere.

~~~text
193 502 526 1112 1175 1416 1544 2551 2679 2920 2983 3569 3593 3902
~~~

| Maximum across fields | Depth 13 | 14 folded | 14 skipped | 15 | 16 | 17 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Absolute bound | 1,420,990,540 | 1,329,469,160 | 2,146,696,680 | 2,144,504,137 | 1,420,676,554 | 2,147,393,389 |

### Octets over all five input bins

For every signed 32-bit x, \(h=\lfloor x/K+1/2\rfloor\)
lies in \([-2,2]\). Then \(|x-hq|\le K/2+2|q-K|=P\).
This covers both signs and half ties. Define
\(Z=\lfloor(qR/2+P\lfloor q/2\rfloor)/R\rfloor\).
The largest P is 596,639,746 and the largest Z is 628,468,800.
Both double safely. Coefficient i of each signed octet has
\(i+1\) ordinary products and \(7-i\) wrapped products counting
off-diagonal terms twice. Thus the absolute partial sum is bounded
by \((i+1)P^2+(7-i)PZ\), at most 2,980,765,242,913,418,116.
Adding \(qR/2\) for the signed Montgomery correction fits 64 bits.
Dividing by R bounds each raw word by 1,245,826,610.

For the first six fields a prefix update has magnitude at most
raw plus P, bounded by 1,842,466,356. Each subsequent fold resets
to P. The two weighted prefix results combine within \(2Z\), so
the join fits \(3P\). In the remaining five fields fold one raw
octet and allow raw plus P at the join. The overall join cap is
1,789,919,238, preserving the [biased inverse entry bound](gfn_carry_mid_back.md).

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u gfn_carry_stagger_audit.py
~~~

The offline check took 0.30 M4 CPU seconds, 0.32 elapsed and
43,679,744 bytes peak RSS. Including the arithmetic probes, the
total was 2.85 CPU seconds, 2.99 elapsed and 58,998,784 bytes peak.
