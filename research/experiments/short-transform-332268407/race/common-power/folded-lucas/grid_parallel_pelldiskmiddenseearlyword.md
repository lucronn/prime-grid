# Testing the predicted terminal zero bits before the odd power

For \(N_{17}=1088^{2^{25}}+1\) the
[fixed endpoint](grid_parallel_pelldiskmiddenseskipseed.md#fixed-proth-endpoint-by-the-same-method)
has 136,553,106 trailing zero bits. I tried keeping that many bits
at **each end** of one shared checkpoint and checking which endpoints
are still possible under the entire remaining odd power.

On a pool of three prize-width labels, every such observation admits
at least \(2^{28883676}\) checkpoint completions giving the predicted
endpoint for 1088 and at least as many giving its negative. The two
final residues differ even in parity. This rules out a screen based
on these retained bands and the exact suffix alone. The real
checkpoint is the specific output of the preceding squarings.
A way to use that computation to constrain the missing bits could
still distinguish the completions.

On seven reduced labels, I forced all eight possible endpoint patterns
on each choice of three labels, preserving the observed top and bottom
64 bits and **all seven Jacobi signs**. The replay verified all 280
completions by exact exponentiation. This tests the continuation from
a compressed canonical modular state, distinct from computing only
the [aggregate reciprocity signs](grid_record_gfn_early.md).
[Single-threaded replay](grid_parallel_pelldiskmiddenseearlyword.py)

## One checkpoint for different bases

Put \(K=2^k,\ M=2K,\ B_d=64d,\ N_d=1+B_d^K\) for positive
odd \(d<64\) coprime to three. Take \(k\ge2\) and a set of such d.
Let \(L=\operatorname{lcm}_d N_d,\ H=\operatorname{lcm}_d d\). At the cut
\[
              X=3^{2^{6K-k-1}}\bmod L
\]
use the least nonnegative residue. The exponent in the fixed test at d
is \(2^{6K-k-1}d^K\). Write \(T_d=B_d^{J_d}\bmod N_d\) for the
[reciprocity prediction](grid_parallel_pelldiskmiddenseskipseed.md).
Every odd u has \(u^K=1\bmod M\), by repeated squaring.
Since \(B_d^K=-1\bmod N_d\), both \(T_d\) and \(-T_d\) have
order M and are fixed by raising to \(u^K\).

It follows that \(X^{H^K}=T_d\bmod N_d\) at every prime label.
Conversely this equality implies the full Proth congruence with
base \(3^{(H/d)^K}\) by raising to K. Thus the shared odd power
is exact, as is the separate odd power \(d^K\) at each label.
The comparison with the negative always fails the prescribed
endpoint equality.

## A simultaneous completion

Suppose the retained values are
\[
       h=\lfloor 2^a X/L\rfloor,\qquad b=X\bmod2^c .
\]
Here the upper band uses the first a fractional bits of the
normalized residue \(X/L\). The lower band uses ordinary integer bits.
The allowed interval has length \(L/2^a\).

Choose any pairwise coprime subset of labels, with product P.
Prescribe either sign \(\epsilon_d\) separately there. The conditions
\[
      Y=b\bmod2^c,\qquad Y=\epsilon_d T_d\bmod N_d
\]
specify one progression modulo \(2^c P\). The allowed interval
therefore contains at least \(\lfloor L/(2^{a+c}P)\rfloor\) solutions.
Each such Y is a canonical residue modulo L. Both the common odd
power and the separate ones give the prescribed signs exactly.
The same argument works for any retained congruence modulo an
integer C coprime to P, replacing \(2^c\) by C.

For every selected label the signs also obey
\((\pm T_d\mid N_d)=+1\). Indeed \(N_d=1\bmod8\) and
\(N_d=1\bmod d\), so quadratic reciprocity gives
\((64d\mid N_d)=1\). The true X has the same Jacobi sign.
There is also an entire family of order checks. At a prime,
the definition of X implies
\[
 X^{(N_d-1)/2^t}=1\bmod N_d,\qquad 0\le t\le6K-k-1 .
\]
Both proposed signs pass every one of these checks even on
composites, since every displayed exponent is divisible by M.
Their K-th powers are both minus one. These constraints leave
the original prefix computation unresolved.

## Full-size count without a coprimality assumption

Use \(d=17,25,35,\ k=25\) and select just \(N_{17}\). Any common
divisor of \(N_u,N_v\) divides
\((u/g)^K-(v/g)^K\), \(g=\gcd(u,v)\), since \(64g\) is a unit
at that divisor. Thus the three pairwise gcds are bounded above
strictly by \(25^K,35^K,7^K\) for the pairs \((17,25),(17,35),(25,35)\).
Bounding the lcm below by the product divided by the three pairwise
gcds gives
\[
     L/N_{17}>(64^2/7)^K>2^{9K}.
\]
For \(a=c=136553106\), \(9K-a-c=28883676\). The prefix has
201,326,566 squarings. The separate suffix exponent \(17^K\)
has 137,152,494 bits and the common exponent \(2975^K\) has
387,173,651 bits. These are arithmetic bounds. No prize-width
power was run.

## Reduced controls

For \(k=2\), use \(d=17,23,29,35,41,47,53\).
The labels are pairwise coprime. FLINT and the actual shared and
separate tests identify precisely \(17,23,35\) as prime positions.
For each of 35 triples and each of eight sign assignments, step
through the CRT progression until all seven Jacobi signs match X.
Every assignment found such a completion within the first 1,024
choices. Of 840 selected endpoint decisions, 420 changed from the
true outcomes. Each requested sign matched both exact suffixes.

The replay additionally checks the \(17,25,35\) pool for
\(k=2,\ldots,7\), taking the two band widths to equal the current
signed endpoint's trailing-zero count. Both signs were possible
at 17 for every k with all three Jacobi signs preserved. The
prize-width count guarantees the Jacobi condition at the selected
label. The extra signs on the other labels were checked only in
the small experiments.
