# Summing a whole interval of theta walk choices by binary carries

## Protocol before the block tests · December 21, 2026

For the odd-square walk on \(N\equiv1\bmod8\), at levels
\(\ell\ge2\) let \(c_\ell=2c_{\ell+1}+k_\ell\) with
\(k_\ell\ge0\) and zero tail. A level passes if the
bitwise AND of \(k_\ell\) and \(N+4c_{\ell+1}+k_\ell\)
is zero. Its cost is \(2^{2\ell-1}c_\ell\). The target
is a specified total cost. Sum admissible paths modulo two.

The initial independent check used every \(N,d\equiv1\bmod8\)
with \(1\le d\le N\le1025\), cost \(N-d\). Require equality
between the top-down k walk, a bottom-up subset walk and
direct powers of the odd-square series. Require failures
both without the term \(4c_{\ell+1}\) and without the bit
test. Compare the local simplification for N equal to 257
at every \(0\le c\le128\). The check passed before this
note. Its protocol was communicated before running. Retain
it in the integrated replay.

* For three adjacent levels use input \(C=c_{\ell+3}\),
  \(U=k_\ell+2k_{\ell+1}+4k_{\ell+2}\) and
  \(J=k_{\ell+1}+6k_{\ell+2}\). Predict that exact parity
  at fixed C,U,J uses at most 18 simultaneous states per
  binary column, independent of N. Compare every U below
  32 and J below 48 at each \(N\in\{1,17,73,257\}\),
  \(C\in\{0,1,3\}\) against literal k choices. Keep
  negative intercepts. Check 512 further choices from
  a fixed seed with U,J below 4096, C below 1024 and
  \(1\le N<2^{16}\) in the same low class. Require failures
  of dropping the fixed external C, suppressing signed
  borrows and omitting parity cancellation.
* Verify the universal replacement \((0,7,0)\leftrightarrow
  (8,1,1)\) at each \(N\equiv1\bmod16\) through 257 and
  \(0\le C<64\). Also test the 9 modulo 16 class. Try
  to embed exponentially many paths with the same external
  data. First take \(C=\sum_{i=0}^{m-1}2^{7i}\),
  \(U=48C,\ J=24C,\ N=1+2^{8m}\). Check all subset
  choices \(t=4\sum_{i\in I}2^{7i}\) through m equal to
  nine. Compare the full parity at m up to 512 to the
  pattern predicted by the first few counts only after
  proving that pattern. Use a different fixed digit
  if it simplifies the proof.
* Generalize to a block of fixed width w by scanning the
  c digits together and charging the state and branch
  bound in w. Compare with independently enumerated paths
  for widths two through six at \(N=17,73\), terminal
  \(C=0,1\), starts through 24 and every attainable
  weighted cost, including at least one cancellation.
  Check perturbed costs as controls. No labels, fitted
  ranking or physical input outcomes enter these tests.
  Charge the enumeration of distinct external data
  separately from evaluating one specified signature.

## Further check after the block census

The transfer replay matched before and after size pruning.
For the endpoint rank claim below, take \(w=2,3,4,5\),
\(N=17,73\), \(C=0,1\) and the full \(2^w\) starts
from \(2^w C\) through \(2^w(C+1)-1\). Count actual
paths, check the proposed unique largest cost for every
start and determine the binary rank on those columns by
independent elimination. Reject any failure. Check the
entire substitution family with \(m=1,2,3\) by direct
t enumeration at digit widths six and seven up to an
iteration cap of 100,000 per case.

## A Catalan derivation of the walk

This independently derives the [filtered sum](gfn_theta_walk.md).
Write \(k_\ell=c_\ell-2c_{\ell+1}\). The bit test on
\(k_\ell\) says that addition to \(N+4c_{\ell+1}+k_\ell\)
has no carries, equivalently \(k_\ell\subseteq N+2c_\ell\),
where the inclusion refers to one bits. For odd N the bottom
bit fixes \(k_\ell\bmod2=c_\ell\bmod2\), and the rest give
\[
 c_{\ell+1}=\lfloor c_\ell/2\rfloor-s,\qquad
 s\subseteq (N-1)/2+c_\ell,\qquad 0\le s\le\lfloor c_\ell/2\rfloor.
\]
When \(N=X^2+1,\ h=\nu_2(X)\) and \(c_\ell<2^{2h-1}\),
the subset mask reduces to \(c_\ell\), because every bit
examined in s lies below the added power of two.

Over the binary field use the Catalan series
\(C(u)=1+uC(u)^2=\sum_{i\ge0}u^{2^i-1}\).
For each positive integer a we have
\[
  \sum_{k\ge0\ :\ k\,\&\,(a+k)=0} u^k
      =\sum_{k\ge0}\binom{a+2k}{k}u^k=C(u)^a.
\]
The first equality is Lucas' theorem. For the second, the
integer coefficient of the Catalan power by Lagrange inversion
is \(\binom{a+2k}{k}-2\binom{a+2k-1}{k-1}\), including k
equal to zero under the zero convention. Reduce after this
integer calculation.

Weight a path by \(\prod_{\ell\ge2}x_\ell^{c_\ell}\).
Summing its lowest variable with fixed next state \(c'\)
contributes \(x_2^{2c'}C(x_2)^{N+4c'}\). The factor raised
to \(c'\) is \((C(x_2)+1)^2\). Hence the unrestricted
generating series is
\[
 \prod_{\ell\ge2} C(t_\ell)^N,\qquad
 t_2=x_2,\quad t_{\ell+1}=x_{\ell+1}(C(t_\ell)+1)^2 .
\]
At \(x_\ell=u^{2^{2\ell-1}}\) all operations are locally
finite. Substitute \(u=\Delta(z)\), the odd-square series.
In the [cyclic tower](gfn_theta_tower.md#a-recursion-at-every-level)
put \(W_0=1,\ W_s=L_s/(1+L_s)\). Its identity
\(W_s=\Delta^{2^{s-1}}W_{s-1}(1+W_s)^2\) gives
\(C(t_\ell)+1=W_{\ell-1}^{2^{\ell+1}}\) inductively,
using uniqueness at constant term zero. Thus
\[
 C(t_\ell)=(1+L_{\ell-1})^{-2^{\ell+1}}
     =F_{\ell,1}/F_{\ell+1,1}.
\]
The product telescopes to \((\Delta(z)/z)^N\), because
\(F_{2,1}=\Delta\) and \(F_{\ell+1,1}\to z\).
Taking the coefficient of \(u^{N-d}\) in the product
now gives \([z^N]\Delta^d\) by formal residue substitution,
since \(d\Delta/\Delta=dz/z\) on odd exponents.
This proves the walk without an auxiliary power cutoff.

## Three levels in eighteen states

Use local indices 0, 1, 2 for three consecutive levels and
fix \(C=c_3,\ U=k_0+2k_1+4k_2,\ J=k_1+6k_2\).
These letters are local to the block. Its other endpoint
is \(A=c_0=8C+U\). Its rescaled cost is
\(S=c_0+4c_1+16c_2=56C+U+4J\). Thus each choice with
that same C,U,J has exactly the same effect on the rest
of the walk. Every possibility is
\[
             (k_0,k_1,k_2)=(U-2J+8t,\ J-6t,\ t).
\]
Use nonnegative t and require nonnegative first and second
entries. The three tests reduce to
\[
 \begin{aligned}
 t\ \&\ (N+4C+t)&=0,\\
 (J-6t)\ \&\ (N+8C+J-2t)&=0,\\
 U-2J+8t&\subseteq N+16C+2U .
 \end{aligned}
\]
Read the four affine expressions on the left and the fixed
mask one digit at a time, starting at the least significant
bit. Use enough bits L that all five intercept magnitudes
are below \(2^{L-1}\), including \(2J\). Every possible
admissible \(t\le J/6\) fits, and all valid expressions fit
also. Store each intercept b modulo \(2^L\). For a slope
a, the next output bit and carry are the remainder and
floor quotient by two of the preceding carry plus the
intercept bit plus a times the chosen bit of t. Keep only
choices passing all three tests at that digit. Add incoming
multiplicities modulo two. At the end each carry must be zero
for a nonnegative intercept and one for a negative intercept,
undoing the modular encoding. This condition enforces both
nonnegativity and the chosen width.

After p digits each carry is
\(\lfloor ((b\bmod2^p)/2^p)+a v\rfloor\), with the same
\(v=(t\bmod2^p)/2^p\) in all four entries. As v increases,
each component changes monotonically through at most
\(\lvert a\rvert\) unit steps. Thus the entire vector visits
at most \(1+1+6+2+8=18\) states. Each requires two candidate
transitions per column. This gives linear bit complexity in L
for the parity of a single specified triple, including
signed intercepts. It avoids a scan over potential t. The
[checker](gfn_theta_local.py) stores the five input streams
as byte arrays before processing bits.

One elementary equality needs no transfer. For \(N=1\bmod16\),
\((0,7,0)\) and \((8,1,1)\) are always both admitted, with
\(U=14,\ J=7\). At the seven the following c is even.
At the eight the following c is three modulo four. Digits
zero and one always pass for odd N. Thus the two cancel
for every upper endpoint. At \(N=9\bmod16\) the eight
fails and the other triple survives. For a fixed disjoint
tiling, pair at the first matching block to cancel all paths
using these substitutions. An arbitrary overlapping rewrite
needs its own consistency proof.

## An exponential family with exact parity

Choose \(R=64\) or 128, \(C=\sum_{i=0}^{m-1}R^i\),
\(U=48C,\ J=24C,\ N=1\bmod 2^{1+m\log_2R}\).
For \(R=128\) one fewer prescribed bit suffices. The mask
on \(8t\) is \(N+112C\), and \(t\le4C\). Thus
\(t\subseteq14C\). Each radix digit belongs to
\(\{0,2,4,6,8,10,12,14\}\). The top test
\(t\ \&\ (N+4C+t)=0\) leaves precisely 0,4,12 in each
digit, since the unit bit in N is disjoint from every t
under consideration. The middle test uses
\(24C-6t\) and \(N+32C-2t\).

With no incoming borrow in that subtraction, digits 0 and 4
give respective first entries 24 and zero, and 12 gives
\(R-48\) with a borrow. The respective second entries are
32, 24 and 8, with one added in the first digit. All pass.
With an incoming borrow the first entries become 23,
\(R-1\) and \(R-49\), and only zero passes as a digit of t,
clearing the borrow. A final borrow is forbidden by
nonnegativity. Hence the choices are sequences of the
one-digit tiles 0, 4 and the two-digit tile 12 followed by
zero, read in increasing significance. Their exact count is
\[
       a_0=1,\qquad a_1=2,\qquad a_m=2a_{m-1}+a_{m-2}.
\]
In particular the parity is one exactly for even m, despite
at least \(2^m\) attainable paths per fixed signature.
This construction proves a local saving at specified
boundaries. The physical query has its own prescribed total
and would require a means of finding and joining the
relevant boundaries.

## Any fixed number of levels

For width w at least two fix \(A=c_0,\ C=c_w\) and
\(S=\sum_{i=0}^{w-1}4^ic_i\). Reject \(A<2^w C\) or a
negative or fractional \(D=(S-A)/4\). The interior variables
satisfy
\[
 \sum_{i=1}^{w-1}4^{i-1}c_i=D,\qquad
 0\le k_i=c_i-2c_{i+1}\subseteq N+2c_i
                 \quad(0\le i<w).
\]
Use the binary columns of the \(c_i\) as letters. At each
column choose the w minus two free digits of \(c_2,\ldots,
c_{w-1}\). The bit of \(c_1\) is determined by the bit of D
and the cost carry. In addition to this carry store the
preceding interior column, one subtraction borrow per level
and one addition carry per level. The current k mask is the
XOR of the current c column, the shifted preceding column
of its children and the borrow column. The allowed mask
is the XOR of the broadcast bit of N, the preceding
column and the addition carries. Reject an illegal one bit.
Update all carries by ordinary bit arithmetic in parallel.
The cost carry is strictly below
\(W=\sum_{i=1}^{w-1}4^{i-1}=(4^{w-1}-1)/3\) by induction.
A zero start and zero finish with a spare high bit give
exact equality, all nonnegative k and no uncharged carries.

At most \(2^{3w-1} W\) states per column and \(2^{w-2}\)
choices per state suffice. The previous endpoint bit is
fixed across all states. The bound is exponential in w but
linear in the number of input bits at fixed w. Since
\(c_i\le\lfloor A/2^i\rfloor\), every digit at p with
\(p+i\) at least the bit length of A is zero. Enforcing this
before branching sped up the miniature replay.

## The entire boundary table has full rank

Even for a fixed C, let A range from \(2^w C\) through
\(2^w(C+1)-1\). Its maximum possible block cost is
\[
 S(A)=\sum_{i=0}^{w-1}4^i\lfloor A/2^i\rfloor .
\]
Exactly one path attains it, since each state has this
individual upper bound and choosing all maxima gives
\(k_i\in\{0,1\}\), always legal. The final endpoint is C.
As \(S(A)\) is strictly increasing, the parity matrix
on these starts and these cost columns is lower triangular
with diagonal one. Its rank is \(2^w\) over any field.
At C equal to zero, starting at level two, even the
largest such total \(8S(A)<2^{2w+3}\) fits below the
physical \(N-d\) for \(w=166096400\) and the individually
retained \(d\le1+4^{55532141}\), since
\(N\ge1+2^{332192806}\). This concerns a table allowing
separate queries of both boundaries. A method that
contracts straight to one specified total may avoid it.

## Checks and accounting

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_local.py
~~~

* The 8,385 direct comparisons had 3,838 ones. Omitting
  \(4c_{\ell+1}\) changed 3,407 answers. Dropping the
  filter changed 4,392. The bottom-up rule agreed, as
  did the N equal to 257 simplification.
* All 18,944 triple tests matched, including 1,901 odd
  results. The peak was ten simultaneous states in
  372,272 candidate transitions. Changing the upper
  boundary to zero changed 959 answers, suppressing
  signed borrows changed 2,259 and testing occupancy
  changed 132. The additional sample used Python's
  Random with seed 132031.
* There were 1,088 replacement pairs and 1,024 failures
  of the second pattern in the other residue. All 1,022
  specified subset paths were present. Both digit
  spacings matched the parity formula on 26 lengths
  each through 512, with peak four states. Direct
  enumeration gave 2, 5 and 12 paths on the first three
  lengths for each spacing.
* The general transfer matched all 1,459 attainable
  signatures, including 44 with multiple paths. Of 2,918
  perturbed costs 2,562 changed the answer. All 16
  separate rank panels reached full rank across 240 rows.

On the M4 the preliminary check took .06 CPU / .07 elapsed
seconds. The first integrated run used 6.77 CPU / 6.84
elapsed seconds. Size pruning on the identical panels
gave .45 CPU / .47 elapsed. Adding the rank and exact
count checks took .46 CPU / .47 elapsed in the final
run. Total 7.74 CPU / 7.85 elapsed seconds, peak RSS
22,642,688 bytes. The single matched replay pair measures
a 93.1% elapsed reduction for this checker. It gives
zero credited savings on the
[physical campaign](gfn_wave_valuation.md#results-at-the-two-matched-budgets).
No GPU, cloud, training or candidate screening.
Next examine whether the prescribed total can be consumed
inside the block transfers without listing all retained
start and cost pairs.
