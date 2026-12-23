# A limit on reconstructing the projected parity from smaller periods

## Protocol · 2026-12-19

Use the [in-band correction](quadratic_line_radius_strip_cofactor.md).
Give the reconstruction every square-scaling identity
at \(p,43\), every lower-row bit and arbitrary interval
sums of upper-row bits weighted by **any** function of
\(u\) modulo a proper divisor of the essential period.
Give all contributions of the known composite for free.
Test whether even adaptive choices suffice with few
endpoints. A formal obstruction for this information
model must preserve all granted answers and change
the target. It makes no claim against new arithmetic
identities for the actual divisor function.

* Seek a product of two local choices per prime, changing
  one essential residue requirement at a time. Treat
  singular and nonsingular roots separately. Fit every
  corner into the same interval of odd parameters,
  avoiding \(p\) and 43. Count the endpoints forced
  at production size.
* On both [reduced examples](quadratic_line_radius_strip_cofactor.py),
  first test whether the available gap can fit the whole
  product. Test the same local system at additional
  powers if needed. Independently enumerate all corners
  of a smaller wheel, checking every maximal proper
  period's marginal and the exact target on every block.
  Include an endpoint splitting a product and a deliberately
  redundant digit at a singular root. Check the binary
  rank of the marginal vectors on a miniature period
  independently of the corner construction. Reject
  the claimed formal obstruction on one failure.

## Which local information is missing?

Use the production notation of the cofactor construction.
On odd \(u\), the target projection is \(u^2=k^2\bmod DP^2\).
At \(q\mid J\) this means \(u=0\bmod q\), since
\(q\mid k\). The second local digit is redundant.
At every other prime power the required residues are
\(\pm k\) at the full local precision. Thus the essential
period, measured in **odd positions**, is
\[
 d=DP^2/J=\prod_{q\mid d}d_q,\qquad d_q=q^{v_q(d)} .
\]
For each \(d_q\) take two choices
\[
             k,\quad k+d_q/q\pmod{d_q}.
\]
The second fails the local condition. At \(q\mid J\)
it is 1, and elsewhere the two choices coincide modulo
\(q\) and cannot be opposite roots. The latter statement
uses \(q\nmid k\) and \(d_q\ge q^2\). All choices
remain units at three and 43.

Consider any block of \(2d\) consecutive odd parameters
in \(I=(.1,.2)\sqrt X\). Choose one parameter at each
corner of the product of these local choices. CRT
puts two representatives of each corner in the block,
differing by \(2d\). At least one is prime to \(p\).
All labels are distinct and satisfy \(X/2<N<X\)
since \(.7381X<A<.8428X\). Exactly one corner passes
the projection. For every \(q\mid d\), pairing corners
that differ at \(q\) pairs identical residues modulo
\(2d/q\). In particular changing all the corner bits
changes the projected parity and preserves **every**
sum with weights of period a proper divisor of \(d\)
on the odd positions. The \(p,43\) unit screens are
constant on these representatives.

### Scope of the linear model

The inputs are formal binary marks of positive labels
up to \(A\), subject to all square comparisons at
\(p,43\) in this range. Allow the actual known square
exceptions as external constants. Grant every mark on
the lower rows, the removed terms, the [complete
order-nine sums](quadratic_line_radius_strip_hecke_nine.md)
and arbitrary interval queries of the indicated shorter
periods. Each changed label is prime to \(p,43\)
and greater than \(X/2\). Its \(p^2\) and \(43^2\)
multiples exceed \(A\), so none of those relations
mix it with any other mark in range. In particular
even exact knowledge of the lower rows is consistent
with the flip. An interval containing all corners
or none of them is insensitive to the flip.
An interval on \(N\) also works since \(N\) decreases
strictly on positive \(u\).

This model tests what follows from these identities
and periodic measurements alone. The actual divisor
function is fixed. A new identity, a direct evaluation
of a joint full-period weight or a stronger oracle
for the actual marks could provide the missing information.
Also, a restriction imposed before making every query
counts toward the weight's period. For instance, on
requiring \(J\mid u\) throughout one must use \(u/J\)
and proper divisors of \(d/J\). The construction then
needs \(2d/J\) odd positions of that coordinate,
still fitting the same original width.

### Endpoints and adaptivity

Partition \(I\) into disjoint blocks of \(2d\) odd
positions and discard a final incomplete block. There
are more than \(\sqrt X/21\) odd positions. From
\(\log_2P<24286631\) and \(J>2^{2837}\),
\[
 \log_2 d<159301363,\qquad
 B=\left\lfloor\frac{\#I_{\rm odd}}{2d}\right\rfloor
       >\frac{\sqrt X}{64d}>2^{6795036}.
\]
The floor costs less than a third since its argument
exceeds three. These bounds use rational logarithm
enclosures. Every transcript recovering the target
exactly on the formal inputs must separate corners in
every block. A single endpoint can separate corners in
at most one block. Thus at least \(B\) endpoints and
\(B/2\) ordinary interval queries are required. Endpoints
can be placed between consecutive positions, including
when the original cut is inclusive.

For the randomized extension, independently flip each
block's corner set with probability one half starting
from a consistent input. Condition on a fixed random
seed and a resulting transcript. If any block is untouched,
flipping the first such block preserves the transcript
step by step and reverses the target. The conditional
success probability is exactly one half for a binary
answer. Hence worst-case error at most \(\epsilon<1/2\)
requires expected endpoint count at least
\((1-2\epsilon)B\) on this input distribution. This is
a formal information bound, distinct from a distribution
of genuine primes.

One may also grant arbitrary simultaneous dependence on
\(u\bmod p\), by using \(pd\) consecutive odd positions
and fixing \(u=1\bmod p\) at every corner. Even with
\(2pd\) positions per block there are more than
\(2^{6795010}\) blocks. This extension works with a
common additional period coprime to \(d\) at the
corresponding width cost.

### Independent dimension check

On a complete period the space generated by all shorter
periods has binary dimension \(d-\varphi(d)\). Indeed
the CRT tensor factors are the spaces of functions on
the \(d_q\) residues. In each factor, the subspace
of functions on residues modulo \(d_q/q\) has dimension
\(d_q/q\). Choose a basis extending a basis of that
subspace. Products having at least one old basis vector
span exactly the smaller-period space, leaving
\(\prod_q(d_q-d_q/q)=\varphi(d)\) independent directions.
The corner sum is one explicit linear functional seeing
the target in this quotient.

The [finite checks](quadratic_line_radius_strip_projection_bound.py)
found ranks 171, 285 and 1,197 at periods 315, 525 and
2,205 by direct binary row elimination. Adding the target
raised each rank by one. Neither paired 73-digit example
has a full block at its original reduced wheel in \(I\).
Omitting 37 leaves three blocks in each. Keeping only
5, 7 and 43 besides three allows 605 blocks each even
with fixed \(u\bmod541\). Using the first four where
available checked 14 blocks, 1,664 corners and 80
maximal proper marginals, the unchanged singular
condition at 5 and an explicit cut separating one
corner in each block.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_projection_bound.py
~~~

The M4 replay used .17 CPU seconds, .20 elapsed seconds
and 29,605,888 bytes peak RSS. No target powers, GPU,
training or cloud. This excludes a proposed reconstruction
route in the stated model and supplies no discovery gain.

