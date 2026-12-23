# A block descent for one extra bit and its two-bit limit

## Protocol · 2026-12-20

Continue the [whole-row solve](prime_norm_wheel_carries.md)
by summing whole rectangles before traversing their
coordinates. Compare to the [prefix moments](prime_norm_half_lottery_prefixes.md)
and [unweighted interval order](prime_norm_cyclic_order.md).
Use no prime-fitting data. One M4 thread, tiny offline
checks and the existing paired proof and replay budget.

* In either parity \(u=2v+e\) take any consecutive
  \(M\)-by-\(M\) square in \(v,t\), with \(M\) dyadic.
  At modulus \(2M\) use the integer sum of carries
  to obtain the hit parity with constant endpoint
  work. For any \(C\mid M/2\) allow arbitrary joint
  binary weights on the two indices modulo \(C\).
  Test the prime-researcher's reduction to the initial
  \(C\)-by-\(C\) square at modulus \(2C\) plus a
  correction. Include \(C=1\), both branches, signed
  translations and loss of the correction term.
  Require a collision for the same summaries at \(4M\).
* At modulus \(4M\) use separate period-\(C\)
  weights on the two first-coordinate branches and
  a common period-\(C\) second-coordinate mask.
  Predict a dichotomy for the width of the whole
  response tape, defined as the modulus minus its
  order at one. Width at most \(M\) should imply
  an exact cancellation or reduction to one \(2M\)
  answer and width at most \(2C\). All other
  responses should have width at least \(M+2\).
  At dyadic \(Q\ge8M\) seek width at least
  \(Q/2-2M+2\) for every nonzero tape.
  Verify the predicted equality including translations,
  reversed masks and both endpoints. Test dyadic
  isometries on arbitrary binary inputs, compare a
  non-isometric permutation and try omitting reversal.
* Exhaust all period masks at small widths, sample
  larger ones deterministically, and compare direct
  convolution, order and the shorter reader for
  every target. Include both possible reflection
  alignments and the centered box. Check whether
  one can pad the actual clips to \(M=2^{k-2}\)
  to use the two-bit reduction on all slots.
  Count unwanted aliases and test a case in which
  this response loses a genuine prime. Require an
  explicit assessment of whether the same descent
  works at the final guarded precision.
  One discrepancy rejects each proposed identity.

## Result

There is an exact way to read **one extra bit**
on any translated square, without visiting each
matched root. For an \(M\)-by-\(M\) square with
an arbitrary joint weight depending on both
coordinates modulo \(C\mid M/2\), a query
modulo \(2M\) reduces to the first \(C\)-by-\(C\)
square modulo \(2C\). There is a branch-dependent
address correction. For unweighted inputs the
answer takes only the endpoint parities.

At \(4M\) a second bit is available for specially
aligned masks. Below we classify exactly which
separable masks give a whole response of width
at most \(M\). There is a choice of padding
covering all the actual sites which attains this
reduction. Its unweighted output is zero **on
every physical target**, even a prime, due to
the extra modular matches. The final guard
modulus is far beyond the two-bit regime.

### A direct read with arbitrary low weights

Let \(M\ge2\) be a power of two, \(e=0,1\), and
\[
   F_e(v)=f(2v+e)=6v^2+(6e-1)v+e,\qquad
   g(t)=8t^2+3t.
\]
In the box \(x\le v<x+M,\ y\le t<y+M\) give
each point a binary weight \(w(v,t)\) of period
\(C\) in each coordinate. Allow any table of
these weights. Write \(P_{e,M}(\rho)\) for the
parity of weighted hits at \(F_e(v)+g(t)=\rho
\bmod 2M\). In the smaller square keep the same
lower endpoints and weights. Then
\[
 \boxed{P_{e,M}(\rho)=P_{e,C}(\rho+C(e+C)).}                 \tag{1}
\]
Indices on the right are taken modulo \(2C\).

Indeed fix \(v_0,t_0\) in the first \(C\) positions
per coordinate matching the target modulo \(C\).
Write \(\nu=(F_e(v_0)+g(t_0)-\rho)/C\) and \(L=M/C\).
The pairs \(v=v_0+Ci,\ t=t_0+Cj\) matching modulo
\(M\) give a permutation of \(0\le i,j<L\).
Each of the divided quadratics has odd difference
quotient. The sum of the integer carries
\((F_e(v)+g(t)-\rho)/M\) is
\[
 \nu+\frac{12v_0+6e-1+16t_0+3}{2}(L-1)
       +\frac{14C}{6}(L-1)(2L-1).
\]
Since \(L\) is even this has parity
\(\nu+e+1+C\). This is also the parity of the
number of **even** carries. The common weight on
the cell can now be applied, proving (1). For a
single query there are just \(C\) candidate pairs
in the small square by inversion modulo \(C\).
Charge the generation or lookup of their weights.
A general \(C^2\) input table can itself be costly.

For \(C=1\) and unit weight the answer is
\(x+y-\rho\bmod2\) on either branch. With \(x\)
and \(y\) shared the two answers cancel. The
same summaries do not give the next bit in
general. At \(M=4,e=0,\rho=2\) take starts
\((-3,-2)\) and \((-2,-3)\). The matched carry
lists are \((15,6,4,6)\) and \((6,17,6,2)\).
Both sum to 31 with three even entries. Only
the first has odd count at zero modulo four.

### Exactly which separable masks reduce twice?

Take \(Q\ge4M\) dyadic. On each branch give
the first coordinate its own mask of period
\(C\) starting at \(x_0,x_1\), and give both
the same nonzero second-coordinate mask of
period \(C\) starting at \(y\). The periods
need not be least periods. Form the parity
tape \(E(z)\) of all sums modulo \(Q\) over
both branches, with the product of the two
masks as weight. Work in
\(\mathbb F_2[z]/(1+z^Q)\). Denote order at
one by \(v\), capped at \(Q\) for zero. The
width \(Q-v(E)\) equals the dimension spanned
by all cyclic translates, since these generate
the ideal of \((1+z)^{v(E)}\).

Let \(A_0,A_1,B\) be the mask polynomials of
degree less than \(C\) in their **actual initial
phases**, reversing the order of the \(C\)
coefficients for branch one only. Define
\[
       R=1-M-x_0-x_1-1/3\bmod Q,\qquad
       D(z)=A_0(z)+z^R A_1(z).
\]
Then the exact order is
\[
   v(E)=\min(Q,\ 2M-2C+v(D)+v(B)).                          \tag{2}
\]

To prove this, any permutation preserving dyadic
distances preserves the order of **every** binary
input. Output digit \(j\) is input digit \(j\)
XOR a function of lower digits. By Lucas the
\(i\)-th Hasse coefficient of a point is the
product of the digits selected by \(i\). Under
the permutation this product changes only by
a sum of digit monomials with smaller indices.
The transformation on Hasse coefficients is
triangular with ones on its diagonal. Thus the
first nonzero index stays fixed.

Use \(F_1(v)=F_0(-v-1/3)\) on the dyadic ring
and reverse the second interval. Removing the
common permutation \(F_0\) leaves the input
\(z^{x_0}D(z)\sum_{j<M/C}z^{Cj}\). The final sum
is \((1+z)^{M-C}\). Applying the same argument
to \(g\) gives order \(M-C+v(B)\). Adding the
two orders with truncation proves (2). This
extends the [unweighted calculation](prime_norm_cyclic_order.md)
to independent periodic inputs on the two branches.

For dyadic \(T\ge2C\), the condition \(v(D)\ge T\)
means the two masks coincide after translation
modulo \(T\). For nonempty masks all differences
of corresponding support indices lie in
\([1-C,C-1]\). There is at most one integer
\(r\) in that range congruent to \(R\bmod T\).
Thus \(A_0=z^r A_1\) as Laurent polynomials.
Either \(D=0\) or
\(v(D)=v(A_0)+2^{\nu_2(R-r)}\). If one mask alone
is zero there is no such alignment.

For \(Q=4M\) take \(T=M\) first. If \(v(D)<M\)
then (2) gives width at least \(M+2\). Otherwise
the translation is aligned modulo \(M\). A shift
by an odd multiple of \(M\) relative to \(r\)
gives width \(M+2C-v(A_0)-v(B)\ge M+2\).
This leaves exactly two possibilities for width
at most \(M\), namely coincidence modulo \(2M\).

* Coincidence modulo \(4M\) gives the zero tape.
* A difference of \(2M\bmod4M\) gives width
  \(2C-v(A_0)-v(B)\le2C\). Every dyadic isometry
  commutes with the half-turn modulo \(4M\).
  The two terms read one branch at both opposite
  positions. This is precisely the branch-zero
  answer modulo \(2M\), so (1) gives it at \(2C\).

For \(Q\ge8M\) apply the same argument at
\(T=Q/2\). Every nonzero \(D\) has
\(v(D)\le Q/2+C-1\), so a nonzero tape has
width at least \(Q/2-2M+2\). All-ones masks
and shifts \(R=M\) at \(4M\) or \(R=Q/2\)
at larger moduli attain the respective lower
bounds. This is a whole-tape result. It does
not require a scalar evaluator to construct
that tape or all its translates.

### Applying the short formula to the actual boxes

Put \(k=166096420,\ T=2^k,\ M=T/4,\ Q=T\).
Take both first-coordinate starts
\(x=(-5M+2)/6\) and \(y=-M/2\).
These are integers because \(k\) is even.
The combined \(u\) interval runs from \(2x\)
through \((M-1)/3\). At the first excluded
upper coordinate \(u=(M+2)/3\),
\(f(u)=(M+2)(M+1)/6>T^2/96\).
The excluded negative side is farther out,
and at \(t=M/2\) and \(t=-M/2-1\) the second
quadratic also exceeds \(T^2/96\). This box
therefore contains all genuine matches, including
both natural clips.

Here \(3(2x+M-1)+1=-2M\), giving \(R=2M\bmod4M\).
For the unweighted box (1) returns \(x+y-\rho\bmod2\)
on branch zero. The start \(x\) is odd and \(y\)
even. Every sampled \(N\) is \(-1\bmod2^d\) so
\(\rho=(N-31)/96\) is odd. The returned bit
is always zero. At a genuine prime the other
matches have to contribute odd parity. More
generally the same two-bit reduction on fixed
aligned masks with \(2C\le2^{d-4}\) sees exactly
the same low target on every slot. It cannot
locate differences between the physical positions
by itself.

At the centered box \(x=-M/2\) instead, \(R=2/3\).
Its least absolute representative modulo \(2M\)
is at least \((2M-2)/3\), greater than the
admissible \(C-1\). No nonempty masks of the
stated periods get the second reduction there.
At the [actual guard depth](prime_norm_cyclic_guards.md)
\(Q=2^{2k-25}\), even the padded box has
\(Q\ge8M\). The short response construction
cannot provide a nonzero tape of width at most
\(M\). The extra points from padding at that
depth would also need their own guard calculation.

### Checks, resources and odds

Use [the replay](prime_norm_block_descent.py)
with the [single-thread offline command](prime_near_stream_order.md)
substituting this filename without arguments.
All 263,232 permutation comparisons passed.
A swap of zero and one alone broke 16,452.
All 149,544 target bits on 2,718 individual
residue cells agreed with (1), and dropping
the correction broke 1,359 cells.

The masked check covers 39,568 products at
moduli through 512. At \(4M\) there were
546 zero tapes, 307 positive short tapes and
18,823 wide tapes, with equality at both
bounds. The other 19,892 tests exercised
\(Q\ge8M\). Omitting reversal broke 11,249
orders. A prime-researcher independently checked
127,264 products through modulus 32 with 35,520
reversal failures. On the padded examples at
\(k=6,8,10\) all 1,408 small positive prime
marks disappeared, with 168,026 extra modular
contributions on those targets.

One low-priority M4 run used 1.40 CPU seconds,
1.47 wall seconds and 65,421,312 bytes peak RSS.
Agent controls were separate, with no production
labels, GPU or cloud. Keep zero prior exclusions,
over \(2^{k+377}\) eligible prime anchors at each
slot and slope under Dirichlet GRH, .57910896
conditional on timely exact acquisition, and
16,082,413–17,631,792 seconds for all remaining
work after setup, visits, primary proof and
independent signed replay. No calendar improvement
is justified by the short low-modulus answer.
