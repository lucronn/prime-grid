# The period of actual tripling carries

## Protocol · December 21, 2026

Use the [rotation trace](gfn_rotation_trace.md) with the literal
tripling map on \(N=B^L+1,\ A=2L\). A local carry calculation
can supply the parity of the tripling phase on a B-orbit. Test
whether a small linear transfer can generate the successive
phase bits, either for one actual word or in aggregate.

* On the physical [shift-four grid](gfn_shift_four.md), predict
  the multiplicative stabilizer of the carry parity function on
  all residues is the rotation group. For a prime passing the
  original all-component checks, predict exact period
  \(\operatorname{ord}_N(3)/A\) on **every** undecimated
  trajectory. Check the analytic margins by integer bounds.
  For the trace powers after decimation, first ask for a bound
  on at least one starting phase in each original cycle. Keep
  the cost of evaluating a single trace separate.
* Check the digit, carry and interval formulas on every word
  for L two, even B through 128 coprime to three, L four
  through 16, and L eight through four. Verify the phase
  identity directly by comparing a cycle with its rotation.
  Count the exceptional small periods separately on primes
  and composites by trial division, with no screening. Check
  the lower bound on ordinary binary linear recurrence rank
  by an independent polynomial gcd on small prime cycles.
* For all words at L two through B=40 and L four through B=8,
  test every additive and multiplicative shift. Check the
  difference bounds and the stabilizer, reporting small
  counterexamples outside the physical assumptions. Verify
  all odd prime axes through 2,017 for the decimated rank.
  Use one low-priority thread, no GPU, cloud or physical
  candidate. No fit, inference about frequencies, or credit
  for a shortcut without a trace evaluator.

## Actual tripling phase

Let \(B\) be even and coprime to three and let L be a power
of two at least two. On the nonzero residues modulo
\(N=1+B^L\) use the digit word for \(x-1\), including leading
zeros. Write \(\theta(x)\) for the sum of its digits modulo
two. Multiplication by B moves the leading digit to the end
and complements it, so \(\theta(Bx)=1+\theta(x)\).
Every orbit of B has length \(A=2L\), including on nonunits,
since \(B^L=-1\). The following is a function on these orbits.
\[
 w(x)=\theta(3x)+\theta(x)
     =\sum_{i=0}^{L-1} b(B^i x/N)\pmod2,\qquad
 b(t)=[1/3<\{t\}<2/3].
\]
Extend w by zero at zero. For any representatives \(x_j\),
write \(3x_j=B^{a_j}x_{Q(j)}\). Then
\(w(x_j)=a_j+\theta(x_j)+\theta(x_{Q(j)})\bmod2\).
Thus each cycle has exactly the required sum of the phase
bits in the [trace](gfn_rotation_trace.md#the-certificate).
The diagonal of every inverse there is constant on that cycle.

For the formula, write \(x_i=B^{-i}x\bmod N\) in the
interval from 1 to \(N-1\), \(q_i=\lfloor3x_i/N\rfloor\),
and \(d_i\) for digit i of \(x-1\), starting with the least
significant. For \(0\le i<L\),
\(Bx_{i+1}=x_i+(B-1-d_i)N\). Hence
\[
 c_i=2-q_i,\qquad
 c_{i+1}=\lfloor(3d_i+c_i)/B\rfloor.
\]
These are precisely the tripling carries. Starting with
\(2-q_0\) and discarding the outgoing \(c_L=q_0\)
produces the word for \(3x\bmod N\) minus one. Since B is
even the change in digit parity equals the incoming carry
modulo two. This odd-carry indicator is \(b(x_i/N)\).
The symmetry \(b(t)=b(-t)\) replaces the inverse rotations
by positive ones. The test concerns the time sequence of
these parities, even though one step uses only three carry
states.

## Separating rotations by additive shifts

For the rest take \(L=2^{23}\) and \(2^{39}<B<2^{40}\).
For a shift u define
\(D(u)=\Pr_x[w(x+u)\ne w(x)]\) on all N residues.
We show
\[
 D(1)<2/(B-1),\qquad
 D(u)>3/B\quad(u\ne0,\ u\notin\langle B\rangle).
\]
For the first claim a translated interval of grid points
changes at most \(2B^i\) places under a shift by \(B^i\).
Sum over i. For general u write \(y_i\in(-1/2,1/2)\)
for the centered fraction of \(B^i u/N\). The i-th bit
flips when \(\{B^i x/N\}\) lies in the symmetric difference
of the middle third with its translate by \(-y_i\). This
is a union of at most two circular intervals of total length
\(p_i=2\min(|y_i|,1/3)\). Put \(S=\sum_i p_i\).

If \(S\ge1/16\), sample x uniformly from the nonzero
residues and replace each \(\{B^i x/N\}\) by an independent
uniform point in the same leading-digit interval. Indeed
the first L leading digits come from distinct independent
digits of the word, and fresh randomness within each
interval makes the replacements independent uniforms on
the circle. For a word of value v the point
\((v+1)/N\) lies strictly between \(v/B^L\) and
\((v+1)/B^L\). A change of membership requires one of at
most four boundaries in the digit interval. The total
change in probability is at most \(4L/B+1/N\), including
restoring zero. As \(|1-2p_i|\le1-p_i\), this gives
\[
 D(u)\ge (1-e^{-S})/2-4L/B-1/N
          \ge 1/34-4L/B-1/N>1/40 .
\]

If \(S<1/16\), use the first two terms of
inclusion-exclusion with pair intersections subtracted
**twice**. A count h of flips has parity at least
\(h-2\binom{h}{2}\). Each marginal differs from \(p_i\)
by at most \(3/N\). Orient each pair \(i,j\) so that j
is r steps ahead modulo L with \(1\le r\le L/2\),
choosing either orientation on a tie. In the circle
variable at i, the j-th condition is the pullback of
its interval set by multiplication by \(\pm B^r\).
Each of the two i-arcs consists of complete periods plus
a remainder meeting at most \(p_j/B^r\) of the pullback
in length. The joint length is at most
\(p_i p_j+2p_j/B^r\). The intersection has at most
\(4+4B^r\) boundary points, so adding
\(8B^r/N\) bounds the grid correction. For fixed j and r
there is at most one i, yielding
\[
 D(u)\ge S-S^2-\frac{4S}{B-1}
              -(3L+8L^2)B^{-L/2}.
\]

Now \(S=2\sum_i|y_i|\), and \(y_L=-y_0\). The integers
\(n_i=By_i-y_{i+1}\) have \(\sum_i|n_i|\le(B+1)S/2\)
and
\[
            Ny_0=\sum_{i=0}^{L-1} n_i B^{L-1-i}.
\]
For nonzero u outside the rotation group, the absolute
sum of the coefficients is at least two. Thus
\(S\ge4/(B+1)\), giving
\(D(u)\ge4(15/16-4/(B-1))/(B+1)-B^{-2}>3/B\).

For a unit u write \(\epsilon(u)=\Pr_x[w(ux)\ne w(x)]\).
Compare the additive differences at x and ux by changing
the two endpoints \(x,x+1\) to \(ux,u(x+1)\).
Then \(|D(u)-D(1)|\le2\epsilon(u)\). In particular the
multiplicative stabilizer of the actual w is exactly
\(\langle B\rangle\), even for a physical composite.
Every other unit has
\[
                 B\epsilon(u)>1/2-1/(B-1).
\]

## Passing to each large coset at a prime

Suppose N is prime. For any multiplicative coset C of
index at most \(2^{333+4L}\), the proportion of x in C
with \(w(ux)\ne w(x)\) differs from \(\epsilon(u)\) by
less than \(2^{-60}\), uniformly in the multiplier u.
Thus for a nonrotation this proportion exceeds \(1/(3B)\).

For a nontrivial additive character, its average on C
has modulus at most
\[
 E=\sqrt N/|C|<2^{334-15.5L}.
\]
This follows by expanding the coset indicator in
multiplicative characters. The trivial character contributes
a sum of modulus one and each other Gauss sum has modulus
\(\sqrt N\). For an interval on the circle the discrepancy
against all N grid points is bounded by \((2+\log N)E\).
Indeed the normalized Fourier coefficient of its grid
indicator at signed frequency \(0<|j|\le(N-1)/2\)
has magnitude at most \(1/(2|j|)\) by geometric summation.

The comparison of w at x and ux uses the product of 2L
factors \(f(t)=1-2b(t)\), one for each of the frequencies
\(B^i,uB^i\). Replace each f by its convolution with the
Fejér kernel
\[
 K_D(t)=D^{-1}(\sin(\pi Dt)/\sin(\pi t))^2,
             \qquad D=2^{200}.
\]
The approximation is bounded by one in absolute value
and its Fourier coefficient sum in absolute value is at
most \(1+(4/\pi)(1+\log D)<181\). Thus the product has
coefficient sum at most \(181^{2L}<2^{15L}\). Frequencies
divisible by N have identical character on both sets.
The discrepancy of the approximated product is at most
\(2^{15L}E<2^{-100}\).

At distance at least \(\delta=2^{-90}\) from both
boundaries the single-factor error is at most \(1/(D\delta)\),
by integrating the bound \(1/(4D\|t\|^2)\) on the kernel.
On either set the exceptional proportion is at most
\(4\delta+2/N+2(2+\log N)E\), as multiplication by a unit
sends C to another coset of the same size. The pointwise
error is at most two there. Telescoping products and
charging both averages, the full error is at most
\[
 2^{15L}E+4L\left(1/(D\delta)+8\delta+4/N+
                              4(2+\log N)E\right)<2^{-60}.
\]
The disagreement probability is half of one minus the
average product, so the claimed precision suffices.

## Periods and required linear state

At a physical prime write \(O=\operatorname{ord}_N(3)\),
\(F=2^{sL}\) for the two-part of \(M=N-1=B^L\), and
\(d=B/2^s\). The prime is five modulo twelve. Thus three
is a nonsquare and its order has full two-part F.
Consequently \(\ell=O/A\) is the period in the rotation
quotient and \(3^\ell\) is an odd rotation.

Consider first the undecimated sequence \(w(3^t x)\).
One period of length \(\ell\) has odd parity by telescoping
\(\theta\). Its binary generating function has denominator
\(1+X^\ell\) and numerator nonzero at one. The pole order
is exactly \(F/A=2^{sL-24}\). This holds also for any
binary sum with an odd number of starting points. In
particular take the starting orbits weighted by w. Their
weight sum is odd because there are \(M/O\) quotient
cycles, an odd number, each with odd sum. Any ordinary
binary linear time transfer generating one of these
sequences has dimension at least this pole order by the
determinant formula for its generating function. This
conclusion requires no odd-component order bound.

For stronger conclusions assume the [original all-component
event](gfn_shift_four.md#proof-price-and-phase-ordering)
\(I=M/O<2^{333}\). For every start \(x\ne0\) and
positive stride \(k\le2^{4L}\), the sequence \(w(3^{kt}x)\)
has exact period \(\ell/\gcd(\ell,k)\). The coset of
\(\langle3^k\rangle\) has index \(I\gcd(k,O)\le Ik\),
so every shift which acts by a nonrotation changes some
bit on that coset. This includes the undecimated case.

For either large trace stride \(k=H/e=P/(Ae)\), use
the [two choices of P](gfn_rotation_trace.md#the-certificate)
and \(e\mid\operatorname{rad}B\). Put
\(h=\ell/\gcd(\ell,k)\). Its odd part is at least
\[
 d^{L-\lceil L/3\rceil}/I > 2^{162179412}.
\]
Here \(d>2^{29}\) and the alternative exponent on d is
at most \(\lceil L/3\rceil\). At most nine odd prime
axes occur. Some prime power \(r^\alpha\parallel h\)
therefore exceeds \(2^{18019934}\).
The multiplier \(3^{kh/r}\) is a nonrotation. On each
**original** coset of \(\langle3\rangle\), more than
\(1/(3B)\) of the starting points change their bit under
this multiplier. At each such start the decimated bit
period must retain the full \(r^\alpha\), since it divides
h and fails to divide \(h/r\).

In a binary linear recurrence of that period some
characteristic root must have order divisible by
\(r^\alpha\). Indeed the period divides the lcm of the
odd orders of its roots times a power of two from their
multiplicities. The required irreducible degree is at least
\(\operatorname{ord}_{r^\alpha}(2)\). For every odd axis
\(5\le r\le2017\), the replay verifies
\(v_r(2^{r-1}-1)\le2\). Lifting the exponent gives degree
at least \(r^{\alpha-2}>2^{18019912}\).
This rules out a common small binary linear time transfer
even after the indicated decimations. It also applies to
at least one decimated phase per original cycle and axis
with the stated large power. The large-stride result
does not assert maximal period at every phase. Direct
evaluation of a single local coefficient, without
generating successive phase bits, remains open.

## Checks and decision

The [replay](gfn_carry_period.py) verified the parity
formula on 422,676 words. Trial division labeled 19
prime and 32 composite parameter rows. The 19 prime
cycles all had their full predicted periods and odd
weight. Polynomial gcds checked the pole-order lower
bound on 18 cycles of length at most 4,096.
Two of 450 composite cycles had smaller period. At
\(B=46,L=2,x=116\), a quotient cycle of length
three has constant carry parity. All 12,572 additive
shifts obeyed the two finite inequalities. The
physical strict gap fails at 288 small nonrotations,
including \(B=4,L=2,u=2\) with \(D(u)=8/17\).
Among the 11,360 unit comparisons no extra stabilizer
occurred. Of the 304 odd prime axes through 2,017
starting at five, only 1,093 lifted twice.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --python 3.12 python -B -u gfn_carry_period.py
~~~

Two low-priority Apple M4 runs took 4.28 CPU / 4.34 wall
seconds together, peak RSS 18,415,616 bytes. The second
used packed additive comparisons and reproduced all the
counts. No GPU or cloud expense. These are exact finite
controls, with no fitted classifier or target-screen
rejections. Credit **0%** additional saving and **1.0000×**
speed. Retain the [pooled projection](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
of 111,472.349 T4-years at roughly 50% under the existing
density, supply, fault and timing assumptions, including
screening, proof and independent replay. A direct formula
for the local diagonal that avoids the time sequence is
the outstanding requirement. For a further test, examine
the binary autocorrelation weighted by w under the large
decimations, where summing across many starting phases
could cancel a large-period component.
