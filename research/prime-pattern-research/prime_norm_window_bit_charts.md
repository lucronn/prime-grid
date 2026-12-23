# The cost of lifting one bit on a positive arc

For either [rotated unary](prime_norm_window_regular.md), the last bit
of its permuted low word needs exactly **\(2^{55\,365\,480}\) arithmetic
progressions** on the finite interval below, if each progression uses one
affine phase and tests every point on it. This count holds even with
error fraction \(1/4-2^{-96}\) on each progression. At \(1/4\) the
first quadratic permits half as many progressions. The bound applies to
one stage of a possible implementation. An exact section parity can be
much cheaper than pointwise decisions on a whole axis.

## Model and physical size

Write \(T=2^{166096404},\ B=2^b,\ b=110730962=2m\). Put
\[
 X(w)=36w^2+21w,\qquad Y(z)=2z^2+z .
\]
The two words \(\xi,\eta\) of the [regular mask](prime_norm_window_regular.md)
are odd multiples of \(X,Y\) plus constants modulo \(B\). Fix the
constants in any way, including after seeing the physical draw. A
section \(j\) requires \(\xi\subseteq j\subseteq\eta\) bitwise. At bit
\(b-1\), it requires the left bit to be zero if the section bit is zero,
and the right bit to be one otherwise.

On the real positive arc \(X(w)+Y(z)=27t/2\), take
\(T/32\le w\le T/16\). Its \(z\) projection contains
\([T/6,T/4]\). Indeed \(27t/(2T^2)\) is between \(3/16\) and \(.19\),
while \(X(T/32)+Y(T/4)<.17T^2\) and
\(X(T/16)+Y(T/6)>.19T^2\). Both projections lie within the clips.
On either axis even a single fixed residue modulo \(27M_0\)
has more than \(2^{116980300}\) representatives in the displayed
interval, using \(M_0<2^{49116055}\). This allows a choice from one
compatible odd pair. On the right one may use the sign that survives
the optional deletion. These are coordinate values of the continuous
arc projection. The other real coordinate need not be integral.

Use any \(U=2^{116980300}\) consecutive members of that class, indexed
by \(0\le x<U\). The word has the form
\[
 Q(x)=ax^2+cx+e\pmod B,\qquad c\ \text{odd},
 \quad \nu_2(a)=v=\begin{cases}2&\text{left},\\1&\text{right}.\end{cases}
\]
The odd class stride preserves these valuations. A chart evaluates the
top bit at **all** points \(x=x_0+d n,\ 0\le n<N,\ d\ne0\)
in its chosen finite progression, using
\(\lfloor 2\{\theta n+\beta\}\rfloor\) for arbitrary real
\(\theta,\beta\). An output complement is a half-turn of the phase.
Allow arbitrary lengths, overlaps, directions and adaptive choices of
charts. In a disjoint implementation charge each progression after
carving the domains. A scattered subset masked out of a longer progression
requires its own argument.

## Exact lifts and the finite cap

Put
\[
 D=2^{m-1},\qquad C=U/D=2^{61614820},\qquad
 \epsilon_*=\tfrac14-2^{-96}.
\]
On each residue modulo \(D\), use the first difference
\(Q(x_0+D)-Q(x_0)\) as slope. The exact residual is
\(aD^2 n(n-1)\), zero modulo \(B\). This gives \(D\) exact charts
even for the whole word. Conversely any chart with \(N>C\) has
error fraction **greater** than \(\epsilon_*\), as proved below.
The covering number follows since at least \(U/C\) charts are necessary.

The error cutoff is close to sharp. On the left take stride \(D/2\),
and use just the ordinary derivative times this stride for the affine
increment. The normalized residual is an odd multiple of \(n^2/4\).
It vanishes at even \(n\); at odd \(n\) it is a fixed quarter turn
in one direction. The affine values at odd \(n\) traverse an equally
spaced grid of size \(B/D\) per complete cycle, since the derivative
is odd. Exactly half of these odd inputs change their top bit. The
chosen length \(U\) gives complete cycles on every such chart.

### Large reduced period

Set \(t=\nu_2(d)\). A progression longer than \(C\) has \(t\le m-2\),
since a single residue modulo \(D\) has only \(C\) values. Write
\[
 q=2^{b-v-2t}\ge4,\qquad M=2^{b-t}.
\]
First take \(q\ge2^{160}\). The signs \(+1,-1\) of the two half
cycles modulo an even integer \(L\) have normalized discrete Fourier
coefficients supported on odd frequencies. The absolute sum is at
most \(2(1+\log L)\) by the geometric series bound
\(1/\min(j,L-j)\) on each nonzero frequency.

Even a real affine phase on this finite sample can use an even
denominator \(L=16N^2\). To see this, preserve the integers
\(k_n=\lfloor 2(\theta n+\beta)\rfloor\). Make the inequalities
strict by slightly increasing \(\beta\). Existence of a common
intercept amounts to every lower bound \(k_n/2-n\theta\) being
below every upper bound \((k_j+1)/2-j\theta\). The open slope
interval has endpoints with denominators at most \(2(N-1)\).
Thus it contains a grid point of denominator \(8N^2\); choose the
intercept halfway between the resulting extreme bounds.

Use both Fourier expansions. Every pair of harmonics gives a
quadratic exponential sum of the form
\[
 \sum_{n<N}\exp(2\pi i (u n^2/q+\gamma n+\lambda)),\qquad u\text{ odd}.
\]
The periodic quadratic factor has normalized Fourier coefficients
bounded by \(\sqrt{2/q}\). In a squared complete sum only differences
\(s\) with \(q\mid2us\) survive, giving at most two choices.
Completing the factor and summing geometric series bounds the
absolute value by
\[
 \sqrt{2/q}\,[N+q(1+\log q)].
\]
The closest of the \(q\) frequencies to an integer costs \(N\);
the \(j\)-th further distance is at least \(j/(2q)\).
The two Fourier norms are below \(2^{28},2^{29}\). Since
\(N>C>2^{m+100}\ge2^{100}\sqrt q\), the absolute mean sign
correlation is below \(2^{-22}+2^{-15}<2^{-14}\). This forces
nearly half the positions to disagree.

### Short reduced period

Now \(4\le q<2^{160}\), so \(t\ge m-80\). Remove the fixed low
\(t\) bits of the quadratic on the progression. The result is
a quadratic permutation \(P\) modulo \(M\), with odd linear
coefficient and leading coefficient an odd multiple of \(M/q\).
Its signs repeat every \(M\) steps and switch at a shift of \(M/2\).
There are \(s=\lfloor N/M\rfloor\ge2^{210}\) full cycles.
The discarded fraction is below \(2^{-210}\).

For a comparator of slope \(l/M\), an even \(l\) makes half the
bits wrong by the half-cycle switch. For odd \(l\), relabel the
input by \(u=ln+\lfloor M\beta\rfloor\bmod M\).
The comparison becomes the ordinary top bit of \(u\) against
that of \(R(u)\), another quadratic permutation with the same
leading valuation. The latter bit changes at least \(M/2-2q\)
times around the cycle. Indeed, on each residue of \(u\bmod q\),
the increment \(R(u+1)-R(u)\) is constant modulo \(M\), and
\(R(u)\) is uniform on one residue modulo \(q\), by bijectivity.
For increment \(\Delta\) the change fraction differs from
\(2\|\Delta/M\|\) by at most \(2q/M\), counting two intervals
on an equally spaced grid. Here \(\|\cdot\|\) is distance to an
integer. As the input residue varies, the increments visit
\(q/2\) equally spaced phases with equal multiplicity.
They pair under a half-turn, giving mean \(1/2\).
The ordinary top bit changes twice. Each wrong value can affect
at most two changes, hence each such rational comparator misses
at least a fraction \(1/4-(q+1)/M\).

For an arbitrary slope let \(M\theta=l+\delta\), with \(l\) a
nearest integer. The following alternatives include phases on a
boundary, using half-open classes throughout.

* If \(|\delta|<2^{-100}\), in cycle \(i\) replace the comparator
  at position \(y<M\) by the phase
  \(\beta+i\delta+ly/M\). The omitted displacement is
  \(\delta y/M\). For fixed \(y\), each sign modification
  requires crossing a half-integer in the step from cycle \(i\)
  to \(i+1\). These steps are monotone on the unwrapped line.
  There are at most \(2s|\delta|+2\) such crossings. The
  resulting error fraction on the full cycles is at least
  \(1/4-(q+1)/M-2|\delta|-2/s>1/4-2^{-98}\).
* Otherwise put \(r=\lfloor1/(2|\delta|)\rfloor\ge1\).
  At fixed \(y\), any \(2r+1\) consecutive cycles contain at most
  \(r+1\) visits to either half-circle. In circular order the
  gaps are \(|\delta|\) except for \(1-2r|\delta|\).
  Spanning \(r+2\) points requires length at least
  \(\min((r+1)|\delta|,1-r|\delta|)\ge1/2\).
  The target is constant across those cycles, so at least one
  third disagree in complete blocks. The final incomplete
  block costs a fraction below \(2^{-108}\).

Including the discarded tail proves the stated cap.

### Exact rigidity on two cycles

There is a shorter proof for exact agreement on two or more full
cycles. In the first two cycles the two phase values at each \(y\)
differ by \(\delta\) modulo one. If their bits agree, the short
arc between them stays on that half-circle. Its point at fraction
\(1-y/M\) has phase \(ly/M+\beta+\delta\).
This gives an exact rational comparator on a full cycle.

Relabel by that comparator as above, with \(M=2H\).
Reflect \(R\mapsto H-1-R\) if necessary so the linear coefficient
is one modulo four. The first half maps into itself, and when
\(M\ge8\) the increment on shifting by \(H/2\) is \(H/2\)
modulo \(M\). Thus the first quarter maps into itself. Continue
down to modulus four. All but the bottom bit are preserved, and
the bottom bit is either the input bit or its complement. The
latter possibility has alternating second differences \(4,-4\),
impossible for a quadratic modulo any \(M\ge16\). The first
possibility requires zero second difference, forcing \(q\le2\).
At three bits the complement exception really occurs.

## What a mask inherits

On a physical product the top bit is tested on just one axis for
each individual \(j\). The two exact word lifts use at most \(D\)
residue classes per axis; the product of independent full lifts
would have \(D^2\) rectangles. If both full words must be affine
on a common integer-affine grid, varying any one parameter through
three consecutive values forces both coordinate increments to be
multiples of \(D\) by second differences. Restricting to compatible
low pairs leaves exactly \(D\) possible residue pairs modulo \(D\),
since each lower bit fixes one of the two endpoint bits. Each
occurs in a full Cartesian box of the two positive projected
intervals, even in the fixed odd classes. Lifting these \(D\) pairs
then still requires testing the higher bits and the band.

For a top-bit test times a gate on the other coordinate, each
nonempty gate row on a Cartesian product inherits the one-axis
bound. Fix such a row and restrict the chart to it. Even allowing
a new comparator on each row, a long chart misses more than
\(\epsilon_*\) of that row. Averaged over the entire box the
resulting error floor is scaled by the active row fraction.
If the inputs on one axis are partitioned into charts and the
total wrong fraction is \(e\), at least
\((1-e/\epsilon_*)D\) charts are required by charging the long
pieces first. In contrast, bounding a *conjunction* on that same
axis does not force a good approximation to each of its bits.
For example, \(j=0\) only needs \(\xi=0\), obtainable by a
single dyadic inverse class. Mixed masks can also test easier
bits before reaching the top bit. For combinations of sections
even the separate-axis predicate can disappear.

The lower bound allows choosing the progression endpoints and
comparators after seeing the data. It concerns pointwise lifts
on all members of each charged progression. Testing a sparse
set of survivors, treating many residue classes by one formula,
and counting the final XOR by an identity require different
cost models. The projected-axis error fractions do not give
probabilities of physical parity error or of losing a prime.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_bit_charts.py
~~~

The [integer replay](prime_norm_window_bit_charts.py) checked
37,440 complete comparisons, four three-bit exceptions, 512
two-cycle comparisons, 44,208 drift blocks, 5,120 crossing counts
and 680 exact squared quadratic sums. The 8,160 lifted values
included 2,040 failures of using the derivative instead of the
first difference. All 45 quarter-error progressions and 80 small
section sizes passed. On one low-priority M4 thread the final
replay took .15 seconds wall, .14 seconds CPU and 17,350,656 bytes
peak RSS. A preliminary run without the drift and quarter-error
controls used .10 seconds wall and .09 seconds CPU. No target
candidate tests, GPU or cloud work.
