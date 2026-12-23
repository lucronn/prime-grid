# Thin strips, one square per row and a shorter address

## Protocol · 2026-12-20

Use the [four-translate construction](prime_norm_window_translates.md)
with the wheel through \(2^{25}\), 7,284 inert guards,
no prior exclusions and the same random law. Replace
the signed triangular shifts by \(18DWJ\,i\) in the
labels. Test three routes on the same bands.

1. In the real strip split by large coordinate.
   Require at most one square per row across all ranks,
   including near both axes and at the two strip ends.
   Compare both exact sweeps with a complete miniature
   enumeration. Include every rank, empty and multiple
   hits and 17-bit weighted replies. Drop the second
   sweep, take the wrong root orientation and omit
   the rank test. Require errors on each broken rule.
2. Try skipping rows by testing the real interval
   together with the odd part \(WJ\) of the stride.
   Bound the actual number of surviving pairs and
   the longest possible run of consecutive occupied
   rows, even after sharing multiple strips. Also test
   \(M=2^{55000000}WJ\), using the free starting
   word to average a narrow annulus over nearby radii.
   Target a lower bound exceeding \(2^{55000000}\)
   surviving pairs per strip and exceptional probability
   below \(2^{-1000000}\) on the whole draw. Test
   local conic counts, frequency bounds, Parseval,
   geometric support of the smoothing, and the
   determinant obstruction on exact small examples.
   A result concerning explicit lists earns no credit
   against an implicit scalar evaluator.
3. Compare \(n=65535\) with \(n=32767,32768\).
   Recheck supply, gaps, pair coefficient, proof
   and replay prices, input and all execution charges.
   Try saving one response bit at six decision levels.
   Compare the power-of-two mask, a missing endpoint
   and a single code collision with its full probability
   debit. Test a zero code and an extra internal binary
   lane for a collision-free power-of-two answer.
   Price the geometric-series inverse in the actual
   cyclic rings, including cancellations and the
   characteristic-two singular case.

Use analytical bounds first and tiny offline controls
on one low-priority M4 thread. No GPU, cloud work,
physical primality tests or predictive holdouts.
Report numerical margins and failed controls. Require
a cost for all exact queries before shortening the
direct discovery estimate.

### Refinement before replay

For the filter with 55 million extra bits, jitter
the lower squared radius uniformly over one complete
rank increment **inside** the strip. A compactly
smoothed annulus of constant radial width then fits
every original interval. Try a second-moment estimate
for its Poisson sum via the prime-researcher's slice
integral. Test both a disk and its radial derivative.
Group the dual frequencies by their common divisor
with the congruence modulus, then by equal elliptical
radius. Check the exact slice norm bound, collisions
of different frequencies, high-frequency tail, jitter
support, and loss factors at every shell. Compare with
the full-period Parseval estimate on the odd filter.

Try a power-of-two rank count with one extra internal
lane and an exactly 17-bit output. Compare the geometric
twist at 32,767 ranks. Check a blind one-primary
22-bit limit, the smaller high-digit charge from the
short linear shifts, and both proof ladders.

### Refinement after the first replay

The two-axis control matched 28,000 sites. Counting
rows before parity can badly overprice a folded answer.
Now test the **whole first binary query** after site,
rank, translate and group cancellation. Let
\(s=71,\ M=K/2^s\). At each extra shift \(hM\)
for \(0\le h<2^s\) take the same answer across the
first 24 quartets. The zero shift is the requested
bit. For distinct shifts, apply the prime-first sieve
to their union within a single quartet. Test whether
the mean square of the signed row average forces
more than \(2^{67}\) nonzero answers with probability
above one half. Compare 70 and 71 bits. Include
complementation, grouping the same quartet twice
and equality of rows. Test both the moment identity
and the full shifted norm counts on a miniature.
Keep the cost claim specific to listing partial
answers. Also check the two deterministic proof
ladders on a smaller arithmetically matched band.

## Result

One integer square root at each swept coordinate
suffices for **all ranks**. The smaller schedule
uses six parity bits and one 17-bit address. Its
7,339,808 slots give a conditional floor of
.500020524640. The [previous six-decision plan](prime_norm_window_translates.md)
used 9,699,180 slots and a 24-bit transcript.
The smaller schedule draws more independent starts
and has less calendar time for exact queries.

The number of entries left even after substantial
filtering rules out two ways of implementing this
reduction. First, a real strip still contains more
than \(2^{55730969}\) pairs after all odd congruences
and **55 million** additional binary digits, except
on a set of draws of probability below \(2^{-1650000}\).
Second, even a list formed **after all parity
cancellations** at 70 remaining bits exceeds a whole
year of projected T4 traffic on more than half the
draws. The latter uses Dirichlet GRH. The former is
a lattice estimate without a prime hypothesis.
Evaluating just the requested bit remains open.

## Linear ranks and the actual strip

Keep \(r=166096404,\ T=2^r,\ X=T^2,\ P=X/2^{18}\),
\(a=110730965,\ D=2^a\) and the
[guarded wheel](prime_norm_window_translates.md).
Write \(W\) for the product of primes from 5 through
\(2^{25}\), \(J\) for the 116,055-bit product of
7,284 guard primes, \(C=W/J\) and \(M_0=WJ\).
Thus \(2^{48116051}<M_0<2^{49116055}\).
Use the same start \(u=c+J^2(y_0+Cv_0)\) with
the same fixed \(c\), uniform passing \(y_0<C\)
and independent uniform \(0\le v_0<Y=2^L\).
Here \(L=221229713-\operatorname{bits}(C)\).
Use no prior exclusions.
For one quartet let
\[
 \begin{aligned}
 K&=2^{a-2}M_0,\qquad H=(n-1)K<2^{159847034},\\
 N_0&=X+1+D(3+18u),\qquad
 t=(N_0-17)/72+dP,\quad 0\le d<4,\\
 N_{i,d}&=72(t+iK)+17,\qquad 0\le i<n .
 \end{aligned}
\]
The rank shift is now \(18DWJ\,i\).
In particular each unit increase of \(v_0\) shifts
the target by exactly \(K\). The four bands stay
disjoint since \(H<P\). Every label lies between
\(X\) and \(2X\), has at least 100 million digits,
and is 17 modulo 72. All guard square residues are
preserved. The unshifted targets stay in bin 3,640.

Use \(f(x)=2x^2+x,\ b(v)=9v^2-2v,\ F=f(x)+b(v)\)
on integers. A mark is the parity at \(F=t+iK\).
Since
\[
           72F+17=9(4x+1)^2+8(9v-1)^2 ,
\]
the following disjoint sweeps count the entire
closed strip \(t\le F\le t+H\).

* For \(|4x+1|\ge T/4\), sweep \(|v|\le T/12\).
  Take the floor square root of \(8(t+H-b(v))+1\)
  when nonnegative. Require \(s\ge T/4\) odd.
  Choose the unique sign of \(s\) giving \(4x+1\).
* For \(|4x+1|<T/4\), sweep those \(x\). The norm
  forces \(|9v-1|>T/5\). Take the floor square root
  of \(9(t+H-f(x))+1\), testing for residue
  \(1\) or \(-1\bmod9\). Choose the sign giving
  \(9v-1\).

Any true large square lies within \(8H\) or \(9H\)
of its respective upper argument, strictly closer
than the next square since \(24H<T\). Both sweeps
recheck \(0\le F-t\le H\). Retain \(K\mid F-t\)
for the final answer and set \(i=(F-t)/K\).
There is no search through ranks at an ordinate.
The ordinary parity and the singleton code sum
over the accepted sites, including all multiplicities.

## A 23-bit schedule

Use \(n=32767\) and 56 independent quartets. The
sizes \(24,16,8,4,2,1,1\) use the
[all-right decoder](prime_norm_window_quartets.md).
At the terminal quartet let \(\gamma\) be the image
of \(z\) modulo \(z^{17}+z^3+1\). The
[replay](prime_norm_window_strips.py) visits each
of the 131,071 nonzero words once. The two clipped
unaries through exponent \(3644P-1\) are as in the
[cyclic construction](prime_norm_window_translates.md).
Use the mask
\[
          q^{-t_0}\sum_{i=0}^{n-1}(\gamma^4 q^{-K})^i,
          \qquad t_0=(N_0-17)/72 ,
\]
and read the constant coefficient modulo \(q^P-\gamma\).
Every wrap outside \(0,1,2,3\) is forbidden, hence
the singleton code is \(\gamma^{4i+d}\). Each binary
query uses \(q^P=1\) and unit rank weights.

At \(n=32768\) the last code collides with \((0,0)\).
Resolving the alias in favor of the latter and debiting
the last label across all 56 groups still gives
.500019899263. For exact discrimination one can use
18 internal binary lanes and return 17. Use
\(\mathbb F_2[e]/(e^3)\) times 15 binary components,
with componentwise arithmetic. Set the wrap element
to \((1+e,1,\ldots,1)\) and the rank weight to
\((1,\operatorname{bits}_{15}(i))\).
The \(e,e^2\) coordinates give the two bits of \(d\)
by the binomial theorem. Discard the constant.
A zero answer can now be a singleton and must be
tried. This 18-lane computation carries a separate
internal cost.

The transcript is tight for a blind one-primary
tree with a draw-independent proposal index at each
leaf, using these independent groups of at most
\(m=4\cdot65535\) positions. Let \(p\) be the uniform
single-slot upper bound below. With \(b_i\) positions
of group \(i\) represented in the leaves, the chance
of any proposed prime is at most
\[
  1-\prod_i(1-p b_i)\le 1-(1-pm)^{2^{22}/m}
                 <.435787
\]
at 22 bits, by independence and concavity of
\(\log(1-px)\) on \([0,m]\). This bound allows
dependence between positions in one quartet.

### Geometric endpoint arithmetic

With \(Z=\gamma^4 q^{-K}\), the length-32,768
mask is \((1+Z)^{32767}\), the product of 15
dyadic binomials. Adding back \(Z^{32767}\) in
characteristic two gives the shorter mask.
For the coded cycle, \(P=64\bmod131071\) and
\(131071\mid W\). Substitution \(q=\gamma^{2048}x\)
gives \(x^P=1\) and leaves \(q^{-K}=x^{-K}\).
Put \(E=P/2^{a-2}=2^{221461827}\). Then
\[
 Z^E=\gamma^{128},\quad
 (1+Z)^{-1}=\frac{\sum_{j<E}Z^j}{1+\gamma^{128}} .
\]
The inverse has exactly \(E\) distinct terms since
\(M_0\) is odd. Multiplying it by \(1+Z^n\) restores
the short mask. Reading two endpoints of a prefix
sum would still require an implicit way to compute
that prefix. In the binary cycle \(Z^E=1\), so
division by \(1+Z\) is invalid there.

### Costs and probabilities

Use the [first-prime Selberg calculation](prime_norm_window_translates.md)
with \(g=221461823,\ H_0=2r+1,\ z=27564654\),
\(\rho=3/(H_0\log 2)\) and
\[
 B_-=\frac1{3\cdot.03240017180909},\quad
 B_+=\frac1{3\cdot.03240017066179},\quad
 \mu=4nB_+\rho,\quad p=(1+10^{-6})B_+\rho .
\]
The full draw offers over \(2^{221229661}\)
prime choices per slot under Dirichlet GRH, summing
over passing classes. The false-mark debit per quartet is
at most \(\alpha\mu,\ \alpha=2^{-23}\).
Within a translate, off-wheel primes cannot divide
a nonzero gap. Across translates divide the label
gap by \(18D\), leaving
\(2^{g+4}(d'-d)+M_0(i'-i)\) of magnitude below
\(2^{g+6}\). At each prime above the wheel each
other translate has at most one possible second
rank. With \(s=40\log2\) define
\[
 v=\log(1.782(s+.5/s)/(3B_-)),\quad
 \eta=(g+6)/(40(2^{40}-1)),\quad
 L_1=3(v+n\eta)/(4n-1).
\]
The log gap factor is bounded by \(v+\eta<.48\),
with average at most \(L_1\). The exponential chord
has slope below 1.3. The pair coefficient is at most
\(H_0^2(1+1.3L_1)/(2r z)+2^{-200}<12.052\).
Write \(k_2=12.052\). Apply the earlier singleton
inequality with \(G_0=(1-10^{-6})\mu-k_2\mu^2\).
The derivative margins are above 18 for every tree.
The net probabilities use the same .002002 execution
loss, full false union and \(2^{-60}+2^{-260}\)
for seed, proof guard and digit tails.

| Ranks | Quartets | Slots | Net floor | One fewer quartet | Bytes | Seconds left |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 65,535 | 37 | 9,699,180 | .501377861777 | .493237536770 | 1,023,187,825 | 19,373,154 |
| 32,767 | 56 | 7,339,808 | .500020524640 | .495231843714 | 1,548,608,600 | 19,018,314 |
| 32,768 | 56 | 7,340,032 | .500027405556 | .495238729276 | 1,548,608,600 | 19,018,314 |

For the last row the full lane decoder is used.
For one attempted proof keep the [deterministic Euler
test and independent replay](prime_norm_window_quartets.md).
Skip remainders at most \(2^{H_0-2a}\) when dividing
\((N-1)/D\) by \(D\). The remainders are shared across
translates and advance by \(18M_0\) per rank. From
the uniform odd first remainder, one cyclic interval
of length at most \(2^{H_0-2a}+18M_0(n-1)\) covers
all skips. The total probability with seed rejection
is below \(2^{-79}\). A prime can be skipped.

The exponent quotient above the final \(D/2\) is
\[
  2^{g+19}+1+9u+144d\,2^g+9M_0 i .
\]
At most eight of the leading 20 bits are set.
Keep the [word split](prime_norm_window_translates.md)
at \(w=221229712\) low bits. Since \(9M_0 n<2^w\),
the next \(g-w\) bits across all ranks are a base
word or its successor. Both pieces below \(g\)
are shared by all translates. With the same
density bounds, the digit loss is at most
\[
 56\cdot2^{28}\left(2\cdot65535 e^{-2(154500)^2/w}
        +18e^{-2(5000)^2/(g-w)}\right)<2^{-260}.
\]
This gives 110,890,419 small products, 332,192,807
squares, 2,444,125.938668 seconds for base 3 and
2,555,016.357668 for independent base 6 at the
earlier projected T4 prices. Deduct both powers,
one CPU second, .0010003 seconds per slot, 4,700
per real start and 75 reserve days from 365.25 days.
The residual includes all queries, input, decoding,
transfer, records and preparation overruns.

## How many rows remain before parity?

For \(M=M_0\) or \(M=2^{55000000}M_0\), count
the pairs in the actual strip with \(F=t\bmod M\).
The rank test will still need higher binary digits.
Write
\[
 F+17/72=2(x+1/4)^2+9(v-1/9)^2,\qquad U=T/M .
\]
After scaling coordinates by \(1/M\), the solutions
are shifted integer lattices, one for each permitted
residue pair. Denote the number of such pairs by
\(C_M\) and their character sum, including the common
center shift, by \(S(k)\) for \(k\in\mathbb Z^2\).
With \(\omega\) the number of primes in \(W\),
\[
     M/11<C_M<11M,\qquad
     |S(k)|\le 3\cdot2^\omega\sqrt{M\gcd(M,k_1,k_2)}.       \tag{1}
\]

At odd primes the norm is a unit, giving
\(p-\chi_p(-2)\) solutions and \(p\) lifts per
solution to a square. Their product after division
by the modulus is between \(1/B_+\) and \(B_+\).
At a prime the nontrivial frequency sum is bounded
by \(2\sqrt p\) by completing the two squares and
applying the [Weil Kloosterman bound](prime_norm_joint_box.md).
At a square a primitive frequency survives lifting
only where the conic normal is parallel to the
frequency modulo \(p\). There are at most two
such points and \(p\) lifts each. A frequency
divisible by \(p\) reduces to \(p\) times the
prime sum. These bounds include the zero frequency.

At two, \(f\) is a permutation modulo every power
since its difference quotient is odd. Write the
unique solution as \(x(v)\). For a primitive
frequency \((h,k)\bmod2^m\) split \(v\) at
\(l=\lceil m/2\rceil\). Translation by \(2^l j\)
changes \(x\) by
\(-2^{l+1}j(9v-1)/(4x+1)\bmod2^m\) by substitution.
Thus the high sum requires
\[
             k-2h(9v-1)/(4x+1)=0\bmod2^{m-l}.
\]
For \(m\ge2\) this forces \(h\) odd. The quotient
\((9v-1)/(4x(v)+1)\) is a permutation at every
precision. Its numerator difference after crossing
denominators is \(9(v-v')(4x(v')+1)\) plus a
multiple of \(4(v-v')\) at that precision, since
\(x(v)-x(v')\) is divisible by the two-part of
\(v-v'\). At most two classes survive modulo
\(2^{m-l}\), giving a bound \(2^{l+1}\le3\sqrt{2^m}\).
Use the trivial bound at \(m=1\) and remove common
two-powers first. CRT gives (1). Counting integers
prime to six through \(2^{20}\) and charging at
least 20 bits for each larger prime gives
\(\omega<2800000\).

### The odd filter at every start

For \(M=M_0\), sandwich each disk count by smoothing
at radii \(R\pm4\delta\), \(\delta=T^{-1/3}\), with
the uniform square kernel on \([-\delta,\delta]^2\).
Here \(R=\sqrt{t+17/72}/M\) or its upper analogue.
The operator norm of a square displacement in the
elliptical metric is \(\sqrt{11}\delta\). Both
strict and closed disks obey these bounds.
Poisson summation uses the kernel multiplier bounded
by \(\min(1,1/(\delta\|k\|_\infty))\). The disk
transform is at most \(32\sqrt U\|k\|_\infty^{-3/2}\)
at a nonzero frequency. This also follows from the
slice estimate below with a single frequency.
The smoothing costs at most \(2^{10}T^{2/3}\)
in the zero mode per disk.

For \(j=\|k\|_\infty<M,\ j>0\),
\[
  \sum_k \sqrt{\gcd(M,k_1,k_2)}\,j^{-3/2}
  \le 16\sqrt M\sum_{d\mid M}d^{-3/2}<48\sqrt M .
\]
Use all common divisors and count the \(8i\)
points of each square shell at divisor \(d\).
The low cost is below \(T^{2/3}\) by (1), since
\(2800000+(49116055+r)/2+14<2r/3\).
For \(A=M2^j,\ j\ge0\), the box \([-2A,2A)^2\)
contains whole Fourier periods. By Parseval on
residues the sum of \(|S(k)|\) there is at most
\(16A^2\sqrt{C_M}\). Sum over shells using
\(\sum_A\sqrt A\min(1,1/(\delta A))<7/\sqrt\delta\).
The error on the difference of both disks is less
than \(2^{16}T^{2/3}\). The strip main term
\(\pi C_M H/(\sqrt{18}M^2)\) exceeds
\(2^{110730970}\). Thus more than **\(2^{110730969}\)**
pairs pass the entire odd filter on every band.

### Another 55 million bits on the actual random starts

Now \(M=2^{55000000}M_0\). Condition on any passing
\(y_0\). The residue pairs and all their character
sums are fixed because \(M\mid K\). Add an independent
real displacement \(s\) uniform on \([H/4,H/4+K)\)
and put
\[
         R=\sqrt{t+17/72+s}/M,\qquad h=H/(MT).
\]
Over the free word and this jitter the squared
argument ranges uniformly through a single interval
of length \(YK\). Since \(YK>T^2/2^{25}\), the
radius interval \(I\subset[U/10,U/6]\) has length
\(\mathcal L\ge U/2^{25}\), with density bounded
by twice the uniform density on \(I\).

Smooth the annulus \([R,R+h]\) with the uniform
square of half-width \(h/16\). Its support lies in
\([R-h/4,R+5h/4]\), inside the original strip.
Indeed the inward energy displacement is at most
\(H/12\) and the outward displacement at most
\(5H/12+2(H/T)^2\). The jitter therefore gives
a lower count for **every** sampled word, regardless
of endpoint ties. Its zero frequency is at least
\[
       \pi C_M(2Rh+h^2)/\sqrt{18}>H/(100M)>2^{55730970}.
\]

We bound the root mean square of the nonzero modes
over \(I\). The following details keep the bound
uniform in the admissible wheel coordinate and in
the frequency multiplicities.

**Common divisors and equal radii.** Put
\(d=\gcd(M,k_1,k_2)\), \(k=d u\) and group
\(A\le\|u\|_\infty<2A\) for dyadic \(A\ge1\).
The elliptical frequencies are
\(\lambda=d\sqrt{m/18}\) with \(m=9u_1^2+2u_2^2
\le44A^2\). In particular \(\lambda\ge dA/3\).
Their multiplicities \(r_m\) are bounded by
\(2\tau(m)\) using the norm of \(3u_1+u_2\sqrt{-2}\).
That ring is norm-Euclidean by rounding both
coordinates, with remainder norm ratio at most
\(3/4\). Counting conjugate exponent splits and
the two units gives the bound. As \(\tau^2\le\tau_4\)
prime power by prime power, summing the four-factor
divisor count gives
\[
 \sum r_m^2\le176 A^2 L_A^3,\qquad L_A=1+\log(44A^2).
\]
Hence the vector of coefficients \(c_m\), after
combining equal radii and multiplying the smoothing
factor, has Euclidean norm at most
\[
  48\cdot 2^\omega\sqrt{Md}\,A L_A^{3/2}
        \min(1,16/(hdA)).
\]
For the exponential sum \(\sum c_m e^{2\pi i\lambda t}\)
over any interval of length \(\mathcal L\), the
RMS is at most
\[
        B_0=\|c\|_2\sqrt{1+40A L_A/(d\mathcal L)} .
\]
Indeed the separation is at least
\(d|m-m'|/(57 A)\). Bound the individual off-diagonal
integrals by \(1/(\pi\mathcal L|\lambda-\lambda'|)\),
use \(2|c_m c_{m'}|\le|c_m|^2+|c_{m'}|^2\)
and sum the harmonic tails. A primitive obtained by
dividing the coefficients by \(2\pi i\lambda\) has
the same bound times \(\epsilon=1/(dA)\).

**Disk slices.** Rotating in the scaled disk gives
the slice kernel \(2\sqrt{R^2-t^2}/\sqrt{18}\)
on \(|t|\le R\). Its radial derivative and its
spatial derivative each have magnitude bounded by
\(2\sqrt U\,y^{-1/2}\), with spatial derivatives
bounded by \(2\sqrt U\,y^{-3/2}\), where
\(y=R-|t|\). These bounds hold also for radii
\(R+s'\) with \(0\le s'\le h\).
Against either derivative, the two edge intervals
\(y\le\epsilon\) cost at most
\(8\sqrt{U\epsilon}B_0\) in RMS. For each fixed
\(y\) the exponential sum is evaluated on a translate
or reflection of \(I\), so the integral triangle
inequality applies. Integrate by parts on the
interior. The two boundary terms cost at most
\(4\sqrt{U\epsilon}B_0\), and integrating the
derivative against the primitive costs at most
\(8\sqrt{U\epsilon}B_0\), using the same translated
interval bound with the indicator \(y\le R+s'\).

Integrating the radial derivative through width \(h\)
bounds the thin annulus. For an entire disk integrate
by parts first, since the original slice vanishes at
both endpoints, gaining another factor \(\epsilon\).
Take the better bound on the difference of disks.
The shell RMS is at most
\[
  2^{24+\omega}\frac{\sqrt T}{d} L_A^2
  \left(A^{-1/2}+(d\mathcal L)^{-1/2}\right)
       \min(hdA,1/(hdA)).
\]
These same integrations with one term give the disk
transform bound used in the odd-filter proof. The
square smoothing makes the Poisson series absolutely
convergent.

**Summing the scales.** For \(A=2^j\), split at
\(j_0=\max(0,\lceil\log_2(1/(hd))\rceil)\le r\).
The minimum in the last display is bounded by
\(2\cdot2^{-|j-j_0|}\), and with \(A^{-1/2}\)
by \(2\sqrt{hd}\,2^{-|j-j_0|/2}\). Using
\(L_A\le 7(r+2)(1+|j-j_0|)\), summing the
two geometric tails costs at most \(2^{75}\)
times \(\sqrt{hd}+(d\mathcal L)^{-1/2}\).
Also
\[
   \sum_{d\mid M}d^{-3/2}<3,\qquad
   \sum_{d\mid M}d^{-1/2}
      \le 4\exp(4\sqrt{2^{25}})<2^{34000}
\]
by the geometric products and the integral of
\(x^{-1/2}\). Thus the total RMS including the
density change is bounded by
\[
  2^{\omega+40300}\sqrt M < 2^{54900000},
\]
since \(H/M<M,\ T/\mathcal L\le 2^{25}M\).
The probability of losing half the zero term is
at most \(2^{2(54900000-55730969)}\). A failure
of the original discrete count implies failure for
every jitter. Taking a union even over 224 bands
costs less than \(2^{-1650000}\). Outside that
exception each has over **\(2^{55730969}\)** pairs.

### Why consecutive sweeps cannot merge these into a short list

In either sweep write the free ordinate as \(u'\) and
the nonnegative plotted integer as \(z'\). Then
\[
   qF=z'^2+A'u'^2+B'u'-1,\qquad
   (q,A',B')=(8,72,-16)\ \text{or}\ (9,18,9).
\]
Here \(z'\ge T/5\). Suppose three surviving points
of one band are in an interval of length
\(B=2^{6200000}\). Write \(h_i,d_i\) for their
ordinate and plotted differences from the first point.
Subtracting norms gives \(|d_i|\le512B\).
Subtract again to eliminate the linear ordinate term.
Then
\[
 2z'_0 |h_2d_1-h_1d_2|
 \le 2B\big(9H+(512^2+72)B^2\big)<2z'_0 .
\]
The integer determinant vanishes. With common slope
\(\lambda\), the integer
\[
  h_2 q(F_1-F_0)-h_1 q(F_2-F_0)
    =(\lambda^2+A')h_1h_2(h_1-h_2)
\]
is nonzero, divisible by \(M_0\), and smaller
in magnitude than \(2^{20}B^3<M_0\). Impossible.
Thus each sweep has at most two hits per band
per such interval. Even the union across all
224 bands has consecutive runs of length at most
448. The larger sweep of a single typical band
alone needs over \(2^{55730959}\) separate runs
after merging. This prices explicit consecutive
runs before the final rank test.

## What survives after the entire binary query is summed?

For the 56-quartet plans the first parity question
uses 24 independent quartets. Let \(s\le a-2\)
and \(B=2^s\). Consider a method that stops the
divisibility test at \(M=K/B\) and forms a list
of residual answers, with all sites of each rank
and all ranks, translates and quartets already
combined by XOR. For \(0\le h<B\) define \(Y_h\)
as this complete binary answer at
\[
                    F=t+iK+hM,\qquad 0\le i<n .
\]
This uses a half-open strip of length \(nK\), so
every row contains every rank. Only \(Y_0\) is
requested. The shifted rows here need no primality
certificate. They retain the entire odd wheel and
guard squares, and all lie inside the same high bin.
Their exact two-part in \(N-1\) may differ from \(D\).

For two distinct row indices the union in one
quartet consists of \(8n\) distinct slots, since
fractional shifts differ by less than \(K\) and
the translates are much farther apart. Fixing a
first slot and the second translate and row again
leaves at most one second rank modulo any prime
above the wheel. Use the complete gap bound
\[
 L_1\le\frac{8v+8nH_0/(40(2^{40}-1))}{8n-1}
\]
in the same Selberg estimate. The pair coefficient
for the doubled mean remains below 12.052. The
unchanged slope in the free word permits the
same endpoint and Bonferroni bounds. The marginal
prime rate and the false-mark charge apply to
both rows.

Let \(q_{h,h'}\) be the chance that their bits
differ in one quartet. A singleton prime in the
union and no false marks suffices. A union bound
on all marks gives the other side. Thus
\[
 q_*=2\mu(1-10^{-6}-\alpha)-12.052(2\mu)^2
     \le q_{h,h'}\le2\mu(1+10^{-6}+\alpha)<1/2 .
\]
For either smaller schedule \(q_*>.02025744\).
Consequently the second moment of the signed average
\(S=B^{-1}\sum_h(-1)^{Y_h}\) is at most
\[
       B^{-1}+(1-2q_*)^{24} ,
       \qquad (1-2q_*)^{24}<.370611 .
\]
Indeed the off-diagonal correlation is the product
of 24 single-quartet correlations. The row indices
can be arbitrarily dependent. A fixed pattern of
bit complements simply signs each correlation.
A common complement chosen after seeing the answers
changes only the sign of \(S\).

If there are at most \(A<B/2\) surviving ones or
at most \(A\) zeros then \(|S|\ge1-2A/B\). Subtract
the second-moment bound divided by \((1-2A/B)^2\)
from one. The following simultaneous lower bounds
for more than \(A\) entries of **each** value use
the worse of the two rank counts.

| Remaining bits | \(A=2^{67}\) | \(A=320\cdot10^9\cdot8\cdot31557600\) |
| ---: | ---: | ---: |
| 69 | 0 | .297400 |
| 70 | .341136 | .502544 |
| 71 | .515937 | .572942 |

There is no union cost over finer integral grids.
The rows at a given \(s\) occur verbatim at
\(h'=2^{s'-s}h\) for every \(s'\ge s\) through
\(a-2\). The same event therefore excludes reducing
the list by choosing a finer level after seeing it.

An adaptive complement per cell is possible as well.
Fix any partition of these rows into \(l\) nonempty
cells before sampling. With proportions \(p_i\)
and signed cell means \(S_i\), the best absolute
average after any such complements is
\(\sum p_i |S_i|\). Its square is bounded by
\(\sum p_i S_i^2\), of expectation at most
\[
    \rho_*+(1-\rho_*)l/B,\qquad \rho_*=(1-2q_*)^{24}.
\]
At 70 bits even \(l=B/1024\) gives probability
above .501719 of exceeding the **full year** traffic
limit for both values. At 71 bits \(l=B/64\)
gives probability above .503092 of exceeding
\(2^{67}\). The partition may be irregular.
Its restrictions must be fixed on the embedded
coarse grid to use the same event at finer levels.

Thus even with free generation and one transferred
bit per listed answer, this implementation cannot
reach .50 annual success at 320 GB/s on these
draws. The result concerns methods that materialize
those answers. It gives no comparable cost for
an operation directed solely at the zero row.

## Replay and next test

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_strips.py
~~~

The [offline replay](prime_norm_window_strips.py)
matched 28,000 sites across 1,056 miniature bands,
including 804 first and 783 last rank occurrences.
The second sweep recovered 15,083 sites. Requiring
just one root sign lost 7,596 and skipping the
stride test added 21,373. All 1,763 prime occurrences
were marked. The field, lane and geometric checks
covered all physical codes, 81 short masks and
27 inverse identities.

The conic control checked 320,836 frequencies and
4,274 residue pairs. Omitting the frequency gcd
broke 1,600 bounds. The two slice calculations
matched to \(1.33\cdot10^{-14}\) on the toy grid.
There were 13,104 secant checks. The folded check
used 384 rows with 190 nonempty cancellations and
576 ordered pairs of starts. Repeating the same
draw instead of sampling independently broke the
moment calculation. The first two miniature proof
bands had no skipped primes, so the negative
control failed to exercise that event. A third
band at \(r=24,a=17\) brought the total to
2,304 Euler powers, 136 accepted and 28 skipped
prime occurrences. This is a guard stress test.

The prime-researchers independently verified the
two sweeps on 84 exact sites and a second sample
of 8,283 clipped pairs, the transform and interval
bounds, the signed moment on 4,096 toy draws,
the sieve, probabilities and proof costs.
Four low-priority M4 runs including the stopped
control used 2.59 CPU seconds, 2.90 summed wall
and 66,093,056 bytes peak RSS. Cumulative timed
parent CPU is 1,496.75 seconds. Agent work included
a .0094 CPU-second control and small arithmetic
checks. Zero GPU, cloud, qualifying-label tests or
predictive holdouts.

The optimistic [direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 years for 50% on a T4 with a
concurrent M4 thread. No qualifying prime under the
December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules).

Next test whether the zero row can be isolated by
a small number of structured sums over the residual
rows. For an exact binary sum over a dyadic subgroup,
derive the surviving alias sets after all character
and prefix contractions. Check whether the actual
signed row correlations exclude a sparse adaptive
combination, charging the risk of a wrong branch
in the 23-bit schedule. Give a separate cost for
computing each retained sum.
