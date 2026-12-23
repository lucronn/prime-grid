# How many folded sections survive a binary mask?

## Protocol before the replay · December 21, 2026

On the [shared Gaussian sections](gfn_theta_line_circle_section.md)
use the original wheel, starts, signed clipping and optimal shared
precision. Test either side of any fixed [one- or three-bit
mask](gfn_theta_line_circle_half.md) before the integer equality
check. Predict at least \(0.09374D\) folded sections on average
with **exactly one selected modular report**. Count all cross-rank
collisions using a shifted Gaussian root, including even reduced
rank differences. For equal ranks use the full secant slope and
account for the two exceptional halfway displacements. This is
a test of cancellation on the actual modular reports. Account
separately for subsequent equality testing and possible aggregate
methods.

Check the primitive Gaussian transform, its fifth coefficient and
the differenced phase against exact direct computations. Test an
omitted phase, a dropped Taylor correction, even and odd conductors,
both orientations of a rank pair, even differences, signed wraps,
zero displacement and the coarse halfway mesh. Compare joint clips
to direct summation over all odd starts at small widths. Check
both mask weights on an eight-rank panel and transfer to a larger
width. Reject a claimed finite identity on one discrepancy. Use
these as arithmetic controls only. Aim below one low-priority
CPU second with no fitting, production label, GPU or cloud use.

## Result and scope

Use the [positive progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts),
with zero-based ranks \(i<n=2^{23}\), \(k_i=1+3i\),
\(N_i=1+2^s P w k_i\), \(s=112000000\), \(P\) the odd
wheel from five through \(2^{25}\), \(w\) uniform on the prescribed
progression of odd starts of step six and length \(W>2^{171700000}\).
Put
\[
 X=2^{166096418},\qquad r_0=110730952,\qquad D=2^r,\qquad
 T=16D^2,\qquad Q=T/8.
\]
Each positive b through \(X/4\) has one folded sign at its low
residue \(\ell\in[0,D/2]\), positive at the two endpoints.
Use \(-X\le x<X,\ x=1\bmod4\). Count a modular report when
\(x^2+16b^2=N_i\bmod 2T\).

* At every \(r_0\le r\le r_0+24\), **for every start and rank**,
  the full number of reports is \(X^2/(32D^2)\) with absolute
  error below \(D\,2^{-3000}\). This is simultaneous for arbitrary
  masks by addition.
* At \(r=r_0\), take **any fixed half** of the ranks, independently
  of w. Write \(M_\ell\) for the number of selected reports in an
  interior folded section. Then
  \[
   \boxed{\displaystyle
   \mathbb E_w\#\{\ell:M_\ell=1\}>
                 (3/32-2^{-200})D.}
  \]
  In particular this applies to the first binary query, including
  a random orientation, and to either fixed alternative before
  adaptive selection. The average number of interior sections
  with an odd modular answer is at least as large.

These are full-box modular counts. An odd modular answer says
nothing about the parity after checking equality. A method
materializing the selected modular sections, even after discarding
all which have even modular parity for free, still faces this
exponential average cost. A direct identity summing many sections
or avoiding them altogether is outside the estimate.

## Uniform Gaussian rectangles

For any integer \(N=1\bmod16\) write
\[
 f_N(y)^2=N-16y^2,\qquad f_N(y)=1\bmod8,\qquad
 g_N(y)=(f_N(y)-1)/8
\]
over the 2-adic integers. The unique root follows also from
\(4g^2+g+y^2=(N-1)/16\), since the difference quotient in g
is odd. Write \(m_0=2r+1\), so \(Q=2^{m_0}\). For intervals I,J
of consecutive integers of lengths at most X, and any one
condition \(y=a_0\bmod2^e,\ 0\le e\le200\), the number of
\(y\in I\) satisfying this condition with \(g_N(y)\in J\bmod Q\)
differs from
\[
 \#\{y\in I:y=a_0\bmod2^e\}\,|J|/Q
\]
by less than \(D\,2^{-3000}\). For the full modular report
count use positive b, no extra condition and \(x=8g+1\).
Both lengths are \(X/4\). The sign folding is bijective.

### The primitive transform

Use \(e_m(t)=\exp(2\pi i t/2^m)\) on binary residues and
\[
 S_m(a,t)=\sum_{y\bmod2^m}e_m(a g_N(y)+t y).
\]
At a primitive frequency pair and \(m\ge12\), translation of y
by \(2^{m-1}\) kills odd t. Otherwise a is odd. Set
\[
 W_*=a^2+4t^2,\qquad C_*^2=N/W_*,\qquad aC_*=1\bmod8,
 \qquad y_*=t C_*/2,\qquad \phi=(C_*W_*-a)/8 .
\]
These choices give \(f_N(y_*)=aC_*\), stationary derivative
\(-2a y_*/f_N(y_*)+t=0\), and phase \(\phi\). In fact
\[
 S_m(a,t)=e_m(\phi)
 \begin{cases}
  2^{m/2}(1+e_2(-a)),& m\text{ even},\\
  2^{(m+1)/2}e_3(-a),&m\text{ odd}.
 \end{cases}
\]
To see this, let \(j=\lfloor m/2\rfloor\) and split y modulo
\(2^{m-j}\). Summing the remaining j bits requires zero
derivative modulo \(2^j\). The map \(y/f_N(y)\) preserves the
first differing bit since a change in y gives at least three
extra powers of two in f. This leaves \(y=y_*\bmod2^{j-1}\).
At increment \(2^{j-1}v\), the quadratic phase coefficient is
\(-aN/f_N(y_*)^3=-a\bmod8\). Higher terms vanish, since
the g expansion has integral coefficients from the implicit
quadratic with unit derivative and \(3(j-1)\ge m\).
Summing over two or four v gives the two factors above.

### Cancellation in the t frequency

At fixed a the first five coefficients of \(\phi(a,t+h)\)
after the constant are
\[
 \frac{C_*t}{2},\quad \frac{a^2 C_*}{4W_*},\quad
 -\frac{a^2 C_*t}{W_*^2},\quad
 -\frac{a^2 C_*(a^2-16t^2)}{4W_*^3},\quad
 \frac{a^2 C_* t(3a^2-16t^2)}{W_*^4}.
\]
Indeed expand \((1+(8th+4h^2)/W_*)^{1/2}\). All coefficients
have valuation at least \(-3\), since the binomial denominator
at order k costs at most \(2k\) bits before dividing by eight.
For \(m>m_0-10000\), put \(\ell=\lceil3m/16\rceil\) and sum
over any interval of t with \(1\le b=v_2(t)<4096\) fixed.
On each residue modulo \(2^\ell\) the phase, including any
linear twist, has degree at most five modulo \(2^m\). Its fifth
coefficient has valuation \(5\ell+b\). Four differences give a
linear phase with slope an odd multiple of the four jumps divided
by \(B=2^{m-5\ell-b-3}\). Thus
\[
 2^\ell B\le2^{m/4},\qquad \log_2 B\ge m/16-4104.
\]
For clarity, on one piece of length at most B the sum U satisfies
\[
 |U|^{16}\le(2B)^{11}\sum_{|h_1|,\ldots,|h_4|<B}
 \left|\sum_{v\in I_{\bf h}}
             \exp(2\pi i c h_1h_2h_3h_4v/B)\right|,
 \qquad c\text{ odd}.
\]
This follows by successive squaring, differencing on intersected
intervals and Cauchy–Schwarz, with exponents \(0,1,4,11\).
Each residue tuple occurs at most 16 times. With the first three
residues fixed, write \(d=\gcd(B,h_1h_2h_3)\). The geometric
bound at nonzero frequencies and length B at zero give at most
\(B(d+1+\log B)\) upon summing the fourth residue. The mean of
d is at most \((1+\log_2(B)/2)^3\), by bounding it by the product
of the three individual gcds. Hence \(|U|\le2^8 B^{15/16}\)
as \(\log_2 B<2^{28}\). Splitting the residue progressions into
at most \(|I'|/B+2^\ell\) such pieces yields on any t interval
\(I'\) the bound
\[
 \left|\sum_{\substack{t\in I'\\v_2(t)=b}}
       e_m(\phi(a,t)+\lambda t)\right|
 \le 2^{265-m/256}(|I'|+2^{m/4})
\]
for any integral 2-adic \(\lambda\). This is the
[four-difference method](prime_norm_half_uniform.md#fourth-differences-on-a-short-interval)
with a varying fifth valuation.

### Completing the intervals

Enforce the extra residue by averaging additive characters
\(e_e(\rho y)\). Invert both intervals modulo Q, using normalized
weights \(Q^{-1}\sum_{x\in J} e_{m_0}(-Ax)\) and
\(Q^{-1}\sum_{y\in I}e_{m_0}(-Ty)e_e(\rho y)\) at frequencies
\((A,T)\) in this paragraph only. The whole \(A=0\) term is
the stated main term by inversion in y. At other pairs take out
the common \(2^v\), leaving primitive \((a,t)\) at \(m=m_0-v\).
The complete sum becomes \(2^v S_m(a,t)\).

The total absolute J weight over nonzero reduced a is at most
\(2^{30-v}\), by geometric summation and \(m_0<2^{28}\).
The total I weight over t is at most \(2X/Q+2^{31-v}\), allowing
the nearest two terms to the character shift separately. For
\(m\ge12\) the complete magnitude is bounded by
\(2^{v+(m+1)/2}\). Thus the sum over \(v\ge10000\) is below
\(D\,2^{-4800}\), also allowing the trivial complete bound Q at
\(m<12\). At \(v<10000\) the shift in the reduced t frequency
is divisible by \(2^{4096}\). On that sublattice, including zero,
the I weight is at most \(X/Q+2^{31-v-4096}\), by the same
geometric bound with this spacing. Its total contribution is
below \(D\,2^{-3900}\).

On the remaining t center the signed frequency at the shift,
which preserves the valuation classes. Write \(A_*=2^m/X\).
For \(|t-\mathrm{shift}|\le A_*\) sum once for each integer
in I, absorbing the linear phase. Outside, use signed dyadic
intervals of radii \(R\ge A_*\). Sum the geometric progression
in the I weight and absorb its two endpoint phases separately.
The supremum plus total variation of the reciprocal denominator
on either interval is at most \(2^{m+1}/R\), from the monotone
cotangent in its imaginary part. Partial summation, with the
preceding interval bound and the factor \(Q^{-1}\), gives in
total, over fewer than \(2^{12}\) valuations and \(2^{29}\)
signed intervals, at most
\[
        2^{315-v-m/256}(1+X\,2^{-3m/4})
\]
for the weighted phase sum at each odd a. The primitive amplitude
factor is constant over t here. Since \(X\le2^{3m_0/4}\), the
parenthesis is at most \(1+2^{3v/4}\). Including J weights and
complete magnitudes, summing \(v<10000\) costs less than
\(D\,2^{-800000}\). Averaging the characters preserves the bound.
This proves the asserted rectangle discrepancy.

## Two different ranks in the same low class

From here set \(r=r_0\). Put
\[
 C=2^{s-1},\quad f=f_1,\quad J_0=X/(2D),\quad
 \theta=2X/T,\quad q=n/2 .
\]
Work first on the complete cycle of odd starts modulo \(T/C\).
Passing to the actual interval changes the average of each
nonnegative count by a relative factor at most
\(T/(2CW)<2^{-62000000}\) away from one. For any
\(b'=b+Dc\), the roots of the two modular tests are
\[
 x=f(b)+C z k,\qquad x'=f(b')+C z k'\pmod T,
 \qquad z=P w/f(b)\pmod{T/C}.
\]
Indeed \(C^2\) is divisible by \(2T\), and
\(f(b')=f(b)\bmod16D\) with \(T/C\mid16D\).
For each fixed b, z is uniform over the odd residues. The
probability of a single clip is exactly \(\theta\), since
\(2C\,2^{v_2(k)}\) divides \(2X\). Each interior folded class
has \(J_0\) signed b, giving \(qJ_0\theta=1/4\) mean reports
per class.

For \(k\ne k'\), let \(g=\gcd(k,k')\), \(u=k'/g,\ v=k/g\),
\(\delta=u-v\), and take the least signed residue
\[
              \tau=u f(b)-v f(b')\pmod T .
\]
The pair of roots runs along
\((f(b)+v t, f(b')+u t)\) on the torus, with t uniform
on a translated mesh of spacing \(h=2C\,2^{v_2(g)}\).
Since \(\gcd(u,v)=1\), this parametrizes the line once.
In the clipped square, \((u+v)X<T/2\) ensures only one lift
\(u x-v x'=\tau\) can meet it. Its parameter length equals
\[
 A(\tau)=\frac{1}{uv}
 \operatorname{length}\big([-uX,uX)\cap[\tau-vX,\tau+vX)\big).
\]
The joint probability is bounded by
\[
        A(\tau)/T+(h/T)\,{\bf1}_{|\tau|<(u+v)X}.
\]
The trapezoid A is even, decreases away from zero, has maximum
\(2X/\max(u,v)\), and integrates to \(4X^2\). Using only the
maximum would cost nearly a factor two for close ranks.

### Projecting the overlap onto one Gaussian root

For fixed c put \(y=b-vDc/\delta\) in the 2-adic integers.
Then
\[
       \tau=\delta f(y)+
            \frac{8uv(Dc)^2}{\delta f(y)^3}\pmod T .
\]
Expand \(u f(y+vDc/\delta)-v f(y+uDc/\delta)\). The linear
terms cancel. The quadratic coefficient in f is \(-8/f^3\).
All higher terms vanish since \(v_2(\delta)\le24\) and
\(3(r-24)>2r+4\). Each coefficient is integral by the g
equation. The correction is constant on each class of y modulo
\(2^{25}\), since its prefactor is divisible by \(2^{2r+3-24}\).
Even reduced differences thus require no division by a
nonunit without removing its two-part.

Take the full signed interval \([-X/4,X/4)\) for b, and call
its intersection with its translate by \(-Dc\) the interval
\(I_c\). As b runs through \(I_c\), y runs through a translate
modulo Q, with the root and correction determined by that residue.
For every \(0\le l\le(u+v)X\), we obtain
\[
 \left|\#\{b\in I_c:|\tau|<l\}
           - |I_c|\frac{2l}{T}\right|<D\,2^{-2800}.       \tag{1}
\]
Indeed, on each of the \(2^{25}\) classes the test on \(g_1(y)\)
is a translated interval under the circle map of degree
\(\delta\), since \(f=1+8g_1\). The preimage on the real circle
of circumference Q has length \(2lQ/T\). Round the at most
\(|\delta|+1\) intervals to integer endpoints and split at length
X. This needs fewer than \(2^{29}\) intervals per class since
\(u,v<2^{25}\). The rounding error in the main term is below
\(2^{28}|I_c|/Q\) after summing the classes. Apply the uniform
Gaussian rectangle bound to every part. The same estimate
holds for closed level sets.

Integrating (1) over the levels of A now bounds the summed joint
probabilities at fixed c by
\[
 |I_c|\left(\theta^2+\frac{2h(u+v)X}{T^2}\right)
       +D\,2^{-2800}(2X+h)/T .                           \tag{2}
\]
Here \(h(u+v)/(2X)<2^{-50000000}\). There are fewer than
\(2J_0\) nonempty intervals, with
\(\sum_c|I_c|=D J_0^2\) by the complete residue counts.
The error term in (2) summed over c is below
\(2^{-2700}D J_0^2\theta^2\), using
\(J_0\theta=1/(2n)\). To return to folded interior classes,
discard both endpoint classes and divide by two by simultaneous
negation of b and \(b'\). The full signed interval is symmetric
away from the discarded endpoints. For each ordered pair of
distinct ranks the resulting sum is at most
\[
               (1+2^{-2600})D J_0^2\theta^2/2 .
\]

## The same rank twice

Write \(B=X/(16D)\), so \(J_0=8B\). For \(b=\ell+Dj\)
the secant formula in the [affine calculation](gfn_theta_line_circle_section.md#all-ranks-inside-one-affine-section)
gives
\[
 x(b+Dc)-x(b)=16D\lambda_\ell c\bmod T,\qquad
 \lambda_\ell=-(\ell+D/2)/f(\ell)\bmod D .
\]
These slopes permute the D residues, since the change in f has
at least three extra factors of two beyond the change in \(\ell\).
Use all D signed classes before folding. For any fixed ordered
offset \(0<|c|<J_0\) there are \(J_0-|c|\) pairs per class.
Average the continuous joint clip probability over the slopes.
Writing \(e=\gcd(c,D)\), the offsets are uniform on the mesh
of spacing \(16De\) modulo T. Their clip overlap is the triangle
\((2X-|\mathrm{offset}|_T)_+/T\), where the absolute value uses
the signed representative. Its mesh average is exactly
\(\theta^2\) when \(e\le2B\), by summing the triangle at a
spacing dividing \(2X\). At \(e=4B\), exactly the two offsets
\(c=\pm J_0/2\), only the peak is sampled and the average
doubles. The extra weight is \(J_0\), restoring exactly the
\(J_0\) omitted diagonal pairs. Thus the weighted sum in
continuous probability is \(J_0^2\theta^2\).

The actual odd-start mesh can add at most
\(2C\,2^{v_2(k)}/T\) per nonempty intersection. Their fraction
over slopes is at most \(2\theta\), including the halfway case.
This bounds the relative error from above by \(2^{-50000000}\).
Dropping the endpoint classes and folding gives the same upper
bound as for an ordered pair of different ranks.

## Singleton count and cost

On the full start cycle the mean total over interior sections
is \((D/2-1)/4\). The second factorial moment summed over
interior sections is bounded by
\[
 \sum_\ell\mathbb E[M_\ell(M_\ell-1)]
 \le (1+2^{-2600})\frac D2(qJ_0\theta)^2
       =(1+2^{-2600})D/32 .
\]
Subtract the second from the first, using
\({\bf1}_{m=1}\ge m-m(m-1)\). The finite-start correction above
gives the boxed lower bound. No assumptions on primality or
independence among the ranks enter this count.

At optimal precision the first half-mask alone therefore has
more than \(2^{110730948}\) singleton sections **in expectation**.
Even one bit per such explicit record at 320 decimal GB/s exceeds
\(2^{110730881}\) years on average. Deciding which classes are
empty or cancel was priced at zero in this lower estimate. The
original explicit traversal pays \(D/2+1\) root setups before
any reports, plus the modular checks and integer verification.
A fixed half has half as many expected reports as the full mask.
The setup count is identical if every root is lifted first.
The [one-year reader allowance](gfn_theta_line_circle_half.md#cost-and-validation)
is 10,295,930.931 seconds after 75 days of generation and reserves
and 7,390,834.534344016 seconds each for a deterministic proof
and independent replay. The new bound earns 0% elapsed saving,
1.0000× on the matched campaign. Same-family direct projections
remain 1,231,257.695553 / 1,243,694.493227 T4-years.

## Finite checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_fold.py
~~~

The [replay](gfn_theta_line_circle_fold.py) passed 126 exact
cyclotomic transforms, 684 Taylor values and 72 linear differences.
Omitting the final Gaussian phase failed 90 times. Dropping the fifth
term failed 528 times. Of 3,360 translated pairs, 552 needed
the quadratic correction. All nine equal-rank mesh checks
passed, including three doubled halfway cases. Of 1,344 joint
clip checks, 267 had a projected overlap and an empty mesh.

At toy widths \(r=6,7\) with \(X=8D,\ s=r+5,\ P=5\), all
32 and 64 odd-start residues were tested at eight ranks, both
sides of all three one-bit masks and the three-bit mask.
There were 1,888 and 3,872 selected interior reports, 1,684
and 3,615 singleton sections, 1,688 and 3,624 odd sections
and 216 and 300 ordered collisions. These are modular controls
with coarse meshes. The small parameters need not fit the
physical real interval or satisfy the physical asymptotic bound.
One M4 thread used .14 CPU / .15 elapsed seconds, peak
18,956,288 bytes. No fitted parameters, physical norms, GPU
or cloud runs. Independent review checked the proof and
24 further exact transforms at conductors 12 and 13, using
direct inversion of the quadratic permutation and stationary
derivative search. This took .06 CPU / .08 elapsed seconds,
peak 17,055,744 bytes.
