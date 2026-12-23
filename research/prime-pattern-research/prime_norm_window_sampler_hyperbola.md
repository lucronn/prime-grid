# Deterministic pair counts for the signed admission test

The [admission test](prime_norm_window_sampler_admission.md)
can use an integer count of pairs under a hyperbola. Its
mean-square bound follows from an exact cancellation. At the
shorter cutoff \(2^{96,817,627}\) a power-of-two normalization
gives a conditional one-year floor above **.50156154**.

For a smaller accumulator, a polynomial of degree 13 computes
the coefficient magnitude from the exponent and 26 leading
fraction bits of the index. With **48-bit accumulators** and
aggregate errors through **1/32** of a prime, the conditional
floor is above **.50563587**. These estimates assume the signed
sums fit the calendar. The cost of generating those sums
implicitly remains open.

## A count with a positive frequency expansion

Keep the [cubic rows](prime_norm_window_sampler_cubic.md) and
the [straight labels](prime_norm_window_sampler_bulk.md)
\(n_i=o+m(x+iy)\), \(K=2^{219000000}\), \(W=2^{20}\),
\(V=\varphi(m)/m\). Use \(M=m\) at a single slot and
\(M=m|i-j|\) after fixing the label at a different prime
slot \(i\). All gaps are below \(W\), so both moduli have
the same prime support and totient ratio. Write \(L=\ln z\).

Let \(D(T)=\#\{(r,s)\in\mathbb N^2:rs\le T\}\) for positive
integers \(r,s\), and define
\[
 a(n)=\frac{1}{D(z)}
       \sum_{d\mid n,\ d\le z}\mu(d)\,d\,D(z/d).
\]
Each prime in the population scores one. In the additive
character expansion of \([d\mid n]\), every primitive frequency
with denominator \(b\mid d\) has coefficient \(1/d\).
For \(b\le z,\ (b,M)=1\), put \(U=z/b\) and \(B=Mb\).
The coefficient at each such frequency is
\[
 t_b=\frac{\mu(b)}{D(z)}
       \sum_{k\le U,\ (k,B)=1}\mu(k)D(U/k)
   =\frac{\mu(b)}{D(z)}
       \sum_{\substack{h\le U\\p\mid h\Rightarrow p\mid B}}
       \left\lfloor\frac Uh\right\rfloor .
\]
Indeed expand the pair count and combine \(k\) with the first
factor of the pair to form \(h\). The inner Möbius sum is one
when \(h\) is supported on \(B\) and zero otherwise. Thus the
nonzero \(t_b\) have the signs of \(\mu(b)\), and extending
the sum of \(1/h\) gives \(\varphi(b)|t_b|\le z/(VD(z))\).
Also \(\sum_b\mu(b)t_b=1\) by inversion at index one.
Consequently
\[
 \sum_b\varphi(b)|t_b|^2\ \le\ \frac{z}{VD(z)}
 \ \le\ \frac1{V(L-1)}.
\]
Here \(L-1\le D(z)/z\le L+1\) by bounding each floor in
\(\sum_{r\le z}\lfloor z/r\rfloor\). The proof uses neither
an asymptotic error term for the divisor problem nor a
random coefficient table.

## Integer circuit and normalization

Choose \(z=A2^{\ell-32}\), \(P=2^{\ell+26}\),
\(\kappa=z/P=A/2^{58}\). Both choices below satisfy
\(1<\kappa(L-1)\le D(z)/P\le\kappa(L+1)<1.00000004\).

| Cutoff | \(\ell\) | \(A\) |
| --- | ---: | ---: |
| Dyadic | 96,817,627 | \(2^{32}\) |
| Long | 109,499,900 | 3,797,524,430 |

Set the integer coefficient at one to \(P\). For \(d>1\)
keep \(\mu(d)dD(z/d)\), then divide the score by \(P\).
This fixes prime response exactly and avoids evaluating \(D(z)\).
Signed sums for the folded bits can be computed modulo \(4P\).

Use Dirichlet convolution truncated at \(z\), unit \(\delta_1\),
all-ones series \(J\), and \(C(d)=[(d,m)=1]\).
Put \(X=\delta_1-C\). Since every nonconstant index of \(C\)
exceeds \(2^{20}\), \(X^{*2^{23}}=0\). Thus
\[
C^{-1}=\mathop{\ast}_{j=0}^{22}
                  (\delta_1+X^{*2^j}).
\]
This common polynomial takes 22 squarings and 22 multiplications.
For any requested mask \(\epsilon_i\) in the row, form the
pointwise decoration
\[
 B(d)=[d>1]\,d\, C^{-1}(d)
                   \sum_i\epsilon_i[d\mid n_i].
\]
The requested integer is \(P\sum_i\epsilon_i+
\sum_{k\le z}(B*J*J)(k)\). The two convolutions with \(J\)
count the pairs implicitly. The factor \(d\) can also be
viewed as the multiplicity of an extra index \(1\le j\le d\).
This is an exact unweighted-series construction with an
index-dependent input operation. The multiplication count
charges whole series as single operations.

## Reducing the accumulator width

At scale \(R=2^r\), keep the coefficient at one equal to \(R\).
For each other index take the sign \(\mu(d)\) times the
nearest integer to \(R\,dD(z/d)/P\). A second option on the
long cutoff replaces this last magnitude before rounding by
\(R\kappa\,\widetilde g(d)\), where
\[
          |\widetilde g(d)-(\ln(z/d)+\gamma)|<2^{-24}.
\]
Here \(\gamma\) is Euler's constant. The replacement has
a small cost in the frequency norm even though individual
values of \(D(T)/T\) can differ significantly from \(\ln T+\gamma\).

Use the same \(U,B\) as in the frequency expansion. Replacing
\(D(T)/T\) first by \(H_T=\sum_{j\le T}1/j\) changes the
coefficient, in units of \(\kappa\mu(b)/b\), by
\[
 \sum_{\substack{h\le U\\p\mid h\Rightarrow p\mid B}}
       \left(\frac1h-\frac{\lfloor U/h\rfloor}{U}\right)
 \ \in [0,1].
\]
This follows by the same \(h\) grouping. For \(b=1\) omit
the fixed index one, subtracting a number also in \([0,1]\).
The absolute difference stays at most one. Then
\(|H_T-\ln T-\gamma|\le1/T\) costs at most a further
\(\sum_{k\le U}(1/k)(k/U)\le1\). With
\(C_0=.041(L+251)\), the [coprime harmonic bound](prime_norm_window_sampler_stair.md)
gives \(\sum_{k\le z,(k,M)=1}1/k\le C_0\). Including the
finite approximation, the change at denominator \(b\) is
at most \(\kappa(2+2^{-24}C_0)/b\) in magnitude.
Using \(\varphi(b)\le b\), the norm cost is
\[
             E_{\rm poly}=\kappa(2+2^{-24}C_0)\sqrt{C_0}.
\]

For the fixed-point calculation write \(d=2^e t,\ 1\le t<2\).
Round \(t\) down to \(\hat t\) on the \(2^{-26}\) grid,
put \(v=2\hat t-3\), and use
\[
 \widetilde g(d)\simeq
 L+\gamma-\ln(3/2)-e\ln2-
 \sum_{j=1}^{13}\frac{(-1)^{j+1}v^j}{j3^j}.
\]
Round \(\ln2\) to 56 fractional bits and the combined constant
and polynomial coefficients to 30. Round the slope product
and each Horner step to 30 fractional bits. The Taylor tail,
mantissa loss, slope error and roundings sum to at most
\[
 \frac{3}{28\cdot3^{14}}+2^{-26}+\ell\,2^{-57}+28\cdot2^{-31}
      <5.111\cdot10^{-8}<2^{-24}.
\]
The [integer implementation](prime_norm_window_sampler_hyperbola.py)
uses a 13-step polynomial and a final rounded shift. This
replaces the [earlier staircase](prime_norm_window_sampler_stair.md)
and its random words with deterministic arithmetic per index.
The compact accumulators require rounding **before** the sum.
Reducing the wide series first would discard the required high bits.

## Combined energy

Use the norm with weights \(\varphi(b)\). The minimum-norm
unit-response vector is \(P_b^*=\mu(b)/(G\varphi(b))\),
where \(G=\sum_{b\le z,(b,M)=1}\mu(b)^2/\varphi(b)\).
Every residual from a unit-response vector is perpendicular
to \(P^*\). The [projection bounds](prime_norm_window_sampler_stair.md)
and the pair norm give
\[
 J_*=\frac{e^{-2^{-20}}}{V_+(L+251)}
 \le 1/G\le H_*=\frac1{V_-(L-1)},\qquad
 V_-=.04049846092781,\quad V_+=.04049846092782.
\]
With \(\sigma=D(z)/P\le s=\kappa(L+1)\), fixing index one
changes the vector to \(\sigma t+(1-\sigma)e_1\).
The residual norm is at most
\(s\sqrt{H_*-J_*}+s-1\) since \(\|e_1-P^*\|\le1\).

Each final deterministic rounding error is at most \(1/(2R)\).
The squared norm of the combined error is at most
\(\sum_{d,e}1/(4R^2[d,e])\), using the lcm for paired
divisibility. Write \(d=ga,e=gb\) with \(g=(d,e)\).
The sum of \(1/(gab)\) is at most \(C_0^3\) by dropping
the joint restrictions and keeping each index coprime to \(M\).
Thus \(E_{\rm round}=C_0^{3/2}/(2R)\).

The [averaged progression estimate](prime_norm_window_sampler_bulk.md)
now bounds both the ordinary slot second moment and the one
conditional on a prime at a different slot by
\[
 u=(1+2^{-122})\left[
 H_*+\left(s\sqrt{H_*-J_*}+s-1+
             E_{\rm poly}+E_{\rm round}\right)^2\right].
\]
Set each unused error term to zero. This step uses the
Dirichlet GRH prime supply and the same long-line endpoint
bound as the admission test.

## Prices and limits

Use the [same one-bit decisions, conservative row losses and four-wise order bound](prime_norm_window_sampler_admission.md).
The 844-bit rows use an admission cap of 32 and quartic roots
10 and 17. The 980-bit rows use 40 and roots 11 and 18.
Keep three proofs, one independent replay, 75 reserve days,
the full 294,903 seconds for optional TF32 and the same
execution and tape allowances. Two cubics, row masks and
the ordering tape require 219,001,413 bytes. The remaining
7,199,776.88 seconds must cover all generation and processing.

| Method | Accumulator bits | Error | Calls | Whole seconds per call | Net floor |
| --- | ---: | ---: | ---: | ---: | ---: |
| Dyadic pair count | 96,817,655 | 1/128 | 980 | 7,346 | .50156154 |
| Long pair count | 109,499,928 | 1/32 | 844 | 8,530 | .51228029 |
| Long rounded pair count | 47 | 1/32 | 844 | 8,530 | .50728098 |
| Long polynomial | 48 | 1/32 | 844 | 8,530 | .50563587 |
| Long polynomial | 46 | 1/128 | 980 | 7,346 | .50109128 |
| Long polynomial control | 47 | 1/32 | 844 | 8,530 | .49830603 |

The two counting dimensions matter. Replace \(D(T)\) by
\(\lfloor T\rfloor\) and normalize at one by \(z\).
At squarefree off-wheel \(z/2<b\le z\) the primitive coefficient
is \(\mu(b)/z\). On that interval the count of off-wheel
indices is at least \(Vz/2-2^{\omega(m)+1}\). Removing
multiples of \(p^2\) above the wheel costs at most \(z/W\).
The sum of \(1-\varphi(b)/b\) over the remaining indices
also costs at most \(z/W\) by summing \(z/p^2\). Hence
the sum of \(\varphi(b)/b\) exceeds \(.0202z\) and the
one-dimensional squared norm exceeds **.0101**.

The same interval contains over \(.0202z\) nonzero coefficients
of the proposed pair scores, including the polynomial because
\(\widetilde g(d)>.57\) there. A direct pass over all those
indices remains prohibitive. The outstanding cost is a clipped
signed sum, including its input mask and index restrictions.

## Reproduction

The replay checks 272 frequency identities and logarithmic
perturbations, 16 direct lcm norms, 128 signed sums using two
separate convolution orders, and 63 prime responses. It checks
1,536 mantissa endpoints at both compact polynomial scales.
The physical estimates use 180-bit intervals.

Two final low-priority offline M4 runs used .96 CPU seconds,
.99 summed wall seconds and 74,006,528 bytes peak RSS. Two
scalar probes and two development runs used .99 CPU seconds
and 1.09 wall seconds. An initial test included exponent one,
outside the nonconstant wheel support. The endpoint tests
now start at exponent 20.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_hyperbola.py
~~~
