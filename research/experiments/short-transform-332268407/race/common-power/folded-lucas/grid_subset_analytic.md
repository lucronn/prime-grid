# Signed translations and finite differences of the 82-bit readout

Two shortcuts for the [redesigned grid](grid_subset_round.md) failed.
Taking rational shifts can cancel early Fourier modes exactly. Even
after these cancellations, retaining up to \(2^{83000000}\) frequencies
still leaves a large **signed** real truncation error under the bounds
below. Finite differences reproduce the desired window but require a
very high degree for interpolation if any prime is present.
[Offline replay](grid_subset_analytic.py)

Use \(S=2^mR^4,\ m=332099460,\ K=Q^3,\ Q=134217773,\ b=S\bmod K\)
and \(U=3(1-3^{S/2})/2\). Let P be the set of prime hits
\(p=1+2^mR^3v\), and \(a_p=R/v\). Write \(B_j(x)\) for the Bernoulli
polynomial. The target is the nearest integer to \((S-b)UB_S(0)\)
modulo K.

## Exact translation rule

For integers d and u let
\(F(d,u)=(S-b)U d^S B_S(u/d)\), extended at zero by its polynomial
expansion. The target residue after rounding F is
\[
 -3\sum_{p\in P,\ p\nmid d} a_p\bmod K.
\]
Indeed the denominator of \(d^S B_S(u/d)\) is squarefree by the
binomial expansion and von Staudt–Clausen. For odd prime p, its
principal part at p has numerator modulo p equal to
\[
 -\sum_{\substack{1\le j\le S\\p-1\mid j}}
      \binom Sj u^{S-j}d^j
 =\sum_{x\bmod p}(u+dx)^S .
\]
This is minus one when \(p\nmid d,\ p-1\mid S\), and zero otherwise.
U kills the pole at two and all unwanted poles by the original grid
argument. The same tiny real correction as before now runs over only
the hits coprime to d. In particular an integer linear combination of
these shifts with coefficients summing to one and \(1\le d<p\)
for every possible target p differs from the original value by an
integer multiple of K. This also works for \(B_S-B_{S/2}\) with both
terms normalized by their own powers of d and the weight three removed.

For \(k\ge1\), the rounded value of
\((-1)^{k+1}\Delta_d^kF(0,1)\) modulo K retains precisely the weights
of hits \(p>k\). In the field modulo p, the k-th difference at zero
of \(1_{p\nmid d}\) is \((-1)^{k+1}\) for \(k<p\) and zero for
\(k\ge p\), since the indicator equals \(d^{p-1}\). Thus the principal
parts give the stated cutoff and the small correction still applies.

If there is a hit, let h be the least one. The rounded outputs modulo
Q start with zero at d zero and equal the same nonzero value
\(-3|P|\bmod Q\) at every \(1\le d<h\). Here \(a_p=1\bmod Q\).
Any integer-valued polynomial matching this sequence on these nodes
has degree at least \(h-1\ge 2^{332194080}\), since its difference of
order \(h-1\) is nonzero modulo Q. This concerns uniform polynomial
interpolation of the rounded sequence.

## Signed error after choosing any set of modes

Put \(D=2^{83000000}\). Take \(1\le d_i\le D,\ 0\le u_i<d_i\)
and integer weights \(c_i\) of sum one and
\(H=\sum_i|c_i|\le 2^{2^{40}}\). Consider the combination of
\(d_i^S B_S(u_i/d_i)\). Combine equal positive frequencies in the
ordinary cosine expansions. Up to an overall sign this gives
\[
 \frac{S!}{(2\pi)^S}\sum_{x>0}A(x)x^{-S},\qquad
 A(x)=\sum_{i:\,d_i x\in\mathbb Z}
    c_i\big(e^{2\pi i u_i x}+e^{-2\pi i u_i x}\big).
\]
The coefficient at every positive integer is two. For every nonzero
coefficient at a rational x, its conjugates have magnitude at most
\(2H\) and its algebraic norm is a nonzero integer. Its field has
degree at most D. Therefore \(|A(x)|\ge (2H)^{-D}\).

After retaining at most D frequencies, the first omitted nonzero one
satisfies \(x\le D+1\). Remaining frequencies are separated by
at least \(D^{-2}\). After dividing the tail by \(x^{-S}\), the sum
of absolute values strictly beyond x is bounded by
\[
 2H\sum_{j\ge1}(1+j/(D^2x))^{-S}
 \le 2H\left(1+\frac{D^2x+1}{S-1}\right)
             e^{-S/(D^2x+1)}
 <\tfrac12(2H)^{-D}.
\]
The middle bound uses the first term plus the decreasing integral.
For the last bound \(2^{332223960}<S<2^{332223961}\) implies
\(S/(D^2 x+1)>2^{83223958}\), while
\(D\log(2H)<2^{83000041}\). Hence cancellation cannot erase half
the first omitted term. Since \(S!\ge(S/e)^S\) and \(2\pi e<32\),
the signed error in absolute value exceeds \(2^{249000000 S}\).
Even the entire absolute Fourier sum for the paired lower index
is at most \(4H(SD)^{S/2}<2^{207612000 S}\). The estimate thus
survives subtracting any omitted lower-index terms, with ample slack.

The bound covers truncation of this grouped Fourier expansion followed
by ordinary real error control. It gives no lower bound for algorithms
that compute only the residue of a rounded value or transform the tail
by some other identity.

## Tests

* At indices 448 and 3,136, exact polynomial evaluations recovered the
  retained prime poles including tests where d equals a hit and where
  d equals the product of hits. All 515 checked difference orders
  matched the cutoff, including orders at and beyond the first prime.
* Seven signed combinations at index 448 preserved both rounded
  formulas. A cyclotomic calculation found 32 exact frequency
  cancellations. Arb checked 70 truncations including the paired
  formula. Every absolute signed error exceeded one. The leading
  omitted term predicted the error within 10% in 68 cases. Two
  exceptions arose in the small experiment where fifth-root cosines
  reduced the initial amplitude to \(5.96\cdot10^{-6}\). The
  large-index dominance inequality uses the full production scale.
* A direct primorial check found that the largest label \(v=R\)
  survives through 16,381. Omitting one factor gave 20 survivors
  out of 25 labels. The top label has predecessor S, so cutting to
  a smaller Bernoulli index could omit an unresolved candidate.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_subset_analytic.py
~~~
