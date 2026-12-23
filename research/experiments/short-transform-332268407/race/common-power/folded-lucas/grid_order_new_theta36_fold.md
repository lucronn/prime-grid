# Cyclic tables with exact square root limits

On a constructed pair of 22,500,000-position lines, **1,952 cyclic
table sizes all selected the same 100,000,001-digit composite**. The
first label passes screening through \(2^{24}\). The prime
16,777,679 divides it exactly once. A companion
input has the same cyclic readings and the same small-prime screens.
Every one of its 45 million true bits is zero.

The [replay](grid_order_new_theta36_fold.py) took 10.9 CPU seconds
on one full-size run, using the [saved product](grid_radial_seed.md#full-size-run).
The planted examples test correctness. A separate bound for fresh
draws below allows all short tables simultaneously, with arbitrary
processing of specified inputs. The [exact common sweep](grid_order_new_theta36_symmetry.md)
uses the joint boundary throughout.

## What the cheaper product reads

Use the [circle sampler and notation](grid_order_new_theta36_circle.md#one-series-and-two-starts).
For a label \(n=24T+13\), the exact bit counts positive pairs
\(x^2+12y^2=n\) modulo two. Write
\[
 a=(x^2-1)/24,\quad b=(y^2-1)/2,\quad
 R=\lfloor\sqrt{24T+1}\rfloor,\quad V=\lfloor\sqrt{2T+1}\rfloor .
\]
With x coprime to six and y odd, these are the exact individual limits
for \(a\le T\) and \(b\le T\). For each line take the final T and compute
\[
 C_m(t)=\left(\sum_{x\le R}t^a\right)
        \left(\sum_{y\le V}t^b\right)\pmod{2,\ t^m-1}.
\]
For position i use the bucket \((k_j+id)\bmod m\) in that line's
product, then apply the usual weight \(u^{jL+i}\). This retains
all exact contributions and includes pairs whose sum differs from
the target by a nonzero multiple of m.

Adding \(12m\) to x or \(2m\) to y preserves admissibility and
the corresponding degree modulo m. Two copies cancel in characteristic
two. Hence only \(R\bmod24m\) and \(V\bmod4m\) terms of the respective
coordinate intervals need consideration, independently of digit length.
The entire computation is cheap at small m.

On all 1,936 reduced lines from the [recurrence comparison](grid_order_new_theta36_recur.md#reduced-check),
periods 4, 8, 16, 32, 64 and 128 matched 371, 273, 191, 121, 190
and 142 whole four-position words. Always returning zero matched
504. A separate direct enumeration reproduced the complete cyclic
products on 54 combinations of cutoff and period.

As a short reproducible example take
\(n_i=7890558733+15779617176i\) for \(0\le i<4\). All four labels
are 23 modulo 529. Checking every odd y and testing the remaining
square gave no pairs. Counting the unshortened lists of 78,337 x
and 33,921 y coordinates independently gave the cyclic answer
\((1,0,0,0)\) at each of 4, 8, 16 and 32.

## A false singleton at prize size

Let
\[
 D=2^{512}\prod_{19<\ell\le997}\ell,\quad
 P=\prod_{997<\ell\le2^{24}}\ell,\quad p=16777679
\]
with products over primes. Use the original \(S=4Wq,\ g=S/24\)
and \(n_{j,i}=1+S/2+S(A_j+iB)\). The code verifies the two starts
and both strides lie inside the sampling intervals. It sets

* \(B=3^e c\) for prime \(c=733585874224829\), with both initial
  labels 1 modulo c and modulo three. Each initial label is therefore
  coprime to B. Both are p modulo \(p^2\).
* \(n_{0,0}=13\bmod 24D\) and \(n_{0,0}=1\bmod P\). Together with
  the wheel through 19 these exclude every prime through \(2^{24}\).
* The x limits are R and \(R-1\), with \(R=1\bmod24D\).
  Both y limits equal V, with \(V=1\bmod4D\).

For every \(m\mid D\) with \(m\ge L\), the first cyclic product
is the constant one and the second is zero. The first degree
\((n_{0,0}-13)/24\) vanishes modulo m and \(\gcd(gB,D)=1\).
Only position zero can select that bucket. The word is one,
which the actual field decoder reads as a singleton at index zero.
This applies to at least \(488\cdot 2^{160}\) periods by choosing a
power of two from 25 through 512 and any subset of the 160 odd primes.
The replay checked all 488 exponents with four odd parts.

The selected label has no representation. Since \(p=2\bmod3\),
\(-12\) is a nonsquare modulo p. A representation would force both
coordinates divisible by p, contradicting the valuation one. For the
companion replace B by \(B'=B-2DPj\), choosing \(0<j<p^2\) to
give \(B'=0\bmod p^2\). The endpoint inequalities still hold and
the complete screens through \(2^{24}\) are identical by congruence.
Now every label is p modulo \(p^2\). A gcd check on the stride alone
can reject this companion. The first case has no such common divisor,
and the true total word in that case is unknown.

### Reaching the endpoint residues

Start R near \(7500\sqrt X\), adjusted to 1 modulo \(24D\).
Increasing R by \(24D\) advances \(R/\sqrt{12}\) by
\(4D\sqrt3\). Use a Pell convergent \(a/b\) with
\(a^2-3b^2=1,\ b\ge1000D\). In units of \(4D\), the first b
steps of this rotation differ from the permuted mesh of spacing
\(1/b\) by less than \(1/b\). Inverting a modulo b picks a step
near \(1+3/8\) modulo \(4D\) in the original units. The replay uses
fixed-point integers and verifies the resulting R and V by squaring.

Write \(C=\lfloor (R^2-1-S/2)/S\rfloor\). Choose B so
\(C-(L-1)B\) is near \(1.5K\). Just above this start choose
\(2A_0+1=Pz\) by simultaneous congruences on z modulo
\(2D,p^2,c\), allowing a full extra period of slack. Choose
\(A_1\) just below that start by congruences modulo \(p^2,c\).
The replay checks both x and y inequalities on each of the four
last labels. The first labels have 332,192,811 bits and the last
have 332,192,836 bits.

## How much can all short tables predict on fresh draws?

Consider the original random sampler. A selection rule receives the
following information, and may choose up to 14 positions before
independent verification.

* Give q and one exact address \(C_j=A_j+v_jB\) on each line, at
  preselected positions \(0\le v_j<L\). Taking \(v_j=L-1\) supplies
  the complete final labels. Any computation depending only on those
  labels is free, including the exact upper boundary on each line.
* Give B modulo \(H=(2^{52}-1)\operatorname{lcm}(1,\dots,2^{25})\).
  This supplies every address modulo H and the small-prime screen
  through \(2^{25}\).
* Give both exact unary limits at **every** position. Thus every
  rectangular product above is available, even with separate cutoffs
  per position, every \(m\le2^{25}\), and all twists
  \(t^m=\lambda\ne0\) in the 52-bit field. A monomial in such a
  quotient depends only on its exponent modulo \(m(2^{52}-1)\).

The chance of selecting a prime is below **0.0258%** from these
observations. It stays below **0.216%** if the rule also gets up
to \(2^{5000000}\) coordinate cuts per axis and position, including
the unary limit. At a chosen x return the greatest possible y
under the norm bound, with an empty flag and an equality flag.
Allow the analogous observation at chosen y. Preselect these probes
using q, the two anchors, the residue of B and independent coins.
Processing the resulting tables may be nonlinear. Use of further
digits of the starts or stride, including full joint boundary
calculations at other addresses, lies outside this model.

### Counting the remaining possibilities

Fix q and the coins. The uniform sample space has \(K^3\) triples.
There are at most \(L^2 K^2\) anchor pairs, since each anchor has
at most \(LK\) possible values. At a fixed pair, B varies in an
interval, with \(A_j=C_j-v_jB\). Each residue modulo H leaves
one arithmetic progression. The [prime bit count](grid_order_new_theta36_recur.md#which-rational-approximations-does-this-cover)
gives \(\log_2 H<49468569\).

Each probed label is affine in B. A clipped square root is monotone,
with fewer than \(2^{166096419}\) possible positive values. Reporting
equality can introduce one more change per value. With \(2^e\)
cuts per axis and position, the union of the change points gives
at most \(2^{166096420+27+e}\) intervals on one progression, since
\(4L+1<2^{27}\). The sum of the lengths of all cells shorter than
\(2^h\) divided by \(K^3\) is below \(2^{-100}\) for
\[
 h=5678750-e,\qquad e\in\{0,5000000\},
\]
using \(K>2^{221243920}\) and \(L^2<2^{50}\).

On any longer cell, a proposed position away from the anchor varies
in a progression of step \(T=S H |i-v_j|<X\). If the class has a
common divisor with T it contains no primes. Otherwise the
[Brun–Titchmarsh estimate and totient bound](grid_order_new_theta36_recur.md#why-periodic-words-miss-prime-locations)
give prime fraction at most \(2(T/\varphi(T))/(h\log 2)\) with
\(T/\varphi(T)<36.133\). Charge both fixed anchors by their
unconditional prime probabilities, at most \(2\cdot2.54\cdot10^{-8}\)
on good q. Add the global \(2^{-52}\) allowance and 14 times the
progression bound. This gives 0.000257074 and 0.002150431 as
upper bounds on the respective probabilities. The calculation
uses no independence assumption for the proposed labels.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_fold.py --full
~~~
