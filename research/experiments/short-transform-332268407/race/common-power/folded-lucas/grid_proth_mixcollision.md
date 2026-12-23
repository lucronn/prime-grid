# Can a short collision identify a prime on either strip?

Two shared products identified every prime in 65 reduced cases across
six batches. Both require exponential enumeration as implemented.
For the [two progressions](grid_proth_mix31.md) even a linear factor
in the shorter list takes 83,066,177 scalar updates by this method.
The tests below check the mathematical criterion. They supply no
prize-size acceleration.

[Replay](grid_proth_mixcollision.py) · [Two-sum test for the plus sign](grid_proth_cross.md)

## A single root order

Take \(D=2^s,\ s\ge3\). Assume every proper prime divisor of n differs
from both signs of 1 modulo D. Let \(1<n<2^t\), with \(t\ge2\), and put
\[
 r=s+\lceil\log_2 t\rceil-1,\qquad R=2^r .
\]
Require \(n=\pm1\bmod R\). Let \(x=z+z^{-1}\) for a primitive R-th
root z. All \(R/4\) distinct traces are roots of
\(P_r(X)=F^{\circ(r-2)}(X)\), where \(F(X)=X^2-2\). This follows by
doubling the root exponent at each step until reaching order four.
The traces stay distinct at every odd prime since z retains order R
and only inverse pairs have the same trace.

For a prime n, Frobenius fixes every trace. Evaluating all binary
polynomials of length t at one trace in the field with n elements
therefore gives a collision. Subtract the words, remove the initial
power of X and normalize the sign. This gives a monic f of degree
below t with coefficients in \(\{-1,0,1\}\), nonzero constant
coefficient and \(f(x)=0\). No primitive trace equals zero for \(r\ge3\).

For a proper prime divisor q of a composite label put
\(a=\max(v_2(q-1),v_2(q+1))<s\). The degree of any trace over the
field of q elements is the least positive j with \(q^j=\pm1\bmod R\).
For odd j the maximum valuation stays a. For even j, squaring first
gives valuation \(a+1\) at 1 and each further squaring adds one.
Odd powers preserve it. The degree is therefore \(2^{r-a}\ge t\).
No such f can vanish at any trace modulo q.

Consequently the product of the integer resultants
\(\operatorname{Res}(P_r,f)\) over this list has gcd n with each prime
label and gcd one with each composite label. Multiplying modulo the
batch product and taking one gcd recovers the product of prime labels.
A collision at every trace on a prime also forces the polynomial
product to have degree at least \(R/4\) over that field. Covering every
trace by degree-below-t factors requires at least \(R/(4(t-1))\)
factors. A resultant needs just one zero for divisibility, so this
last bound applies specifically to retaining full trace coverage.

## Evaluation and reductions

With \(f(X)=E(X^2)+XO(X^2)\), replace f by
\[
 E(Y+2)^2-(Y+2)O(Y+2)^2 .
\]
This pairs the two conjugates above \(Y=X^2-2\). The degree never
increases. After \(r-2\) folds the constant coefficient is the
resultant. The normalized list has \(3^{t-1}\) elements including 1.
Pairing f with \((-1)^{\deg f} f(-X)\) preserves the norm. Only even
polynomials are fixed, leaving
\((3^{t-1}+3^{\lfloor(t-1)/2\rfloor})/2\) representatives.

A simpler list consists only of \(X-a\) for \(1\le a<2^{t-1}\).
At a prime, one of each pair of opposite traces has a representative
in that interval. At a proper prime divisor no trace has degree one.
Each resultant is just \(P_r(a)\). This reduces the work substantially
on small examples and still leaves \(2^{332192838}-1\) scalar inputs
for the prize-size parameters.

## Parameter and implementation checks

Take \(M=332192807,\ t=M+32,\ s=83066151\). Both signs meet the size
and residue conditions for \(r=83066179\). For the positive multiplier
\(2+3i\) extract its power of two \(2^v\) and use \(m=M+v,\ b=30-v\)
in the [divisor exclusion](suffix.md). For the negative strip use
\(m=M+1,\ b=31\). The replay checks the sufficient integer inequalities
for all 31 cases at \(L=1157\). The negative odd multiplier is 5 modulo
6, excluding squares. Skip cube cores on both signs since \(u^3\pm1\)
splits directly. These are the [prefix](grid_proth_oddchannels.md),
[extension](proth_cm58wraplogreuse.md) and [negative](suffix.md) guards.

The six reduced batches used \(t=7,8,9,10\) and \(s=3,4\) in the
combinations listed in the replay. The proper-divisor guard was checked
by enumeration. The 65 cases include repetitions across parameter sets.
Both methods agreed with FLINT at 32 prime and 33 composite cases. Direct
evaluation found collisions at all 568 prime traces counted with those
repetitions. Independent polynomial resultants checked the fold on all
378 representatives in the smallest batch and on samples in the others.
For \(t=10,s=4\), 9,882 representatives took 157 ms including sampled
checks, versus 0.205 ms for 511 linear inputs in one run.
Without the guard, \(127^2=16129\) gives a false pass at \(s=3,t=14\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_mixcollision.py
~~~
