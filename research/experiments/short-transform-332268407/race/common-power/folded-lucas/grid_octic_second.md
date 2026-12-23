# Counting octic prime labels with a second moment in quadratic fields

The [replay](grid_octic_second.py) partitions all **28,758,602** original
[grid positions](grid_octic.md) into 23 groups by small residue tests.
For the survivors in any one group, the difference of two valuations
counts the prime labels exactly. Both queries sum over ordinary divisors.
The second query uses powers of elements of norm one, averaged over a
finite set determined by the divisor. The first change from a constant
weight is quadratic, making the two conjugate orientations agree.

The calculation below establishes a count formula. Its direct evaluation
still requires exponentially many divisor terms in at least one group.
The full-size prime count remains open.

## The partition

For primes \(\ell\equiv5\bmod8\) in increasing order, retain those with
class number \(h(-7\ell)=2s\) for odd \(s\). Assign a label \(N_v\) to
the first retained \(\ell\) for which \((N_v/\ell)=-1\). The replay
counts reduced positive binary quadratic forms of fundamental
discriminant \(-7\ell\) and applies the periodic residue test
\(F(2^R(134217731+14j))\bmod\ell\) on the original grid. The list is

~~~
5 13 61 101 157 173 181 229 269 293 349 397
461 509 661 677 733 773 797 829 853 941 997
~~~

The first three leave 2,611,127 positions unassigned. After 853 there
are five, after 941 two and after 997 zero. This checks coverage before
any trial screen. For the divisor bounds below use only the
[6,072,399 survivors](grid_octic_strips.md).

## Arithmetic of the two weights

Fix a group and put \(K=\mathbf Q(\sqrt{-7\ell})\). For odd \(d\)
prime to \(7\ell\), let \(\mathcal I_d\) be all integral ideals of
norm \(d^2\) in its ring of integers. Its size is
\[
 r(d)=\prod_{p^e\parallel d,\ p\ {\rm split}} (2e+1).
\]
Indeed each inert prime gives one choice, and a split power distributes
\(2e\) copies between two conjugate primes. Every ideal \(I\) on this
list is in a square class in the ideal class group, since the two split
exponents differ by an even number. Thus \(I^s=(\alpha)\) by the
class number \(2s\). The generator is unique up to sign. Put
\(\eta_I=\alpha/d^s\), of norm one.

Choose an even \(L\) and exponent \(m\) as follows, using the
[proper divisor gap](grid_octic_row.md).
\[
 h=110730944,\qquad k=124572225,\qquad
 h+46<L<k,\qquad m=3\cdot2^{L/2-2}.
\]
The replay uses \(L=k-1\) for the size check. Define
\[
 W_m(d)=\frac1{r(d)}\sum_{I\in\mathcal I_d}\eta_I^m,\qquad
 S_m(M)=\sum_{d\mid M}(d/7)d W_m(d).
\]
Take \(W_0(d)=1\) for the other sum. The even power removes the
choice of sign. Conjugation gives rational weights with odd denominators.
Unique factorization of ideals makes these weights multiplicative on
coprime arguments. For \(M\) the product of any subset of the screened
labels in the group,
\[
 \boxed{\#\{v:N_v\text{ prime in the subset}\}
       =\frac{\nu_2 S_0(M)-\nu_2 S_m(M)}{k-L}.}
\]
The notation \(\nu_2\) on a nonzero signed rational takes the exponent
of two in its numerator minus that in its denominator.

## The quadratic change in the weight

Two is inert since \(-7\ell\equiv5\bmod8\). Work at its unique prime
with \(\nu_2(2)=1\). A norm-one unit \(\eta\) reduces to a nonzero
element of the four-element field, so \(\eta^3=1+2z\). The norm
condition gives \(z+\bar z+2z\bar z=0\). Modulo two the trace-zero
elements are 0 and 1. Consequently \(\eta^3\equiv\pm1\bmod4\),
and \(\eta^6\equiv1\bmod8\). Each further squaring increases the
valuation of the difference from one by exactly one when finite.
It follows that
\[
 \nu_2(\eta^m-1)\ge L/2,\qquad
 \eta^m+\eta^{-m}-2=\frac{(\eta^m-1)^2}{\eta^m}.
\]
After pairing conjugates and dividing by odd \(r(d)\) we have
\(W_m(d)\equiv1\bmod2^L\). The only self-conjugate ideal is \((d)\)
and its contribution is one.

For a prime hit \(p=N_v\), both \((p/7)\) and \((p/\ell)\) are
negative, so \(p\) splits by quadratic reciprocity. Write \(P\) for
one prime above it. The class of \(P^s\) has order dividing two and
is nontrivial. Otherwise \(p^s\) would be a norm of an algebraic
integer, hence a square modulo seven, impossible for odd \(s\).
The ramified prime above seven is also in a nontrivial class of
order two, because \(4\cdot7=x^2+7\ell y^2\) has no integer solution.
A group of order \(2s\) with odd \(s\) has a unique order-two class
here by commutativity. Thus \(P^s\) times the ramified prime is
principal. A generator \((7u+w\sqrt{-7\ell})/2\) has norm \(7p^s\),
where divisibility of the real numerator by seven follows from the norm.
We obtain
\[
 4p^s=7u^2+\ell w^2,\qquad
 \eta=\frac{7u^2-\ell w^2+2uw\sqrt{-7\ell}}{4p^s}.
\]
This \(\eta\) belongs to \(I=P^2\) by squaring the generator and
dividing by seven and \(p^s\).

* If \(u,w\) are odd, \(T=\eta+\eta^{-1}=7u^2/p^s-2\equiv5\bmod8\).
  Thus \(\eta^2-1\) is a unit and
  \(\eta^6-1=(\eta^2-1)\eta^2(T^2-1)\) has valuation three.
* If \(u,w\) are even, write \(a=u/2,\ b=w/2\). Since
  \(7a^2+5b^2\equiv1\bmod8\), \(b\) is odd and \(\nu_2(a)=1\).
  Hence \(\nu_2(\eta^2-1)=\nu_2(4ab\sqrt{-7\ell}/p^s)=3\).
  The quotient \((\eta^6-1)/(\eta^2-1)\) is a unit.

Exactly one conjugate pair occurs along with \((p)\) at a split prime.
Consequently \(W_m(p)-1=(\eta^m+\eta^{-m}-2)/3\) has valuation
**exactly \(L\)**.

## Passing to the count

At a prime label, which occurs once in \(M\), the two local factors
are \(1-p\) and \(1-pW_m(p)\), of valuations \(k\) and \(L\).
For a proper prime component \(p^e\parallel M\), set \(x=(p/7)p\).
The ordinary factor \(\sum_{j=0}^e x^j\) is odd for even \(e\).
For odd \(e\), lifting the exponent gives valuation
\(\nu_2(1+x)+\nu_2(e+1)-1\). The proper-divisor gap bounds the
first term by \(h-1\). The [multiplicity bound](grid_octic_row.md)
gives \(e<2^{47}\), so \(\nu_2(e+1)\le47\).
Every ordinary factor from a composite has valuation below \(L\).
The weighted factor is congruent to it modulo \(2^L\), preserving
its valuation. Multiplicativity now gives the formula, also for shared
or repeated components. Adding the 23 counts covers the grid.

## Checks and cost

For \(\ell=5,\ s=1\), the replay directly enumerates
\(x^2+35y^2=4d^2\) up to simultaneous sign. It compared all 343 odd
\(d\le1000\) prime to 35 against local ideal calculations, plus
\(F(4)=1062913\) with \(\nu_2(F(4)-1)=11\). At \(L=8\) its weighted
factor had valuation eight.

On the [scaled batches](grid_octic_row.py), the replay uses supplied
small-instance components checked by FLINT. For a split prime it lifts
a root of the quadratic ring polynomial to modulus \(p^{2s}\) and
reduces the corresponding two-dimensional ideal lattice. A shortest
vector generates the principal ideal \(P^{2s}\), which is also
checked by its norm and the root congruence. The recurrence on
\(\eta+\eta^{-1}\) then supplies the power averages. Each scaled
run checks the ordinary local valuation bound directly at \(L=k-2\).

| \(k\) | \(\ell\) | \(s\) | Grid inputs \(v\) | Subsets | Divisor visits |
|---:|---:|---:|---|---:|---:|
| 282 | 61 | 1 | 277, 921, 1075 | 8 | 45 |
| 282 | 157 | 3 | 277, 907, 921, 1075 | 16 | 405 |
| 282 | 661 | 5 | 277, 375, 921, 1075 | 16 | 135 |
| 12 | 733 | 5 | 25, 81, 165, 14459 | 16 | 2,691 |

All 56 subsets agreed with the independently checked counts. The runs
overlap by design and include shared and repeated prime components.
One offline single-threaded replay took 3.93 CPU seconds.

The direct power schedule at full size takes 62,286,110 squarings
after cubing each trace. In addition, at least one group contains
\(\lceil6072399/23\rceil=264018\) survivors. Each component can
divide at most eight labels by the degree and screen cutoff, so
that group alone has at least \(2^{33003}\) ordinary divisor terms.
The scaled lattice calculation relies on supplied small components.
Efficient full-size evaluation of the two sums remains unresolved.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_second.py
~~~
