# How the four powered Gaussian labels survive trial division

The two lists of 1,280 Gaussian primes give 1,638,400 products before
choosing conjugates, or 6,553,600 labels. Through \(2^{40}\) the actual
sieve retained **4,621,607**. The local model predicts 4,622,208.03.
The correlation from reusing the same rational norm is small. The
largest relative difference between the pair survival model and
independent labels is 0.0594% for two opposite choices.

For the next band, the prediction fixed from the 40-bit results was
**4,400,602.30** survivors at 42 bits. The actual result was
**4,401,545**, a relative difference of +0.0214%. A generic \(40/42\)
ratio predicted 4,401,530.48 and was closer on this band.
These are trial-division predictions.
Prime density beyond the screen and independence of prime hits
require additional assumptions.

[Local model](grid_affine_word_twist_density.py) · [Actual screen](grid_affine_word_twist.py) · [Native sieve](grid_affine_word_twist.cpp)

## Roots at one prime

Write \(w=2^kab\), \(t=|w|^2\), \(m=2^d\), \(d\ge1\), \(k\ge1\), and
\(N=|1+iw^m|^2\) for Gaussian integers a and b. Two never divides N.
For an odd prime q, the Gaussian factor vanishes in a residue field
precisely when \(w^m=i\) in that field. Each root has order \(4m\)
and a cyclic field group has exactly m roots if \(4m\) divides its
order, zero otherwise.

* For \(q=1\bmod4\) use the two embeddings of i in the prime field.
  Either can give a hit. Necessarily \(q=1\bmod4m\).
  Among all \(q^2\) input residues w there are \(2mq-m^2\) hits,
  of which \(m^2\) have *both* coordinates of \(1+iw^m\) zero
  modulo q. On uniform Gaussian units the survival probability
  is \((1-m/(q-1))^2\).
* For \(q=3\bmod4\) use the field of \(q^2\) elements.
  Since \(v_2(q-1)=1\), the condition is \(q=2mj-1\).
  Exactly m of the \(q^2\) input residues give a hit, all with
  both coordinates zero. On units the survival probability is
  \(1-m/(q^2-1)\). At a hit \(t=w^{q+1}=i^{2j}=(-1)^j\bmod q\).
  Thus one can match the product of the two input norms to
  \((-1)^j 2^{-2k}\bmod q\) before evaluating a Gaussian power.

Both coordinates zero implies \(q^2\mid N\). One embedding alone
suffices for a split prime to divide N. The formulas count split
hits even for a w with one component zero in the product of fields.
For the grid, \(d=21,\ k=54\), and every input prime norm is below
\(2^{26}\). The first eligible split and inert primes are 167,772,161
and 109,051,903, respectively, so each input is a unit there and
at all subsequent eligible primes. Under independent local samples,
the predicted number of labels with a simultaneous coordinate zero at
some q through the 40-bit screen is 1,912.84. Inert primes alone
have modeled rejection probability \(7.00726\cdot10^{-10}\).

If w is a Gaussian square times a unit, an eligible split q must
satisfy \(q=1\bmod8m\). All Gaussian units are squares in the
two split fields at \(q=1\bmod4m\), so the \(4m\) order of w must
divide \((q-1)/2\). With two distinct Gaussian primes in the product
their valuations are odd, so the square condition does not apply
throughout this grid.

## Single-label and quartet laws

Sample a and b independently and uniformly among Gaussian units
modulo each active prime, with independent samples between primes.
This assumption is used only in the model. The actual arms are short
lists of primes. Denote the single-label survival product through
\(2^B\) by \(S(B)\).

| B | Split primes at d=21 | Inert primes at d=21 | S(B) at d=21 | S(B) at d=22 |
|---:|---:|---:|---:|---:|
| 32 | 44 | 112 | 0.871488233 | 0.857076592 |
| 36 | 630 | 1,360 | 0.783630517 | 0.770687845 |
| 38 | 2,553 | 5,106 | 0.742431272 | 0.731462129 |
| 40 | 9,748 | 19,600 | 0.705292973 | 0.694447984 |
| 42 | 37,416 | 74,308 | 0.671565946 | 0.661310370 |

At \(d=21\), \(S(42)/S(40)=0.952180117642\). Relative to
the generic \(40/42\) ratio, this gives a correction of 0.9997891.

The quartet consists of ab and its conjugate, plus \(a\bar b\)
and its conjugate. Call the two choices within each of these pairs
opposite. Call a choice from each pair adjacent.

For split q set \(s=(q-1)/m\), the size of the m-th power subgroup.
In one embedding take \(A,B,C,D\) to be the m-th powers of \(2^ka\),
\(2^k\bar a\), b and \(\bar b\), respectively. They are independent
uniform elements of that subgroup. The three products \(U=AC,\ V=AD\)
and \(T=ABCD=t^m\) are independent uniform elements as well, since
given the products, choosing A freely determines B, C and D. Thus the
two opposite pairs are independent conditional on T.

For the first choice, the two forbidden values of U are i and \(iT\),
from \(AC=i\) or \(BD=-i\). For the opposite choice they are
\(-i,-iT\). The second pair follows the same rule with V.
The probabilities of survival for zero, one or two specified members
of an opposite pair conditional on T are
\[
 f_0=1,\qquad
 f_1=1-(2-[T=1])/s,\qquad
 f_2=1-(4-2[T=\pm1])/s .
\]

For inert q put \(c=(q+1)/m\). In the field of \(q^2\) elements,
the subgroup H of m-th powers has size \((q-1)c\).
Take \(U=(2^kab)^m,\ V=(2^ka\bar b)^m\).
Then \(U^c=V^c=t\). Conditional on t, these two variables are
independent uniform elements of the fiber of size c. Indeed U and
\(b^m\) are independent uniform in H, and \(V/U=(b^m)^{q-1}\)
is uniform in the kernel of the c-th power map. The two forbidden
values for opposite choices are i and \(-i\). Both are in the
fiber \(t=(-1)^j\), with \(j=(q+1)/(2m)\). Here
\[
                 f_a=1-\frac a c [t=(-1)^j],\qquad 0\le a\le2.
\]

At each prime the joint probability for choosing a labels in one pair
and b in the other is the expectation of \(f_a f_b\) over T or t.
Multiply over primes. The 40-bit results are

| Specified members | Probability |
|---|---:|
| One | 0.705292973 |
| Two opposite | 0.497143018 |
| Two adjacent | 0.497439404 |
| Three | 0.350633226 |
| Four | 0.247156222 |

For \(J\) total surviving labels in the quartet the binomial moments
\(E\binom{J}{s}\) are the sums over subsets of size s. At \(s=2\)
there are two opposite and four adjacent choices. Binomial inversion
gives these counts over the full grid.

| J | 40-bit model | 40-bit independent | 40-bit observed | 42-bit model | 42-bit independent | 42-bit observed |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 12,279.94 | 12,358.96 | 12,209 | 18,973.65 | 19,063.94 | 18,882 |
| 1 | 118,060.49 | 118,309.87 | 118,078 | 155,713.87 | 155,924.06 | 155,820 |
| 2 | 424,971.93 | 424,708.83 | 425,618 | 478,541.54 | 478,238.88 | 478,353 |
| 3 | 678,146.89 | 677,608.89 | 677,687 | 652,306.13 | 651,919.71 | 652,361 |
| 4 | 404,940.75 | 405,413.46 | 404,808 | 332,864.81 | 333,253.41 | 332,984 |

The rows and columns reuse the same primes. These are expectation
comparisons, with no assumption of independence between different
quartets needed for the predicted totals.

## How much can norm selection buy after 40 bits?

Hold t fixed. At split q assume uniform w among residues of this
norm. Its first component is uniform nonzero and the second is forced
by the first. This gives exactly the single-label law \(f_1\) above.
The conditional survival product can beat the unconditional
single-label product at split q only when \(q\mid t^m-1\).
For \(q=4m\ell+1>2^{40}\), the local gain there is
\(1/(1-1/(4\ell))\). Its log is below \(1/(4\ell-2)\).

Here \(t<2^{160}\), so the sum of \(\log_2 q\) over these exceptional
primes is less than \(160m\). This gives a deterministic bound on the
conditional model for **every** t in the grid. The replay removes
indices \(\ell\ge 2^{17}\) with \(4m\ell+1\) divisible by any prime
through \(2^{18}\). In successive blocks of 2,048 indices starting at
j, each survivor is charged only
\(c_j=\lfloor\log_2(4mj+1)\rfloor\) bits and credited a log gain of
\(1/(4j-2)\). Profit per bit decreases, so filling the \(160m\) bits
in ascending order with a fractional last item is an upper bound.
The last block starts at 78,338,048. Rounding each block upward in
units of \(2^{-64}\) gives a total log gain bounded by
\(2644735712620053657/2^{64}<0.143372\).

For inert \(q=2mj-1>2^{40}\) even perfect local survival has
log gain at most \(2m/(q^2-1)\). Summing over every integer
\(j>2^{18}\) gives less than \(1/[2(m-1)2^{18}]<10^{-12}\).
The combined multiplier is below **1.155** for any finite extension
of the screen. This bounds the local model with uniform orientation
at fixed norm. It imposes no such limit on an arbitrary composite
test using extra information.

Under the additional independent-uniform model for t across the
unscreened primes, a much tighter typical estimate applies. Let
\(L=2^{17},\ \theta=4L-1\). For each split q the event
\(t^m=1\bmod q\) has probability \(1/(4\ell)\). Let X be the sum
of \(1/(4\ell-1)\) over those events, also bounding the positive
split log gains. Since \(e^v-1\le(e-1)v\) on \([0,1]\),
\[
 \log E(e^{\theta X})\le
 (e-1)\theta\sum_{\ell\ge L}\frac{1}{4\ell(4\ell-1)}
 \le \frac{(e-1)L}{4(L-1)}.
\]
Markov's inequality at \(\log(1.00004)-10^{-12}\), followed by
a union bound over all 1,638,400 norms, gives probability below
0.00197 of even one gain above \(1.00004\). The fixed-norm ceiling
above does not require random t.

## Checks

At all odd primes through 31 and \(1\le d\le5\) the replay directly
enumerates all 16,770 single-input Gaussian residues across the tests.
For the 13 active prime and exponent cases it also groups the
m-th powers of the units by multiplicity and checks all four
conjugations of 4,523,712 weighted input pairs against the exact
rational quartet law. It independently verifies the 40-bit
progression sieve for both exponents by FLINT primality tests on
every possible progression entry. One single-thread replay took
1.25 CPU seconds after imports.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_affine_word_twist_density.py
~~~
