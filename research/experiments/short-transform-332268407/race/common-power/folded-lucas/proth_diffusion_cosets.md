# How much of a hidden square class survives a short observation?

At a prime of 23,068,673 an optimal decision rule given the low
eight bits of the masked output is correct **50.37%** of the time.
The complete output separates the classes perfectly. At prize
size the prime-coordinate contribution to distinguishing the two
experiments from 61 adaptive bit probes is below \(2^{-166087219}\)
in total variation under the conditions below.
[Replay](proth_diffusion_cosets.py) · [Arithmetic diffusion](proth_diffusion_unitary.md)

## Experiment

Let H be the product of a subset of the
[9,306,307 tagged labels](proth_cm58wraplogtags.md).
For a uniform unit z modulo H and a fair hidden bit h, form

\[
  Y=(3^h z^2)^{2^t}\bmod H,\qquad 0\le t\le4096 .
\]

At a prime label \(p=1+k2^M\), \(M=332192807\), three is a
quadratic nonresidue. The two conditional laws are uniform on
disjoint cosets of the subgroup of \(d=2^{t+1}\) powers.
Raising Y to \((p-1)/d\) modulo p yields \((-1)^h\).
At any odd prime power with \(v_2(p-1)\le t\), both laws
coincide because raising to \(2^t\) has already removed the
entire even part of the unit group.

To isolate information from actual prime labels, compare replacing
their coordinates from the first law by those of the second law,
holding **all other CRT components fixed**, or independently drawn
from the same distribution in both cases. Proper factors with
large \(v_2(p-1)\) can also change law in a complete experiment.
The bound below concerns the contribution of prime labels.
The observer gets the modulus, independent advice and bit responses.
It can use any decision rule after observing these. The seed and
the hidden bit are private. This leaves full modular arithmetic,
chosen bases and other kinds of information open.

## Adaptive bit measurements

Change one prime coordinate p and condition on the rest.
Write \(B=H/p\). A prime label divides no other selected candidate
since all distinct index differences are smaller than p and p
is coprime to six. The canonical output is \(b+Bj\) with
\(0\le b<B,\ 0\le j<p\). Modulo p this is an affine permutation.
At every nonzero additive frequency of j the absolute difference
of the two means is at most

\[
                  d\sqrt p/(p-1).
\]

Indeed expand each coset indicator in the d multiplicative
characters trivial on the subgroup. Translation by \(3^{2^t}\)
fixes half the terms and flips half. The trivial term cancels,
and the remaining Gauss sums have magnitude \(\sqrt p\).
The affine permutation changes frequencies and phases only.

Expand any bit predicate or its complement in normalized discrete
Fourier coefficients. Bit k of an integer is a half-interval
modulo \(R=2^{k+1}\). Its coefficient at a nonzero frequency
of least absolute value r is bounded by \(1/(2r)\) by summing
the geometric series. Its Fourier absolute sum is at most
\(2+\log R\), with natural logarithms. On the CRT slice each
tone restricts, up to phase, to \(e^{2\pi i\theta j}\).
On the p-point grid the nearest Fourier coefficient is at most
one, and those at distance r from that nearest grid index are
bounded by \(1/(2(r-1/2))\). The absolute sum is at most
\(3+\log p\). Thus each predicate has Fourier absolute sum
below
\[
 (2+\log R)(3+\log p)<2^{82},
\]
since the bit length of H is at most \(9306307(M+30)<2^{52}\)
and \(p<2^{M+30}\). Higher bits are constant.

A particular transcript of a depth-61 decision tree multiplies
up to 61 predicates, so its Fourier absolute sum is at most
\(2^{82\cdot61}\) by convolution. Sum over at most \(2^{61}\)
leaves and divide by two for total variation. Summing over fewer
than \(2^{24}\) prime coordinates by a hybrid argument gives

\[
  \operatorname{TV}<2^{60+82\cdot61+4098+24-M/2}
                  =2^{-166087219.5}.
\]

The same bound covers revealing one remainder modulo \(2^{61}-1\).
Each residue predicate has normalized Fourier absolute sum one
before restricting to the CRT slice. It also covers randomized
trees by averaging over their private coins.

## Checks

At \(t=3\), enumerate the two cosets completely. For equal class
priors the best accuracy is one half plus the sum of absolute
histogram differences divided by four times the coset size.
The high observation is \(\lfloor256Y/p\rfloor\).
Because p is one modulo 256, multiplication by 256 interchanges
that observation with the negated low byte. Two is square modulo
p, so 256 is a sixteenth power and preserves each coset.

| Prime | Points per class | Low or high byte | Remainder modulo 255 |
|---:|---:|---:|---:|
| 40,961 | 2,560 | 59.258% | 58.633% |
| 65,537 | 4,096 | 57.520% | 57.910% |
| 5,767,169 | 360,448 | 50.762% | 50.777% |
| 23,068,673 | 1,441,792 | 50.368% | 50.379% |

Direct enumeration of all unit seeds checked both smaller primes.
At \(H=257\cdot23\) each law had 176 outputs of multiplicity 32,
identical support modulo 23 and disjoint support modulo 257.
A two-bit adaptive query gave counts 1824, 1568, 1152, 1088
and 1280, 1600, 1280, 1472. These controls ran on one low-priority
thread. No GPU was used.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_diffusion_cosets.py
~~~
