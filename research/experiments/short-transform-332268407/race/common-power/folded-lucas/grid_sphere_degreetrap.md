# Separating the original grid from the rest of a degree lift

At degrees 9 and 27 the [viewer](<../../../../../../Explore Prime Grid.html>)
helped determine all nine singleton source marks from the outside
labels alone. One square correction left five primes. The example
required classifying **6,508 outside labels**.

There is an exact subfield filter for all trace bins at once.
At degree \(M=kD\), write \(k=2^a h\) with h odd and
\(s=2^aD\). For \(h>1\) its Boolean degree **\(M-s\) is optimal**
even for matching a single specified moment of the actual curves.
At the precision required by the signed strip this gives a minimum
of **166,096,392 nonlinear layers** for this filtering strategy.
[Replay](grid_sphere_degreetrap.py)

## What the viewer supplies

Let \(D\ge3\) be odd and choose the sign of t to be 1 modulo 4.
At each \(N_D(t)=2^{D+2}-t^2>0\) the mark is the parity of
the positive divisor-pair count. A mark requires
\(N_D(t)=p v^2\), p prime and \(v_p(v)\) even. The [complete
trace identity](grid_sphere_tracegroup.md#why-the-complete-trace-has-one-exceptional-entry)
gives parity one for \(u=1\bmod64\) and zero for every other
signed cell at degree 27, since the width 16 in \((u-1)/4\)
is at most 27.

At \(D=9,\ k=3\), the 23 signed traces lift to
\(u=t^3-1536t\). Nine cells each have one source trace.
The [lifting rule](grid_sphere_liftmarks.md#what-changes-under-a-power)
preserves every mark here because every possible kernel prime is
7 modulo 8 and cannot divide three. Remove the nine image positions.
In each cell XOR the known total with the parity of the remaining
marks to recover the source mark.

| u mod 64 | Source label | Lifted u | Outside labels | Outside primes | Extra marks | Inferred mark |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2,047 | −1,535 | 724 | 144 | 13 | 0 |
| 13 | 1,927 | 15,565 | 723 | 122 | 12 | 0 |
| 17 | 1,823 | 19,665 | 723 | 140 | 11 | 1 |
| 21 | 1,879 | −17,771 | 723 | 153 | 10 | 1 |
| 25 | 1,967 | −13,095 | 723 | 141 | 17 | 0 |
| 37 | 2,039 | 4,581 | 723 | 132 | 11 | 1 |
| 41 | 1,999 | 10,409 | 723 | 130 | 17 | 1 |
| 49 | 1,759 | −21,199 | 723 | 129 | 16 | 1 |
| 61 | 2,023 | −7,555 | 723 | 147 | 16 | 1 |

For example, **1,759** is at upper pixel **(14,625, 16,383)**.
Its lifted number is **87,473,311** at **(30,963, 13,713)**,
equal to \(1759\cdot223^2\). The cell total is even, and the other
145 marks force the source bit. Among the six inferred marks,
\(2023=7\cdot17^2\) is the only composite.

The replay strips square factors and checks the cofactor and the
kernel valuation rule. The viewer's own number mapping and sieve
checked 6,460 distinct visible values in both directions, and direct
trial division handled 48 above the viewer ceiling. All nine source
values and their nine lifts were withheld from those lookups. The
example was explored during development. Subsequent verification
used direct divisor counts, FLINT primality and the 18 withheld
viewer pixels.

## Which outside terms cancel?

Use the ordinary curves
\[
 E_b:\quad y^2+xy=x^3+b,\quad b\in\mathbf F_{2^M}^{\times}.
\]
Let the signed trace be \(t_M(b)\). By the [class-number
identity](grid_igusa_witt.md#from-class-numbers-to-the-filter),
counting parameters with a given trace modulo two gives its mark.
Write F for a function of the trace, or any function of b
invariant under \(b\mapsto b^2\), with values in characteristic two.

Select the subfield \(\mathbf F_{2^s}\) with its indicator H.
Then
\[
 \sum_{b\in\mathbf F_{2^M}^{\times}} H(b)F(b)
   =\sum_{b\in\mathbf F_{2^D}^{\times}}F(b).
\]
Indeed each additional orbit under the \(2^D\)-power map in
\(\mathbf F_{2^s}\) has even length. Replacing H by \(1+H\)
gives the outside-parameter contribution.

On the source subfield the trace becomes \(V_k(t,2^D)\), the
sum of the kth powers of the roots of \(Z^2-tZ+2^D\). The
[valuation identity](grid_sphere_degreezoom.md#the-binary-precision-cost)
makes this map injective on signed traces. The parity of parameters
coming from a source trace equals its source mark. The actual mark
at its image can differ by \(v_p(k)\bmod2\) when \(N_D(t)=p v^2\),
by the lifting rule. Hence one must XOR these exceptions into the
outside-parameter result to get the contribution of labels outside
the image. All multipliers used here avoid prime factors 7 modulo 8.

## Exact minimum degree for a trace moment

Use the odd 2-adic unit root \(\alpha_M(b)\) of
\(Z^2-t_M(b)Z+2^M\), and put
\[
 \ell_M(b)=-\log(\alpha_M(b))/4,\qquad
 f_i(b)=[X^i](1+X)^{\ell_M(b)}\pmod2 .
\]
Set \(f_i(0)=0\) for \(i>0\). View b in any binary vector basis.

**The degree of \(f_i\) is at most i.** In the [Witt splitting
product](grid_igusa_witt.md#two-transfer-matrices) the change of
variable \(X=\mathcal E(W)-1=W+\cdots\) gives
\[
 (1+X)^{\ell_M(b)}
 =\prod_{j=0}^{M-1}\sum_{l\ge0} g_l(W)(b^{2^j})^l,\qquad
 v_W(g_l)\ge l,\quad g_0=1,\quad g_1=W+\cdots .
\]
The splitting product before applying any trace-modulo-three
restriction works at every extension degree. Frobenius powers are
binary linear. At cost i the product uses at most i linear factors,
and changing back to X uses only lower or equal costs. The top-degree
part comes from choosing i distinct positions with \(l=1\).
Indeed \(l\ge2\) costs at least l and \(b^l\) uses only
\({\rm popcount}(l)<l\) linear factors. In particular
\(\sum_{b\ne0}(1+X)^{\ell_M(b)}=1+X^M+O(X^{M+1})\).
Every positive lower-degree term sums to zero on the binary cube,
and the unique full product \(b^{2^M-1}\) sums to one.

On the source subfield \(\ell_M=k\ell_D\). Substitute
\((1+X)^k-1=X^{2^a}+\cdots\) in the complete source sum.
The first positive term becomes \(X^s\) with coefficient one.
For \(h>1\), the raw M sum has zero coefficient there.
Thus **both** the desired source sum and its outside complement
give one on \(f_s\).

Suppose any weight H matches either of these two sums on \(f_s\).
If its Boolean degree were below \(M-s\), every component of
\(H f_s\) would have degree below M. Its sum over the binary cube
would vanish, and the zero parameter contributes zero. This
contradicts the required one. The subfield has binary codimension
\(M-s\), so the product of \(1+L_i(b)\) over independent linear
equations \(L_i(b)=0\) defining it attains the bound. The complement
has the same degree. In a circuit with free linear operations and
two-input multiplications the exact minimum nonlinear depth is
\(\lceil\log_2(M-s)\rceil\), by degree doubling and a balanced product.

### The actual filter excluding multiples of three

For odd k write \(b=x^3\), a bijection on both fields. The
[trace criterion](grid_igusa_witt.md) for \(3\nmid t_M(b)\)
is \({\rm Tr}(x)=1\) with absolute binary trace. The first nonzero
filtered source moment is at \(i=(D-1)/2\) by the
[sphere moments](grid_sphere_sections.md). It stays there because
k is odd, and odd powering preserves the condition modulo three.
The raw filtered M sum starts at \((M-1)/2\).
The receiver \({\rm Tr}(x) f_i(x^3)\) has degree at most
\(1+2i=D\) and vanishes at zero. The same proof gives the **exact
minimum \(M-D\)** in the cubic variable x for \(k>1\).
The subfield indicator in x reaches it.

### Cost at the original strip

The two offset classes in the [degree precision calculation](grid_sphere_degreezoom.md#the-binary-precision-cost)
need moment index at least \(2^{r-1+a}\) after a power k.
Even granting every moment through M requires \(Dh\ge2^{r-1}\).
At \(D=332192839,\ r=166096393\), this forces
\(M-s=2^a(Dh-D)>2^{r-2+a}\), giving depth at least
\(166096392+a\). This counts nonlinear layers for a common
pointwise filter that reproduces the indicated actual moment.
It leaves open methods evaluating an isolated different moment
or summing the aggregate by another identity.

## A sparse alternative

There is an exact minimum support when a univariate polynomial
weight must work for **all** Frobenius-invariant functions F.
Write \(n=Dh,\ m=(2^n-1)/(2^D-1)\). Under doubling modulo m,
choose one representative j per orbit. The minimum number of terms is
\[
   \frac1n\sum_{i=0}^{n-1}\gcd(m,2^i-1).
\]
An attaining polynomial is
\[
 H_*(b)=\sum_j \left(b^{(2^M-1)/(2^n-1)}\right)^{j(2^D-1)}.
\]

To see the lower bound, restrict a proposed weight to degree n
and reduce exponents modulo \(2^n-1\). Every absolute Frobenius
orbit there has odd size, so testing F on each orbit requires
\(\sum_{i=0}^{n-1}H(b^{2^i})\) to equal the pointwise indicator
of the degree-D subfield there. Its reduced polynomial is
\(\sum_{j=0}^{m-1} b^{j(2^D-1)}\), by geometric summation.
Thus each orbit on those exponents needs a term. Burnside counting
gives the formula. Taking one term per orbit works because the
repetition counts are odd. The outer norm in \(H_*\) restricts to
a Frobenius power in degree n, and on any orbit outside that field
its values repeat with even multiplicity. This proves attainment.

The replay formed Kloosterman sums by cyclic convolution and
verified the image and outside sets against independently computed
divisor-pair counts in **every** signed trace bin. It also checked
the first distinguishing moment and its degree by binary Möbius
transformation, including the cubic receiver in the odd extensions.

| Source D | Lift k | Indicator terms at odd degree | Sparse terms | Minimum Boolean degree | Marked image labels | Marked outside labels |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 73 | 9 | 6 | 3 | 12 |
| 3 | 5 | 4,681 | 317 | 12 | 3 | 70 |
| 5 | 3 | 1,057 | 73 | 10 | 5 | 68 |
| 3 | 6 | 73 | 9 | 12 | 3 | 12 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_degreetrap.py
~~~
