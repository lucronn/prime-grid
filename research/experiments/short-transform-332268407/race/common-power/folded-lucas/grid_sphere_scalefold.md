# Isolating a signed residue by scaling a Pell form

The form \(2M^2v^2-x^2\), of discriminant \(8M^2\), selects either
initial [signed strip](grid_translate_family.md) by the residue of
x alone at \(M=2^{83048198}\). Primitive representation parity then
gives **prime-count parity**. The fundamental interval has length
\(2^{83048197}\) ordinary Pell steps.

There is a tradeoff for a direct enumeration using the centered
representative of each orbit. At every \(M=2^k,\ 2\le k\le524288\),
a primitive point from outside the strip has the same x residue
as a point inside. At every larger tested scale up to the sufficient
one, actual points on the strip have coordinates longer than
\(2^{524286}\) bits. Both constructions use known composites with
a factor seven. They concern individual terms before screening.
Sieve-aware sums, compressed coordinates and cancellation of several
terms remain open. [Executable replay](grid_sphere_scalefold.py)

## One coordinate as a filter

Write \(T=2^r,\ K=2^bT,\ H=4T=2^h\), with
\(r=166096393,\ b=27\). Use all signed \(z=1\bmod4,\ 3\nmid z\)
with \(n_z=2K^2-z^2>0\). The two targets are \(z=1+cT\bmod H\)
for \(c=1,3\). First take \(2\le k\le r+b\) and \(M=2^k\).

As in the [primitive norm count](grid_record_phasepair.md), use
\(\alpha=x+y\sqrt2\) with
\[
             2y^2-x^2=n_z,\qquad \gcd(x,y)=1,\qquad
             y>0,\qquad x-y=1\bmod4 .
\]
Every prime divisor of \(n_z\) splits in the norm-Euclidean ring
\(\mathbf Z[\sqrt2]\). A primitive point chooses an entire prime
power on one conjugate side. The signs above identify conjugates,
and are preserved by the norm-one unit \(\epsilon=3+2\sqrt2\).
There are \(2^{\omega(n_z)-1}\) orbits. At either target this is odd
exactly at primes, since [proper powers are excluded](grid_sphere_formprobe.md#two-counts-on-one-graph).

Write \(\epsilon^t=a_t+b_t\sqrt2\). The values \(b_t\bmod M\)
run through all even residues once per period \(P=M/2\). Indeed
\(\nu_2(b_t)=1+\nu_2(t)\) for \(t\ne0\) by doubling and the odd
case modulo four. Differences at the same parity use
\(b_t-b_u=2a_{(t+u)/2}b_{(t-u)/2}\). Opposite parities differ
modulo four. To see the same permutation for the ordinate of
\(\alpha\epsilon^t\), replace \(a_{(t+u)/2}\) in that identity by
the odd first coordinate of \(\alpha\epsilon^{(t+u)/2}\). The
opposite-parity argument still works since y is even and x is odd.

Consequently \(M\mid y\) selects one step per P, and setting \(y=Mv\)
retains the primitive count in the scaled form. Use
\[
 \lambda(\alpha)=\log_\epsilon(\alpha/\sqrt{n_z}),\qquad
                 -P/2\le\lambda(\alpha)<P/2
\]
for a single centered representative. Unit multiplication adds one
and \(-\bar\alpha\) negates this coordinate.

Since \(M\mid K\), every scaled solution satisfies
\[
      x^2-z^2=2(y^2-K^2)=0\bmod 2M^2,\qquad x=z=1\bmod4 .
\]
The sum \(x+z\) has valuation one. Thus **\(x=z\bmod M^2\)**.
Taking \(k=\lceil h/2\rceil=83048198\) gives the desired x-only
filter, independent of the choice of representative.

For this independence the threshold is sharp. With \(2k<h\),
the orbit of \(\gamma_z=z+K\sqrt2\) at steps 0 and P gives x
residues \(z\) and \(a_P z\bmod H\). The second differs because
\(\nu_2(a_P-1)=2k\) by \(a_P^2-2b_P^2=1\) and \(a_P=1\bmod4\).
Take an eligible target z and another eligible label
\(z'=a_P z\bmod H\) outside that target. Such a lift exists since
\(K/H=2^{25}\). Its step zero coincides with the second residue.
Thus a rule required to classify each point irrespective of unit
representative cannot recover the target from \(x\bmod H\).

## Two bits controlling the centered representatives

For a stronger check with a fixed representative use
\[
  \xi=\frac{11+6\sqrt2}{7}=\frac{3+\sqrt2}{3-\sqrt2},
  \qquad \xi\epsilon^t=\frac{A_t+B_t\sqrt2}{7}.
\]
Define the 2-adic units
\[
 L(d)=\sum_{i\ge0}\frac{2^i}{d^{2i+1}(2i+1)},\qquad
                s_*=-L(3)/L(1).
\]
Then
\[
                    \nu_2(B_t)=1+\nu_2(t-s_*).                 \tag{1}
\]
To verify (1), use the valuation with \(\nu_2(2)=1\) in
\(\mathbf Q_2(\sqrt2)\). Both \(\xi\) and
\(-\epsilon=(1+\sqrt2)/(1-\sqrt2)\) differ from one by valuation
\(3/2\). Their logarithms are \(2\sqrt2 L(3)\) and \(2\sqrt2 L(1)\)
by the odd terms in the logarithm expansion. For
\(u=\xi(-\epsilon)^t\) one has \(\nu_2(\log u)=\nu_2(u-1)\)
since the latter is greater than one. Its rational numerator is
\((-1)^t A_t=7\bmod4\) by the product formula for the coefficients.
Since \(A_t^2-2B_t^2=49\), the rational part of \(u-1\) has valuation
\(2\nu_2(B_t)\). The other part has valuation \(\nu_2(B_t)+1/2\)
and determines the sum. Comparing with the logarithm proves (1).
The coefficient \(B_t\) cannot vanish since \(\xi\) is positive and
strictly between 1 and \(\epsilon\).

The replay computes \(s_N=s_*\bmod 2^N\) for \(N=524288\).
Its high 32 bits are hexadecimal **b693bd0f**, giving
\[
            2^{N-2}<s_N<3\cdot2^{N-2}.                         \tag{2}
\]
Only N terms per series are needed. After factoring out \(1/d\)
their consecutive ratio is \(p_i/q_i=2(2i+1)/(d^2(2i+3))\).
For a block store the two products of numerators and denominators
and the sum of successive prefix products times the denominator,
starting with the empty prefix and excluding the full prefix.
Two blocks \((p,q,u),(a,b,v)\) combine to
\((pa,qb,ub+pv)\). The denominators are odd, so the final divisions
are invertible modulo \(2^N\). Direct powering also verified the
phase through 2,048 bits.

## A collision for each smaller scale

Take t to be the centered representative of \(s_*\bmod P\), using
\(-P/2\le t<P/2\). It is odd. Then \(M\mid B_t\) by (1).
For \(2\le k\le N\), (2) and \(|t|\le2^{N-2}\) force
\[
       k\le\nu_2(B_t)\le N,\qquad
       \nu_2(A_t+7)=2\nu_2(B_t)<r .
\]
Here \(A_t=1\bmod4\) because t is odd.

Choose either \(z_0=1+5T\) or \(z_0=1+3T\), both eligible. Choose
an outside z with
\[
 z=-7A_t^{-1}z_0\bmod H,\qquad z=4K\bmod7,\qquad
                  7\parallel n_z,\qquad 3\nmid z.
\]
The root \(4K\bmod7\) is simple and only one lift modulo 49 gives
a second seven. The Chinese remainder theorem gives
\(0<z<147H<K/4\). This z is 1 modulo four but differs from \(z_0\)
modulo T by the valuation of \(A_t+7\).

Now \(\gamma_z\xi\) is integral by \(z=4K\bmod7\). It is primitive
since \(7\parallel n_z\) and the transformation is invertible at
every other prime. Form
\[
      \alpha=-\overline{\gamma_z\xi\epsilon^t}.
\]
Its ordinate is divisible by M, its x-coordinate equals
\(-(A_t z+2B_t K)/7=z_0\bmod H\), and \(y>0\). To check centering,
\(0<\lambda(\gamma_z)<1/4\) since \(0<z<K/4\), and
\(1/2<\log_\epsilon\xi<2/3\) by squaring and cubing.
For \(k=2\) use \(t=-1\). For \(k\ge3\), t is odd and
\(|t|\le P/2-1\). In both cases
\(\left|t+\lambda(\gamma_z)+\log_\epsilon\xi\right|<P/2\).
Thus this outside primitive point shares the x residue of the
centered \(\gamma_{z_0}\). This rules out exact termwise membership
from that residue, including a nonlinear classifier of its bits.

## A coordinate size bound for larger scales

For \(N<k\le r+b\), the centered t equals \(s_N\bmod 2^N\) and
therefore \(|t|>2^{N-2}\). Use the actual target labels \(j=77,35\).
Here \(z=1+Tj\) is less than \(K/4\), \(z=4K\bmod7\) and \(n_z\)
is respectively 21 and 42 modulo 49. The same \(\alpha\) is integral,
primitive and centered with \(M\mid y\). Its absolute logarithmic
coordinate exceeds \(2^{N-2}\) since t is integral and the remaining
shift is between zero and one. In particular
\[
         y=\frac{\sqrt{n_z}}{2\sqrt2}
            \left(\epsilon^{\lambda(\alpha)}
                         +\epsilon^{-\lambda(\alpha)}\right).
\]
Since \(\epsilon>4\) and \(k\le r+b<2^{N-2}\), even \(v=y/M\)
has more than \(2^{N-2}\) binary digits. This example requires no
large coordinate construction. It restricts explicit enumeration
of every point before using the known factors.

## Checks

Across 3,258 eligible labels and 8,266 primitive points all projections
matched at the sufficient scale. In each pair the first entry uses
\(c=1\) and the second \(c=3\).

| \(r,b\) | Primitive counts | Prime counts | Primitive counts at \(k-1\) |
|---|---|---|---|
| 6, 2 | 4, 3 | 0, 1 | 3, 3 |
| 7, 2 | 5, 2 | 1, 2 | 3, 4 |
| 8, 3 | 9, 8 | 1, 2 | 7, 9 |
| 9, 3 | 9, 10 | 1, 0 | 11, 8 |

The smaller scale misassigned 15 incoming terms and gave two wrong
parities across the eight cells. A separate replay constructed 32
actual pairs of coincident residues at \(r=37,\ b=16\) and
\(2\le k\le17\). The full-size part uses the two bits in (2)
and small modular arithmetic. A single low-priority run took 2.51
CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_scalefold.py
~~~
