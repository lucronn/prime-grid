# One exponent for 6,723,555 Gaussian candidates

A single integer power supplies a primality witness simultaneously at
every prime in a family of **6,723,555 distinct numbers with 100,000,001
to 100,000,017 digits**. Each number avoids all primes through two
million by construction. One subsequent chain of squares and one gcd
would give the exact product of the prime labels.

The common modulus exceeds **69.69 decimal TB**. Splitting into batches
fitting 16 decimal GB and writing each full residue once per binary square
would require more than 9,205 T4-years at 320 GB/s. The full-size work
here counted the labels and checked the parameters. Complete power
evaluations cover 768 reduced labels. [Replay](grid_parallel_transfer.py)
· [Population sieve](grid_parallel_transfer.cpp)

## Why change the grid?

On the [original Gaussian grid](grid_parallel_shape.md) the odd factors
of \(N-1\) are \(h=Ru^2+2u+v^2\), where \(R=2^{166096406}\).
If the ratios \((2u+v^2)/u^2\) differ, the gcd of two h values divides
a nonzero cross difference of magnitude below \(2^{52}\). Sorting
the reduced ratios gave 1,048,418 singletons and 79 pairs, with no
larger class. At least \(k=116708-79\) distinct ratios remain among
the 116,708 survivors. Thus an exponent designed to include every
surviving h must have more than
\[
 k\cdot166096406-52\binom{k}{2}=19018000353062
\]
bits. This follows by multiplying the h values for distinct ratios and
dividing by all their pairwise gcds. It applies to explicit divisibility
by h. A fixed base can sometimes have smaller order.

## Constructing one ratio

Choose an odd L prime to three and an odd divisor d of L. Set
\[
 r=6d,\quad t=L/d,\quad H=12L=2rt,\quad
 w=t(r+1)^2,\quad u=Hw,\quad v=t(r^2-1).
\]
Then \(2u+v^2=w^2\), making the preceding ratio \(1/H^2\) for **every**
d. With \(m=160044210,\ R=2^m,\ W=1+RH^2\), put
\[
 A=1+Ru,\quad B=2^{m/2}v,\quad
 N_d=A^2+B^2=1+R W w^2 .
\]
Here \(w/L=36d+12+1/d\) increases strictly for integer \(d\ge1\), so
the labels are distinct.

Take \(L_0\) to be the product, for each prime \(5\le p\le65536\), of
the largest power of p below \(2^{30}\). Write
\[
 P=\prod_{5\le p\le2000000,\ p\ {\rm prime}}p,\quad
 L=P L_0,\qquad \Lambda=L L_0^2.
\]
Use \(1\le d<2^{27}\) coprime to six with both d and \(6d+1\)
dividing \(L_0\). As both are below \(2^{30}\), it suffices to check
that their prime factors are at most 65,536. For each label,
\[
 P\mid w,\qquad
 \frac{\Lambda}{w}=d\left(\frac{L_0}{6d+1}\right)^2
 \quad\text{is an odd integer}.
\]
Every \(N_d\) is 1 modulo P and 17 modulo 24. Its exact two-adic
valuation at \(N_d-1\) is m.

The bit lengths of \(P,L_0,L,\Lambda\) are 2,883,351, 142,744,
3,026,094 and 3,311,580. Write \(\ell=3026094\). From
\(49\le w/L<2^{33}\) one obtains
\[
 2^{2\ell+7}<u<2^{2\ell+37},\qquad
 w<2^{\ell+33},\qquad 2^{332192810}<N_d<2^{332192871}.
\]
The endpoint digit counts used the top bits of \(u^2\) in
\(N_d=2^{2m}u^2+2^m w^2+1\) with interval logarithms.

## Generating and checking the witness

Set \(s=110730957,\ Q=2^s,\ c=2^{m-s}\). The common powers are
\[
 D=W\Lambda^2,\qquad Z=3^{cD},\qquad
 Y=Z^{2^{s-2}}=3^{2^{m-2}D}.
\]
The bit lengths of D, the exponent of Z and the exponent of Y
are 172,719,563, 222,032,816 and 332,763,771. These follow directly
from \(D=\Lambda^2+R(H\Lambda)^2\) since the two blocks are disjoint.

At each prime label, 3 is a quadratic nonresidue and
\(Y=3^{((N_d-1)/4)(\Lambda/w)^2}\), so \(Y^2=-1\bmod N_d\).
The odd square correction is 1 modulo four. In fact the sign is
determined. Put \(\epsilon=1\) for \(t\equiv1\bmod3\) and
\(\epsilon=-1\) otherwise. The primary Gaussian prime \(A+iB\)
reduces to \(1+\epsilon i\bmod3\) since \(m/2\) is odd. By
[quartic reciprocity](grid_parallel_roottower.md#the-square-on-the-grid)
the quartic character of three is the Gaussian unit reducing to
\((1+\epsilon i)^2=-\epsilon i\bmod3\). As \(Bi=-A\bmod(A+iB)\),
we have \(BY=\epsilon A\bmod N_d\).

Even an arbitrary supplied Z with \(Z^{2^{s-1}}=-1\bmod N_d\)
proves primality. Indeed **no proper divisor greater than one can
be 1 modulo Q**. Otherwise both factors are 1 modulo Q, so
\[
 N_d=(1+Qa)(1+Qb),\qquad a+b+Qab=cw^2+Qc^2u^2 .
\]
Here \(cw^2<Q,\ c^2u^2+1<Q\) by the bit bounds and
\(2(m-s)+4\ell+75\le s\). Thus \(ab\le c^2u^2\) and
\(a+b\le ab+1<Q\). Comparing both digits gives
\[
 (a-b)^2=c^2v^2(v^2+4u),\qquad
 v^2+4u=t^2(r+1)^2(r^2+6r+1).
\]
But \((r+2)^2<r^2+6r+1<(r+3)^2\) for \(r\ge6\), a contradiction.
At any prime p dividing both \(N_d\) and \(Y^2+1\), the order of Z
modulo p is Q. Such a p must equal \(N_d\). Therefore, for any
subset of labels with lcm M,
\[
 \gcd(M,Y^2+1)=\prod_{d:\,N_d\ {\rm prime}}N_d .
\]
The power can be reduced modulo M from the start. Distinct prime
labels occur once and cannot divide any other label. This proof also
handles composites with common factors. For a single label, the
signed test \(\gcd(A,v)=1,\ BY=\epsilon A\bmod N_d\) is equivalent,
since the gcd makes B invertible.

## Cost of the shared power

Put \(C=R W L^2\). Each label satisfies \(d^2 N_d=d^2+C(6d+1)^4\).
For distinct d and e the common divisor of their labels divides the
nonzero integer
\[
 e^2(6d+1)^4-d^2(6e+1)^4 .
\]
It has magnitude below \(2^{175}\). Any k labels thus have log-base-two
lcm greater than \(332192810k-175\binom{k}{2}\). This already exceeds
4.43 TB for 110,000 labels.

For the full population, count multiplicities of prime powers in
the labels. A prime p dividing a label is above two million. It
cannot divide C because p is coprime to d. The displayed quartic
in d has at most four roots modulo p. If a power of p divides more
than four labels then \(p<2^{27}\), and it divides at most
\(4\lceil2^{27}/2000000\rceil=272\) labels. The highest such power
is below \(2^{175}\) by the pairwise bound. There are fewer than
\(2^{26}\) odd primes in this range. Thus the total contribution
of powers with multiplicity above four to the log of the product
is below \(175\cdot272\cdot2^{26}\). All other powers contribute
at most four times their contribution to the log of the lcm. It follows
that the log-base-two lcm exceeds
\[
 \frac{6723555\cdot332192810-175\cdot272\cdot2^{26}}4
 >557580561678287\ \text{bits}.
\]

For a 16 decimal GB limit, even 386 labels exceed capacity by the
pairwise bound. With groups of at most 385 the summed lcm widths
are at least \(6723555(332192810-175\cdot384/2)\) bits. This also
allows free regrouping at each step. At one full write per binary
square and 320 billion bytes per second, the producer alone would
take over 6,142 device-years, rising to 9,205 through Y. The lower
bounds use 365 days per year and omit reads, extra multiplications
and gcds. They apply to this explicit full-width representation.
Compressed or indirect extraction of the gcd requires separate
analysis. [T4 specifications](https://www.nvidia.com/en-us/data-center/tesla-t4/)

## Checks and interpretation

A segmented sieve stripped powers of each prime from 5 to 65,536
on the two progressions \(d=6j+1,6j+5\) and their respective
\(6d+1\). It counted 3,362,351 and 3,361,204 labels, with largest d
134,217,713. The count took 0.50 and 1.03 CPU seconds in two runs.
An independent sieve using the opposite set of primes matched all
87,381 eligible d below \(2^{18}\). Direct divisibility by \(L_0\)
matched 221 further positive and negative probes.

For complete reduced calculations use \(d=1,5,7\), \(L_0\) the
lcm of these d and their \(6d+1\), \(L=35L_0(6i+1)\) for
\(0\le i<256\), \(m=4\ell+42+4(i\bmod4)\) and
\(s=\lceil(2m+4\ell+27)/3\rceil\) with \(\ell\) the bit length of L.
The shared method, signed check and separate Euler powers all agreed
with FLINT on every label. There were 20 primes, 15 with positive sign
and 5 with negative sign. One group had two primes, 18 had one and
237 had none. Seven groups had a nontrivial gcd between labels.
The common calculation took 0.629 and 1.235 CPU seconds in two
runs, versus 0.332 and 0.569 for separate Euler powers. The shared
timing includes lcm and gcd. Both timings exclude generating the
candidate list and the independent controls.

The [earlier rough-number model](grid_parallel_sanity.md) applied
to all 6,723,555 labels gives 52.98% under the assumption of
independent candidates with ordinary odds after screening. This
extrapolation has no calibration for the fixed, highly correlated
family. The full-size work supplies a population and exact proof
criterion. It gives no evidence that a particular label is prime.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_transfer.py
~~~
