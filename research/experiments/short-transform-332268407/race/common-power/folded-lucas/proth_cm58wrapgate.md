# Encoding twelve prime positions in one denominator degree

For any subset of the [pairwise coprime survivors](proth_cm58wrappartition.md),
one integer determines the prime count. At most twelve primes also
give all their indices. The integer is the degree of the reduced
denominator of a binary series defined by one product GCD per
coefficient. Computing this degree cheaply remains open.
[Replay](proth_cm58wrapgate.py)

## One series with prescribed pole multiplicities

For \(n_i=1+k_i2^M\) use any odd \(t\ge1\). Work over
\(\mathbf F_2\). Put
\[
 f_i(m)=[\gcd(m,n_i^t)\equiv1\bmod3],\qquad
 F_i(X)=\sum_{m\ge0} f_i(m)X^m .
\]
By the [GCD expansion](proth_cm58wrapprefixrank.md), \(F_i\)
is \(1/(1+X)\) plus the prime-power terms there with each
exponent multiplied by \(t\). The pole at one cancels since
\(n_i^t\equiv2\bmod3\). Every remaining pole is simple and of
order dividing \(n_i^t\) as a root of unity. Different labels
have disjoint pole sets. The reduced denominator degree is
\[
    r_i=\sum_{p^e\parallel n_i,\ p\equiv2\bmod3}
              \sum_{j=te,te-2,\ldots>0}(p-1)p^{j-1}.
\]
For a prime this is \((n_i^{t+1}-1)/(n_i+1)\). For a composite,
split into two coprime factors above \(B=402656251\) as in the
prefix method. Then \(r_i<2 n_i^t/B^t\).

Choose arbitrary positive integer multiplicities \(u_i\).
At coefficient \(m\), select the indices
\(I_m=\{i:m\mathbin{\&}(u_i-1)=0\}\). Form
\[
 A(X)=\sum_{m\ge0}X^m\left(
 |I_m|+[\gcd(m,(\prod_{i\in I_m} n_i)^t)\equiv2\bmod3]\right).
\]
This is the sum of \(f_i(m)\) over the selected indices, since
the selected GCDs multiply. Its denominator degree is exactly
\[
                         D=\sum_i u_i r_i .
\]
Indeed Lucas's theorem equates the selection bit to
\(\binom{m+u_i-1}{u_i-1}\bmod2\). For a geometric term
\(1/(1-zX)\) multiplying each coefficient by this bit produces
\(1/(1-zX)^{u_i}\) by the negative binomial identity.
All partial fractions of \(F_i\) have simple poles and no
polynomial part. Thus each pole survives with multiplicity
\(u_i\), and disjointness prevents inter-label cancellation.

## Reading the indices

Take \(t=15,\ L=976,\ P=67108879\) prime,
\(k_i=29(3073+6i)^2<2^{63}\), and
\[
 w_i=1+2^{24}\sum_{j=1}^{12}(i^j\bmod P)\,2^{30(j-1)},\qquad
 u_i=\left\lfloor 2^L w_i/k_i^{15}\right\rfloor .
\]
Then
\[
          \operatorname{round}(D/2^{15M+L})=\sum_{n_i\ {\rm prime}}w_i.
\]
To see this, the population is less than \(2^{24}\) and every
weight is less than \(2^{384}\). On primes, replacing \(r_i\)
by \((n_i-1)^{15}\) changes the normalized sum by at most
\(2^{408}( (1+2^{-M})^{15}-1)<2^{413-M}\), using
\((n_i-1)^{15}\le r_i<n_i^{15}\). The total rounding loss
from the floors when using \((n_i-1)^{15}\) is less than
\(2^{24+945-976}=2^{-7}\). All composites together contribute
less than \(2^{24+384+2-28\cdot15}=2^{-10}\) because
\(B>2^{28}\). These bounds apply at \(M=332192807\).

Read the low 24 bits to count primes. Up to twelve primes give
the sums of powers in 30-bit fields without carries because
\(12(P-1)<2^{30}\). Apply Newton's identities modulo \(P\)
and recover the roots of the monic polynomial as indices.
For more than twelve, subdivide and use the same rule. Any
proposed prize label still needs a direct primality proof and
independent verification.

## Checks and remaining cost

The replay reduced 54 binary fractions by polynomial GCD and
checked 55,296 individual coefficients against the single-product
formula. At \(t=3\), the pairs \((n_i,u_i)=(11,3),(17,2),(35,1)\)
gave degree 13,044. The set \((5,2),(11,1),(17,3)\) gave 15,348.

At the smaller exponent \(M=395\), the replay supplied complete
factorizations for 20 labels to evaluate the degree formula.
There were twelve primes and eight semiprimes with both factors
above \(B\). This test uses the exact calculated error at that
exponent. The very loose bound \(2^{413-M}\) above is specific
to the prize-scale estimate. The result had 7,284 bits, and the
normalized value exceeded the decoded integer by about
\(2.67\cdot10^{-12}\). The indices recovered were
54, 69, 353, 483, 770, 851, 910, 1120, 1164, 1253, 1844 and 1971.
Two hundred random subset replays also agreed. Independent
calculations reproduced the degree, decoded indices and the two
literal example degrees. SHA-256 of the minimal little-endian degree
was

~~~text
7f4a14489bdf75a4f20d498ad983bf41a11b851e5862fec5369bcce5859a912c
~~~

The obstacle is the degree evaluation. For any \(m>0\), strip
whole powers of \(n_i\) up to \(t\), writing \(m=n_i^e z\). When
\(e=t\) or \(\gcd(z,n_i)=1\), the local bit is \([e\text{ even}]\)
regardless of primality. Otherwise a proper factor is already
available from the GCD. In particular all products of raw labels
times \(B\)-smooth integers give just those predictable bits since
each survivor is coprime even to other raw labels. Sparse sampling
on those inputs supplies no prime signal. The full recurrence
would have at least \(2^{15M+976}-2^{15M+970}\) binary cells in a
linear shift register if the set included a prime, by the degree
bound. A successful method must extract the needed degree information
without expanding that register.

The replay used 0.63 internal CPU seconds on one low-priority
thread. Independent runs were additional. GPU and Colab use was zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapgate.py
~~~
