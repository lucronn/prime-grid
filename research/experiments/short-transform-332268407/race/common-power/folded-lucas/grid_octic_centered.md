# Centering the divisor frequencies on individual labels

The [29-sample count](grid_octic_frequency.md) uses a function on the product of a batch. Recenter the frequency separately for each label and **one positive real evaluation per label** gives the count and three moments by summation. This avoids the [cancellation across labels](grid_octic_frequency_noise.md). It introduces a separate ratio for every label.

The [replay](grid_octic_centered.py) started from the polynomial alone, borrowing the viewer's possible divisor positions. It found all five prime inputs on a 14-label control. Direct primality tests were much faster. Even with the new screen the position loop below has at least \(2^{40960}\) possible entries at full size.

## A stable evaluation

For \(N=N_v,\ \ell=\log_2 N,\ z=\ell+\delta,\ \delta=2^{-116}\), put
\[
 f_N(z)=\sum_{d\mid N}\cos\!\left(\frac{\pi(\ell/2-\log_2d)}{z}\right),
 \qquad q_N=\delta\,f'_N(z)/f_N(z).
\]
A divisor and its complement contribute equally. For \(d\le\sqrt N\) and \(x=\log_2d\), evaluate the mass and derivative as
\[
 \sin\!\left(\frac{\pi(x+\delta/2)}z\right),\qquad
 \frac{\pi(\ell/2-x)}{z^2}\cos\!\left(\frac{\pi(x+\delta/2)}z\right).
\]
These terms are nonnegative, including the endpoint \(d=1\). This form keeps the tiny endpoint explicit.

For a prime only the endpoints occur. With \(u=\pi\delta/(2z)\) the score is \((\ell/z)u\cot u\). Since \(\cos u\le u\cot u\le1\), its difference from one is at most \(\delta/z+u^2/2<3\delta\). For a composite each proper divisor contributes at least \(2/z\) to the mass by the sine chord bound. Each derivative term is at most \(\pi/(2z)\). With \(\tau\ge3\) divisors,
\[
 0\le q_N\le\frac{\pi\delta\,\tau}{4(\tau-2)}<3\delta .
\]
Thus \(\sum_v v^j q_{N_v}\) rounds to the prime-label moment for \(0\le j\le3\). On the [eight-layer survivors](grid_octic_layers.md), the error is below \(5504563\cdot2^{87}\cdot3\delta<1/16\), before numerical roundoff. The proof uses all positive divisors, including composite ones.

## Shared scan without supplied divisors

Take \(t=-94,-80,\ldots,88\) with step 14. These are the inputs \(t=4\bmod14\) for which \(\sqrt{F(t)}\) fits in the viewer. The largest integer square-root bound is 418,199,685. All the values are 1 modulo 48 and 5 modulo 7, so there is no middle square divisor. Every divisor is 1 or 7 modulo 48 because these classes are closed under multiplication.

The viewer's two-row diagonal supplies all permissible primes. Generate their products in nondecreasing factor order, allowing repeated factors. For \(d=48a+r\), the complementary factor is \(48b+r\) because \(r^2=1\bmod48\). For all labels with \(d^2<N\), the membership test is
\[
 \frac{N-1}{48}\equiv\frac{rd-1}{48}\pmod d.
\]
The right side and list of possible positions are shared across labels. The left side requires one comparison per in-range label. This scan discovers divisors in the process of computing the sums.

The replay visited 3,210,987 distinct positions above one and made 10,767,978 label comparisons. It obtained 31 lower divisors including the 14 endpoints. With 160-bit ball arithmetic the first four rounded moments in \(t\) were **5, −50, 13,436 and −755,288**. The prime inputs were **−94, −38, 4, 32 and 46**. Independent FLINT checks of primality and all divisor lists agreed. The largest composite score was below \(1.60\cdot10^{-36}\). One run used 0.63 Python CPU seconds plus Node time. FLINT primality decisions took about 27 microseconds on these inputs.

## Why the direct scan stops here

The replay verified 4,096 permissible primes above 4,278,059,520 through 4,278,783,079, all below \(2^{33}\). Assigning each an exponent from zero through 1,023 produces \(2^{40960}\) distinct possible positions including one. Even the largest such product has fewer than \(33\cdot4096\cdot1023+1\) bits, below the square root of every full-size candidate. Every position survives the restriction on allowed prime divisors. This lower bound applies to scanning all such products. A faster evaluation would need to skip or combine them.

~~~sh
python -B grid_octic_centered.py
~~~
