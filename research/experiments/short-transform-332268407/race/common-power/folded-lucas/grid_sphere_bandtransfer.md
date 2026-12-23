# Moving a whole screened band to new 100-million-digit candidates

A single displacement transfers the trial screen through **33,554,432**
to all **12,266,645** positions in the [current list](grid_sphere_orbitsigns.md).
The translated values still admit a deterministic Lucas proof. Building
the odd primorial for the displacement took 0.33 CPU seconds on one
low-priority thread. The transfer supplies trial survivors. Its use of
the earlier screen saves no modular squarings in a full primality test.
[Replay](grid_sphere_bandtransfer.py)

The [horizontal ambiguity](grid_sphere_pellbinary.md) also persists
through the **full trial cutoff of 759,250,124** for an arbitrary
fixed list of one million shifts. The construction below proves that
the required surviving labels exist via a simultaneous count. It leaves
their individual primality unresolved.

## Explicit displacements

Keep the [sphere](grid_translate_family.md)
\(R=166096393,\ B=27,\ K=2^{R+B},\ T=2^R,\ J=189812531\).
Write \(z=1+Tj,\ n=2K^2-z^2\) for one of the current labels j.
Put
\[
 e_0=\left\lceil(2(R+B)+2)/3\right\rceil=110730948,\qquad
 P_0=\frac12\prod_{p\le 2^{25}}p .
\]
The product includes two exactly once. Its odd part \(P_0\) has
48,402,919 bits. Take **any** integer \(0<u<2^{6962522}\) and set
\[
 \delta=2^{e_0}P_0u,\qquad z'=z-\delta,\qquad n'=2K^2-(z')^2.
\]
For every prime through \(2^{25}\), \(n'=n\bmod p\). Every eligible
array entry therefore survives at the new offset. All values across
positions and displacements are distinct. Equality of squares would
force the same signed root since each is 1 modulo four. The displacements
are smaller than \(T/16\), whereas the original signed roots are
spaced by at least T.

More generally require \(0<\delta<T/16,\ 3\mid\delta\) and
\(e=v_2(\delta)\ge e_0\). Put \(b'=R+B-e,\ j'=(z'-1)/2^e\).
Then \(j'\) is odd, \(e\ge2b'+2\), and \(3\nmid z'\).
The size follows from
\[
  |z'|/T<J+1/16,\qquad 2^{55}-(J+1/16)^2>2^{26},\qquad
  n'>2^{332192812}>10^{100000000}.
\]
The [Lucas criterion](grid_sphere_lucas.md) applies with parameters
\((e,b',j')\). Its cost is bounded by
\(2e-1+2((2b'+1)+(b'+1)-2)\le553654727\)
modular products, versus at most 332,192,945 on the original strip.
The bound uses \(b'\le55365472\). For the explicit primorial
displacements there is also a lower bound for this implementation.
Since \(|j|\ge1\), the bit length of \(|j'|\) is at least \(R-e\).
The size bound on \(n'\) makes the bit length of
\(2^{2b'+1}-(j')^2\) at least \(2(R-e)+27\), as
\((z')^2=(2^e j')^2+2^{e+1}j'+1\) and the margin above
\(2^{26}T^2\) exceeds \(T^2\). The ladder therefore uses at least
\(6R-4e+49\) products. With \(e\le e_0+6962521\), that is
**525,804,531 products or more**. This exceeds the original
upper bound by over 58%. Generating more bands does not improve
the cost of primality testing with this ladder.

## Tests and an exact limit on reuse

I constructed \(P_0\), read the saved list, and checked 40 modular
identities for displacements with \(u=1\) on full-size indices.
The first split prime above the cutoff is **33,554,473**. At
\(j=-189812517\) the original n has remainder 17,840,556 there.
For \(u=35526165\) the new value has remainder zero. The lower
screen transfers perfectly while this higher prime rejects the new value.

A separate, reduced test used \(R=70,B=5\) and 16 displacements
given by subset sums of \(357\cdot2^{51+i}\), \(0\le i<4\),
where \(357=3\cdot7\cdot17\). Among 496 distinct numbers, all
factor masks through 17 agreed with their sources. There were
320 survivors through 17 and 201 through 180. The Lucas proof
and FLINT agreed on all labels, including 14 primes. Direct unit
steps also gave 124 matching pairs of integer histograms.

## Preserving the full screen over many bands

The following construction concerns existence and information in
horizontal counts. No large displaced array needs to be materialized.
Take any one of the four odd classes of j modulo eight. The actual
ordered survivor arrays give the following sizes.

| j mod 8 | 1 | 3 | 5 | 7 |
|---|---:|---:|---:|---:|
| Screened positions | 3,066,149 | 3,067,352 | 3,068,597 | 3,064,547 |

Keep \(M=3000000\) of them, including a chosen target if required.
Let \(Z=4J\), \(Y=\lfloor2^{30}/22\rfloor=48806446\),
and set
\[
 L=3\prod_{\substack{p\le Y\\p=1,7\bmod8}}p .
\]
The 1,466,609 primes in the product give \(L<2^{38131836}\).
For \(0\le i<\ell\le1000000\), choose independently
\[
  \delta_i=2^{e_0+i} L(1+2U_i),\qquad
  U_i\text{ uniform in }[0,2^{16000000})\cap\mathbb Z .
\]
All subset sums are distinct by their successive binary valuations.
The sum of all displacements is less than \(2^{165862785}<T/16\).
For each nonempty subset S write \(\delta_S=\sum_{i\in S}\delta_i\).
The previous size and Lucas arguments apply to every translated
value. All M positions pass the screen through Y, since a divisor of
\(2K^2-(z-\delta_S)^2\) other than two must have two as a quadratic
residue.

### A simultaneous probability bound

Fix a nonempty S. For each split prime \(Y<p\le Z\) let \(X_p\)
be half the number of positions struck by p. Because j is fixed
modulo eight and \(2J/8<Y\), all its M residues modulo p are distinct.
There are two possible roots, so \(0\le X_p\le1\). For a uniform
shift modulo p, its expectation is \(M/p\).

For any set A of \(d=530000\) distinct such primes, condition on
all the random integers except one with index in S. The remaining
coefficient is a unit modulo every prime in A. The product of those
primes is smaller than \(2^{15900000}\). Each residue of this
product occurs with probability at most twice uniform, since the
remaining integer has \(2^{16000000}\) choices. By the Chinese
remainder theorem
\[
    \mathbb E\prod_{p\in A}X_p\le 2\prod_{p\in A}M/p .
\]
Only this finite-order estimate is required.

Write \(\pi_+(x)\) for the number of primes equal to 1 or 7
modulo eight through x. The replay computes it at the distinct
quotients of \(2^{30}\) and Z. It starts from the counts of odd
integers above one in each quadratic sign, then deletes multiples
in descending endpoint order. Multiplication by a prime of negative
sign interchanges the two counts. An independent character-sum
sieve agreed at Y, \(2^{29}\) and Z. With \(v_i=\lfloor2^{30}/i\rfloor\)
the reciprocal sum is at most
\[
 \frac{\pi_+(Z)-\pi_+(v_2)}{v_2+1}
   +\sum_{i=2}^{21}\frac{\pi_+(v_i)-\pi_+(v_{i+1})}{v_{i+1}+1}
 =0.08010072223\ldots <0.081.
\]
Thus the expected degree-d elementary symmetric function in all
\(X_p\) is at most \(2\cdot243000^d/d!\).

If fewer than 200,000 positions survive, \(\sum_pX_p\ge1400000\).
The degree-d elementary symmetric function is then at least
\(\binom{1400000}{d}\). To see this, reduce the sum to the integer
threshold and move mass between any two fractional coordinates
until one reaches zero or one. Concentrating their mass decreases
their product, with all the other terms fixed or nonincreasing.
Continuing gives a zero-one vector.

Markov's inequality now bounds the probability of this failure by
\[
 \frac{2\cdot243000^d}{1400000\cdots(1400000-d+1)}
 \le 2\left(\frac{243000^2}{1135000\cdot870000}\right)^{265000}
 < 2^{-1059999}.
\]
The denominator bound splits the falling product into two equal
halves. A union bound over all nonempty subsets gives failure
probability below \(2^{-59999}\). Hence there is a choice of
displacements for which every band simultaneously has at least
200,000 positions passing the full trial screen. The probability
is over the random displacements and makes no assumptions about
prime density or independence of primality.

### Consequence for shifted histograms

Use \(H=8T,\ q=2^{83048197}\) and the slopes \(u_v\) of the
[binary displacement construction](grid_sphere_pellbinary.md).
For each requested shift \(i_j\), choose a common t avoiding
\(-i_j\bmod2^{20}\) for every j. Solve
\(8q u_{t+i_j}d_j=\delta_j\bmod H\). The coefficient has valuation
at most \(83048197+3+19\), below \(e_0\).

For each S select any passing position in that band and start its
point at phase \(t+q\sum_{j\in S}d_j\). Its signed root modulo H
equals \(c-\delta_S\), with the same c for all positions because
the source j is fixed modulo eight. Toggling j cancels its
displacement at shift \(i_j\), since \(8qc=8q\bmod H\) and
\((8q)^2=0\bmod H\). The two halves have identical horizontal
histograms at every requested shift, while only the empty subset
lies on the original strip. All chosen labels satisfy the size,
screening and proof-form conditions. Each has a known primitive
orbit regardless of primality. This ambiguity concerns arbitrary
subcollections with independently chosen phases. Computing the
full arithmetic count can use constraints beyond these observations.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_bandtransfer.py
~~~
