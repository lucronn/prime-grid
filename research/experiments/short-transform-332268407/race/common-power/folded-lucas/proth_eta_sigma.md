# A shared 64-bit divisor-sum comparison

For the [5,826,647 clean labels](proth_eta.md), compute one coefficient
of a fixed level-two Eisenstein series per label. Every prime passes.
The chance that **any** composite survives a fresh, uniformly random
64-bit prime modulus is below **0.0204%**. This bound includes repeated
factors. The [replay](proth_eta_sigma.py) generated the entire list of
comparison targets in about 1.5 CPU seconds. The expensive side of the
comparison, the divisor sums themselves, remains open at prize size.

## Three equivalent series

Take \(m=332192807\), \(n_t=1+2^m(2+3t)\), \(0\le t<2^{26}\).
For a single prime \(P\) sampled after fixing the list, keep a label if
\[
       \sigma_1(n_t)=\sum_{d\mid n_t}d\equiv n_t+1\pmod P.
\]
Write \(E_2(q)=1-24\sum_{n\ge1}\sigma_1(n)q^n\) and
\(G(q)=2E_2(q^2)-E_2(q)\), a weight-two modular form on
\(\Gamma_0(2)\). Then
\[
 \frac{G(q)-1}{24}=\sum_{d\ge1,\ d\ {\rm odd}}d\frac{q^d}{1-q^d}.
\]
Indeed, the second term in \(\sigma_1(n)-2\sigma_1(n/2)\) removes
the even divisors. All targets are odd. The series coefficients
require only the weight \(d\), independent of the random modulus.

Put \(\theta(q)=\sum_{x\in\mathbb Z}q^{x^2}\) and
\(T(q)=\sum_{x\ge0}q^{x(x+1)/2}\). For odd \(n\),
\[
 \sigma_1(n)=\tfrac18[q^n]\theta(q)^4
             =[q^{(n-1)/2}]T(q)^4.
\]
Jacobi's four-square theorem gives \(r_4(n)=8\sigma_1(n)\) and
\(r_4(4n)=24\sigma_1(n)\). The representations of \(4n\) have all
coordinates even or all odd by reduction modulo four. Removing the
even ones leaves \(16\sigma_1(n)\). Dividing by 16 for signs and using
\((2x+1)^2=8x(x+1)/2+1\) gives the second identity.

## Collision bound on the fixed list

Every composite \(n\) has
\[
 0< D_n=\sigma_1(n)-n-1<n(1+\log n)<2^{332192864}.
\]
The middle inequality follows by summing \(n/d\) over all integers
through \(n\). The last uses \(n<2^{332192835}\) and
\(1+332192835\log 2<2^{29}\).

Sample a uniform prime from \([2^{b-1},2^b)\) by rejection of
uniform odd draws. The product of \(k\) distinct primes in the
interval exceeds \(2^{k(b-1)}\). At most
\(\lfloor332192863/(b-1)\rfloor\) such primes divide any \(D_n\).
For \(x=2^b\), a lower bound for the number of available primes is
\[
      x/\log x-1.25506(x/2)/\log(x/2).
\]
Summing the individual failure bounds works even though the same
prime is used throughout the list.
[Rosser and Schoenfeld, Corollary 1](https://doi.org/10.1215/ijm/1255631807)

| Bits | Maximum bad primes per composite | Prime count exceeds | Whole-list risk below |
|---:|---:|---:|---:|
| 56 | 6,039,870 | 670,264,293,783,441 | 5.251% |
| 58 | 5,827,944 | 2,591,477,134,833,371 | 1.311% |
| 64 | 5,272,902 | 150,741,671,949,214,516 | 0.0204% |

The [clean-label density and joint assumptions](proth_eta.md) through
order 12 give a probability above 0.58028 of at least one clean prime
by the [Bonferroni calculation](proth_eta_probes.md). Subtracting the
64-bit bound gives a **modeled** probability above 58.007% that a
prime occurs and every survivor is prime. This projection requires
correct coefficient extraction. For one 365-day year with 1,000
setup seconds and two [projected proof slots](proth_root_budget.md)
of 2,256,001 seconds, selection has \(27022998/5826647\approx4.63783\)
seconds per candidate including overhead. A 4.5-second average would cost
30,732,913.5 seconds total. Final certification uses the base-three
Proth congruence and an independent check.

## An obstruction to fixed-width digit recurrences

The triangular index is \(2^{m-1}(2+3t)\). Thus for
\(U_2(\sum c_j q^j)=\sum c_{2j}q^j\) the desired values are the
coefficients at \(2+3t\) of \(U_2^{m-1}T^4\). Repeated applications of
\(U_2\) would be attractive if they stayed in a small linear space.
In fact the following rows are linearly independent over \(\mathbb F_P\)
for every odd \(a\) from 1 through \(m\), with unbounded \(t\ge0\).
\[
 F_a(t)=\sigma_1(1+2^a(2+3t))\bmod P.
\]

To isolate row \(a\), choose distinct primes \(q_c\equiv-1\bmod P\)
for every other row \(c\), each larger than \(P,3\) and
\(\lvert 2^a-2^c\rvert\). Dirichlet's theorem supplies such primes.
Choose \(t\) by CRT so that
\[
 2+3t\equiv0\pmod P,\qquad
 1+2^c(2+3t)\equiv q_c\pmod{q_c^2}\quad(c\ne a).
\]
Every other row now vanishes by multiplicativity since its input has
\(q_c\) exactly once. The selected input is 1 modulo \(P\), a unit
modulo 6 and congruent to \(1-2^a/2^c\ne0\bmod q_c\). As \(t\) runs
through the CRT progression, that input runs through a reduced
arithmetic progression. Dirichlet's theorem supplies a prime in it.
Its row value is 2. This isolates each row, proving independence.

The same proof works for the Boolean pass flags because the imposed
condition \(2+3t\equiv0\bmod P\) makes every right side 2. A linear
state space spanning all these sections for arbitrary upper digits
therefore needs at least **166,096,404 dimensions**. This bound concerns
all depths and unbounded upper digits. The actual task uses one depth
and only 26 label bits.

For fixed \(m\) and unbounded upper digits there is a related bound.
All \(2^d\) rows \(t\mapsto F_m(2^d t+j)\) for \(0\le j<2^d\) are
independent. In the same construction take \(q_c>2^d\) and use the
differences \(3\cdot2^m(j-c)\) of the row inputs. Choose the selected
input to be 1 modulo \(P\). This gives the isolating value 2 for
the divisor sum. The replay found rank 64 on just the first 64 upper
indices for \(d=6\) and \(m=3,7,13\). The first 32 odd exponents
on the first 32 labels gave rank 32.

Dense expansion is also prohibitive. Even the triangular seed through
the smallest full-family index \(2^{332192807}\) has at least
\(2^{166096404}\) nonzero positions. A practical method would have to
exploit the finite, sparse set of requested indices or another structure.

## Reproducible controls

The fixed replay prime \(P=15605926965467053921\) comes from Python
Random(20261217) with uniform odd 64-bit proposals and FLINT primality
checks. The risk bound above applies to a fresh uniform prime. The
three series matched full factorizations at all 10,000 inputs
\(24k+17\) for \(0\le k<10000\). All 2,657 primes passed and all
7,343 composites failed. A deliberate collision outside the batch
uses primes \(a=2^{28}+3\), \(b=126P-a\). Their product is 17 modulo
24 and \(D_{ab}=a+b=126P\).

At prize size the known right sides equal
\[
 7211886643430031312+10817829965145046965\,t\bmod P.
\]
The replay verifies the [trial mask](proth_eta.md), removes 517
exceptional labels, streams 46,613,176 bytes of residues in ascending
label order as little-endian unsigned 64-bit words and checks their sum
modulo \(P\) against the sum of the labels. The sum is
12529579052368739553. The SHA-256 digest is
1837a4db14ac577a6aabb610d502546467564075d6867f8a333b9c39ed913ff9.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_sigma.py
~~~
