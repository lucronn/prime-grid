# A prime ceiling on low signed slices

## Protocol · 2026-12-19

Use the [finite walk](quadratic_line_radius_strip_singular_grid_cmspinwalk.md)
and [matrix phases](quadratic_line_radius_strip_singular_grid_cmspinpanels.md)
to upper-bound the fraction of words with no prime factor
of \(N\) up to \(Z=2^{22545000}\), on every prescribed
\(m\le K/16\) signed slice and fixed nonempty suffix of
at most 128 signs. Test the prediction \(2.04\cdot10^{-7}\)
at production height. Work first with all words, keeping
the content axes in the local count. An odd primitive
parity surviving the same sieve requires at least one such
word. The bound should also hold for every qualifying
prime label in the tree.

Use a Selberg square. Predict that its harmonic denominator
dominates the four-character sum of the
[divisor tail](quadratic_line_radius_strip_singular_grid_cmspintail.md)
after deleting inactive factors and collapsing all active
powers to one copy. Bound the three character series by
integer rounding and periodic tails. Compare with the
[single-label progression argument](quadratic_line_radius_strip_singular_grid_cmfinite.md)
on complete signed slices, and specialize that argument
to the much narrower actual TF40 and TF42 start intervals.
Keep the prime-moment assumptions separate.

Check the local shell counts directly at 7 and 17, then
23, 31 and 41. Test both power collapses through 4,096.
Check all subset weights of two small Selberg squares
and every low signed residue on the complete word and
integer-label sets at \(K=4,6,8\), then 10 and 12.
Test that every selected prime occurs once. Include
controls for using the primitive local law on the raw
population, using a two-root progression in place of
word counts, and dropping the condition at five. Reject
identities on first discrepancy. Use only tiny integers
and exponents for the production checks.

## Results and populations

Take \(K=166490646,\ H=2K+3\) and
\(N=2^H-z^2\), with \(z=1\bmod4,\ |z|<2^{H/2}\).
A complete signed slice specifies
\(z=5^y\bmod2^{m+2}\), \(2\le m\le\lfloor K/16\rfloor\).
The selection at five keeps \(z=0,\pm1\bmod5\).
The following are upper bounds for primes among the indicated
populations, including all qualifying primes.

| Population | Sieve cutoff, bits | Fraction below |
|---|---:|---:|
| Uniform raw words on a slice, any fixed suffix of 1–128 signs | 22,545,000 | \(2.04\cdot10^{-7}\) |
| Selected signed labels on a complete slice, via those words | 22,545,000 | \(2.41\cdot10^{-7}\) |
| Same selected labels, via the integer progression | 78,042,300 | \(7.12\cdot10^{-8}\) |
| One admitted slot over the actual TF40 starts | 1,376,600 | \(4.04\cdot10^{-6}\) |
| One admitted slot over the actual TF42 starts | 590,160 | \(9.42\cdot10^{-6}\) |

Each bound also applies to the fraction avoiding **all**
prime divisors up to the stated power of two. For primes
below the cutoff, the possible endpoint correction is
absorbed in rounding. The distinction between weights is
important. A represented composite may occupy several raw
words, while a selected prime occupies exactly one.

### Mapping words to selected primes

The [integer spin correspondence](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
identifies raw words with positive representations
\(2u^2+5v^2=N\) at the signed label. All represented
labels are selected since \(N\) is prime to five and
\(N=2u^2\bmod5\). Conversely at a selected prime \(N\),
\((-10/N)=1\) by \(N=7\bmod8\) and \((N/5)=-1\).
The primitive reduced positive forms of discriminant
\(-40\) are \([1,0,10]\) and \([2,0,5]\), by checking
leading coefficient at most three. A square root of
minus ten modulo \(N\) gives a form
\([N,2a,(a^2+10)/N]\) of this discriminant representing
\(N\). The principal class is impossible modulo five.
Thus there is a positive representation by the second
form. There is at most one, since the principal ideal of
\(2u+v\sqrt{-10}\) has norm \(2N\). There is one prime
ideal above two and two conjugate choices above \(N\).
Only the units \(\pm1\) and conjugation relate generators,
so the positive absolute coordinates are unique.

In particular the rough part of a primitive parity count
has at most as many nonzero labels as there are rough
raw words, even when some composite labels survive
parity. Here rough means having no prime divisor
through the stated cutoff.

## The local norm weights and the error after squaring

Only active primes \(p=\pm1\bmod8\) can divide \(N\),
because \(H\) is odd. Put
\(\epsilon_p=(-10/p)\). The signed finite shell has
\(p(p+\epsilon_p)\) states. At each of the two roots
of \(x^2=8\) its binary form
\(12u^2-8uv+3v^2\) must vanish. A split binary form
has \(2p-1\) zeros and an anisotropic one has only
the origin. Thus the local probabilities on raw words
under the uniform shell law are
\[
  g(p)=\begin{cases}
    (4p-2)/(p(p+1))&\epsilon_p=1,\\
    2/(p(p-1))&\epsilon_p=-1 .
  \end{cases}                                                 \tag{1}
\]
After excluding both content poles at that prime the
rates would be \(4/(p+2)\) and zero respectively.
Keeping the poles lets us bound primes without an
inversion of the primitive condition inside the sieve.

Write \(m_0=10405665,\ r_0=K-128=166490518\),
\(E=2^{(3m_0-r_0)/2}\). On a fixed suffix and slice,
for any squarefree active \(D\),
\[
   \left|\Pr(D\mid N)-g(D)\right|
            \le4E\,\sqrt{D\,2^{\omega(D)}} ,                  \tag{2}
\]
where \(g\) extends multiplicatively. Indeed the event
on the product of the separate antipodal quotients has
at most \(D\,2^{\omega(D)}\) points. The
[common-sign operator estimate](quadratic_line_radius_strip_singular_grid_cmspinmass.md)
charges the square root of that number times
\((2E+2(r_0+1)2^{-r_0/2})/(1-E)<4E\).
The fixed suffix permutes the states.

For cutoff \(Z=2^{22545000}\) put \(b(p)=g(p)/(1-g(p))\)
and \(G(Z)=\sum_{d\le Z}b(d)\), where the sum and
multiplicative extension use only squarefree active
integers. The [Selberg square](quadratic_line_radius_strip_singular_grid_cmbulk.md)
\[
 \left(\sum_{d\le Z,\ d\mid N}\lambda_d\right)^2,\qquad
 \lambda_d=\frac{\mu(d)}{G(Z)}\prod_{p\mid d}(1+b(p))
            \sum_{\substack{a\le Z/d\\(a,d)=1}}b(a),
\]
majorizes roughness. Its mean with all intersection
weights replaced by \(g([d,e])\) is \(1/G(Z)\) and
\(|\lambda_d|\le1\). Applying (2) to all pairs costs
at most
\[
  4E Z\left(\sum_{d\le Z}\tau(d)\right)^2
          \le 4E Z^3(1+\log Z)^2<2^{-1700}.                  \tag{3}
\]
Here \([d,e]\le Z^2\), and
\(2^{\omega([d,e])/2}\le\tau(d)\tau(e)\).
In bits, \((r_0-3m_0)/2-3\log_2 Z=1761.5\) and
\(1+\log Z<2^{24}\). The logarithm without a subscript
is natural. This calculation charges the full
intersection level \(Z^2=2^{45090000}\).

## A lower bound for the denominator

Use the nonnegative coefficients of
\[
 A=1*\chi_8*\chi_{-20}*\chi_{-40},
 \qquad S(Z)=\sum_{n\le Z}A(n)/n .
\]
The [local series](quadratic_line_radius_strip_singular_grid_cmspintail.md)
of \(A\) at \(1/p\) is \((1-1/p)^{-4}\) at active
split primes and \((1-1/p^2)^{-2}\) at active inert
primes. In both cases it is at most \(1+b(p)\).
For split primes the comparison follows from
\[
       (p+1)(p-1)^3-p^3(p-2)=2p-1>0 .
\]
For inert primes use \(2/[p(p-1)]>2/p^2\).
Therefore all positive powers of each active prime
can be collapsed to a single copy. Their total
coefficient with the harmonic weight is bounded by
\(b(p)\), and the integer being summed only decreases.

At inactive primes the factors are 2 at two,
\((1-5^{-2})^{-1}\) at five and
\((1-p^{-2})^{-2}\) elsewhere. Put
\[
   J=\frac{\pi^2}{8}\prod_{\substack{p\le100\\p=\pm1\bmod8}}
                       (1-p^{-2}).
\]
The product here is over primes. The odd zeta product
at two, after deleting just these active primes, still
includes all inactive odd factors. Consequently
\[
   S(Z)\le 2(24/25)J^2 G(Z)<2.759\,G(Z).                       \tag{4}
\]

### Explicit harmonic estimates

For the production cutoff here and the progression
cutoffs below the estimates needed are
\[
 \sum_{n\le Z} A(n)/n > .869\log Z,\qquad
 \sum_{n\le Z} (1*\chi_8)(n)/n > .623\log Z .                  \tag{5}
\]
To verify them use \(T=2^{112}\). The three character
partial sums have absolute bounds \(B_i=1,4,8\),
by periodicity. Direct summation to 65,520, a multiple
of all three periods, rounding each term down to a
multiple of \(2^{-48}\) and deducting \(B_i/65520\)
for the remainder, gives lower bounds on
\(L_i=\sum_{a\le T}\chi_i(a)/a\) of
\(.6232099,1.4048713,.9933062\), respectively.
They give \(\prod_i L_i>.8695\). All three are
less than two by the same rounding and remainder
estimate in the other direction.

In the convolution defining \(S(Z)\), restrict
the three character variables to \(a_i\le T\)
one at a time. Along a discarded interval above
\(T\), partial summation gives absolute cost at most
\(2B_i/T\) for each setting of the other variables.
Thus the total error is at most
\(26(1+\log Z)^3/T<2^{-30}\) for the word cutoff.
On the remaining box the unrestricted variable
has harmonic sum
\[
       \log Z+\gamma-\sum_i\log a_i
                +O(2T^3/Z),
\]
with absolute error at most \(2T^3/Z\) by integral
comparison. Even after multiplying by
\((1+\log T)^3\) this error is below \(2^{-30}\).
The weighted sum of \(\chi_i(a)\log a/a\) through
\(T\) has absolute value at most \(2B_i\) by partial
summation and the single maximum of \(\log t/t\).
The three log terms therefore cost at most
\(8\sum B_i=104\). This proves
\(S(Z)>.8695\log Z-105>.869\log Z\) at the
word cutoff. With just \(\chi_8\) the same derivation
gives \(>.6232\log Z-3>.623\log Z\) at each
progression cutoff. All uses of (5) are at these
specified cutoffs.

Equations (3)–(5) give the raw-word ceiling
\(2.759/(.869\log Z)+2^{-1700}<2.04\cdot10^{-7}\).
To pass to complete labels, take both suffixes
of length one and put \(X=2^{K-m}\). Together
they have at most \(1.0001X\) words at the target
by the scalar phase estimate. The selected labels
in the three residue classes modulo five number
\((3\sqrt2/5)X\) up to error three, hence more than
\(.848X\). This proves the second row of the table.
If \(N\) is itself prime but at most the cutoff,
the interval near either end for \(z\) has length
below one, since \(Z<2^{H/2}\). At most two
extra words or labels need be counted, far below
the slack in the displayed bounds.

## A progression control at two resolutions

On the complete selected label set the three progressions
each have slope a unit at every active prime. On the
[actual starts](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
a single admitted slot \(j\) has
\[
    z=1+(27+90v)2^{K-W-1}+j2^{K-a-1},\qquad
    0\le v<2^{W-75}.
\]
Its slope is also a unit at all active primes,
and all its \(N\)'s exceed the cutoffs. In either
case the complete root rate is \(g_0(p)=2/p\),
unweighted by the number of representations. The
floor error in count at \(D\) is at most
\(b_0\,2^{\omega(D)}\), with \(b_0=3\) or 1
progressions respectively.

For this comparison the Selberg denominator \(G_0\)
uses \(2/(p-2)\). It dominates the positive active
prime-power contribution \((1-1/p)^{-2}-1\) of
\(1*\chi_8\). Removing the inactive factors costs
at most \(2J<2.398\). Thus the
[progression sieve](quadratic_line_radius_strip_singular_grid_cmfinite.md)
gives an upper bound
\[
 \frac{2.398}{.623\log Z_0}
       +\frac{b_0 Z_0^2(1+\log Z_0)^2}{\#\text{labels}} .
\]
Taking \(\log_2 Z_0=78042300,1376600,590160\)
in the last three rows of the table gives a second
term below \(2^{-200}\) in each case. The complete
slice again has at most two extra endpoint primes.

The [provisional prime rate](quadratic_line_radius_strip_singular_grid_cmlength.md)
\(3.7003/(H\log2)\) is about \(1.6032\cdot10^{-8}\).
The direct complete-slice ceiling is about 4.44
times that rate, while the fixed-slot bounds over
the actual starts are about 252 and 588 times it.
The word estimate also applies within a specified
suffix, where the labels need not form a progression.
The proof supplies neither a lower bound on prime
yield nor the pair moment in the discovery model.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinupper.py
~~~

At primes \(7,17,23,31,41\) the raw shell counts
were \(26/56,2/272,90/552,2/930,162/1722\).
Both the primitive and progression substitutions
changed all five local rates. All 564 power-collapse
comparisons and 64 Selberg subset cases passed.
The 300 low-residue comparisons across five heights
found exactly one word for each of 1,038 selected
prime labels. Omitting selection at five adds 657
prime labels absent from the word list. The replay
took **.13 M4 CPU seconds**, .14 wall, peak RSS
20,103,168 bytes.

The cutoffs here are analytic sieve parameters.
Even at the smallest one the denominator contains
at least one term per active prime through
\(2^{590160}\). The proof bounds this sum without
constructing those terms or obtaining a single
addressed parity. It assigns no speedup to the
physical sieve, testing, proof or independent replay.
No fitting, production powers, GPU or cloud.
