# Thresholds and mixed moments on the global inverse curve

## Protocol · 2026-12-20

Use the first bit on the original 24 of 56 guarded quartets.
The [affine lift](prime_norm_window_progressions.md) and
[mixed differences](prime_norm_window_mixedsteps.md)
already treat dyadic graph charts and common-shift degree.
The [unary lift](prime_norm_window_unary_lifts.md) treats
individual lift recovery. Test the entire first scalar via
\(x_t(v)=f^{-1}(t-b(v))\bmod P\) on a rectangular clip.

Trim only vertical ends that cannot meet a legal target.
Predict exact recovery by two floor thresholds at each
ordinate. Try summing the inverse by all integral polynomial
moments modulo \(P\), including mixtures of multiple roots
and arbitrary shifts on the same parameter. Predict that
each quartet's top high-word bit is invisible on any
complete block of length \(2^m\), for
\(m=\log_2 P-\nu_2(KY/2)+1\). Seek a sharp loss of one
bit with the moment \(v x_t(v)\) on half a block. Use
the prime-first pair bound on the two legal halves of a
quartet to test error above .19 on the first XOR under
Dirichlet GRH, even with all other sampler bits revealed.

Test dyadic periods \(2^8,2^{10},2^{12}\), block exponents
3 through 6, 64 evenly spaced targets per period, two
signed blocks and both signs of the shift. Use direct
integer enumeration on the signed horizontal interval
\([-7,10)\). Compare mixed moments including nonlinear
affine arguments, the exact clipping decision and the
half-block defect. Require actual parity changes, a
visible error on shortening by one term and a wrong
threshold. Check the hidden-bit error formula by exhaustively
combining four small paired inputs. Reject on one failed
identity. Use tiny offline arithmetic on one low-priority
M4 thread. No production search, predictive holdout, GPU,
cloud or fitted labels.

## Result

The clipped inverse gives an exact difference of two
thresholds. An unrestricted set of integral polynomial
moments modulo \(P\) on complete blocks of
\(2^{48518980}\) ordinates loses information needed by
the first scalar. Even if the decoder knows every other
sampler bit, withholding only the top high-word bit of
each of its 24 quartets gives first-bit error greater than
**.1940436164** under Dirichlet GRH. This holds with
arbitrary joint moments across all the ranks and quartets.
The moment \(v x_t(v)\) distinguishes the hidden shift
one block-size bit below the exact threshold.

The information restriction is important. All sampler bits
are available to a full reader. This is an obstruction to
passing just the stated aggregates through a stage of a
reader, and leaves threshold sums and direct use of the
high words open.

## The actual clipped threshold

Use the [guarded first decision](prime_norm_window_zero.md)
with \(P=S^2=2^{332192790}\), \(s=\log_2 S=166096395\),
\(f(x)=2x^2+x,\ b(v)=9v^2-2v\).
A rank \(t=t_0+iK\) accepts the four levels
\(t+dP\), \(0\le d<4\). Every one is below \(3643.96P\)
by the [bin bounds](prime_norm_window_translates.md).
The clipped horizontal indices form a signed interval
\([l,u)\) on which \(f(x)<3644P\).
It has length less than \(P\).

For the vertical interval put
\[
    R=1318705\,S/2^{16},\qquad -R\le v<R .
\]
The multiplier is \(\lfloor2^{16}\sqrt{3644}/3\rfloor\).
Exact rational comparison gives
\(3643.96+2^{-40}<9R^2/P<3644-2^{-40}\),
and \(2R/P<2^{-40}\). Every retained vertical energy
is below the original clip. Every omitted one is above
all four wanted levels. Thus the change loses no solution,
and the original guards still exclude all unwanted wraps.
Both new endpoints are multiples of \(2^{s-16}\).

The [horizontal permutation](prime_norm_window_unary_lifts.md)
gives the sole residue
\(x_t(v)=f^{-1}(t-b(v))\bmod P\).
For any integer representative of that residue,
\[
  \mathbf 1_{\text{horizontal hit}}=
       \left\lfloor\frac{x_t(v)-l}{P}\right\rfloor-
       \left\lfloor\frac{x_t(v)-u}{P}\right\rfloor .
\]
This counts all integer representatives in \([l,u)\).
Sum over the trimmed vertical interval, all 32,768 ranks
and the first 24 quartets. Reducing modulo two gives the
first decision itself, including cancellations. The floor
difference depends on the location of an individual root
relative to the endpoints.

## What survives summing first

Write \(K=2^a WJ,\ a=110730963\) and \(Y=2^L\) for
the number of uniform high words in a quartet. The
[wheel length](prime_norm_window_guarded_rows.md) gives
\(L\ge172942849\). Toggling that word's top bit moves
every rank by \(\pm\Delta,\ \Delta=KY/2\). Put
\[
    p=\log_2 P,\qquad d=\nu_2(\Delta)=a+L-1,\qquad
    m=p-d+1\le48518980 .
\]
For a function \(g\) on integers with values in the
2-adic integers, call it congruence preserving if
\(v=v'\bmod2^j\) implies \(g(v)=g(v')\bmod2^j\)
at every \(j\). A sum over \(2^k\) consecutive arguments
of such a function belongs to \(2^{k-1}\mathbb Z_2\)
for \(k\ge1\). Split into halves. The second sum equals
the first modulo \(2^{k-1}\) by translation, and the
claim follows by induction from \(k=1\).

Use the compatible 2-adic roots \(x=x_t(v)\),
\(x'=x_{t\pm\Delta}(v)\), whose reductions give the
required residues. Both are congruence preserving in
\(v\), since the difference quotient of \(f\) is odd.
Their normalized change is
\[
            (x'-x)/\Delta=\pm(1+2(x'+x))^{-1}.
\]
It is again integral and congruence preserving. This
still holds when \(v\) is replaced by any congruence
preserving argument, including an arbitrary affine
progression or an integral polynomial in another index.

Allow any integral polynomial \(H\) in the index, any
number of those roots, and the rank levels themselves.
The change in \(H\) divided by \(\Delta\) is congruence
preserving. Expand the change one argument at a time
using the polynomial divided difference. A shifted root
contributes the unit above, a changed rank contributes
\(\pm1\), and a fixed argument contributes zero. The
whole change summed over \(2^k\) consecutive parameter
values is divisible by \(2^{d+k-1}\). At \(k\ge m\)
this vanishes modulo \(P\). Reducing roots before
forming these integral moments gives the same result.

Consequently **all** such moments on **all** complete
blocks at these lengths are insensitive to each of the
24 hidden bits separately. The blocks may overlap.
The decoder may choose arbitrary degrees and argument
lists using the disclosed bits or previous replies.
The vertical clip admits a partition into the stated
blocks. One can also split by prescribed low residues
of the parameter and sum complete progressions, provided
each remaining progression has a qualifying length.

### Sharpness

For a single shifted root take \(H=vx_t(v)\). On a
consecutive block of \(2^{m-1}\) arguments the normalized
change equals \(\pm v\) plus twice a congruence preserving
function. The latter term sums to zero modulo \(2^{m-1}\).
The consecutive integers sum to \(2^{m-2}\bmod2^{m-1}\).
The original moment therefore changes by exactly
\(P/2\bmod P\). Dropping a single endpoint from a full
block can also reveal the shift through the unweighted
root sum, since that endpoint's normalized change is
odd. The trimmed interval and complete-block condition
are part of the experiment.

## Measuring the lost first bit

Condition on all sampling data except the 24 independent
top bits. For one quartet write the lower high-word part
as \(0\le z<Y/2\). Compare its two full parity windows
at \(z\) and \(z+Y/2\). The two rank intervals are
disjoint since \(Y/2>32768\); the four translate bands
are disjoint by construction. The XOR thus covers
\(8\cdot32768\) distinct labels. The lower part is
uniform, with no wrap adjustment.

Apply the [prime-first estimate](prime_norm_window_translates.md)
on this half-length interval as in the
[grid calculation](prime_norm_window_mixedsteps.md).
Before conditioning on the wheel the parameter length
is \((W/J)Y/2\), so endpoint errors lose only a factor
two. At fixed wheel word the half-length is still
above \(2^{166096404+6000000}\). The original marginal
relative tolerance \(10^{-6}\) and false-mark debit
\(2^{-23}\) remain valid. At each off-wheel prime
fix the first position, second translate and second
half. At most one second rank has zero gap, since
\(72K\) is invertible and the rank interval is shorter
than the prime. The [linear gap bound](prime_norm_window_zero.md)
therefore gives a pair coefficient at most
\(12.05153+7.382/32768<12.052\).
This uses the original accepted draw and Dirichlet GRH.

Let \(x_-=2(.0175689),\ x_+=2(.0175691)\) bound the
nominal mean on the two halves. One prime and no other
mark forces a flip. Debit the ordered second moment
of primes and the whole false union. The probability
that the two quartet parities differ is at least
\[
 q=x_-(1-10^{-6}-2^{-23})-12.052x_+^2
                     >.02025723944.
\]
This event depends only on the disclosed portion of
that quartet. Such events are independent over the
24 quartets before conditioning. If any occurs, the
first scalar conditioned on all the disclosures and
all the moment replies is a fair bit. Randomized
decoding has error at least
\[
                     \frac{1-(1-q)^{24}}2>.1940436164 .
\]
The comparison concerns fidelity to the first XOR.
A wrong answer on a draw containing no prime need not
cost a discovery.

## Replay, scope and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_global_lifts.py
~~~

The [replay](prime_norm_window_global_lifts.py) verified
24,576 moment equalities and 3,072 sharp half-block
defects. All shortened root sums changed. Direct signed
enumeration matched the threshold counts. The perturbed
threshold changed 179 counts, and 1,016 pairs gave
different parities despite identical moments. Exhaustive
four-quartet combinations checked 256 conditional XOR
cases. The first offline M4 run took .13 CPU and .14
wall seconds, with 18,677,760 bytes peak RSS.

The error bound grants the entire moment family for
free. Even evaluating the threshold once per ordinate
for one rank still requires more than \(2^{166096395}\)
terms. A successful reader must fit the
[one-primary allowance](prime_norm_window_address_cost.md)
of 19,018,314.47 seconds after reserves, proof and replay.
The [direct estimate](prime_norm_window_reciprocal.md)
stays about 138,222 years for .50 on a T4 with one
concurrent M4 thread. A next test would retain the
quotient carries of threshold crossings when two blocks
are combined, since these carries are discarded by
modular polynomial moments.
