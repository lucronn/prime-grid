# One centered sum per inverse butterfly

## Result · December 23, 2026

Each [four-lane inverse](gfn_family_four_sign_vector.md#an-exact-four-lane-butterfly-on-this-field-set)
can center its **sum alone** and rotate the raw difference. This
removes one rounded shift and one multiply-subtract per butterfly.
The exact bounds cover all eleven moduli, both signs, all three
weights and every power-of-two length from 64 to $2^{21}$.
They include the [preweighted inverse](gfn_family_four_sign_preweight.md)
at depth $\min(8,\log_2(n/32))$, including its first adjusted join.

| Length | Scale schedule | Maximum signed input bound, first five | All eleven |
| ---: | --- | ---: | ---: |
| 32,768 | Ordinary or deferred octet | 1,960,303,032 | 2,008,316,214 |
| 32,768 | Preweighted | 2,031,681,394 | 2,123,224,623 |
| 2,097,152 | Ordinary or deferred octet | 2,012,574,702 | 2,074,725,223 |
| 2,097,152 | Preweighted | 2,034,269,347 | 2,124,512,636 |

The largest bound has **22,971,012** units of headroom below
$2^{31}$. It concerns signed inputs after the initial canonical join.
The first sum uses unsigned arithmetic.

### Arithmetic contract

Write $\rho$ for integer rounding with ties upward. For inputs a,b
store the centered sum $C(a+b)$ and rotated difference $T_w(b-a)$
with the same twiddle w as the previous inverse.

$$
C(x)=x-q\rho(x/2^{30}),\quad
T_w(x)=wx-q\rho(xh/2^{31}),\quad h=\rho(2^{31}w/q).
$$

* The first layer takes canonical $0\le a,b<q$. Compute $a+b$
  unsigned with URSHR by 30 for its quotient and MLS for the
  signed residual. The sum fits 32 unsigned bits. The raw
  difference is signed with $|b-a|<q$.
* Subsequent layers take signed inputs. Use SRSHR by 30 and MLS
  on the sum. Apply the twiddle to the raw signed difference.
  When a separate quarter-boundary factor remains, apply it
  **after centering the sum**. Retain the ordinary final twiddle
  normalization and add q to any negative resulting word.

The stored unsigned quotient $\lfloor 2^{32}w/q\rfloor$ gives
h by adding one and shifting right once. For $0\le w<q$ it
fits and $0\le h<2^{31}$. Hence SQRDMULH rounds the exact signed
product without saturation. MUL and MLS may wrap modulo $2^{32}$
because the final differences fit the signed word. Each output
agrees modulo q with the inverse that initially centered both
operands.

### Uniform bounds for the exceptional lanes

For the first sum, $|C(x)|/q\le1/2+2|q/2^{30}-1|$.
For later sums with $|x|<2^{31}$ this becomes
$1/2+2|2^{30}/q-1|$. Both are below .56 for every field.
Put $D_w=|2^{31}w-hq|\le\lfloor q/2\rfloor$. Then

$$
|T_w(x)|\le q/2+D_w|x|/2^{31}.
$$

In particular $|T_w(x)|<.80q$ for $|x|\le1.12q$. This
covers the canonical first difference, every explicit scale
on a centered sum and any difference of two centered sums.
Every signed input below $2^{31}$ yields $|T_w(x)|<q$,
which justifies canonicalization after the final normalization.

With deferred octet weighting the first eight positions of each
half carry the pending factor. After the first join they come
only from centered sums. The adjusted differences therefore
obey the .80q bound regardless of which multiplier they use.
With preweight depth d, the first $L=n/(4\cdot2^d)$ positions
behave this way **after** their first adjusted join. At that first
join, with $g=2^{d+1}$ groups, the preceding layers may have
produced rotated words. Use the worst slope $\lfloor q/2\rfloor$
for every lane of this join. At $n\le8192$ it is already the
canonical first join. At target length it follows eight ordinary
layers. The final two joins in either schedule are ordinary.

### Actual tree certificate

The [integer replay](gfn_family_four_sign_single_center.py)
reconstructs the [plan](gfn_family_four_sign_inverse.h) by the
same least-base root rule and modular products. For $m=n/8$,
start with $m/2$ bounds $\lceil.80q\rceil$ on the first outputs.
For each following layer $g=m/4,m/8,\ldots,1$, group i joins
the preceding groups $2i,2i+1$. Let S be their two bounds added.
Require $S<2^{31}$ before using either signed sum or difference.
Take the normal mirror w at index $2g-1-i$, subject to the
first-adjusted-join override above. Bound every output of group i by

$$
\max\left(\lceil.80q\rceil,\ \lfloor q/2\rfloor+1+
  \left\lfloor SD_w/2^{31}\right\rfloor\right).
$$

All computed products fit signed 64 bits, including $SD_w<2^{61}$.
The replay verified 352 trees and 11,533,808 group bounds. A change
of root selection, modulus or weighting schedule needs its own check.

At target length there are $n/8$ four-lane butterflies per layer.
Across 18 layers in eleven fields the schedule removes
$2\cdot11\cdot18\cdot2^{18}=103809024$ vector arithmetic operations
per full inverse set, counting the last centered sum as executed.
The ordinary butterfly drops from nine to seven arithmetic
instructions under this counting convention. This calculation
assigns no time saving to the changed dependency chain.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with numpy==2.5.5 --python 3.12 python -B gfn_family_four_sign_single_center.py
~~~

One low-priority M4 thread used .16 CPU / .19 wall seconds,
peak RSS 52,772,864 bytes.
