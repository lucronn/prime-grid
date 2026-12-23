# Physical seed and exit replay

The [driver](gfn_skip_held_seed.py) obtains each complete generated
[worker](gfn_skip_held_t4.py) locally. The [host harness](gfn_skip_held_seed.cpp)
uses its seed body with host memory copies and verifies that the first
two packed digits equal \(3S\) over the integers. Every later digit
must be zero. It runs the signed export, the field and parity validator
and the [scaled host comparison](gfn_skip_held_equivalence.md) before
generating a deterministic test table.

The first 16 high bits of each draw from MT19937 seeded with 4 go
through the worker's midpoint quantizer. At both radices the first
draw makes the seed's low digit carry into digit one. The refresh uses
separate input and output buffers. Digit one's parity must change and
the ordinary value must remain three.

Use the same table for both following steps. Each step runs the
[ordinary scalar traversal](gfn_skip_scale_native.py) with the worker's
forward, middle and inverse arithmetic, then its generated 256-lane
carry body suspended at both barriers. The harness swaps parity buffers.
At every exit the independent ordinary reference encodes a small
integer in its first digit and zero in all others. The scaled update
is \(Y'=aY^2/S\) modulo the physical modulus.

| Exit | Ordinary value | Scaled value |
| --- | ---: | ---: |
| Generated seed | 3 | 3S |
| Midpoint refresh | 3 | 3S |
| First step, multiplier 3 | 27 | 27S |
| Second step, multiplier 1 | 729 | 729S |

All four exits passed on both shifts. Each exit verified all
23,068,672 signed words, 25,165,824 exported words, 2,097,152 signed
parities and 4,194,304 ordinary parities. Across eight exits all 112
injected changes to the last word of each signed plane, the negacyclic
seam witness, a signed parity and an ordinary parity were detected.
This exercises the ordinary materialized boundaries. Internal
cooperative tile transitions have a separate joined replay.

On December 21, 2026, each command used one low-priority M4 lane
with Clang C++20 and undefined-behavior sanitizer. Shift one took
8.42 CPU seconds and 8.85 elapsed seconds. Shift four took 9.64 CPU
seconds and 10.42 elapsed seconds. Peak RSS was 337,133,568 bytes,
including the host buffers. These checks give zero device-time credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 \
  --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 \
  python -B -u gfn_skip_held_seed.py --point one
~~~

Repeat with `--point four`.
