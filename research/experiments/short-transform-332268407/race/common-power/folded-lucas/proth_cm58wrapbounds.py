"""Find extrema of a fitted reverse-mask log likelihood ratio, by reveal order."""

import numpy as np

from proth_diffusion_fareyboxneural import score


def signs(codes, steps):
    """Nibble order follows the reveal path, least significant bit first per nibble."""
    shifts = np.arange(4*steps-1, -1, -1).reshape(steps, 4)[:, ::-1].ravel()
    return 2.*((codes[:, None] >> shifts) & 1)-1.


def extreme(model, path):
    """Enumerate every prefix. Maximize the final four independent signs exactly."""
    w, bias, output, offset = model
    choices = (signs(np.arange(16), 1)+1)/2
    low, high = (np.inf, None), (-np.inf, None)
    prefix = np.zeros(1)
    for step, group in enumerate(path):
        seen = path[:step].ravel()
        last = step == len(path)-1
        if not last:
            extended = np.empty((len(prefix), 16))
        for start in range(0, len(prefix), 8192):
            stop = min(start+8192, len(prefix))
            visible = signs(np.arange(start, stop), step)
            hidden = np.tanh(visible@w[seen]+bias)
            logit0, logit1 = hidden@output[:, :, group]+offset[:, None, group]
            # All signs negative, switching coordinate j adds logit1[j]-logit0[j].
            base = prefix[start:stop]+(np.logaddexp(0., logit0)-
                                      np.logaddexp(0., logit1)).sum(axis=1)
            delta = logit1-logit0
            if last:
                mins = base+np.minimum(delta, 0).sum(axis=1)
                maxs = base+np.maximum(delta, 0).sum(axis=1)
                i, j = mins.argmin(), maxs.argmax()
                if mins[i] < low[0]:
                    low = mins[i], 16*(start+i)+int((delta[i] < 0) @ (1 << np.arange(4)))
                if maxs[j] > high[0]:
                    high = maxs[j], 16*(start+j)+int((delta[j] > 0) @ (1 << np.arange(4)))
            else:
                extended[start:stop] = base[:, None]+delta@choices.T
        if not last:
            prefix = extended.ravel()
    return low, high


def check_model(model, paths):
    low, high = np.inf, -np.inf
    for path in paths:
        # Compare a shorter path against ordinary scoring of all 4096 words.
        for part in (path[:3], path):
            (lo, x), (hi, y) = extreme(model, part)
            codes = np.array([x, y]) if len(part) == len(path) else np.arange(4096)
            data = np.zeros((len(codes), path.size))
            data[:, part.ravel()] = signs(codes, len(part))
            scores = score(model, data, [part])
            np.testing.assert_allclose([lo, hi], [scores.min(), scores.max()], rtol=0, atol=1e-11)
        print("Single path log bounds, achieving path-order codes", lo, hi, x, y, flush=True)
        low, high = min(low, lo), max(high, hi)
    prior = 1.78825/13_332_059
    odds = prior/(1-prior)*np.exp(high)
    print("Max likelihood ratio bound, range factor, twelve-pick posterior union bound",
          np.exp(high), np.exp(high-low), 12*odds/(1+odds), flush=True)
