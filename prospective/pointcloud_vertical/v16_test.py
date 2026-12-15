"""Independent checks of V16 on two short artificial sequences."""
from itertools import product

import numpy as np
from scipy.optimize import approx_fprime
from scipy.special import softmax
from scipy.stats import t


def brute(p, X, mode):
    """Enumerate latent paths afresh for every observed prefix of each bout."""
    nll, post = [], []
    for i, (y, u, h, aid, start, _) in enumerate(X):
        if start:
            mass, emissions, transition = 1., [], []
        a = p[17 + 8 * int(aid):][:8]
        logits = np.insert(p[:8].reshape(4, 2) + p[8:10] * h, 1, 0., axis=1)
        if mode in ('H1', 'H3'):
            logits[:3] += np.diag(a[:3])
        transition.append(softmax(logits, axis=1))
        dev = a[3:] if mode in ('H2', 'H3') else np.zeros(5)
        lo, hi = np.exp(p[10:12] + u + dev[:2])
        loc = np.zeros(3) if mode == 'V' else [-lo, 0., hi]
        scale = np.exp(p[12:15] + p[15]*u + p[16]*h + dev[2:])
        emissions.append(t.pdf(y, df=4, loc=loc, scale=scale))
        terminal = np.zeros(3)
        for path in product(range(3), repeat=len(emissions)):
            prob = 1.
            for j, state in enumerate(path):
                prev = 3 if j == 0 or mode == 'IID' else path[j-1]
                prob *= transition[j][prev, state] * emissions[j][state]
            terminal[path[-1]] += prob
        nll.append(np.log(mass) - np.log(terminal.sum()))
        mass = terminal.sum()
        post.append(terminal / mass)
    return np.array(nll), np.array(post)


def tests():
    from v16_hmm import kernel
    X = np.array([[-24, .13, -.6, 0, 1, 0], [1, -.22, .1, 0, 0, 0],
                  [35, .02, .4, 0, 0, 0], [17, -.09, .2, 1, 1, 0],
                  [-41, .33, -.3, 1, 0, 0], [5, .06, .7, 1, 0, 0]], dtype=float)
    p = np.random.default_rng(1601).normal(0, .37, 17 + 2*8)
    p[10:15] = np.log([23., 31., 11., 7., 19.])
    for mode in ('H0', 'H1', 'H2', 'H3', 'IID', 'V'):
        val, grad, scores, post = kernel(p, X, mode)
        truth, filt = brute(p, X, mode)
        close = np.testing.assert_allclose
        close(val, truth.sum(), atol=1e-10, rtol=1e-10, err_msg=mode)
        close(scores, truth, atol=1e-10, rtol=1e-10, err_msg=mode)
        close(post, filt, atol=1e-10, rtol=1e-10, err_msg=mode)
        fun = lambda v: kernel(v, X, mode)[0]
        fd = (approx_fprime(p, fun, 1e-5) + approx_fprime(p, fun, -1e-5)) / 2
        close(grad, fd, atol=2e-7, rtol=2e-6, err_msg=mode)
        # A later observation cannot affect a prefix. A new bout forgets the past.
        for sl in (slice(None, 2), slice(3, None)):
            _, _, pred, filt = kernel(p, X[sl].copy(), mode)
            close(pred, scores[sl], atol=1e-11, rtol=1e-11, err_msg=mode)
            close(filt, post[sl], atol=1e-11, rtol=1e-11, err_msg=mode)
    print('V16 path enumeration, gradients, resets and causal filtering passed')


if __name__ == '__main__':
    tests()
