from pathlib import Path
import sys
import os

sys.dont_write_bytecode = True
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent
RING = HERE.parent / 'Ring'
sys.path.insert(0, str(RING))
import ordered as ring
import site_choice
import matched_cost as bench

def projection(lo, hi):

    s = np.empty_like(lo)
    z = hi[:, -1]
    for i in range(lo.shape[1]-2, -1, -1):
        z = np.clip(z, lo[:, i], hi[:, i])
    s[:, 0] = z
    for i in range(1, lo.shape[1]):
        s[:, i] = np.clip(s[:, i-1], lo[:, i], hi[:, i])
    return s

def demand(s):

    a = np.sign(np.diff(s, axis=1))
    for j in range(1, a.shape[1]):
        a[:, j] = np.where(a[:, j] != 0, a[:, j], a[:, j-1])
    turn = np.ones_like(s, dtype=bool)
    turn[:, 1:-1] = a[:, :-1]*a[:, 1:] < 0
    size = turn.sum(1)
    result = np.zeros(len(s))
    for n in np.unique(size):
        rows = np.flatnonzero(size == n)
        x = s[rows][turn[rows]].reshape(-1, n)
        if n == 2:
            result[rows] = .5*(np.abs(x[:, 1]-x[:, 0])/ring.sig)**5
        else:
            result[rows] = ring.rain(x, np.zeros_like(x))[0]
    return result

def envelope(lo, hi):

    n, m = lo.shape
    plus = np.full((m, n), -np.inf)
    minus = plus.copy()
    v = plus.copy()
    v[0], plus[0], minus[0] = 0., hi[:, 0], -lo[:, 0]
    for i in range(1, m):

        left, right = lo[:, i], hi[:, i]
        low = np.maximum(plus[:i]-left, minus[:i]+left)
        high = np.maximum(plus[:i]-right, minus[:i]+right)
        k = slice(1, i+1)
        v[k] = np.maximum(v[k], np.maximum(low, high))
        plus[k] = np.maximum(plus[k], np.maximum(low+left, high+right))
        minus[k] = np.maximum(minus[k], np.maximum(low-left, high-right))
        plus[0] = np.maximum(plus[0], right)
        minus[0] = np.maximum(minus[0], -left)

    v = np.maximum.accumulate(v, axis=0)
    col = np.arange(n)
    pos = np.zeros(n, dtype=int)
    out = np.zeros(n)
    ind = np.arange(m)[:, None]
    for _ in range(m-1):
        active = pos < m-1
        if not active.any():
            break
        length = ind-pos
        slope = np.where(length > 0, (v-v[pos, col])/np.maximum(length, 1), -1.)
        nxt = slope.argmax(0)
        out[active] += (nxt-pos)[active]*(slope[nxt, col][active]/ring.sig)**5
        pos[active] = nxt[active]
    return .5*out

def paired(ranges, radius):

    d = np.sort(np.column_stack((radius, radius[:, 1:-1])), axis=1)[:, ::-1]
    increments = (d[:, ::2]+d[:, 1::2])/ring.sig
    return .5*((ranges+increments)**5).sum(1)

def tighten(x, e, low, high, chosen, nsites):

    lo, hi = x-e, x+e
    floor = demand(projection(lo, hi))
    lower = np.maximum(low, floor)
    rows = lower.reshape(-1, nsites)
    cutoff = np.minimum(rows.max(1), rows[np.arange(len(chosen)), chosen]/.95)
    mask = (high.reshape(-1, nsites) > cutoff[:, None]).ravel()
    bound = envelope(lo[mask], hi[mask])
    upper = high.copy()
    upper[mask] = np.minimum(upper[mask], bound)
    return lower, upper, floor, mask, bound

def sector_matrices(K, k, C):
    full = np.linalg.inv(K + np.diag(k))
    free = np.linalg.inv(K)
    diff = free-full
    beta = np.sqrt(np.maximum(((C@diff)*C).sum(1), 0.))
    return free+full, diff, beta

def sector(s, r, C, matrices):

    total, diff, beta = matrices
    x = s - .5*((r@total)@C.T).swapaxes(-1, -2).reshape(s.shape)
    amp = np.sqrt(np.maximum(((r@diff)*r).sum(-1), 0.))
    e = .5*(amp[:, None, :]*beta[None, :, None]).reshape(s.shape)+ring.guard
    return x, e
