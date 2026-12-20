from pathlib import Path
import csv
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

ROOT = Path(__file__).resolve().parent
GUARD = 1.e-8
TOL = 1.e-7
SREF = 100.0
M = 5
NODES, DX, E, WIDTH = 17, 10., 210000., 32.


def save(name, rows):
    with (ROOT / name).open("w", encoding="utf-8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def mechanics():
    n = 4 * NODES
    K = np.zeros((n, n))
    G = np.zeros((NODES-2, n))
    C = []
    shape = np.array([[12, 6, -12, 6], [6, 4, -6, 2],
                      [-12, -6, 12, -6], [6, 2, -6, 4]], float)
    for layer, depth in enumerate([8., 10.]):
        EI = E * WIDTH * depth**3 / 12
        for i in range(NODES-1):
            ix = 2*layer*NODES + 2*i + np.arange(4)
            K[np.ix_(ix, ix)] += EI / DX**3 * shape
            c = np.zeros(n)
            c[ix] = -E*depth/(2*DX**2)*np.array([0., -1., 0., 1.])
            C.append(c)
    for i in range(1, NODES-1):
        G[i-1, 2*i] = 1.
        G[i-1, 2*(NODES+i)] = -1.
    bolts = G[[3, 11]]
    K += 100000.*bolts.T @ bolts
    f0 = -800.*bolts.sum(axis=0)
    B = np.zeros((n, 2))
    B[12, 0], B[20, 1] = 1., 1.
    fixed = [0, 2*(NODES-1), 2*NODES, 2*(2*NODES-1)]
    free = np.delete(np.arange(n), fixed)
    K = K[np.ix_(free, free)]
    np.linalg.cholesky(K)
    return K, G[:, free], np.array(C)[:, free], f0[free], B[free], 200000.


K, G, C, F0, B, KC = mechanics()
KI = np.linalg.inv(K)
BETA = np.sqrt(np.sum((C @ KI)*C, axis=1))
FULL = np.ones(len(G), dtype=bool)


def loads(N, phi):
    t = np.linspace(0, 1, N)
    w = 2*np.pi*t
    q = np.array([1200*np.sin(3*w)+500*np.cos(11*w)+200*t,
                  1150*np.sin(5*w+phi)+450*np.sin(13*w)-150*t+200])
    return F0 + (B @ q).T


def residual(U, F):
    return U @ K.T + KC*np.minimum(U @ G.T, 0.) @ G - F


def linear(mask, f, cache):
    key = mask.tobytes()
    if key not in cache:
        ga = G[mask]
        cache[key] = np.linalg.inv(K + KC*ga.T @ ga)
    return cache[key] @ f


def solve(f, mask, cache):
    for step in range(1, 41):
        u = linear(mask, f, cache)
        if np.linalg.norm(residual(u, f)) <= TOL:
            return u, step
        mask = G @ u < 0.
    raise RuntimeError("Active-set iteration did not meet the force tolerance.")


def direct(F, warm):
    cache = {}
    U = np.empty_like(F)
    count = 0
    for i, f in enumerate(F):
        mask = G @ U[i-1] < 0. if warm and i else FULL
        U[i], it = solve(f, mask, cache)
        count += it
    return U, count, len(cache)


def predict(F):
    N = len(F)
    anchors = np.arange(0, N, 16)
    assert anchors[-1] == N-1
    cache, rhs = {}, 0
    U = np.empty_like(F)
    for i in anchors:
        U[i], it = solve(F[i], FULL, cache)
        rhs += it
    interp = np.column_stack([np.interp(np.arange(N), anchors, v)
                              for v in U[anchors].T])
    for i in range(N):
        if i % 16:
            U[i] = linear(G @ interp[i] < 0., F[i], cache)
            rhs += 1
    R = residual(U, F)
    norm = np.sqrt(np.maximum(np.sum((R @ KI)*R, axis=1), 0.))
    ids = np.flatnonzero(np.linalg.norm(R, axis=1) > TOL)
    order = ids[np.argsort(-norm[ids], kind="stable")]
    assert not np.any(order % 16 == 0)
    Q = U.copy()
    work, matrices = [rhs], [len(cache)]
    for i in order:
        Q[i], it = solve(F[i], G @ U[i] < 0., cache)
        work.append(work[-1] + it)
        matrices.append(len(cache))
    return U, Q, order, len(anchors), work, matrices

def counts(X, delta):
    dx = np.diff(X, axis=0)
    sure = (np.abs(dx) > delta[1:] + delta[:-1]).all(axis=0)
    interior = (dx[1:]*dx[:-1] < 0.)
    out = np.empty((X.shape[1], 3))
    for j, (s, d) in enumerate(zip(X.T, delta.T)):
        ok = sure[j]
        if (dx[:, j] == 0.).any():
            ix = np.flatnonzero(np.r_[True, dx[:, j] != 0.])
            ds = np.diff(s[ix])
            turns = ix[np.r_[0, 1 + np.flatnonzero(ds[1:]*ds[:-1] < 0.), len(ix)-1]]
            if len(ix) == 1:
                out[j] = 0., 0., np.inf
                continue
        else:
            turns = np.r_[0, 1 + np.flatnonzero(interior[:, j]), len(s)-1]
        stack, pairs = [], []
        for idx in turns:
            stack.append(idx)
            while len(stack) >= 3:
                a, b, c = stack[-3:]
                x, y = abs(s[b]-s[a]), abs(s[c]-s[b])
                if abs(x-y) <= d[a] + 2*d[b] + d[c]:
                    ok = False
                if x > y:
                    break
                if len(stack) == 3:
                    pairs.append((a, b, .5))
                    del stack[0]
                else:
                    pairs.append((a, b, 1.))
                    del stack[-3:-1]
        pairs.extend((a, b, .5) for a, b in zip(stack, stack[1:]))
        D = low = high = 0.
        for a, b, weight in pairs:
            r = abs(s[b]-s[a])/SREF
            h = (d[a]+d[b])/SREF
            D += weight*r**M
            low += weight*max(r-h, 0.)**M
            high += weight*(r+h)**M
        out[j] = D, low if ok else 0., high if ok else np.inf
    return out.T


def certificates(X, delta):
    D, L, H = counts(X, delta)
    n = len(X)
    p = D**(1/M)
    ordinary = 2*((n-1)/2)**(1/M)*delta.max(axis=0)/SREF
    powers = delta**M
    weights = powers[1:-1].sum(axis=0)+.5*(powers[0]+powers[-1])
    weighted = (2**(M-1)*weights)**(1/M)/SREF
    assert (weighted <= ordinary*(1+1.e-12)).all()
    for label, radius in [('uniform', ordinary), ('weighted', weighted)]:
        lo = np.maximum(p-radius, 0.)**M
        hi = (p+radius)**M
        for local in (False, True):
            if local:
                lo, hi = np.maximum(lo, L), np.minimum(hi, H)
            yield label + ('_trace' if local else ''), D, lo, hi


def decision(D, lo, hi, truth):
    j = int(D.argmax())
    l, u = lo.max(), hi.max()
    rival = np.max(np.delete(hi, j))
    W = 2*(u-l)/(u+l) if u > 0 else 0.
    R = max(0., 1-lo[j]/u) if u > 0 else 0.
    box = max(0., 1-lo[j]/rival) if rival > 0 else 0.
    loss = max(0., 1-truth[j]/truth.max())
    error = np.maximum(lo-truth, truth-hi).max()/truth.max()
    assert error <= 1.e-10 and loss <= box+1.e-10 and box <= R+1.e-10
    return dict(site=j+1, width=W, bound=R, rival_bound=box, loss=loss,
                width_pass=int(W<=.1), joint_pass=int(W<=.1 and R<=.05),
                rival_pass=int(W<=.1 and box<=.05),
                demand_excess_scaled=max(0., error))


def benchmark(N, phase):
    F = loads(N, phase*np.pi/4)
    U, Q, order, a, work, matrices = predict(F)
    ref, cold, cm = direct(F, False)
    warm, hot, hm = direct(F, True)
    assert np.max(abs(warm-ref)) < 1.e-9
    assert np.max(abs(Q-ref)) < 1.e-9
    truth = counts(ref @ C.T, np.zeros((N, len(C))))[0]
    X0 = np.linalg.solve(K, F.T)
    RG = np.linalg.solve(K, G.T)
    Xalt = X0.copy()
    active, inverse = np.unique(ref @ G.T < 0., axis=0, return_inverse=True)
    for rank, mask in enumerate(active):
        ix = np.flatnonzero(inverse == rank)
        J = RG[:, mask]
        if mask.any():
            h = G[mask] @ J + np.eye(mask.sum())/KC
            Xalt[:, ix] -= J @ np.linalg.solve(h, G[mask] @ X0[:, ix])
    schur_error = np.max(abs((Xalt.T-ref) @ C.T))
    assert schur_error < 1.e-7
    assert np.max(np.linalg.norm(residual(Xalt.T,F), axis=1)) < 1.e-7
    ids = dict(samples=N, phase_deg=45*phase)
    baseline = dict(**ids, anchors=a, failures=len(order),
                    masks=len(active), schur_error_MPa=schur_error,
                    bolt_min_N=(800.+100000.*(ref @ G[[3, 11]].T)).min(),
                    peak=truth.max(), site=int(truth.argmax()+1),
                    cold_rhs=cold, cold_matrices=cm, warm_rhs=hot, warm_matrices=hm,
                    screening_rhs=work[-1], screening_matrices=matrices[-1],
                    max_residual_N=np.linalg.norm(residual(ref,F),axis=1).max())
    R = residual(U, F)
    v = R @ KI
    S = U @ C.T
    ref_stress = ref @ C.T
    done = 0
    checkpoints = set(range(0, len(order)+1, 8))
    checkpoints.update(range(max(0, len(order)-8), len(order)+1))
    history = []
    for b in sorted(checkpoints):
        ix = order[done:b]
        R[ix] = residual(Q[ix], F[ix])
        S[ix] = Q[ix] @ C.T
        v[ix] = R[ix] @ KI
        done = b
        eta = np.sqrt(np.maximum(np.sum(v*R, axis=1), 0.))
        E0 = eta[:, None]*BETA
        for centre, X, d in [('raw', S, E0+GUARD),
                             ('shifted', S-.5*v @ C.T, .5*E0+GUARD)]:
            error = np.abs(X-ref_stress)
            assert (error <= d+1.e-8).all()
            for method, D, lo, hi in certificates(X, d):
                metrics = decision(D, lo, hi, truth)
                history.append(dict(**ids, method=centre+'_'+method, corrections=b,
                                    anchors=a, all_queries=a+b, rhs=work[b],
                                    matrices=matrices[b], dual_rhs=N+b,
                                    stress_excess_MPa=max(0., (error-d).max()),
                                    **metrics))
    stops = []
    for policy in sorted(set(row['method'] for row in history)):
        rows = [r for r in history if r['method']==policy]
        stop = next(r for r in rows if r['joint_pass'])
        first = next(r for r in rows if r['width_pass'])
        rival = next(r for r in rows if r['rival_pass'])
        stops.append(dict(**stop, width_only_corrections=first['corrections'],
                          width_only_loss=first['loss'],
                          rival_corrections=rival['corrections']))
    return baseline, history, stops

def two_coordinate():
    stiff = 10000.*np.eye(2)
    g = np.array([1., -1.])
    c = np.diag([100., 1000.])
    force = np.array([[-100., 100.], [1000., 98.8]])
    exact = np.array([[0., 0.], [.1, .00988]])
    pred = np.array([[0., 0.], [.1, .01001]])

    def imbalance(u):
        return u @ stiff + 10000.*np.outer(np.minimum(u @ g-.01, 0.), g)-force

    assert np.max(abs(imbalance(exact))) < 1.e-10
    r = imbalance(pred)
    v = r/10000.
    eta = np.sqrt((r*v).sum(axis=1))
    E0 = eta[:,None]*np.diag(c)/100.
    truth = counts(exact @ c, np.zeros_like(exact))[0]
    result = []
    for label, X, d in [('raw', pred @ c, E0+GUARD),
                        ('shifted', (pred-.5*v) @ c, .5*E0+GUARD)]:
        for method, D, lo, hi in certificates(X, d):
            result.append(dict(method=label+'_'+method, **decision(D, lo, hi, truth)))
    return result


def main():
    base, paths, first = [], [], []
    for N in (257, 1025):
        for phase in range(8):
            one, h, s = benchmark(N, phase)
            base.append(one)
            paths.extend(h)
            first.extend(s)
    save('beam_reference.csv', base)
    save('beam_checkpoints.csv', paths)
    save('beam_stops.csv', first)
    save('two_coordinate.csv', two_coordinate())
    summary = []
    for N in (257, 1025):
        full = [row for row in base if row['samples'] == N]
        for label in sorted(set(row['method'] for row in first)):
            picks = [row for row in first if row['samples'] == N and row['method'] == label]
            sums = {key: sum(row[key] for row in picks) for key in
                    ['anchors','corrections','all_queries','rhs','matrices','dual_rhs',
                     'width_only_corrections','rival_corrections']}
            direct_sums = {key: sum(row[key] for row in full) for key in
                           ['failures', 'cold_rhs','warm_rhs','screening_rhs',
                            'cold_matrices','warm_matrices','screening_matrices']}
            summary.append(dict(samples=N, method=label, **sums, **direct_sums,
                                max_width_only_loss=max(p['width_only_loss'] for p in picks),
                                max_joint_loss=max(p['loss'] for p in picks)))
    save('beam_summary.csv', summary)
    print('Completed', len(base), 'records and', len(paths), 'certificate checks.')


if __name__ == '__main__':
    main()

