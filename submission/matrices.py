"""Direct density-matrix checks in physical bipartition ordering."""

import numpy as np

rng = np.random.default_rng(90180)


def outer(v):
    return np.outer(v, v.conj())


def pt(x):
    d = round(len(x) ** 0.5)
    return x.reshape(d, d, d, d).transpose(0, 3, 2, 1).reshape(x.shape)


def physical(x, d):
    return (
        x.reshape(2, 2, d, d, 2, 2, d, d)
        .transpose(0, 2, 1, 3, 4, 6, 5, 7)
        .reshape(x.shape)
    )


def entropy(rho):
    ev = np.linalg.eigvalsh(rho)
    assert ev.min() > -2e-13
    ev = ev[ev > 1e-13]
    return -ev @ np.log2(ev)


def h(p):
    return -p * np.log2(p) - (1 - p) * np.log2(1 - p)


def dephase(x):
    d = len(x) // 2
    ans = x.copy()
    ans[:d, d:] = 0
    ans[d:, :d] = 0
    return ans


def fourier(d, mu):
    # Small instances: vary s so that mu covers both sides of the PPT threshold.
    s = 1 / (1 + mu * d**0.5)
    a, b = (1 - s) / (2 * d * d), s / (2 * d)
    v = np.zeros((d * d, d * d), complex)
    p = np.zeros_like(v)
    for i in range(d):
        p[i * d + i, i * d + i] = 1
        for j in range(d):
            v[i * d + j, j * d + i] = np.exp(2j * np.pi * i * j / d)
    state = np.zeros((4, 4, d * d, d * d), complex)
    state[0, 0] = state[3, 3] = a * np.eye(d * d)
    state[0, 3] = a * v
    state[3, 0] = a * v.conj().T
    state[1, 1] = state[2, 2] = b * p
    x = physical(state.transpose(0, 2, 1, 3).reshape(4 * d * d, 4 * d * d), d)
    diag = np.diag(x).real
    assert abs(diag.sum() - 1) < 1e-12
    assert abs(entropy(dephase(x)) - entropy(x) - (1 - s)) < 2e-12
    keep = diag > 0
    rt = pt(x)
    assert np.linalg.norm(rt[~keep]) < 2e-12
    w = 1 / np.sqrt(diag[keep])
    vals = np.linalg.eigvalsh(rt[keep][:, keep] * np.outer(w, w))
    assert abs(vals[0] - 1 + mu) < 2e-12 and abs(vals[-1] - 1 - mu) < 2e-12
    if mu > 1:
        assert vals[0] < -0.01


def hadamard():
    p = np.diag([1, 0, 0, 1])
    v = np.diag([1.0, 0, 0, -1])
    v[1, 2] = v[2, 1] = 1
    q = 2 - np.sqrt(2)
    b = np.zeros((4, 4, 4, 4))
    b[0, 0] = b[3, 3] = q * np.eye(4) / 8
    b[0, 3] = b[3, 0] = q * v / 8
    b[1, 1] = b[2, 2] = (1 - q) * p / 4
    b[1, 2] = b[2, 1] = q * pt(v) / 8
    tau = physical(b.transpose(0, 2, 1, 3).reshape(16, 16), 2)
    rot = np.kron(np.eye(8), [[0, 1], [-1, 0]])
    sigma = rot @ tau @ rot.T
    phi = np.eye(4).ravel() / 2
    assert np.linalg.norm(sigma @ phi) < 1e-14
    assert np.linalg.norm(sigma - pt(sigma)) < 1e-14
    assert abs(np.linalg.norm(sigma, 2) - (np.sqrt(2) - 1) / 2) < 1e-14
    assert abs(entropy(dephase(tau)) - entropy(tau) - 1) < 1e-12
    assert 1 - h(q) > 1 / 50
    ident = np.eye(16)
    flip = pt(4 * outer(phi))
    for eps in [0, 29 / 360000, 1 / 12000]:
        a = 1 / 12000
        rho = (
            (1 - a - eps) * sigma
            + a * (4 * ident - flip) / 60
            + eps * (8 * ident - 3 * flip) / 116
        )
        assert np.linalg.eigvalsh(rho)[0] >= a / 20 - 1e-13
        ev = np.linalg.eigvalsh(pt(rho))
        assert abs(ev[0] + eps / 29) < 1e-13 and ev[1] > 5.5e-6
        probs = np.diag(rot.T @ rho @ rot).reshape(2, 2, 2, 2).sum(axis=(1, 3))
        rate = entropy(dephase(rho)) - entropy(rho) - h(probs[0, 1] + probs[1, 0])
        assert rate > 0.01


def rank_checks(d, n):
    # Construct SR-two vectors across A^n:B^n, regroup as (AB)^n.
    phi = outer(np.eye(d).ravel()) / d
    q = np.eye(d * d) - phi

    def evaluate(x, ops):
        y = x
        for axis, op in enumerate(ops):
            y = np.moveaxis(np.tensordot(op, y, axes=(1, axis)), 0, axis)
        return np.vdot(x, y).real

    for _ in range(26):
        z = rng.normal(size=(4, d**n)) + 1j * rng.normal(size=(4, d**n))
        v = z[:2].T @ z[2:]
        v /= np.linalg.norm(v)
        x = (
            v.reshape((d,) * (2 * n))
            .transpose([j for i in range(n) for j in (i, i + n)])
            .reshape((d * d,) * n)
        )
        base = evaluate(x, [q] * n)
        assert base >= (1 - 2 / d) ** n - 1e-12
        if d == 4:
            for k in range(1, n + 1):
                assert (
                    evaluate(x, [phi] * k + [q] * (n - k))
                    <= 2 ** (1 - k) * base + 1e-12
                )
        if d == 8:
            assert (
                evaluate(x, [q - phi / 23] * n)
                >= (10 / 13) ** n * evaluate(x, [q + phi / 23] * n) - 1e-12
            )
    # Unrestricted vector: the maximally entangled factor violates both conclusions.
    assert abs(np.trace(q @ phi)) < 1e-12
    assert np.trace((q - phi / 23) @ phi) < 0


if __name__ == "__main__":
    for d in range(2, 7):
        for mu in (0.03, 0.7, 1.0, 1.03):
            fourier(d, mu)
    hadamard()
    for args in ((4, 1), (4, 2), (4, 3), (8, 1), (8, 2)):
        rank_checks(*args)
    print(
        "20 Fourier checks including 5 non-PPT controls; rotated Hadamard checks passed."
    )
    print("130 grouped SR-two tests and unrestricted-rank controls passed.")
