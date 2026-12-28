"""Independent Python/Numba implementation of the two-coordinate BAOAB model.
No C++ binding or separate executable is needed. The random stream follows
the mt19937_64 engine and the libstdc++ polar normal convention.
"""

import math
import numpy as np
from numba import njit
from numpy import uint64 as U

W = math.sqrt(8.0)
T = 0.20
S = math.sqrt(T)
C = np.array((0.0, 0.1, 0.2, 0.4, 0.6, 0.7, 0.8, 1.0))
L = np.array((-0.8, -0.65, -0.50, -0.34, -0.12, 0.80))


@njit(cache=True)
def stream(seed):
    a = np.zeros(313, dtype=np.uint64)
    a[0] = U(seed)
    for i in range(1, 312):
        z = a[i - 1]
        a[i] = U(6364136223846793005) * (z ^ (z >> U(62))) + U(i)
    a[312] = U(312)
    return a


@njit(cache=True)
def word(a):
    i = np.int64(a[312])
    if i == 312:
        for j in range(312):
            z = (a[j] & U(0xFFFFFFFF80000000)) | (a[(j + 1) % 312] & U(0x7FFFFFFF))
            m = U(0xB5026F5AA96619E9) if z & U(1) else U(0)
            a[j] = a[(j + 156) % 312] ^ (z >> U(1)) ^ m
        i = 0
    z = a[i]
    a[312] = U(i + 1)
    z ^= (z >> U(29)) & U(0x5555555555555555)
    z ^= (z << U(17)) & U(0x71D67FFFEDA60000)
    z ^= (z << U(37)) & U(0xFFF7EEE000000000)
    return z ^ (z >> U(43))


@njit(cache=True, inline="always")
def uniform(a):
    z = word(a)
    return min(float(z) * 5.42101086242752217e-20, 0.9999999999999999)


@njit(cache=True)
def gauss(a):
    while True:
        u = 2.0 * uniform(a) - 1.0
        v = 2.0 * uniform(a) - 1.0
        r = u * u + v * v
        if 0.0 < r <= 1.0:
            z = math.sqrt(-2.0 * math.log(r) / r)
            return v * z, u * z


@njit(cache=True, inline="always")
def advance(x, v, q, p, g, h, b, s, vn, pn):
    """Two half kicks and half drifts around an exact stochastic velocity update."""
    d = W * q - g * x
    v += h * 0.5 * (4.0 * x * (1.0 - x * x) + g * d)
    p -= h * 0.5 * W * d
    x += h * 0.5 * v
    q += h * 0.5 * p
    v = b * v + s * vn
    p = b * p + s * pn
    x += h * 0.5 * v
    q += h * 0.5 * p
    d = W * q - g * x
    v += h * 0.5 * (4.0 * x * (1.0 - x * x) + g * d)
    p -= h * 0.5 * W * d
    return x, v, q, p


@njit(cache=True, nogil=True)
def direct(seed, ratio, h, duration=30000.0, warm=100.0):
    """Count forward events, A exposure steps and reverse events for all widths."""
    g = ratio * W
    a = stream(seed)
    x = -1.0 if seed % 2 == 0 else 1.0
    z1, z2 = gauss(a)
    z3, z4 = gauss(a)
    q = (g * x + S * z1) / W
    v, p = S * z2, S * z3
    b = math.exp(-h)
    s = math.sqrt(-T * math.expm1(-2.0 * h))
    last = np.full(8, int(x), np.int64)
    results = np.zeros((8, 3), np.int64)
    for j in range(-round(warm / h), round(duration / h)):
        z5, z6 = gauss(a)
        x, v, q, p = advance(x, v, q, p, g, h, b, s, z4, z5)
        z4 = z6
        for k in range(8):
            i = last[k]
            now = -1 if x <= -C[k] else (1 if x >= C[k] else i)
            if j >= 0:
                if i < 0:
                    results[k, 1] += 1
                    if now > 0:
                        results[k, 0] += 1
                elif now < 0:
                    results[k, 2] += 1
            last[k] = now
    assert math.isfinite(x + v + q + p)
    return results


@njit(cache=True, nogil=True)
def source(seed, ratio, initial):
    """Return the full phase-space state at each positive exit from core A."""
    h = 0.01
    b = math.exp(-h)
    s = math.sqrt(-T * math.expm1(-2.0 * h))
    g = ratio * W
    a = stream(1000 * seed + 1)
    z1, z2 = gauss(a)
    z3, z4 = gauss(a)
    x = 1.0 * initial
    v, q, p = S * z1, (g * x + S * z2) / W, S * z3
    history = initial
    n = ab = ba = exits = 0
    bank = np.zeros((20000, 5))
    for j in range(-10000, 3000000):
        if j == 0:
            first = history
        prev = x
        z5, z6 = gauss(a)
        x, v, q, p = advance(x, v, q, p, g, h, b, s, z4, z5)
        z4 = z6
        if j >= 0:
            n += int(history < 0)
            if prev <= L[0] and x > L[0]:
                assert exits < len(bank)
                bank[exits, 0] = x
                bank[exits, 1] = v
                bank[exits, 2] = q
                bank[exits, 3] = p
                bank[exits, 4] = j + 1
                exits += 1
        new = -1 if x <= L[0] else (1 if x >= L[5] else history)
        if j >= 0 and new != history:
            ab += int(new > 0)
            ba += int(new < 0)
        history = new
    assert exits > 0 and n > 0 and math.isfinite(x + v + q + p)
    return bank[:exits].copy(), np.array([initial, first, history, n, ab, ba, exits])


@njit(cache=True, nogil=True)
def branches(seed, ratio, bank, arm):
    """arm=0 retain, 1 new q, 2 new p, 3 new q and p. Same normal
    components across interventions. Future draws shift with hitting times."""
    nt = 4096
    h = 0.01
    g = ratio * W
    b = math.exp(-h)
    s = math.sqrt(-T * math.expm1(-2.0 * h))
    traces = np.zeros((5, nt, 3), np.uint16)
    entering = np.zeros((5, nt, 6), np.float64)  # x v q p q_used p_used
    pool = bank[:, :4].copy()
    for i in range(5):
        select = stream(1000 * seed + 10 + i)
        noise = stream(1000 * seed + 20 + i)
        redraw = stream(1000 * seed + 30 + i)
        child = np.empty((nt, 4))
        nh = 0
        for j in range(nt):
            k = int(uniform(select) * len(pool))
            x, v, q, p = pool[k]
            for m in range(4):
                entering[i, j, m] = pool[k, m]
            u1, u2 = gauss(redraw)
            if arm & 1:
                q = (g * x + S * u1) / W
            if arm & 2:
                p = S * u2
            entering[i, j, 4] = q
            entering[i, j, 5] = p
            cost = 0
            while L[0] < x < L[i + 1]:
                assert cost < 60000
                a1, a2 = gauss(noise)
                x, v, q, p = advance(x, v, q, p, g, h, b, s, a1, a2)
                cost += 1
            assert math.isfinite(x + v + q + p)
            traces[i, j, 0] = k
            traces[i, j, 1] = cost
            if x >= L[i + 1]:
                child[nh, 0] = x
                child[nh, 1] = v
                child[nh, 2] = q
                child[nh, 3] = p
                nh += 1
                traces[i, j, 2] = 1
        assert nh > 0
        pool = child[:nh].copy()
    return traces, entering


@njit(cache=True)
def extract():
    """Extract the first qualifying production passage of seed 870001."""
    h = 0.01
    b = math.exp(-h)
    s = math.sqrt(-T * math.expm1(-2 * h))
    a = stream(870001001)
    z1, z2 = gauss(a)
    z3, z4 = gauss(a)
    x = -1.0
    g = 0.8 * W
    v, q, p = S * z1, (g * x + S * z2) / W, S * z3
    history = -1
    start = 0
    nc = 0
    count = 0
    series = np.zeros((3000000, 5))
    for j in range(-10000, 3000000):
        prev = x
        z5, z6 = gauss(a)
        x, v, q, p = advance(x, v, q, p, g, h, b, s, z4, z5)
        z4 = z6
        if x <= -0.8:
            history = -1
            start = j
            nc = 0
        if prev <= 0 and x > 0 and history < 0:
            nc += 1
        if j >= 0:
            series[j] = np.array([j + 1.0, x, v, q, p])
        if x >= 0.8 and history < 0:
            if start > 80 and j > 0:
                count += 1
                if nc >= 2:
                    return series[start - 80 : j + 1].copy(), count, nc
            history = 1
    raise RuntimeError("No qualifying passage")
