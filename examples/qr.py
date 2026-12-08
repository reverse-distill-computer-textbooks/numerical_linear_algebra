"""Small dense QR experiments; column arrays internally, no dependencies."""
from math import hypot, sqrt


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def thin_qr(a, method):
    """Factor a finite tall matrix with numerically independent columns.

    This scale-aware guard is pedagogical, not a rank-revealing factorization.
    """
    m, n = len(a), len(a[0]) if a else 0
    if not 0 < n <= m or any(len(row) != n for row in a):
        raise ValueError("expected a tall rectangular matrix")
    if method not in ("classical", "modified", "householder"):
        raise ValueError("unknown method")
    cols = [list(col) for col in zip(*a)]
    threshold = 8 * 2**-52 * max(hypot(*c) for c in cols)
    q, r = [], [[0.0]*n for _ in range(n)]
    if method != "householder":
        for j, c in enumerate(cols):
            v = c.copy()
            for i, qi in enumerate(q):
                r[i][j] = dot(qi, c if method == "classical" else v)
                v = [x-r[i][j]*y for x, y in zip(v, qi, strict=True)]
            r[j][j] = scale = hypot(*v)
            if scale <= threshold:
                raise ValueError("numerically dependent columns")
            q.append([x/scale for x in v])
        return q, r

    reflectors = []
    for j in range(n):
        v = cols[j][j:]
        scale = hypot(*v)
        if scale <= threshold:
            raise ValueError("numerically dependent columns")
        # Normalize before adding the signed unit to avoid scale-dependent overflow.
        v = [z/scale for z in v]
        v[0] += 1 if v[0] >= 0 else -1
        length = hypot(*v)
        v = [z/length for z in v]
        reflectors.append(v)
        for col in cols[j:]:
            h = 2*dot(v, col[j:])
            for i, z in enumerate(v, j):
                col[i] -= h*z
        for k in range(j, n):
            r[j][k] = cols[k][j]
    for j in range(n):
        c = [float(i == j) for i in range(m)]
        for k in reversed(range(n)):
            v = reflectors[k]
            h = 2*dot(v, c[k:])
            for i, z in enumerate(v, k):
                c[i] -= h*z
        q.append(c)
    return q, r


def measure(a, q, r):
    n = len(q)
    reconstruction = sqrt(sum(
        (x-sum(q[k][i]*r[k][j] for k in range(n)))**2
        for i, row in enumerate(a) for j, x in enumerate(row)
    )) / sqrt(sum(x*x for row in a for x in row))
    orthogonality = sqrt(sum(
        (dot(q[i], q[j])-(i == j))**2 for i in range(n) for j in range(n)
    ))
    return reconstruction, orthogonality


def lauchli(eps):
    return [[1.0]*3] + [[eps*float(i == j) for j in range(3)] for i in range(3)]


def self_check():
    methods = ("classical", "modified", "householder")
    for seed in range(1024):
        # The leading symmetric block is strongly diagonally dominant.
        a = [[(16.0 if i == j else 0.0) +
              float(((i+j+2)*(seed+5)+(i*j+1)*(seed//7+3)) % 17-8)/8
              for j in range(3)] for i in range(5)]
        for method in methods:
            recon, orth = measure(a, *thin_qr(a, method))
            assert recon < 3e-15 and orth < 3e-15, (seed, method, recon, orth)
    for method in methods:
        try:
            thin_qr([[1., 1.], [0., 0.], [0., 0.]], method)
        except ValueError:
            pass
        else:
            raise AssertionError(f"{method} accepted duplicate axis column")
    scores = [measure(lauchli(1e-8), *thin_qr(lauchli(1e-8), m)) for m in methods]
    assert all(rec < 3e-15 for rec, _ in scores)
    assert scores[0][1] > 0.3
    assert scores[1][1] < 1e-6
    assert scores[2][1] < 3e-15
    for method, (recon, orth) in zip(methods, scores, strict=True):
        print(f"{method:12s} relative residual={recon:.3e} orthogonality={orth:.3e}")
    print("3072 well-conditioned factorizations, 3 rank guards and 3 stress cases passed")


if __name__ == "__main__":
    self_check()
