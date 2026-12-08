"""Unpreconditioned vs diagonal-preconditioned CG on a scaled 1D Laplacian."""
from math import sqrt


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def solve(apply, b, diag, rtol=1e-10, limit=3000):
    if len(b) != len(diag) or any(d <= 0 for d in diag):
        raise ValueError("expected a positive preconditioner diagonal")
    target2 = rtol**2 * dot(b, b)
    x, r = [0.0]*len(b), b.copy()
    if dot(r, r) <= target2:
        return x, 0
    z = [v/d for v, d in zip(r, diag, strict=True)]
    p, rz = z.copy(), dot(r, z)
    for k in range(1, limit+1):
        ap = apply(p)
        curvature = dot(p, ap)
        if not curvature > 0:
            raise ValueError("nonpositive curvature")
        alpha = rz/curvature
        x = [u+alpha*v for u, v in zip(x, p, strict=True)]
        r = [u-alpha*v for u, v in zip(r, ap, strict=True)]
        if dot(r, r) <= target2:
            true_r = [u-v for u, v in zip(b, apply(x), strict=True)]
            if dot(true_r, true_r) <= target2:
                return x, k
            # Restart if the recursively maintained residual drifted.
            r = true_r
            z = [v/d for v, d in zip(r, diag, strict=True)]
            p, rz = z.copy(), dot(r, z)
            continue
        z = [v/d for v, d in zip(r, diag, strict=True)]
        new_rz = dot(r, z)
        beta = new_rz/rz
        p = [u+beta*v for u, v in zip(z, p, strict=True)]
        rz = new_rz
    raise RuntimeError("CG iteration limit")


def check():
    comparisons = []
    for n in (8, 16, 32):
        for seed in range(8):
            s = [10.0**((3*i+seed)%5/2) for i in range(n)]
            def apply(x):
                v = [d*y for d, y in zip(s, x, strict=True)]
                z = [0.0, *v, 0.0]
                return [d*(2*z[i+1]-z[i]-z[i+2]) for i, d in enumerate(s)]
            exact = [float((7*i+3*seed)%11-5) for i in range(n)]
            b = apply(exact)
            trial = []
            for diag in ([1.0]*n, [2*d*d for d in s]):
                x, k = solve(apply, b, diag)
                r = [u-v for u, v in zip(b, apply(x), strict=True)]
                assert sqrt(dot(r, r)/dot(b, b)) <= 1e-10
                assert max(abs(u-v) for u, v in zip(x, exact, strict=True)) < 3e-5
                trial.append(k)
            assert trial[1] <= n+1
            comparisons.append(trial)
    plain, jacobi = map(sum, zip(*comparisons))
    assert plain > jacobi
    assert solve(lambda x: x, [0.0], [1.0]) == ([0.0], 0)
    try:
        solve(lambda x: [-u for u in x], [1.0], [1.0])
    except ValueError:
        pass
    else:
        raise AssertionError("negative curvature should fail")
    print(f"48 solves and 2 edge cases passed; total iterations: CG={plain}, Jacobi PCG={jacobi}")


if __name__ == "__main__":
    check()
