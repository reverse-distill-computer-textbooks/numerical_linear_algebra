# Lab · When a small QR residual misleads

## Same matrix, independent checks

Use four rows and three columns: row one is all ones; the bottom three rows are εI. With ε=10⁻⁸, all three columns are almost parallel but linearly independent. The Gram matrix is the all-ones matrix plus ε²I, so the squared singular values are 3+ε², ε², ε². Each algorithm works on A directly, not on that Gram matrix.

![Three columns share a dominant component and differ only in their separate small components](../diagrams/qr-fixture.svg)

Measure both ‖A−QR‖F/‖A‖F and ‖QᵀQ−I‖F. The first checks whether the factors reconstruct the input. The second checks a distinct condition: whether Q is close to orthonormal. Only testing the first could permit the wrong projector QQᵀ.

## What to expect

The classical variant projects against the original column each time. The modified variant projects the current residual. Householder works with reflectors, choosing the sign that avoids cancellation in their construction. In the checked runs all three had residual below 3×10⁻¹⁵, but orthogonality defects were roughly 0.71, 1.2×10⁻⁸ and below 2×10⁻¹⁶, respectively. These values are observations on one fixture, not general method bounds.

| Trial | Independent check |
| --- | --- |
| 1,024 well-conditioned tall inputs × 3 methods | Both metrics below 3×10⁻¹⁵ |
| Identical axis columns | Each implementation rejects the second column |
| Nearly dependent columns | Compare metrics rather than choosing by reconstruction alone |

No pivoting, blocked kernels, rank-revealing guarantees or arbitrary dynamic-range handling are provided.

## Run and inspect

- [Python source](../examples/qr.py)
- [Rust source](../examples/qr.rs)

```bash
python3 examples/qr.py
rustc --edition=2021 -D warnings examples/qr.rs -o qr-lab
./qr-lab
```

Change ε while keeping the stress-test assertions tied to the original fixture. Which metric first tells you that the computed basis is unreliable? Read [Gram–Schmidt](08.md), [Householder transformations](10.md), and [Householder stability](16.md) for the separate mechanisms.
