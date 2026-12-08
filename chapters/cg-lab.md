# Lab · Check the original residual after preconditioning

## Build an operator with a known answer

Let T be tridiagonal with 2 on the diagonal, −1 just off the diagonal, and zero boundary values. Its energy is a sum of squared differences, including the differences to the two boundaries. For a positive diagonal scaling S, A=STS remains SPD because xᵀAx=(Sx)ᵀT(Sx). Apply A with two diagonal scalings and one stencil instead of storing the matrix. Pick xₛ beforehand and set b=Axₛ.

## Compare two solves

Use the same recurrence with M=I for ordinary CG and M=diag(A)=2S² for Jacobi PCG. Apply M⁻¹ by elementwise division. The symmetric transformed operator M⁻¹ᐟ²AM⁻¹ᐟ² is T/2, so this preconditioner removes the artificial scale variation but does not remove the stencil’s mesh-dependent conditioning.

Use ‖b−Ax‖₂/‖b‖₂≤10⁻¹⁰ as the measured acceptance test and separately compare the computed x with xₛ. Before accepting, recompute b−Ax from the original operator. A recursively updated residual can drift; in that case the demo restarts its recurrence from the recomputed value. Positive curvature is necessary but not a general test that the supplied operator is SPD.

## Run and inspect

- [Python source](../examples/cg.py)
- [Rust source](../examples/cg.rs)

```bash
python3 examples/cg.py
rustc --edition=2021 -D warnings examples/cg.rs -o cg-lab
./cg-lab
```

Each version checks 48 solves across 24 small SPD fixtures plus two edge cases (zero right-hand side and negative curvature). In the checked runs PCG took 448 total iterations, versus 525 in Python and 528 in Rust for ordinary CG. Rounding can change the exact counts; fewer iterations here do not imply less wall time on every problem. See [CG](38.md) and [preconditioning](40.md).
