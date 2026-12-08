# Reading plan

## Start with the object you want to trust

Read [matrix–vector multiplication](01.md), [norms](03.md), and [conditioning](12.md). Then try a two-by-two example where the same right-hand-side change gives a much larger solution change. The matrix property explains the sensitivity; a different solver cannot remove it.

| Goal | Start here | Check before moving on |
| --- | --- | --- |
| Fit inconsistent data | [6](06.md), [7](07.md), [10](10.md), [11](11.md), [18](18.md) | Is the fit unique? Are the coefficients? |
| Solve a dense system | [20](20.md)–[23](23.md) | What structure justifies the factorization? |
| Extract eigenpairs | [24](24.md)–[29](29.md) | What does an eigenpair residual establish for symmetric versus nonnormal A? |
| Work without building the matrix | [32](32.md), [33](33.md), [35](35.md), [38](38.md)–[40](40.md) | What residual is being minimized, and what is its actual cost? |

## Practical workflow

1. State the mathematical input, desired output and acceptable error.
2. Choose a method that fits the dimensions, structure and interface. A dense triangular factor can be reused; a matrix-free solver needs only a suitable operator application.
3. Check a scaled residual independently. For a factorization, check the claimed structural property too. For uncertain forward accuracy, estimate conditioning.
4. Change one parameter, such as rank gap or scaling. A result that passes only on a friendly synthetic fixture is not a general accuracy guarantee.

## Run two experiments

- [QR lab](qr-lab.md): compare two different measures of a computed factorization on nearly dependent columns.
- [CG lab](cg-lab.md): compare original residuals and iteration counts before and after diagonal preconditioning.

## Source and scope

The [authors’ 1997 edition page](https://people.maths.ox.ac.uk/trefethen/text.html) links to the original contents and sample lectures. The 40 numbered lectures and appendix use that edition’s order. Within each lecture, the guide follows the sequence of the book’s unnumbered topics with paraphrased navigation headings. Worked checks and labs are original. This guide is a companion to the book, not a reproduction of it.
