# Numerical Linear Algebra — study companion

Original lecture-by-lecture notes for Lloyd N. Trefethen and David Bau III's *Numerical Linear Algebra*, SIAM, April 1997. Start with the [reading plan](chapters/reading-plan.md). All 40 lectures and the appendix follow the [authors' edition-specific contents](https://people.maths.ox.ac.uk/trefethen/text.html). Subtopics inside each lecture follow the 1997 print sequence where identifiable; their headings are paraphrased. The worked checks and runnable labs are original. The [SIAM edition record](https://doi.org/10.1137/1.9780898719574) gives the print edition and identifiers.

## Read locally

From the repository root, run `python3 -m http.server 8000 --bind 127.0.0.1` and open `http://localhost:8000/`. The reader has full-text search, a lecture index, section links and code previews. It fetches pinned Markdown, sanitization and highlighting scripts from a CDN; the Markdown files can also be read directly without those scripts.

## Run the experiments

Python 3.10+ and a Rust compiler with edition 2021 support. No third-party runtime packages for the labs.

```sh
python3 examples/qr.py
rustc --edition=2021 -D warnings examples/qr.rs -o qr-lab
./qr-lab
python3 examples/cg.py
rustc --edition=2021 -D warnings examples/cg.rs -o cg-lab
./cg-lab
```

[QR](chapters/qr-lab.md) checks residual and orthogonality independently. [CG](chapters/cg-lab.md) compares ordinary and Jacobi-preconditioned iterations using the original residual and a known solution. Both are deliberately small teaching implementations, not substitutes for production numerical libraries.

The [MIT license](LICENSE) applies to this companion's original material, not to the referenced book or the reader’s third-party libraries. This is not a SIAM publication.
