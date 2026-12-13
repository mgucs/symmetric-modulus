# Frobenius bounds for the arithmetic symmetric modulus

**[Read the paper](paper.pdf)** · [LaTeX source](paper.tex) · [Verification code](checks/) · [Problem MI-09](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/main/matrix-inequalities-and-norms/MI-09/README.md)

Research preprint by [mgucs](https://github.com/mgucs), version 1.0, 13 December 2026. AI-assisted, open for independent review.

For a complex square matrix let $S(X)=(|X|+|X^*|)/2$, where $|X|=(X^*X)^{1/2}$. The problem asks for the least constant in

$$
\left\|S\left(\sum_{i=1}^{m}A_i\right)\right\|_p
\le c_p^{\mathrm{sym}}(m,n)
\left\|\sum_{i=1}^{m}S(A_i)\right\|_p
$$

for matrices of size $n$ and Schatten exponent $p$. We consider $m\ge 2$.

## Main results

- **Dimension three.** The sharp Frobenius constant is $\sqrt{3/(2\sqrt{2})}\approx 1.029884$ for every number of summands. The upper bound covers sums of full rank. Only this part uses an interval computation.
- **Every finite dimension.** The paper proves $c_2^{\mathrm{sym}}(m,n)<\sqrt{10}/3$ using a two-component vector inequality and two degree-14 polynomial checks.
- **Larger examples.** Two real matrices of size four already exceed the dimension-three value. In size six the construction gives the lower bound below.
- **Other exponents.** In size five, two summands strictly improve the lower curve recorded in MI-09 for every $1<p<\infty$. Allowing the dimension to double reduces the general problem to two summands.

The sharp dimension-free Frobenius constant remains open in this work. For every $m\ge2$,

$$
1.04260\ldots=\sqrt{\frac{11111121}{10221605}}
\le \sup_{n\ge 2} c_2^{\mathrm{sym}}(m,n)
\le \frac{\sqrt{10}}{3}=1.05409\ldots .
$$

## Reproduce the checks

From the repository root, use Python 3.9 or later and GCC or Clang on a 64-bit target supporting signed 128-bit integers and `__builtin_clzll`. No Python packages are needed.

```sh
python3 checks/check_bounds.py
g++ -std=c++17 -O3 -ftrapv checks/verify_S3.cpp -o verify_S3
./verify_S3
```

The Python script independently expands the polynomials by rational interpolation, prints their transformed coefficients and checks both integer examples. Its final lines should be

```text
minimum coefficients: [1600, 1600, 571, 4739]
squared ratios: 3233/2977 11111121/10221605
VERIFIED
```

The C++ program uses fixed-point integer arithmetic with outward rounding. It checks whole parameter boxes by inequalities proved in Section 6. The expected output is shown below.

```text
VERIFIED
outer=5591 certified=2796 inner=57103022 local=7322
max_depth_xy=20 max_depth_pw=23
```

An incomplete covering or failed arithmetic check exits with nonzero status. The inner count includes retries. To repeat the checked Clang build used here, run

```sh
clang++ -std=c++17 -O3 -fno-exceptions -fsanitize=undefined -fsanitize-trap=undefined checks/verify_S3.cpp -o verify_S3
./verify_S3
```

The authoring environment used Zig 0.13.0's Clang driver (`zig c++`) with these flags. Build the paper with `tectonic paper.tex`.

## Prior work and scope

The question is [Zhang, Problem 1.17](https://arxiv.org/abs/2603.01046) and [Bourin and Zhang, Problem 7.14](https://arxiv.org/abs/2610.30538). The [MI-09 entry](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/main/matrix-inequalities-and-norms/MI-09/README.md) records work by Matthew J. Colbrook and Danilo Hernandez. The lower example in dimension three was known. [Carptopus, Theorem 1.3](https://doi.org/10.5281/zenodo.23395582) treats the Frobenius problem when the sum has rank at most two.

This is a partial result on MI-09. It does not determine the sharp constants for all exponents and dimensions.

## Review and provenance

The initial proof and C++ verifier were developed with ChatGPT. OpenAI Codex contributed to the mathematical extensions, writing, literature search and reproducibility checks. The programs certify particular scalar statements. The mathematical reductions still require independent review. There is no claim of external peer review or formal verification. Reports identifying an equation, a counterexample or a reproducible discrepancy are welcome in [Issues](https://github.com/mgucs/symmetric-modulus/issues).
