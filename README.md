# Partial Key Exposure Attacks on Common Prime RSA

A SageMath implementation of lattice-based **Partial Key Exposure (PKE)** attacks
on **Common Prime RSA (CP-RSA)**, built around Coppersmith's method
(Jochemsz–May strategy) with LLL/BKZ reduction via
[`fpylll`](https://github.com/fplll/fpylll).

> Research code for an undergraduate thesis in cryptanalysis (Politeknik Siber
> dan Sandi Negara). It reproduces the single-block PKE attack on CP-RSA and
> provides a framework for a new **two non-consecutive blocks** scenario.

## Background

In CP-RSA (Hinek, 2006) the primes share a large common factor `g`:

```
p = 2*g*a + 1,   q = 2*g*b + 1,   gcd(a, b) = 1,   λ(N) = lcm(p-1, q-1) = 2*g*a*b
```

so the RSA key equation becomes `e*d = 2*g*a*b*k + 1`. A PKE attacker who learns
part of the private exponent `d` can try to factor `N`. Writing the leaked key as

```
d = D0 + 2^{t1}*x1 + 2^{t2}*x2          (two unknown blocks x1, x2)
```

and combining the two congruences `e*d-1+b*k ≡ 0 (mod p)`,
`e*d-1+a*k ≡ 0 (mod q)` yields the modular relation

```
g(x1, x2, y, z) = (A + y)(A + z) ≡ 0 (mod N),
A = (e*D0 - 1) + e*2^{t1}*x1 + e*2^{t2}*x2,   y = a*k,   z = b*k
```

whose small roots are recovered with a Coppersmith/Jochemsz–May lattice.

## What's here

| File | Purpose |
|------|---------|
| `cprsa_keygen.sage` | Generate CP-RSA instances for target `(n, γ, δ)` and split `d` into known/unknown blocks |
| `lattice_common.sage` | Core: target polynomial, **modular** Jochemsz–May lattice, `fpylll` LLL/BKZ reduction, root extraction |
| `baseline_zheng_nitaj.sage` | Single-block (trivariate) attack — baseline replication |
| `attack_two_block.sage` | Two non-consecutive blocks (four-variable) attack |
| `run_experiments.sage` | Parameter sweep, per-trial timeout, incremental CSV logging |
| `analyze_results.py` | Summary tables + success-rate plots from the CSV logs |

## Requirements

- **SageMath** 9.5+ (tested on SageMath 9.5, Python 3.10)
- **fpylll** (bundled with Sage; used for LLL and BKZ)

## Usage

```bash
# single-block baseline sweep, modulus n=256 bits, 20 trials per point
sage run_experiments.sage one 256 20

# two-block characterization
sage run_experiments.sage two 256 20

# summarize + plot
sage -python analyze_results.py
```

A single attack instance:

```python
sage: load("cprsa_keygen.sage"); load("lattice_common.sage")
sage: load("baseline_zheng_nitaj.sage")
sage: inst = gen_cprsa(256, 0.45, 0.15, rng_seed=1)
sage: leak = make_leak_one(inst, 0.30)          # ~30% of d unknown (LSB block)
sage: attack_one_block(inst, leak, m=2)["success"]
True
```

## Method notes

- The key relation is treated as a **modular** equation `g ≡ 0 (mod N)` (monic in
  the leading monomial `yz`), reduced with the Jochemsz–May integer/modular
  strategy. An earlier integer formulation `f = (A+y)(A+z) - N*y*z = 0` is
  mathematically exact but does not yield independent helper polynomials for this
  structure — the modular construction is the one that recovers roots.
- Reduction uses `fpylll` (LLL by default, optional BKZ). Root extraction uses
  Gröbner/`variety` over ℚ with a time budget.

## Results

See [`results/`](results/) (`summary.md`, CSV logs, and plots).

- **Single-block (baseline):** recovers `d` and factors `N` (verified `p·q = N`)
  in a characterized region. At `n = 256`, `m = 2` (`ω = 27`) the success rate
  reaches **~50%** at the sweet spot `γ = 0.45, δ = 0.15` (across ~26–45% unknown
  bits of `d`), and ~25–42% at `γ = 0.35, δ = 0.10`. The feasible region needs
  `δ` small relative to `γ`, because `y = a·k, z = b·k ≈ N^{δ-γ+1/2}` are not
  shrunk by leakage; for `δ ≥ 0.20` at `m = 2` no success was observed.
- **Two-block:** the four-variable formulation and `O(m^4)` lattice are
  implemented (`ω = 60` at `m = 2`, `180` at `m = 3`) and the target relation is
  verified, but full key recovery at practical sizes is **not yet achieved** with
  the generic construction — the reduced ideal stays 2-dimensional (2 of 4
  independent relations). This needs an optimized multi-block index set
  (à la Jiang–Zhou–Liu) or much larger `m`, noted as future work.

## References

- M. J. Hinek, *Another Look at Small RSA Exponents*, CT-RSA 2006.
- E. Jochemsz, A. May, *A Strategy for Finding Roots of Multivariate Polynomials…*, ASIACRYPT 2006.
- M. Zheng, A. Nitaj, *A Novel Partial Key Exposure Attack on Common Prime RSA*, AFRICACRYPT 2025.
- Z. Jiang, Y. Zhou, Y. Liu, *Partial Key Exposure Attacks on Prime Power RSA with Non-consecutive Blocks*, TCS 2024.

## License

MIT — see [LICENSE](LICENSE).
