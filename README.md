# Euler's Mathematics

A comprehensive reference book and companion Python library exploring Leonhard Euler's foundational contributions to mathematics.

## Overview

This project contains:

- **Euler's Mathematics** — a reference book covering Euler's work in analysis, number theory, graph theory, and more
- **Euler Student Guide** — an extended edition with exercises, solutions, and computational explorations
- **Python library** (`src/euler/`) — 14 implementation modules for Euler's algorithms and formulas
- **105 test functions and methods** across three test files

## Chapter Source Files

The `chapters/` directory contains 18 LaTeX source files (7,122 lines total):

| File | Topic | Lines |
|------|-------|------:|
| `ch01_totient.tex` | Euler's Totient Function and Theorems | 491 |
| `ch02_primes.tex` | Prime Numbers and Factorization | 667 |
| `ch03_perfect_amicable.tex` | Perfect Numbers and Amicable Pairs | 360 |
| `ch04_harmonic.tex` | Harmonic Series and Euler's Constant | 406 |
| `ch05_basel.tex` | Basel Problem and Riemann Zeta Function | 355 |
| `ch06_infinite_products.tex` | Infinite Products | 464 |
| `ch07_konigsberg.tex` | Königsberg Bridges and Graph Theory | 411 |
| `ch08_polyhedra.tex` | Polyhedra and Euler's Formula | 412 |
| `ch09_euler_formula.tex` | Euler's Formula and Identity | 377 |
| `ch10_gamma.tex` | Gamma Function and Reflection Formula | 478 |
| `ch12_euler_formula.tex` | Complex Analysis and Euler's Formula | 389 |
| `ch18_streamlines.tex` | Streamlines and Euler's Fluid Equations | 587 |
| `ch19_pdes.tex` | Numerical PDE Solvers | 383 |
| `ch20_euler_numbers.tex` | Euler Numbers and Tangent/Secant Expansions | 481 |
| `ch21_high_precision.tex` | High-Precision Computation | 555 |
| `ch22_partitions_calculus.tex` | Partitions, Power Sums, and Numerical ODEs | 120 |
| `ch23_continued_fractions_sums.tex` | Continued Fractions and Euler Sums | 73 |
| `ch24_variation_elliptic_mechanics.tex` | Variational Problems, Elliptic Integrals, and Mechanics | 113 |

These files are LaTeX chapter sources; the reference book also contains chapters written directly in `euler_book.tex`.

## Quick Start

### Build PDFs

```bash
make pdf
```

This builds `euler_book.pdf`. To build the companion guide, run
`make student-guide-pdf`.

### Run Tests

```bash
make test
```

### Install Package

```bash
make install
# or
pip install -e .
```

## Project Structure

```
Euler/
├── euler_book.tex                    # Main reference book
├── euler_student_guide.tex           # Student guide with exercises
├── Makefile                          # Build automation
├── pyproject.toml                    # Python package config
├── .gitignore                        # Excludes build artifacts
├── appendix/
│   ├── appendix_constants.tex
│   ├── appendix_glossary.tex
│   └── appendix_solutions.tex
├── chapters/                         # 18 chapter source files
│   ├── ch01_totient.tex
│   ├── ch02_primes.tex
│   └── ...
├── figures/                          # Diagrams and illustrations
├── src/euler/                        # Python library
│   ├── __init__.py
│   ├── calculus.py
│   ├── complex_analysis.py
│   ├── discovery.py
│   ├── euler_numbers.py
│   ├── fluid_dynamics.py
│   ├── graph_theory.py
│   ├── high_precision.py
│   ├── infinite_products.py
│   ├── infinite_series.py
│   ├── number_partitions.py
│   ├── number_theory.py
│   ├── pde_solvers.py
│   ├── polyhedron.py
│   └── special_functions.py
└── tests/
    ├── test_discovery.py
    ├── test_euler.py
    └── test_high_precision.py
```

## Python Library

The `euler` package implements algorithms from the book:

```python
from euler import (
    euler_totient,           # Euler's totient function
    euler_acceleration_alternating,  # Accelerate an alternating series
    euler_mascheroni_gamma,  # Euler-Mascheroni constant γ
    partition_function,     # Integer partition count
)

from euler.high_precision import (
    ScaledInt,               # Arbitrary precision integers
    pi_gauss_agm,            # AGM algorithm for π
    e_continued_fraction,    # Continued fraction for e
)
```

## Quality Metrics

| Metric | Value |
|--------|-------|
| Chapter source files | 18 (7,122 lines total) |
| Test functions and methods | 105 across 3 files |
| Reference book PDF artifact | 56 pages |
| Student Guide PDF artifact | 233 pages |

## Requirements

- Python 3.9+
- TeX Live (for PDF generation)
- pytest (for tests)

No external Python dependencies required — the library is pure Python.

## Building

```bash
# Build the reference book
make pdf

# Build the student guide
make student-guide-pdf

# Run all tests
make test

# Build PDF and run tests
make all

# Clean build artifacts
make clean
```

## License

MIT License

## References

- Euler, L. (1707-1783) — Original works and correspondence
- The book references standard mathematical texts and primary sources
