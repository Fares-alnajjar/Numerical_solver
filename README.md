# Numerical Solver

A simple command-line tool for common numerical analysis methods, built with Python and SymPy.

## Features

**Numerical Integration**
- Composite Trapezoidal Rule
- Composite Simpson's 1/3 Rule
- Gaussian Quadrature (3 points)
- Romberg Integration

**Root Finding (single equation)**
- Bisection
- False Position
- Fixed Point Iteration
- Newton-Raphson
- Secant

**Systems of Equations**
- Jacobi
- Gauss-Seidel
- Relaxation
- SOR
- Newton-Raphson (nonlinear systems)

## Requirements

- Python 3.8+
- numpy, pandas, sympy

```bash
pip install numpy pandas sympy
```

## Usage

```bash
python main_all.py
```

Then pick a topic and a method from the menu and follow the prompts.

Example input:

```
Enter the function f(x): sin(x)
Enter lower limit a: 0
Enter upper limit b: pi
```

Supported functions include `sin`, `cos`, `tan`, `exp`, `log`, `ln`, `sqrt`, `pi`, `E`, and more. Use `**` for powers (e.g. `x**2`).

For systems of equations, name the variables `x1` to `x10` (e.g. `4*x1 + x2 = 5`).

## Project Structure

| File | Description |
|------|-------------|
| `main_all.py` | Entry point with the main menu |
| `main_integration.py` | Numerical integration interface |
| `main_roots.py` | Root finding interface |
| `main_systems.py` | Systems of equations interface |
| `logic_integration.py` | Integration methods |
| `logic_root.py` | Root finding methods |
| `logic_systems.py` | Linear and nonlinear system solvers |
