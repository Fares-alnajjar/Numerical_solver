import sympy as sp
from logic_systems import (
    extractCoefficients,
    diagonallyCheck,
    jacobi,
    gauss,
    relaxation,
    sor,
    newton_raphson_system,
)


def main():
    print("=" * 40)
    print("       SYSTEM OF EQUATIONS SOLVER")
    print("=" * 40)

    print("\nChoose a method:")
    print("1. Jacobi Method")
    print("2. Gauss-Seidel Method")
    print("3. Relaxation Method")
    print("4. SOR Method")
    print("5. Newton-Raphson (Nonlinear System)")

    try:
        choice = int(input("\nEnter your choice (1-5): "))

        if choice not in [1, 2, 3, 4, 5]:
            raise ValueError("Invalid choice. Choose between 1 and 5.")

        n = int(input("Enter number of equations n (max 10): "))
        if n < 1 or n > 10:
            raise ValueError("n must be between 1 and 10.")

        if choice == 5:
            print("\nEnter each equation in the form f(x1, x2, ...) = 0")
            print("(write only the left side, e.g. x1**2 + x2**2 - 4)")
            equations = []
            for i in range(n):
                equations.append(input(f"Equation {i + 1}: "))

            x0 = [float(v) for v in input(f"Enter {n} initial guesses (space separated): ").split()]
            if len(x0) != n:
                raise ValueError(f"You must enter exactly {n} initial guesses.")

            error = float(sp.sympify(input("Enter error tolerance: ")))
            result = newton_raphson_system(equations, x0, error)
            method = "Newton-Raphson (Nonlinear System)"

        else:
            print("\nEnter each equation with two sides, e.g. 4*x1 + x2 = 5")
            equations = []
            coff = []
            const = []
            for i in range(n):
                eq = input(f"Equation {i + 1}: ")
                extracted = extractCoefficients(eq, n)
                if extracted is None:
                    raise ValueError(f"Invalid linear equation: {eq}")
                equations.append(eq)
                coff.append(extracted[0])
                const.append(extracted[1])

            if not diagonallyCheck(coff):
                raise ValueError("The system is not diagonally dominant.")

            if choice == 4:
                w = float(input("Enter relaxation factor w: "))

            error = float(sp.sympify(input("Enter error tolerance: ")))

            if choice == 1:
                result = jacobi(coff, const, error)
                method = "Jacobi Method"

            elif choice == 2:
                result = gauss(coff, const, error)
                method = "Gauss-Seidel Method"

            elif choice == 3:
                result = relaxation(coff, const, error)
                method = "Relaxation Method"

            elif choice == 4:
                result = sor(coff, const, w, error)
                method = "SOR Method"

        print("\n" + "=" * 40)
        print("RESULT")
        print("=" * 40)
        print(f"Method: {method}")
        for i, eq in enumerate(equations):
            print(f"Equation {i + 1}: {eq}")
        print()
        if not result["table"].empty:
            print(result["table"].to_string(index=False))
            print()
        if result["root"] is not None:
            for i, value in enumerate(result["root"]):
                print(f"x{i + 1} ≈ {value:.10f}")
        print(f"Message: {result['message']}")
        print("=" * 40)

    except (ValueError, TypeError, ZeroDivisionError) as e:
        print(f"\nError: {e}")


if __name__ == "__main__":
    main()
