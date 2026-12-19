import sympy as sp
from logic_integration import compositeTrabezoidal, compositeSimpson, gaussQuadrature, romberg


def main():
    print("=" * 40)
    print("       NUMERICAL INTEGRATION SOLVER")
    print("=" * 40)

    print("\nChoose an integration method:")
    print("1. Composite Trapezoidal Rule")
    print("2. Composite Simpson's 1/3 Rule")
    print("3. Gaussian Quadrature (3 points)")
    print("4. Romberg Integration")

    try:
        choice = int(input("\nEnter your choice (1-4): "))

        if choice not in [1, 2, 3, 4]:
            raise ValueError("Invalid choice. Choose between 1 and 4.")

        eq = input("\nEnter the function f(x): ")
        a = float(input("Enter lower limit a: "))
        b = float(input("Enter upper limit b: "))

        if choice == 1:
            n = int(input("Enter number of subintervals n: "))
            result = compositeTrabezoidal(eq, n, a, b)
            method = "Composite Trapezoidal Rule"

        elif choice == 2:
            n = int(input("Enter number of subintervals n (even): "))
            result = compositeSimpson(eq, n, a, b)
            method = "Composite Simpson's 1/3 Rule"

        elif choice == 3:
            result = gaussQuadrature(eq, a, b)
            method = "Gaussian Quadrature"

        elif choice == 4:
            error = float(
                sp.sympify(input("Enter error tolerance: "))
            )
            max_iter = int(input("Enter maximum iterations: "))
            result = romberg(eq, a, b, error, max_iter)
            method = "Romberg Integration"

        print("\n" + "=" * 40)
        print("RESULT")
        print("=" * 40)
        print(f"Method: {method}")
        print(f"Function: {eq}")
        print(f"Interval: [{a}, {b}]")
        print(f"Integral ≈ {float(result):.10f}")
        print("=" * 40)

    except (ValueError, TypeError, ZeroDivisionError) as e:
        print(f"\nError: {e}")


if __name__ == "__main__":
    main()
