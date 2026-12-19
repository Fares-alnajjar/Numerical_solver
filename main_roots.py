import sympy as sp
from logic_root import formatInputEquation, bisection, falsePosition, fixedPoint, newton, secant


def main():
    print("=" * 40)
    print("       ROOT FINDING SOLVER")
    print("=" * 40)

    print("\nChoose a method:")
    print("1. Bisection Method")
    print("2. False Position Method")
    print("3. Fixed Point Iteration")
    print("4. Newton-Raphson Method")
    print("5. Secant Method")

    try:
        choice = int(input("\nEnter your choice (1-5): "))

        if choice not in [1, 2, 3, 4, 5]:
            raise ValueError("Invalid choice. Choose between 1 and 5.")

        if choice == 3:
            eq = input("\nEnter the function g(x): ")
        else:
            eq = input("\nEnter the function f(x): ")

        f = formatInputEquation(eq)
        if f is None:
            raise ValueError("Invalid function format.")

        if choice == 1:
            a = float(input("Enter a: "))
            b = float(input("Enter b: "))
            error = float(sp.sympify(input("Enter error tolerance: ")))
            result = bisection(f, a, b, error)
            method = "Bisection Method"

        elif choice == 2:
            a = float(input("Enter a: "))
            b = float(input("Enter b: "))
            error = float(sp.sympify(input("Enter error tolerance: ")))
            result = falsePosition(f, a, b, error)
            method = "False Position Method"

        elif choice == 3:
            x0 = float(input("Enter initial guess x0: "))
            error = float(sp.sympify(input("Enter error tolerance: ")))
            result = fixedPoint(f, x0, error)
            method = "Fixed Point Iteration"

        elif choice == 4:
            x0 = float(input("Enter initial guess x0: "))
            error = float(sp.sympify(input("Enter error tolerance: ")))
            result = newton(f, x0, error)
            method = "Newton-Raphson Method"

        elif choice == 5:
            x0 = float(input("Enter first guess x0: "))
            x1 = float(input("Enter second guess x1: "))
            error = float(sp.sympify(input("Enter error tolerance: ")))
            result = secant(f, x0, x1, error)
            method = "Secant Method"

        if result is None:
            raise ValueError("Maximum iterations exceeded without a result.")

        print("\n" + "=" * 40)
        print("RESULT")
        print("=" * 40)
        print(f"Method: {method}")
        print(f"Function: {eq}")
        print()
        if not result["table"].empty:
            print(result["table"].to_string(index=False))
            print()
        if result["root"] is not None:
            print(f"Root ≈ {result['root']:.10f}")
        print(f"Message: {result['message']}")
        print("=" * 40)

    except (ValueError, TypeError, ZeroDivisionError) as e:
        print(f"\nError: {e}")


if __name__ == "__main__":
    main()
