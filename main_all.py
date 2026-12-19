from main_integration import main as integration_main
from main_roots import main as roots_main
from main_systems import main as systems_main


def main():
    print("=" * 40)
    print("       NUMERICAL ANALYSIS SOLVER")
    print("=" * 40)

    print("\nChoose a topic:")
    print("1. Numerical Integration")
    print("2. Root Finding (Single Equation)")
    print("3. Systems of Equations")

    try:
        choice = int(input("\nEnter your choice (1-3): "))

        if choice not in [1, 2, 3]:
            raise ValueError("Invalid choice. Choose between 1 and 3.")

    except (ValueError, TypeError) as e:
        print(f"\nError: {e}")
        return

    print()

    if choice == 1:
        integration_main()

    elif choice == 2:
        roots_main()

    elif choice == 3:
        systems_main()


if __name__ == "__main__":
    main()
