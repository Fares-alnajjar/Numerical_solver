import numpy as np
import math
import pandas as pd
import sympy as sp
from sympy import symbols, diff, lambdify

x = sp.symbols('x')
variables = (x)

math_locals = {
    'x': x
}

math_locals.update({
    'sin': sp.sin,
    'cos': sp.cos,
    'tan': sp.tan,
    'cot': sp.cot,
    'sec': sp.sec,
    'csc': sp.csc,

    'asin': sp.asin,
    'acos': sp.acos,
    'atan': sp.atan,
    'acot': sp.acot,

    'sinh': sp.sinh,
    'cosh': sp.cosh,
    'tanh': sp.tanh,

    'exp': sp.exp,
    'log': sp.log,
    'ln': sp.log,

    'sqrt': sp.sqrt,
    'cbrt': sp.cbrt,
    'Abs': sp.Abs,

    'pi': sp.pi,
    'E': sp.E,
    'oo': sp.oo,

    'floor': sp.floor,
    'ceiling': sp.ceiling,
    'factorial': sp.factorial,
    'Min': sp.Min,
    'Max': sp.Max,
})


def formatInputEquation(eq_str):
    eq_str = eq_str.strip() 

    try:
        eq = sp.sympify(eq_str, locals=math_locals)
        return eq

    except (sp.SympifyError, ValueError, TypeError):
        return None

def compositeTrabezoidal (eq,n,a,b):
    f = formatInputEquation(eq)
    h = (b-a)/n
    res = 0
    res += f.subs('x',a)
    res += f.subs('x',b)
    for i in range(1,n):
        res+= 2*f.subs('x',a+i*h)
    res*=h
    res/=2
    return res 

def compositeSimpson (eq,n,a,b):
    f = formatInputEquation(eq)
    if n%2!=0:
        raise ValueError("n must be even")
    h = (b-a)/n
    res = 0
    res += f.subs('x',a)
    res += f.subs('x',b)
    for i in range(2,n+1):
        if i%2!=0:
            res+= 2*f.subs('x',a+(i-1)*h)
        else:
            res+= 4*f.subs('x',a+(i-1)*h)
    res*=h
    res/=3
    return res

def gaussQuadrature(eq,a,b):
    f = formatInputEquation(eq)
    c1 = (b-a)/2
    c2 = (b+a)/2
    f = f.subs(x,c1*x+c2)
    res = 5*f.subs(x,(0.6)**0.5)
    res += 5*f.subs(x,-(0.6)**0.5)
    res += 8*f.subs(x,0)
    res/=9
    res*=c1
    return res

def romberg(eq,a,b,error,max_iter=50):
    f = formatInputEquation(eq)
    c1 = (b-a)
    c2 = a
    f = f.subs(x,c1*x+c2)
    f*=c1
    res = f.subs(x,0)
    res += f.subs(x,1)
    # res*=c1 
    res/=2
    for i in range(1,max_iter):
        temp = res 
        c = 0
        for j in range(1,2**(i-1)):
            c+= f.subs(x,((2*j)-1)/(2**i))
        # c*=c1    
        res = (2**(i-1))*res 
        res+=c
        res/=2**i
        if abs(float(temp-res)) <= error:
            return res
    raise ValueError(f"Maximum iterations exceeded. Last result: {res}")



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
