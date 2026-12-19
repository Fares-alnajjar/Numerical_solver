import numpy as np
import math
import pandas as pd
import sympy as sp
from sympy import symbols, diff, lambdify

def make_result(table, root, message):
    if isinstance(table, pd.DataFrame):
        df = table
    else:
        df = pd.DataFrame(table)
        
    return {
        "table": df,
        "root":root,
        "message": message
    }
variables = sp.symbols('x1:11')

math_locals = {
    str(var): var for var in variables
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

def extractCoefficients(eq_str, n):
    try:
        lhs, rhs = eq_str.split('=')
        if eq_str.count('=') != 1:
            return None
        lhs = sp.sympify(lhs, locals=math_locals)
        rhs = sp.sympify(rhs, locals=math_locals)

        expression = sp.expand(lhs - rhs)
        
        poly = sp.Poly(expression, *variables[:n])

        if poly.total_degree() != 1:
            raise ValueError("Nonlinear equation!")
        
        coefficients = [
            float(poly.coeff_monomial(var))
            for var in variables[:n]
        ]
        constant = float(-poly.coeff_monomial(1))
        if not np.all(np.isfinite(coefficients)) or not math.isfinite(constant):
            return None
        return coefficients, constant

    except (ValueError, sp.SympifyError, TypeError,sp.PolynomialError):
        return None 

def diagonallyCheck(matrixCoff):
    n = len(matrixCoff)
    for i in range(n):
        diagonalElement = abs(matrixCoff[i][i])
        sum = 0
        for j in range(n):
            if i == j :
                continue
            sum += abs(matrixCoff[i][j])
        if sum >= diagonalElement:
            return False
    return True

# input must have two sides & diagonally dominant 
def jacobi(coff, const, erorr):
    ms = "max iterations exceeded"
    table = []
    n = len(const)
    temp = [0.0] * n
    x = [0.0] * n
    columns = ['iter'] + [f'x{j+1}' for j in range(n)] + ['error']
    for i in range(1000):
        for j in range(n):
            temp[j] = const[j] / coff[j][j]
            for k in range(n):
                if k == j:
                    continue
                temp[j] -= (coff[j][k] / coff[j][j]) * x[k]
        
        maxError = abs(temp[0] - x[0])
        for q in range(n):
            tempErorr = abs(temp[q] - x[q])
            if tempErorr > maxError:
                maxError = tempErorr
        
        x = temp.copy()
        table.append((i, *x, maxError))
        
        if maxError <= erorr:
            ms = "converged correctly"
            break
    df = pd.DataFrame(table, columns=columns)
    return make_result(df, x, ms)


def gauss(coff, const, erorr):
    ms = "max iterations exceeded"
    table = []
    n = len(const)
    x = [0.0] * n
    columns = ['iter'] + [f'x{j+1}' for j in range(n)] + ['error']
    for i in range(1000):
        temp = x.copy()
        for j in range(n):
            x[j] = const[j] / coff[j][j]
            for k in range(n):
                if k == j:
                    continue
                x[j] -= (coff[j][k] / coff[j][j]) * x[k]
        
        maxError = abs(temp[0] - x[0])
        for q in range(n):
            tempErorr = abs(temp[q] - x[q])
            if tempErorr > maxError:
                maxError = tempErorr
        
        table.append((i, *x, maxError))
        
        if maxError <= erorr:
            ms = "converged correctly"
            break
    df = pd.DataFrame(table, columns=columns)
    return make_result(df, x, ms)


def relaxation(coff, const, erorr):
    ms = "max iterations exceeded"
    table = []
    n = len(const)
    x = [0.0] * n
    r = [0.0] * n
    columns = ['iter'] + [f'x{j+1}' for j in range(n)] + [f'R{j+1}' for j in range(n)]
    for i in range(1000):
        for j in range(n):
            r[j] = const[j] / coff[j][j]
            for k in range(n):
                r[j] -= (coff[j][k] / coff[j][j]) * x[k]
        
        maxError = abs(r[0])
        key = 0
        for q in range(n):
            tempErorr = abs(r[q])
            if tempErorr > maxError:
                maxError = tempErorr
                key = q
        
        table.append((i, *x, *r))
        x[key] += r[key]
        
        if maxError <= erorr:
            ms = "converged correctly"
            break
    df = pd.DataFrame(table, columns=columns)
    return make_result(df, x, ms)


def sor(coff, const, w, erorr):
    ms = "max iterations exceeded"
    table = []
    n = len(const)
    x = [0.0] * n
    columns = ['iter'] + [f'x{j+1}' for j in range(n)] + ['error']
    for i in range(1000):
        temp = x.copy()
        for j in range(n):
            t = x[j]
            x[j] = const[j] / coff[j][j]
            for k in range(n):
                if k == j:
                    continue
                x[j] -= (coff[j][k] / coff[j][j]) * x[k]
            x[j] = (1 - w) * t + w * x[j]
        
        maxError = abs(temp[0] - x[0])
        for q in range(n):
            tempErorr = abs(temp[q] - x[q])
            if tempErorr > maxError:
                maxError = tempErorr
        
        table.append((i, *x, maxError))
        
        if maxError <= erorr:
            ms = "converged correctly"
            break
    df = pd.DataFrame(table, columns=columns)
    return make_result(df, x, ms)


def newton_raphson_system(equations_str, x0, erorr):
    ms = "max iterations exceeded"
    n = len(equations_str)
    
    equations = []
    for eq_str in equations_str:
        eq = formatInputEquation(eq_str)
        if eq is None:
            return make_result([], None, "Invalid equation format")
        equations.append(eq)
    
    varsUsed = variables[:n]
    J = [[diff(equations[i], varsUsed[j]) for j in range(n)] for i in range(n)]
    
    FLambdas = [lambdify(varsUsed, eq) for eq in equations]
    JLambdas = [[lambdify(varsUsed, J[i][j]) for j in range(n)] for i in range(n)]
    
    x = np.array(x0, dtype=float)
    table = []
    
    columns = ['iter'] + [f'x{j+1}' for j in range(n)] + [f'F{j+1}' for j in range(n)] + ['error']
    
    for i in range(1000):
        try:
            F_val = np.array([f(*x) for f in FLambdas], dtype=float)
            J_val = np.array([[JLambdas[j][k](*x) for k in range(n)] for j in range(n)], dtype=float)
        except Exception as e:
            df = pd.DataFrame(table, columns=columns)
            return make_result(df, x.tolist(), f"Error: {str(e)}")
        
        try:
            delta = np.linalg.solve(J_val, -F_val)
        except np.linalg.LinAlgError:
            df = pd.DataFrame(table, columns=columns)
            return make_result(df, x.tolist(), "Singular Jacobian")
        
        x_new = x + delta
        error = float(np.linalg.norm(delta))
        
        row = [i] + x.tolist() + F_val.tolist() + [error]
        table.append(tuple(row))
        
        if error <= erorr:
            x = x_new
            ms = "converged correctly"
            break
        
        x = x_new
    
    df = pd.DataFrame(table, columns=columns)
    return make_result(df, x.tolist(), ms)