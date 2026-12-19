import numpy as np  
import sympy as sp
import pandas as pd
import math

def make_result(table, root, message):
    return {
        "table": pd.DataFrame(table),
        "root": root,
        "message": message
    }

def formatInputEquation(eq_str):
    eq_str = eq_str.strip()
    x = sp.Symbol('x')
    math_locals = {
        # Variables
        'x': x,
    
        # Trigonometric functions
        'sin': sp.sin,
        'cos': sp.cos,
        'tan': sp.tan,
        'cot': sp.cot,
        'sec': sp.sec,
        'csc': sp.csc,
    
        # Inverse trigonometric functions
        'asin': sp.asin,
        'acos': sp.acos,
        'atan': sp.atan,
        'acot': sp.acot,
    
        # Hyperbolic functions
        'sinh': sp.sinh,
        'cosh': sp.cosh,
        'tanh': sp.tanh,
    
        # Exponential and logarithmic functions
        'exp': sp.exp,
        'log': sp.log, # log(x) = ln(x) && log(x,2) = log(x) base 2
        'ln': sp.log,
    
        # Roots and powers
        'sqrt': sp.sqrt,
        'cbrt': sp.cbrt,
        'Abs': sp.Abs,
    
        # Mathematical constants
        'pi': sp.pi,
        'E': sp.E,
        'oo': sp.oo,
    
        # Other useful functions
        'floor': sp.floor,
        'ceiling': sp.ceiling,
        'factorial': sp.factorial,
        'Min': sp.Min,
        'Max': sp.Max,
    }
    try:
        eq = sp.sympify(eq_str,locals=math_locals)
    except(sp.SympifyError, ValueError)as e:
        print(f"invalid format: {e}")
        eq = None
    return eq

def bisection(f,a,b,error):
    fa = float(f.subs('x',a))
    fb = float(f.subs('x',b))
    table=[]
    print("f(a) =", fa)
    print("f(b) =", fb)
    if fa == 0:
        return make_result(table,float(a),"a is the exact root")
    elif fb == 0:
        return make_result(table,float(b),"b is the exact root")
    elif fb*fa < 0:
        c = 0
        pre = None
        for i in range(1000):# to avoid infinte loop
            pre = float(c)
            c =float((a+b)/2)
            fc = float(f.subs('x',c))
            # print(i," ",f"{a:.10f}"," ",f"{b:.10f}"," ",f"{c:.10f}"," ",f"{fc:.6f}")  #f"Root = {root:.6f}"
            table.append({
            "i": i,
            "a": a,
            "b": b,
            "c": c,
            "f(c)": fc,
            "Error": abs(c - pre) if pre is not None else None
            })
            if pre is not None and abs(pre-c) <= 0.5*error:
                return make_result(table, float(c), "Converged successfully")
            elif fc == 0:
                return make_result(table, float(c), "Exact root found")  
            elif fb*fc < 0:
                a = float(c)
                fa = float(fc)
            else:
                b = float(c) 
                fb = float(fc)   
    else: 
        return make_result(table, None, "Invalid interval: No sign change")    

def falsePosition(f,a,b,error):
    fa = float(f.subs('x',a))
    fb = float(f.subs('x',b))
    table =[]
    print("f(a) =", fa)
    print("f(b) =", fb)
    if fa == 0:
        return make_result(table,float(a),"a is the exact root")
    elif fb == 0:
        return make_result(table,float(b),"b is the exact root")  
    elif fb*fa < 0:
        c = 0
        pre = None
        # print(f"{'i':<8}{'a':<16}{'b':<16}{'c':<16}{'f(c)':<16}")
        for i in range(1000):# to avoid infinte loop
            fa = float(f.subs('x',a))
            fb = float(f.subs('x',b))
            pre = float(c)
            c =float(((a*fb)-(b*fa))/(fb-fa))
            fc = float(f.subs('x',c))
            table.append({
                        "i": i,
                        "a": a,
                        "b": b,
                        "c": c,
                        "f(c)": fc,
                        "Error": abs(c - pre) if pre is not None else None
                        })
            # print(i," ",f"{a:.10f}"," ",f"{b:.10f}"," ",f"{c:.10f}"," ",f"{fc:.6f}")  #f"Root = {root:.6f}"
            if pre is not None and abs(pre-c) <= 0.5*error:
                return make_result(table, float(c), "Converged successfully") 
            elif fc == 0:
                return make_result(table,float(c),"c is the exact root")  
            elif fb*fc < 0:
                a = float(c)
                fa = float(fc)
            else:
                b = float(c) 
                fb = float(fc)   
    else:
        return make_result(table, None, "Invalid interval: No sign change")  

def fixedPoint(g,x0,error):
    dg = sp.diff(g, 'x')
    table=[]
    # xi = float(g.subs('x',x0))
    xi = float(x0)
    state = "ok"
    for i in range(1000):
        pre = xi
        xi = float(g.subs('x',pre)) 
        g_test = float(dg.subs('x',pre))
        if(abs(g_test)>=1):
            return make_result(table, None, "convergence condition broken") 
        table.append({
          "i": i,
           "xi": pre,
           "xi+1": xi,
           "Error": abs(pre - xi),
         "|g'(xi)|": abs(g_test)
         })
        if abs(pre-xi) <= error:
            return make_result(table, float(xi), "convergence achived")
    if state == "ok": 
        return make_result(table, None, "max iterrations exceeded")

def newton(f,x0,error):
    df = sp.diff(f, 'x')
    ddf = sp.diff(df, 'x')
    table=[]
    # xi = float(g.subs('x',x0))
    xi = float(x0)
    for i in range(1000):
        pre = xi
        fx = float(f.subs('x',pre))
        fxd = float(df.subs('x',pre))
        fxdd = float(ddf.subs('x',pre))
        if fxd == 0:
            return make_result(table, None, "zero derivative")
        xi = float(pre-(fx/fxd)) 
        condition = abs(fx*fxdd) / abs(fxd**2)
        # if(condition>=1):
        #     return make_result(table, None, "convergence broken")
        table.append({
                  "i": i,
                   "xi": pre,
                   "xi+1": xi,
                   "Error": abs(pre - xi),
                 "Newton condition": abs(condition)
                 })
        if abs(pre-xi) <= error:
            return make_result(table, float(xi), "Converged successfully")
    return make_result(table, None, "max iterrations exceeded")
    # else:
    #     print(f"{'i':<8}{'xi':<16}{'xi+1':<16}{'Error':<16}{'condition':<16}")
    #     for row in table:
    #         print(f"{row[0]:<8}{row[1]:<16.10f}{row[2]:<16.10f}"f"{row[3]:<16.10f}{row[4]:<16.6f}")
    #     return table     

def secant(f,x0,x1,error):
    table=[]
    xi2 = float(x0)
    xi1 = float(x1)
    state = "ok"
    for i in range(1000):
        if not i == 0:
            xi2 = xi1
            xi1 = xi  
        fx1 = float(f.subs('x',xi1))
        fx2 = float(f.subs('x',xi2))
        if fx1 == fx2:
            return make_result(table, None, "zero denominator")
        xi = float(xi1-(((xi1-xi2)/(fx1-fx2)))*fx1) 
        table.append({
                  "i": i,
                   "x(i-2)": xi2,
                   "x(i-1)": xi1,
                   "xi": xi,
                   "Error": abs(xi1 - xi)
                 })
        if abs(xi1-xi) <= error:
            return make_result(table, float(xi), "Converged successfully")
    if state == "ok": 
        return make_result(table,None,"max iterrations exceeded without convergence")  
    # else:
    #     print(f"{'i':<8}{'x(i-2)':<16}{'x(i-1)':<16}{'xi':<16}{'Error':<16}")
    #     for row in table:
    #         print(f"{row[0]:<8}{row[1]:<16.10f}{row[2]:<16.10f}"f"{row[3]:<16.10f}{row[4]:<16.10f}")
    #     return table     
        




# f = input("enter f(x): ")    
# f = formatInputEquation(f)
# print(f)
# a = float(input("Enter a: "))
# b = float(input("Enter b: "))
# # res = bisection(f,a,b,10**-4)
# # print("result = ",res) 
# # res = falsePosition(f,a,b,10**-4)
# # print("result = ",res) 
# # table = fixedPoint(f,a,10**-5)
# # table = newton(f,a,10**-6)
# table = secant(f,a,b,10**-6)
# print(f"{'i':<8}{'xi':<16}{'xi+1':<16}{'Error':<16}{'|g_dash(xi)|':<16}")
# for row in table:
#     print(f"{row[0]:<8}{row[1]:<16.10f}{row[2]:<16.10f}"f"{row[3]:<16.10f}{row[4]:<16.6f}")



