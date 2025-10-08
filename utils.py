import math
import numpy as np

a = 1.1
b = 2.5
alpha = 0.4
beta = 0

def generate_terms(n, a, b):
    h = (b - a) / n
    return [a + (i + 0.5) * h for i in range(n)]

# poids function
def p(x):
    return (x - a)**(-alpha)

def f(x):
    return 0.5 * np.cos(2 * x) * np.exp(0.4 * x) + 2.4 * np.sin(1.5 * x) * np.exp(-6 * x) + 6 * x

def F(x):
    t = x + a
    return f(t) * p(t)

def medium_rectangle(n, a, b):
    h = (b - a) / n
    nodes = generate_terms(n, a, b)
    return h * sum(f(x) for x in nodes)

def left_rectangle(n, a, b):
    h = (b - a) / n
    nodes = [a + i * h for i in range(n)]
    return h * sum(f(x) for x in nodes)

def trapezoid(n, a, b):
    h = (b - a) / n
    nodes = [a + i * h for i in range(1, n)]
    return h * ((f(a) + f(b)) / 2 + sum(f(x) for x in nodes))

def simpson(n, a, b):
    
    h = (b - a) / n
    integral = f(a) + f(b)
    
    for i in range(1, n):
        x = a + i * h
        if i % 2 == 0:
            integral += 2 * f(x)
        else:
            integral += 4 * f(x)
    
    return integral * h / 3