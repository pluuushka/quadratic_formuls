import math

a = 1.1
b = 2.5
alpha = 0.4
beta = 0

def generate_terms(n, a, b):
    h = (b - a) / n
    return [a + (i + 0.5) * h for i in range(n)]

def f(x):
    return 0.5 * math.cos(2 * x) * math.exp(2 * x / 5) + 2.4 * math.sin(1.5 * x) * math.exp(-6 * x) + 6 * x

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