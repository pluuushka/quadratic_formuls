import numpy as np
from utils import *
from hauss import *
from newton_cotec import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

a = 1.1
b = 2.5
alpha = 0.4
beta = 0
k = 100

# F(2.5) - F(1.1), where F is integral
integral = 14.273141 

# F(2.5) - F(1.1), where F is integral with p(x)
integral_p = 18.6029
 
n_values = [10, 20, 50, 100, 150]



errors_med_rec = []
errors_left_rec = []
errors_trap = []
errors_simpson = []
errors_newton_cotec = []



for n in n_values:
    # Medium rectangle
    approx_med = medium_rectangle(n, a, b)
    errors_med_rec.append(abs(integral - approx_med))
    
    # Left rectangle 
    approx_left = left_rectangle(n, a, b)
    errors_left_rec.append(abs(integral - approx_left))
    
    # Trapezoid
    approx_trap = trapezoid(n, a, b)
    errors_trap.append(abs(integral - approx_trap))
    
    # Simpson
    approx_simp = simpson(n, a, b)
    errors_simpson.append(abs(integral - approx_simp))

    h = (b - a) / n
    result_newton_cotec = 0

    # Newton-Cotec
    for j in range(n):
        a_i = a + j * h
        b_i = a + (j + 1) * h
        z_i = (a_i + b_i) / 2.0

        x_values = [a_i, z_i, b_i]
        A = coefs_newton_cotec(n, 3, alpha, beta, a_i, b_i)

        for i in range(3):
            result_newton_cotec += A[i] * f(x_values[i])
            print("result nc = ", result_newton_cotec)

    errors_newton_cotec.append(abs(result_newton_cotec - integral_p))
    

h = (b - a) / k
result_hauss = 0
for j in range(k):
    
    a_i = a + j * h
    b_i = a + (j + 1) * h

    print(f"a_i, b_i = {a_i:.6f}, {b_i:.6f}")
    A = coef_of_quadratic_formula(k, 3, alpha, beta, a_i, b_i)
        
    x_values = cardano(k, 3, alpha, beta, a_i, b_i)

    for i in range(3):
        result_hauss += A[i] * f(x_values[i])

print(f"Gauss = {result_hauss}")

plt.figure(figsize=(10, 6))
plt.plot(n_values, errors_med_rec, 'o-', label='Medium Rectangle')
plt.plot(n_values, errors_left_rec, 's-', label='Left Rectangle')
plt.plot(n_values, errors_trap, '^-', label='Trapezoid')
plt.plot(n_values, errors_simpson, 'd-', label='Simpson')
plt.plot(n_values, errors_newton_cotec, 'x-', label='Newton-Cotec')

plt.xlabel('Number of intervals (n)')
plt.ylabel('Absolute Error')
plt.title('Comparison of Integration Methods')
plt.yscale('log') 
plt.xscale('log')

plt.xticks(n_values, [str(n) for n in n_values])

plt.legend()
plt.grid(True)
plt.savefig('integration_errors.png', dpi=300, bbox_inches='tight')
plt.close()

print("Graphic saved as 'integration_errors.png'")




