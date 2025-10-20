import numpy as np
from utils import *
from hauss import *
from newton_cotec import *
from richardson_eitken_newton_cotec import *
from richardson_eitken_hauss import * 
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scipy.integrate as spi

a = 1.1
b = 2.5
alpha = 0.4
beta = 0
k = 100

# F(2.5) - F(1.1), where F is integral
integral, error_estimate_1 = spi.quad(f, 1.1, 2.5)

# F(2.5) - F(1.1), where F is integral with p(x)
integral_p, error_estimate = spi.quad(F, 1.1, 2.5)
 
n_values = [5, 10, 20, 50, 100]



errors_med_rec = []
errors_left_rec = []
errors_trap = []
errors_simpson = []
errors_newton_cotec = []
errors_hauss = []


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
    result_hauss = 0

    # Newton-Cotec and Hauus 
    for j in range(n):
        # Newton-Cotec
        a_i = a + j * h
        b_i = a + (j + 1) * h
        z_i = (a_i + b_i) / 2.0

        x_values = [a_i, z_i, b_i]


        A = coefs_newton_cotec(alpha, beta, a_i, b_i)
        for i in range(3):
            result_newton_cotec += A[i] * f(x_values[i])

    for k in range(n):
        # Here Hauss is starting
        a_i = k * h
        b_i = (k + 1) * h

        A = coef_of_quadratic_formula(3, alpha, beta, a_i, b_i)
            
        x_values = cardano(3, alpha, beta, a_i, b_i)

        for i in range(3):
            result_hauss += A[i] * f(x_values[i] + a)

    errors_newton_cotec.append(abs(result_newton_cotec - integral_p))
    errors_hauss.append(abs(result_hauss - integral_p))

plt.figure(figsize=(10, 6))
plt.plot(n_values, errors_med_rec, 'o-', label='Medium Rectangle')
plt.plot(n_values, errors_left_rec, 's-', label='Left Rectangle')
plt.plot(n_values, errors_trap, '^-', label='Trapezoid')
plt.plot(n_values, errors_simpson, 'd-', label='Simpson')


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

plt.figure(figsize=(10,6))
plt.plot(n_values, errors_newton_cotec, 'x-', label='Newton-Cotec')
plt.plot(n_values, errors_hauss, 'D-', label='Hauss')
plt.xlabel('Number of intervals (n)')
plt.ylabel('Absolute Error')
plt.title('Comparison of Hauss and Cotec Methods')
plt.yscale('log') 
plt.xscale('log')

plt.xticks(n_values, [str(n) for n in n_values])
plt.legend()
plt.grid(True)
plt.savefig('hauss_and_cotec_errors.png', dpi=300, bbox_inches='tight')
plt.close()


print("Graphic saved as 'integration_errors.png'")
print("Graphic saved as 'hauss_and_cotec_errors.png'")


######################################################################################################
################################# THE SECOND PART OF LAB #############################################
print("THE SECOND PART OF LAB HAVE ALREADY STARTED")
start_h = 1.4
richarson_eitken_newton_cotec(start_h)
richardson_eitken_hauss(start_h)


