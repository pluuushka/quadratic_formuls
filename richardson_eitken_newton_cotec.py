from utils import *
from newton_cotec import *
import math
import numpy as np
import scipy.integrate as spi

alpha = 0.4
beta = 0
a = 1.1
b_border = 2.5
n = 3


# F(2.5) - F(1.1), where F is integral with p(x)
integral_p, error_estimate = spi.quad(F, 1.1, 2.5)

# eps is accuracy in calculating
eps = 1e-6

def final_newton_cotec(h):

    k = int((b_border - a) / h)

    result_newton_cotec = 0

    # Newton-Cotec
    for j in range(k):
        # Newton-Cotec
        a_i = a + j * h
        b_i = a + (j + 1) * h
        z_i = (a_i + b_i) / 2.0

        x_values = [a_i, z_i, b_i]


        A_cofs = coefs_newton_cotec(alpha, beta, a_i, b_i)
        for i in range(3):
            result_newton_cotec += A_cofs[i] * f(x_values[i])

    return result_newton_cotec 

# m's, aitken_process
def aitken(S_h):
    return (-1) * np.log((abs((S_h[-1]) - (S_h[-2]))) / abs(((S_h[-2]) - (S_h[-3])))) / np.log(2) # main error (check eitken's process)

def clean(arr):
    for i in range(arr.size):
        arr[i] = 0
    return arr


# special method for calculate integral with good accuracy
def richarson_eitken_newton_cotec(h, max_iteration = 7):

    iter = 0
    i = 2
    j = 2

    R = np.zeros(i + 1)

    h_mas = np.array([h, h/2, h/4])

    S_h = np.array([final_newton_cotec(h_mas[0]), final_newton_cotec(h_mas[1]), final_newton_cotec(h_mas[2])]) # quadratic summs
    print(S_h)
    while(iter < max_iteration):
        A = np.zeros((i, j))
        b = np.zeros(i)

        m = aitken(S_h)
        print(f"Calculated m (aitken): {m}")

        for k in range(i):
            for l in range(j):
                A[k, l] = h_mas[k + 1]**(aitken(S_h) + l) - h_mas[k]**(aitken(S_h) + l)

            b[k] = S_h[k] - S_h[k+1]


        C_m = np.linalg.solve(A, b)

        h_where_kaifik = [] # where buf < eps
        print(f'start of iter = {iter}')
        for p in range(h_mas.size):
            buf = 0
            for r in range(C_m.size):
                buf += C_m[r]*h_mas[p]**(aitken(S_h) + r)
                if (buf < eps):
                    h_where_kaifik.append(h_mas[p])

            R = np.append(R, buf)

        R_nonzero = R[~np.isclose(R, 0, atol=1e-15)]
        
        print(f"  R:")
        for idx, val in enumerate(R_nonzero):
            print(f"    R[{idx}] = {val:12.6e}, but true - sh = {integral_p - S_h[-1]}")



        print(f'end of iter = {iter}')
                
        R = clean(R)
        C_m = clean(C_m)
        new_h = h_mas[-1] / 2
        new_S = final_newton_cotec(new_h)
        
        h_mas = np.append(h_mas, new_h)
        S_h = np.append(S_h, new_S)


        i += 1
        j += 1
        iter += 1
        

    print(f'h_min for accur = {eps} is {h_where_kaifik[0]} for Newton-Cotec')

    return
