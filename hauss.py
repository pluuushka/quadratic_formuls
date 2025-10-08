import numpy as np
from utils import *
import math

# calculate moments
# a_i, b_i - borders of segments, n = 3 (because formula is 3-points formula), alpha, beta from variant
def moments(n, alpha, beta, a_i, b_i):
    m_values = [0.0] * (2 * n)
    for i in range(2 * n):
        
        # integral t^{i-alpha} dt = t^{i-alpha+1}/(i-alpha+1)
        power = i - alpha + 1
      #  print(b_i, a_i)
        m_values[i] = (b_i**power - a_i**power) / power
    
       # print("m[i] =", m_values[i])
    return m_values

# calculate coefs
# that coefs will be using when we'll be calculating cubic eqal solutions# calculate coefs
def coefs(n, alpha, beta, a_i, b_i):
    m_values = moments(n, alpha, beta, a_i, b_i)
    m0, m1, m2, m3, m4, m5 = m_values[0], m_values[1], m_values[2], m_values[3], m_values[4], m_values[5]

    A = np.array([
        [m0, m1, m2],
        [m1, m2, m3],
        [m2, m3, m4]
    ])

    b_right = np.array([-m3, -m4, -m5])

    return np.linalg.solve(A, b_right)

# by the cardano's formuls, we're calculating solutions of cubic polimons, all formuls are from help file
def cardano(n, alpha, beta, a_i, b_i):
    a_values = coefs(n, alpha, beta, a_i, b_i)
    
    a0, a1, a2 = a_values[0], a_values[1], a_values[2]

    q = (2 * a2**3)/54 - a2*a1/6 + a0/2
    p = (3*a1 - a2**2) / 9

    r = np.sqrt(abs(p)) * (-1.0 if q < 0 else 1.0)

    phi = np.arccos(q / r**3)
    phi3 = phi * (1.0 / 3)
    pi3 = np.pi * (1.0/3)

    shift = a2 / 3
    
    return np.array([-2 * r * np.cos(phi3) - shift,
                      2 * r * np.cos(pi3 - phi3) - shift,
                      2 * r * np.cos(pi3 + phi3) - shift])


# finally coefs for Hauss formula, I use it in the main file, when calculatim finally sum
def coef_of_quadratic_formula(n, alpha, beta, a_i, b_i):
    x_values = cardano(n, alpha, beta, a_i, b_i)

    x0, x1, x2 = x_values[0], x_values[1], x_values[2]
        
    m_values = moments(n, alpha, beta, a_i, b_i)
    m0, m1, m2 = m_values[0], m_values[1], m_values[2]

    A_matrix = np.array([
        [1, 1, 1],
        [x0, x1, x2],
        [x0**2, x1**2, x2**2],
    ])

    b_right = np.array([m0, m1, m2])

    return np.linalg.solve(A_matrix, b_right)


    

