import numpy as np
from utils import *
import math

# poids function
def p(x):
    return (x - a)**(-alpha) * (b - x)**(-beta)

# calculate moments
def moments(k, n, alpha, beta, a_i, b_i):
    m_values = [0] * (2 * n)
    
    for i in range(2 * n):
        power = i - alpha + 1
        m_values[i] = ((b_i - a)**power - (a_i - a)**power) / power
        print("m[i] = ", m_values[i])
        
    return m_values

# calculate coefs
def coefs(k, n, alpha, beta, a_i, b_i):
    m_values = moments(k, n, alpha, beta, a_i, b_i)

    A = np.array([
        [m_values[0], m_values[1], m_values[2]],
        [m_values[1], m_values[2], m_values[3]],
        [m_values[2], m_values[3], m_values[4]]
    ])

    b_right = np.array([-m_values[3], -m_values[4], -m_values[5]])

    return np.linalg.solve(A, b_right)


def cardano(k, n, alpha, beta, a_i, b_i):
    a_values = coefs(k, n, alpha, beta, a_i, b_i)
    
    a0, a1, a2 = a_values[0], a_values[1], a_values[2]

    x_values = [0, 0, 0]

    q = 0.5 * ((2 * a0**3 / 27.0) - (a0 * a1 / 3.0) + a2)
    p = (1.0 / 9.0) * (3 * a1 - a0**2)

    r = math.sqrt(abs(p)) * (-1.0 if q < 0 else 1.0)

    phi = math.acos(q / r**3)
    phi3 = phi * (1.0 / 3.0)
    pi3 = math.pi * (1.0/3.0)

    shift = a0 / 3.0

    x_values = [-2 * r * math.cos(phi3), 2 * r * math.cos(pi3 - phi3), 2 * r * math.cos(pi3 + phi3)]
    
    return x_values

def coef_of_quadratic_formula(k, n, alpha, beta, a_i, b_i):
    x_values = cardano(k, n, alpha, beta, a_i, b_i)
    if x_values is None:
        return None
        
    m_values = moments(k, n, alpha, beta, a_i, b_i)

    A_matrix = np.array([
        [1, 1, 1],
        [x_values[0], x_values[1], x_values[2]],
        [x_values[0]**2, x_values[1]**2, x_values[2]**2]
    ])

    b_right = np.array([m_values[0], m_values[1], m_values[2]])

    return np.linalg.solve(A_matrix, b_right)

    

