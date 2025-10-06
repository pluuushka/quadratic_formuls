from utils import *
import math

def moments(k, n, alpha, beta, a_i, b_i):

    m_values = [0, 0, 0]

    m_values[0] = ((b_i - a)**(1 - alpha) - (a_i - a)**(1 - alpha)) * (1.0 / (1 - alpha))
    m_values[1] = ((b_i - a)**(2 - alpha) - (a_i - a)**(2 - alpha)) * (1.0 / (2 - alpha)) + a * m_values[0]
    m_values[2] = ((b_i - a)**(3 - alpha) - (a_i - a)**(3 - alpha)) * (1.0 / (3 - alpha)) + 2 * a * m_values[1] - m_values[0] * a**2 

    print("m[0], m[1], m[2] = ", m_values[0], m_values[1], m_values[2])
    return m_values

def coefs_newton_cotec(k, n, alpha, beta, a_i, b_i):

    A = [0, 0, 0]
    m_values = moments(k, n, alpha, beta, a_i, b_i)

    z_i = (a_i + b_i) / 2.0

    A[0] = (m_values[2] - m_values[1]*(z_i + b_i) + m_values[0] * z_i * b_i) * (1.0 / ((z_i - a_i) * (b_i - a_i)))
    A[1] = -(m_values[2] - m_values[1]*(a_i + b_i) + m_values[0] * a_i * b_i) * (1.0 / ((z_i - a_i) * (b_i - z_i)))
    A[2] = (m_values[2] - m_values[1]*(z_i + a_i) + m_values[0] * z_i * a_i) * (1.0 / ((b_i - z_i) * (b_i - a_i)))    

    print("A[0], A[1], A[2] = ", A[0], A[1], A[2])
    return A
