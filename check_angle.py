import numpy as np
import math

M = 8
K = 2

def get_dp2(dx1, dx2, theta):
    c = math.cos(theta)
    s = math.sin(theta)
    dy1 = dx1 * c - dx2 * s
    dy2 = dx1 * s + dx2 * c
    return (dy1 * dy2)**2

def min_dp2(theta):
    min_val = float('inf')
    for dx1 in range(M):
        for dx2 in range(M):
            if dx1 == 0 and dx2 == 0:
                continue
            # Note: dx1 and dx2 can be negative in the actual difference?
            # Yes, m_i - m_hat_i can be anything from -(M-1) to M-1
            # But due to symmetry, we can just check dx1 in [0..M-1] and dx2 in [-(M-1)..M-1]
            pass
    min_val = float('inf')
    for dx1 in range(M):
        for dx2 in range(-(M-1), M):
            if dx1 == 0 and dx2 == 0:
                continue
            val = get_dp2(dx1, dx2, theta)
            if val < min_val:
                min_val = val
    return min_val

opt_theta_maxmin = 0
max_min_dp2 = -1

for t in np.arange(0.1, 45.0, 0.01):
    rad = math.radians(t)
    val = min_dp2(rad)
    if val > max_min_dp2:
        max_min_dp2 = val
        opt_theta_maxmin = t

print(f"Angle that maximizes min product distance: {opt_theta_maxmin:.2f} deg, min dp2: {max_min_dp2}")

