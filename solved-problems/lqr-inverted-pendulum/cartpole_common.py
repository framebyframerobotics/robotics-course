"""Cart-pole (inverted pendulum on a cart).

Model (point mass on a massless rod, frictionless cart; theta = pole angle from upright, + = leaning right):
    den      = M + m sin^2(theta)
    x''      = ( u + m l w^2 sin(theta) - m g sin(theta) cos(theta) ) / den
    theta''  = ( -u cos(theta) - m l w^2 sin(theta) cos(theta) + (M + m) g sin(theta) ) / ( l den )
M = 1 kg cart, m = 0.2 kg pole mass, l = 0.6 m, g = 9.81 m/s^2. Push force u limited to +-25 N.
Controller: LQR on the model linearised about upright, state (x, x', theta, theta'), Q = diag(10, 1, 100, 1), R = 0.1.
A tap on the pole = a sudden change of theta' (pushes)..
"""
import numpy as np
from scipy.linalg import solve_continuous_are

M, m, L, G, UMAX = 1.0, 0.2, 0.6, 9.81, 25.0
DT = 1e-3


def lqr_gain():
    A = np.array([[0, 1, 0, 0],
                  [0, 0, -m * G / M, 0],
                  [0, 0, 0, 1],
                  [0, 0, (M + m) * G / (M * L), 0]])
    B = np.array([[0], [1 / M], [0], [-1 / (M * L)]])
    Q, R = np.diag([10.0, 1.0, 100.0, 1.0]), np.array([[0.1]])
    P = solve_continuous_are(A, B, Q, R)
    return (np.linalg.inv(R) @ B.T @ P).ravel(), A, B


K, A_LIN, B_LIN = lqr_gain()
FALLEN = 1.45


def sim(T, on=True, th0=0.0, taps=(), tap_w=1.2):
    """Returns t, x, theta, u every DT. taps: list of (time, sign) that kick theta' by sign*tap_w."""
    n = int(round(T / DT))
    s = np.array([0.0, 0.0, th0, 0.0])
    hits = {int(round(t / DT)): sg for t, sg in taps}
    out = np.zeros((n, 4))
    for k in range(n):
        if k in hits:
            s[3] += hits[k] * tap_w
        x, v, th, w = s
        if abs(th) >= FALLEN:                       # resting on the cart deck
            s = np.array([x, 0.0, np.sign(th) * FALLEN, 0.0])
            out[k] = x, s[2], 0.0, 0.0
            continue
        u = float(np.clip(-K @ s, -UMAX, UMAX)) if on else 0.0
        sn, cs = np.sin(th), np.cos(th)
        den = M + m * sn ** 2
        a = (u + m * L * w ** 2 * sn - m * G * sn * cs) / den
        al = (-u * cs - m * L * w ** 2 * sn * cs + (M + m) * G * sn) / (L * den)
        v += a * DT; x += v * DT; w += al * DT; th += w * DT
        s = np.array([x, v, th, w])
        out[k] = x, th, u, v
    return np.arange(n) * DT, out[:, 0], out[:, 1], out[:, 2]
