"""Double inverted pendulum on a cart (two sticks stacked).

Model: cart M on a frictionless track, two point masses m1, m2 on massless rods L1, L2, stacked (stick 2 is hinged
on the tip of stick 1). Angles th1, th2 from upright (+ = leaning right), absolute. Lagrange equations M(q) q'' = r:
    M = [[M+m1+m2, (m1+m2)L1 c1, m2 L2 c2],
         [(m1+m2)L1 c1, (m1+m2)L1^2, m2 L1 L2 c12],
         [m2 L2 c2, m2 L1 L2 c12, m2 L2^2]]
    r = [u + (m1+m2)L1 s1 w1^2 + m2 L2 s2 w2^2,
         (m1+m2) g L1 s1 - m2 L1 L2 s12 w2^2,
         m2 g L2 s2 + m2 L1 L2 s12 w1^2]
with c12 = cos(th1-th2), s12 = sin(th1-th2). Push force u limited to +-UMAX.
Controller: LQR on the numerically linearised model about upright..
"""
import numpy as np
from scipy.linalg import solve_continuous_are

M, m1, m2, L1, L2, G, UMAX = 1.0, 0.2, 0.2, 0.5, 0.5, 9.81, 40.0
DT = 2e-4
FALLEN = 1.3


def accel(s, u):
    x, th1, th2, v, w1, w2 = s
    c1, c2, s1, s2 = np.cos(th1), np.cos(th2), np.sin(th1), np.sin(th2)
    c12, s12 = np.cos(th1 - th2), np.sin(th1 - th2)
    Mm = np.array([[M + m1 + m2, (m1 + m2) * L1 * c1, m2 * L2 * c2],
                   [(m1 + m2) * L1 * c1, (m1 + m2) * L1 ** 2, m2 * L1 * L2 * c12],
                   [m2 * L2 * c2, m2 * L1 * L2 * c12, m2 * L2 ** 2]])
    r = np.array([u + (m1 + m2) * L1 * s1 * w1 ** 2 + m2 * L2 * s2 * w2 ** 2,
                  (m1 + m2) * G * L1 * s1 - m2 * L1 * L2 * s12 * w2 ** 2,
                  m2 * G * L2 * s2 + m2 * L1 * L2 * s12 * w1 ** 2])
    return np.linalg.solve(Mm, r)


def f(s, u):
    return np.concatenate([s[3:], accel(s, u)])


def linearise(eps=1e-6):
    s0 = np.zeros(6)
    A = np.column_stack([(f(s0 + eps * e, 0) - f(s0 - eps * e, 0)) / (2 * eps) for e in np.eye(6)])
    B = ((f(s0, eps) - f(s0, -eps)) / (2 * eps)).reshape(6, 1)
    return A, B


A_LIN, B_LIN = linearise()
Q, R = np.diag([10.0, 100.0, 100.0, 1.0, 1.0, 1.0]), np.array([[0.05]])
P_ARE = solve_continuous_are(A_LIN, B_LIN, Q, R)
K = (np.linalg.inv(R) @ B_LIN.T @ P_ARE).ravel()


def rk4(s, u):
    k1 = f(s, u); k2 = f(s + DT / 2 * k1, u); k3 = f(s + DT / 2 * k2, u); k4 = f(s + DT * k3, u)
    return s + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


def sim(T, on=True, th0=(0.0, 0.0), taps=(), tap_w=0.6, every=5):
    """Returns t, x, th1, th2, u every `every` steps (1 ms). taps: (time, sign) kick the TOP stick's rate by sign*tap_w."""
    n = int(round(T / DT))
    s = np.array([0.0, th0[0], th0[1], 0.0, 0.0, 0.0])
    hits = {int(round(t / DT)): sg for t, sg in taps}
    out = []
    fallen = False
    for k in range(n):
        if k in hits:
            s[5] += hits[k] * tap_w
        if fallen or max(abs(s[1]), abs(s[2])) >= FALLEN:
            fallen = True
            u = 0.0
            s = np.array([s[0], np.clip(s[1], -FALLEN, FALLEN), np.clip(s[2], -FALLEN, FALLEN) , 0, 0, 0])
        else:
            u = float(np.clip(-K @ s, -UMAX, UMAX)) if on else 0.0
            s = rk4(s, u)
        if k % every == 0:
            out.append((k * DT, s[0], s[1], s[2], u))
    o = np.array(out)
    return o[:, 0], o[:, 1], o[:, 2], o[:, 3], o[:, 4]
