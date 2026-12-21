"""Ground-truth numbers for "LQR Control Explained: Balancing an Inverted Pendulum (vs PID)".
Model and LQR: cartpole_common.py: M = 1 kg cart, m = 0.2 kg point mass,
l = 0.6 m massless rod, frictionless, force limit 25 N. theta = 0 upright, + = leaning right.
LQR as in Astrom & Murray, Feedback Systems 2nd ed., Sec. 7.5, Eqs. (7.29)-(7.33):
    J = int (x' Qx x + u' Qu u) dt,  u = -K x,  K = Qu^-1 B' S,  A'S + SA - S B Qu^-1 B' S + Qx = 0.
Bryson's rule: FBS Exercise 7.16 (diagonal weights = 1 / max^2).
Run: python3 lqr_solutions.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import solve_continuous_are
from scipy.signal import ss2tf

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cartpole_common as C  # noqa: E402
import cartpole2_common as C2  # noqa: E402

np.set_printoptions(precision=3, suppress=True)
A, B = C.A_LIN, C.B_LIN
M, m, L, G, UMAX, DT = C.M, C.m, C.L, C.G, C.UMAX, C.DT


def lqr(Q, R):
    S = solve_continuous_are(A, B, Q, R)
    K = (np.linalg.inv(R) @ B.T @ S).ravel()
    res = A.T @ S + S @ A - S @ B @ np.linalg.inv(R) @ B.T @ S + Q
    assert np.abs(res).max() < 1e-6 * max(1, np.abs(S).max())
    return K, S


def f(s, u):
    x, v, th, w = s
    sn, cs = np.sin(th), np.cos(th)
    den = M + m * sn ** 2
    a = (u + m * L * w ** 2 * sn - m * G * sn * cs) / den
    al = (-u * cs - m * L * w ** 2 * sn * cs + (M + m) * G * sn) / (L * den)
    return np.array([v, a, w, al])


def sim(ctrl, s0, T, umax=UMAX, xref=0.0):
    """Nonlinear cart-pole, RK4. ctrl(state_error) -> force. Returns t, states (n,4), u (n). Stops if it falls."""
    n = int(round(T / DT))
    s = np.array(s0, float)
    S, U = np.zeros((n, 4)), np.zeros(n)
    fell = None
    for k in range(n):
        e = s - np.array([xref, 0, 0, 0])
        u = float(np.clip(ctrl(e), -umax, umax))
        k1 = f(s, u); k2 = f(s + DT / 2 * k1, u); k3 = f(s + DT / 2 * k2, u); k4 = f(s + DT * k3, u)
        s = s + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        S[k], U[k] = s, u
        if abs(s[2]) > np.deg2rad(80):
            fell = k * DT
            S[k:], U[k:] = s, 0
            break
    return np.arange(n) * DT, S, U, fell


def settle_time(t, y, tol):
    out = np.where(np.abs(y) > tol)[0]
    return t[out[-1]] if len(out) else 0.0


K0, _S0 = lqr(np.diag([10.0, 1.0, 100.0, 1.0]), np.array([[0.1]]))
Q0, R0 = np.diag([10.0, 1.0, 100.0, 1.0]), np.array([[0.1]])


def main():
    print("=== 1. The model, linearised about upright ===")
    print("A =\n", A, "\nB =", B.ravel())
    ev = np.linalg.eigvals(A)
    print("open-loop eigenvalues:", np.round(np.sort_complex(ev), 3))
    print("unstable pole sqrt((M+m) g / (M l)) =", round(np.sqrt((M + m) * G / (M * L)), 3), "1/s",
          "-> time to double the tilt ln2/p =", round(np.log(2) / np.sqrt((M + m) * G / (M * L)), 3), "s")
    t, S0, _, fell = sim(lambda e: 0.0, [0, 0, np.deg2rad(1.0), 0], 3.0)
    print("no control, 1 deg start: falls past 80 deg at", round(fell, 3), "s")

    print("\n=== 2. PD on the angle only (one loop, as in PID control) ===")
    Kq, _ = lqr(np.diag([10.0, 1.0, 100.0, 1.0]), np.array([[0.1]]))
    kp, kd = -Kq[2], -Kq[3]                    # use the LQR's own angle gains, so only the cart feedback is missing
    pd = lambda e: kp * e[2] + kd * e[3]       # noqa: E731   (push towards the lean)
    Apd = A - B @ np.array([[0, 0, -kp, -kd]])
    print(f"PD gains: Kp = {kp:.2f} N/rad, Kd = {kd:.2f} N s/rad")
    print("closed-loop eigenvalues:", np.round(np.sort_complex(np.linalg.eigvals(Apd)), 3))
    t, Spd, Upd, fell = sim(pd, [0, 0, np.deg2rad(5), 0], 10.0)
    print("PD, 5 deg start: falls?", fell, "| final tilt deg", round(np.rad2deg(Spd[-1, 2]), 3),
          "| cart x at 10 s", round(Spd[-1, 0], 3), "m | cart speed", round(Spd[-1, 1], 3), "m/s")
    for tt in (2, 5, 10):
        i = int(tt / DT) - 1
        print(f"   t = {tt} s: x = {Spd[i, 0]:.3f} m")

    print("\n=== 3. LQR, Q = diag(10, 1, 100, 1), R = 0.1 ===")
    K, S = lqr(np.diag([10.0, 1.0, 100.0, 1.0]), np.array([[0.1]]))
    assert np.allclose(K, C.K)
    print("K (x, x', theta, theta') =", np.round(K, 2))
    ecl = np.linalg.eigvals(A - B @ K.reshape(1, -1))
    print("closed-loop eigenvalues:", np.round(np.sort_complex(ecl), 2), " all stable:", bool(np.all(ecl.real < 0)))
    lq = lambda e: -K @ e  # noqa: E731
    t, Sl, Ul, fell = sim(lq, [0, 0, np.deg2rad(5), 0], 10.0)
    print("LQR, 5 deg start: falls?", fell, "| peak force", round(np.abs(Ul).max(), 2), "N",
          "| cart min/max", round(Sl[:, 0].min(), 3), round(Sl[:, 0].max(), 3), "m",
          "| final x", round(Sl[-1, 0], 4), "| tilt within 0.5 deg after", round(settle_time(t, np.rad2deg(Sl[:, 2]), 0.5), 2), "s")
    print("first push direction for a lean to the RIGHT (+5 deg): u(0) =", round(Ul[0], 2), "N (+ = push right)")

    print("\n=== 4. Turning the knobs: R (cost of force) ===")
    for R in (0.01, 0.1, 1.0, 10.0):
        Kr, _ = lqr(np.diag([10.0, 1.0, 100.0, 1.0]), np.array([[R]]))
        t, Sr, Ur, fell = sim(lambda e, Kr=Kr: -Kr @ e, [0, 0, np.deg2rad(5), 0], 10.0, umax=1e9)
        print(f"R = {R:5}: K = {np.round(Kr, 1)} | peak force {np.abs(Ur).max():6.2f} N | "
              f"cart travel {Sr[:, 0].max() - Sr[:, 0].min():.3f} m | x within 1 cm after {settle_time(t, Sr[:, 0], 0.01):.2f} s")

    print("\n=== 5. Bryson's rule (FBS Ex. 7.16): weights = 1 / max^2 ===")
    mx = dict(x=0.5, v=1.0, th=np.deg2rad(5), w=1.0, u=10.0)
    Qb = np.diag([1 / mx["x"] ** 2, 1 / mx["v"] ** 2, 1 / mx["th"] ** 2, 1 / mx["w"] ** 2])
    Rb = np.array([[1 / mx["u"] ** 2]])
    print("maxima: x 0.5 m, x' 1 m/s, theta 5 deg, theta' 1 rad/s, u 10 N")
    print("Q =", np.round(np.diag(Qb), 2), " R =", Rb.ravel())
    Kb, _ = lqr(Qb, Rb)
    print("K =", np.round(Kb, 2))
    t, Sb, Ub, fell = sim(lambda e: -Kb @ e, [0, 0, np.deg2rad(5), 0], 10.0)
    print("5 deg start: peak force", round(np.abs(Ub).max(), 2), "N | cart travel", round(Sb[:, 0].max() - Sb[:, 0].min(), 3),
          "m | falls?", fell)

    print("\n=== 6. Largest starting tilt LQR recovers (25 N limit, nonlinear model) ===")
    ok = 0.0
    for deg in np.arange(1, 60, 0.5):
        _, Ss, _, fell = sim(lq, [0, 0, np.deg2rad(deg), 0], 8.0)
        if fell is None and abs(Ss[-1, 2]) < np.deg2rad(1):
            ok = deg
        else:
            break
    print("recovers from", ok, "deg; fails at", ok + 0.5, "deg")

    print("\n=== 7. Move the cart 1 m to the right: the wrong way first ===")
    t, Sm, Um, fell = sim(lq, [0, 0, 0, 0], 8.0, xref=1.0)
    i = np.argmin(Sm[:, 0])
    print("first force u(0) =", round(Um[0], 2), "N (negative = pushes LEFT)")
    print("cart goes LEFT to", round(Sm[i, 0], 4), "m at t =", round(t[i], 3), "s before going right")
    print("max lean", round(np.rad2deg(Sm[:, 2]).max(), 2), "deg (+ = right) | x at 8 s", round(Sm[-1, 0], 4), "m")
    num, den = ss2tf(A, B, np.array([[1, 0, 0, 0]]), np.array([[0]]))
    z = np.roots(np.trim_zeros(num.ravel(), "f")); z = z[np.abs(z) < 1e6]  # drop the spurious root from a ~1e-16 leading coefficient
    print("zeros of force -> cart position:", np.round(np.sort(z.real), 3), " = +-sqrt(g/l) =", round(np.sqrt(G / L), 3))
    assert np.isclose(np.max(z.real), np.sqrt(G / L), atol=1e-3)

    print("\n=== 8. Two sticks (cartpole2_common.py): same recipe, 6 states ===")
    print("K =", np.round(C2.K, 2))
    print("open-loop unstable poles:", np.round(np.sort(np.linalg.eigvals(C2.A_LIN).real)[-2:], 2))

    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
