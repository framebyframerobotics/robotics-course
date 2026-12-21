"""Ground-truth answers for "DH Parameters: 5 Solved Problems".
Convention: modified DH, same as episode 5 (MR App. C.3 = Springer Handbook 1st ed. Eq. 1.42):
    T_{i-1,i} = Rot(x, alpha_{i-1}) Trans(x, a_{i-1}) Trans(z, d_i) Rot(z, theta_i)
Problems 3-5 use the DH tables printed in MR App. C.4 (Examples C.1, C.2, C.3; figures 4.3, C.4, C.5).
Checks:
  P1, P2: DH result == closed-form geometry.
  P3: DH result == MR Example 4.1 PoE (screw axes and M printed in the book), random configurations.
  P4, P5: DH result == PoE built from the zero-position joint axes (MR Eq. C.12), plus geometry facts
          (P5: wrist centre depends on joints 1-3 only; P4: slide moves the hand along the forearm).
Run:  python3 dh_solutions.py
"""
import numpy as np
from scipy.linalg import expm

np.set_printoptions(precision=4, suppress=True)
d = np.deg2rad
rng = np.random.default_rng(0)


def rot_z(t):
    c, s = np.cos(t), np.sin(t)
    return np.array([[c, -s, 0, 0], [s, c, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1.0]])


def rot_x(t):
    c, s = np.cos(t), np.sin(t)
    return np.array([[1, 0, 0, 0], [0, c, -s, 0], [0, s, c, 0], [0, 0, 0, 1.0]])


def trans(x=0, y=0, z=0):
    T = np.eye(4); T[:3, 3] = [x, y, z]; return T


def dh(alpha_prev, a_prev, d_i, theta_i):
    return rot_x(alpha_prev) @ trans(x=a_prev) @ trans(z=d_i) @ rot_z(theta_i)


def dh_classic(theta_i, d_i, a_i, alpha_i):
    return rot_z(theta_i) @ trans(z=d_i) @ trans(x=a_i) @ rot_x(alpha_i)


def chain(Ts):
    T = np.eye(4)
    for t in Ts:
        T = T @ t
    return T


def frames(rows):
    """All link frames T_{0i} for a list of DH rows (alpha_{i-1}, a_{i-1}, d_i, theta_i)."""
    T, out = np.eye(4), []
    for r in rows:
        T = T @ dh(*r)
        out.append(T.copy())
    return out


def screw(w, q=None, v=None):
    """[S] for a revolute axis (w through q) or a prismatic axis (w=0, v)."""
    S = np.zeros((4, 4))
    if v is None:
        w = np.asarray(w, float); q = np.asarray(q, float)
        S[:3, :3] = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
        S[:3, 3] = -np.cross(w, q)
    else:
        S[:3, 3] = v
    return S


def poe(Ss, M, th):
    return chain([expm(S * t) for S, t in zip(Ss, th)]) @ M


def poe_from_dh(rows_at, kinds):
    """Screw axes read off the zero-position DH frames: joint i acts about/along z_i at origin o_i."""
    F = frames(rows_at)
    Ss = []
    for T, k in zip(F, kinds):
        z, o = T[:3, 2], T[:3, 3]
        Ss.append(screw(z, o) if k == "R" else screw(None, v=z))
    return Ss, F[-1]


def show(tag, v, unit=""):
    print(f"{tag}: {np.round(v, 4)} {unit}")


def rpy_deg(R):
    """ZYX angles (yaw, pitch, roll) in degrees, for on-screen orientation readouts."""
    yaw = np.arctan2(R[1, 0], R[0, 0]); pitch = np.arcsin(-R[2, 0]); roll = np.arctan2(R[2, 1], R[2, 2])
    return np.rad2deg([yaw, pitch, roll])


def rows1_at(th, L1=0.4):
    return [(0, 0, 0, th[0]), (0, L1, 0, th[1])]


def rows2_at(th, d4, L1=0.35, L2=0.25):
    return [(0, 0, 0, th[0]), (0, L1, 0, th[1]), (0, L2, 0, th[2]), (d(180), 0, d4, 0)]


print("=== Problem 1: planar 2R (warm-up) ===")
P1 = dict(L1=0.4, L2=0.3, th=(30, 45))
L1, L2 = P1["L1"], P1["L2"]
t1, t2 = d(P1["th"])
rows1 = rows1_at((t1, t2), L1)
T1 = chain([dh(*r) for r in rows1] + [trans(x=L2)])        # tool frame: Trans(x, L2)
geo1 = np.array([L1 * np.cos(t1) + L2 * np.cos(t1 + t2), L1 * np.sin(t1) + L2 * np.sin(t1 + t2)])
assert np.allclose(T1[:2, 3], geo1)
show("P1 hand (x, y) m", T1[:2, 3])
show("P1 hand angle deg", np.rad2deg(np.arctan2(T1[1, 0], T1[0, 0])))
T1_notool = chain([dh(*r) for r in rows1])
show("P1 WITHOUT tool row: origin of frame 2 (the elbow!) m", T1_notool[:2, 3])

print("\n=== Problem 2: SCARA RRRP (MR Ex. 2.9 structure), modified DH ===")
P2 = dict(L1=0.35, L2=0.25, th=(60, -30, 45), d4=0.10)
L1, L2 = P2["L1"], P2["L2"]
a1, a2, a3 = d(P2["th"]); d4 = P2["d4"]
rows2 = rows2_at((a1, a2, a3), d4, L1, L2)
T2 = chain([dh(*r) for r in rows2])
geo2 = np.array([L1 * np.cos(a1) + L2 * np.cos(a1 + a2), L1 * np.sin(a1) + L2 * np.sin(a1 + a2), -d4])
assert np.allclose(T2[:3, 3], geo2)
assert np.allclose(T2[:3, 2], [0, 0, -1])                   # tool z points down: alpha_3 = 180 deg
show("P2 hand (x, y, z) m", T2[:3, 3])
show("P2 tool yaw seen from above deg", np.rad2deg(np.arctan2(T2[1, 0], T2[0, 0])))
assert np.isclose(np.rad2deg(np.arctan2(T2[1, 0], T2[0, 0])), sum(P2["th"]))
# d4 grows -> hand goes DOWN (because of alpha = 180)
T2b = chain([dh(*r) for r in rows2[:3]] + [dh(d(180), 0, d4 + 0.05, 0)])
assert T2b[2, 3] < T2[2, 3]
print("P2 check: +5 cm on d4 moves the hand 5 cm DOWN:", round(T2b[2, 3] - T2[2, 3], 4))

print("\n=== Problem 3: MR Example C.1, 3R spatial (Fig. 4.3) ===")
P3 = dict(L1=0.4, L2=0.3, th=(30, 45, -60))
L1, L2 = P3["L1"], P3["L2"]


def rows3(th, L1=P3["L1"], L2=P3["L2"]):
    return [(0, 0, 0, th[0]), (d(90), L1, 0, th[1] - d(90)), (d(-90), L2, 0, th[2])]


# MR Example 4.1: screw axes and M printed in the book (independent of the DH table)
S3 = [screw([0, 0, 1], [0, 0, 0]), screw([0, -1, 0], [L1, 0, 0]), screw([1, 0, 0], [0, 0, -L2])]
M3 = np.array([[0, 0, 1, L1], [0, 1, 0, 0], [-1, 0, 0, -L2], [0, 0, 0, 1.0]])
for _ in range(200):
    th = rng.uniform(-np.pi, np.pi, 3)
    assert np.allclose(chain([dh(*r) for r in rows3(th)]), poe(S3, M3, th)), th
assert np.allclose(chain([dh(*r) for r in rows3([0, 0, 0])]), M3)
print("P3 check: DH table == MR Example 4.1 PoE on 200 random configurations: OK")
T3 = chain([dh(*r) for r in rows3(d(P3["th"]))])
show("P3 zero position hand m", M3[:3, 3])
show("P3 hand (x, y, z) m", T3[:3, 3])
show("P3 hand R", T3[:3, :3])
# why the -90 deg offset: without it the second link would point along +x at zero, not down
T3_no = chain([dh(0, 0, 0, 0), dh(d(90), L1, 0, 0), dh(d(-90), L2, 0, 0)])
show("P3 zero position WITHOUT the -90 offset m", T3_no[:3, 3])

print("\n=== Problem 4: MR Example C.2, RRRP spatial (Fig. C.4) ===")
P4 = dict(L2=0.4, th=(30, 45, -30), d4=0.2)
L2 = P4["L2"]


def rows4(th, d4, L2=P4["L2"]):
    return [(0, 0, 0, th[0]), (d(90), 0, 0, th[1]), (0, L2, 0, th[2] + d(90)), (d(90), 0, d4, 0)]


S4, M4 = poe_from_dh(rows4([0, 0, 0], 0.0), "RRRP")
for _ in range(200):
    th = rng.uniform(-np.pi, np.pi, 3); s = rng.uniform(0, 0.5)
    assert np.allclose(chain([dh(*r) for r in rows4(th, s)]), poe(S4, M4, list(th) + [s]))
print("P4 check: DH == PoE from zero-position axes on 200 random configurations: OK")
show("P4 zero position (d4 = 0) hand m", M4[:3, 3])
show("P4 zero position joint axes z1..z4", np.array([T[:3, 2] for T in frames(rows4([0, 0, 0], 0))]))
T4 = chain([dh(*r) for r in rows4(d(P4["th"]), P4["d4"])])
show("P4 hand (x, y, z) m", T4[:3, 3])
# the slide pushes the hand along the forearm direction (z4)
T4b = chain([dh(*r) for r in rows4(d(P4["th"]), P4["d4"] + 0.1)])
assert np.allclose(T4b[:3, 3] - T4[:3, 3], 0.1 * T4[:3, 2])
print("P4 check: +0.1 on d4 moves the hand 0.1 m along z4: OK")
reach4 = np.linalg.norm(T4[:3, 3])
show("P4 distance shoulder->hand m", reach4)

print("\n=== Problem 5: MR Example C.3, 6R with a spherical wrist (Fig. C.5) ===")
P5 = dict(L1=0.4, L2=0.3, th=(30, 45, -60, 20, 30, 40))
L1, L2 = P5["L1"], P5["L2"]


def rows5(th, L1=P5["L1"], L2=P5["L2"]):
    return [(0, 0, 0, th[0]), (d(90), 0, 0, th[1]), (0, L1, 0, th[2] + d(90)),
            (d(90), 0, L2, th[3] + d(180)), (d(90), 0, 0, th[4] + d(180)), (d(90), 0, 0, th[5])]


S5, M5 = poe_from_dh(rows5(np.zeros(6)), "RRRRRR")
for _ in range(200):
    th = rng.uniform(-np.pi, np.pi, 6)
    assert np.allclose(chain([dh(*r) for r in rows5(th)]), poe(S5, M5, th))
print("P5 check: DH == PoE from zero-position axes on 200 random configurations: OK")
F0 = frames(rows5(np.zeros(6)))
show("P5 zero position origins o1..o6 m", np.array([T[:3, 3] for T in F0]))
show("P5 zero position axes z1..z6", np.array([T[:3, 2] for T in F0]))
# spherical wrist: axes 4, 5, 6 meet at one point (o4 = o5 = o6), consecutive axes perpendicular
assert np.allclose(F0[3][:3, 3], F0[4][:3, 3]) and np.allclose(F0[4][:3, 3], F0[5][:3, 3])
th5 = d(P5["th"])
F5 = frames(rows5(th5))
wc = F5[3][:3, 3]
for _ in range(50):
    th = th5.copy(); th[3:] = rng.uniform(-np.pi, np.pi, 3)
    assert np.allclose(frames(rows5(th))[3][:3, 3], wc)
print("P5 check: wrist centre does not move when joints 4-6 move: OK")
show("P5 wrist centre (x, y, z) m", wc)
show("P5 hand R", F5[5][:3, :3])
show("P5 hand yaw/pitch/roll (ZYX) deg", rpy_deg(F5[5][:3, :3]))

print("\n=== Mistake: reading a modified table as classic ===")
wrong = chain([dh_classic(t, dd, a, al) for (al, a, dd, t) in rows3(d(P3["th"]))])
show("P3 hand if the same numbers go into the classic formula m", wrong[:3, 3])
show("P3 correct hand m", T3[:3, 3])
print("error m:", round(np.linalg.norm(wrong[:3, 3] - T3[:3, 3]), 4))

print("\n=== Degrees vs radians (P1) ===")
bad = chain([dh(0, 0, 0, 30), dh(0, L1 if False else P1['L1'], 0, 45), trans(x=P1['L2'])])
show("P1 hand with cos(30) in radians m", bad[:2, 3])
print("\nALL CHECKS PASSED")
