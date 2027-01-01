# Frame by Frame Robotics: free formula sheets & notebooks

Companion material for the YouTube course **[Frame by Frame Robotics](https://www.youtube.com/@FrameByFrameRobotics)**: robotics for bachelor's and master's students, from simple to advanced, one idea per animated episode.

For every episode you get:
- **`sheet.pdf`**: a formula sheet with the key formulas, step-by-step recipes, worked examples and practice problems with answers.
- **`notebook.ipynb`**: a Python notebook that reproduces every number from the video. Change the inputs and see what happens.

Notation follows *Modern Robotics* (Lynch & Park). The sheets also cross-reference the *Springer Handbook of Robotics*, Craig, Siciliano et al. and the original papers.

**Playlists:** [Level 1 (English)](https://www.youtube.com/playlist?list=PLVlDDYGjaGek) · [Niveau 1 (en français)](https://www.youtube.com/playlist?list=PLB-TOQq2H9tw)

**Find us:** [YouTube](https://www.youtube.com/@FrameByFrameRobotics) · [TikTok (Shorts)](https://www.tiktok.com/@framebyframerobotics) · [Instagram](https://www.instagram.com/framebyframerobotics/) · [Exam Pack](https://payhip.com/b/42U3X) · [Buy Me a Coffee (memberships)](https://buymeacoffee.com/framebyframerobotics) · [all links](https://framebyframerobotics.github.io/)

## Episodes

| # | Topic | Video | Sheet | Notebook |
|---|---|---|---|---|
| 1 | What is a robot? Degrees of freedom & Grübler's formula | [watch](https://youtu.be/Hhr5BIkEOTU) · [FR](https://youtu.be/rUIPBmIeq4E) | [PDF](episodes/01-what-is-a-robot/sheet.pdf) | [ipynb](episodes/01-what-is-a-robot/notebook.ipynb) |
| 2 | Coordinate frames & rotation matrices | [watch](https://youtu.be/UwAPyksmShI) · [FR](https://youtu.be/N6-ApOfymCE) | [PDF](episodes/02-frames-and-rotation-matrices/sheet.pdf) | [ipynb](episodes/02-frames-and-rotation-matrices/notebook.ipynb) |
| 3 | Euler angles, axis–angle & quaternions | [watch](https://youtu.be/FteEUeTaefQ) · [FR](https://youtu.be/JjblmlKB2Z4) | [PDF](episodes/03-euler-angles-and-quaternions/sheet.pdf) | [ipynb](episodes/03-euler-angles-and-quaternions/notebook.ipynb) |
| 4 | Homogeneous transformation matrices | [watch](https://youtu.be/KDiv9p9-oow) · [FR](https://youtu.be/3nZ9REL_T7A) | [PDF](episodes/04-homogeneous-transforms/sheet.pdf) | [ipynb](episodes/04-homogeneous-transforms/notebook.ipynb) |
| 5 | Forward kinematics & Denavit–Hartenberg | [watch](https://youtu.be/u-VCYu1kpKI) · [FR](https://youtu.be/68MZXIh9aZY) | [PDF](episodes/05-forward-kinematics-dh/sheet.pdf) | [ipynb](episodes/05-forward-kinematics-dh/notebook.ipynb) |
| 6 | Product of exponentials vs DH | [watch](https://youtu.be/fDeNIm7O7NA) · [FR](https://youtu.be/iAa7jWp8ECs) | [PDF](episodes/06-product-of-exponentials-vs-dh/sheet.pdf) | [ipynb](episodes/06-product-of-exponentials-vs-dh/notebook.ipynb) |
| 7 | Inverse kinematics: 2-link arm, atan2 & Newton–Raphson | [watch](https://youtu.be/gDBM6UlxhCc) · [FR](https://youtu.be/uqY2MuLVZZM) | [PDF](episodes/07-inverse-kinematics/sheet.pdf) | [ipynb](episodes/07-inverse-kinematics/notebook.ipynb) |
| 8 | Jacobians, singularities & τ = Jᵀ F | [watch](https://youtu.be/9m53mF9sv9o) · [FR](https://youtu.be/ZSpy6UEldHg) | [PDF](episodes/08-jacobians/sheet.pdf) | [ipynb](episodes/08-jacobians/notebook.ipynb) |
| S1 | Robot + RGB-D camera: hand–eye calibration, sync & visual servoing | [watch](https://youtu.be/gurHjuwTl9Y) · [FR](https://youtu.be/hGY5AZA4mdM) | [PDF](episodes/S1-robot-and-rgbd-camera/sheet.pdf) | [ipynb](episodes/S1-robot-and-rgbd-camera/notebook.ipynb) |
| S2 | How humanoid robots balance: ZMP, capture point & the inverted pendulum | [watch](https://youtu.be/QsRQedzg7MQ) · [FR](https://youtu.be/rmHKRHgMD-o) | [PDF](episodes/S2-humanoid-balance-zmp/sheet.pdf) | [ipynb](episodes/S2-humanoid-balance-zmp/notebook.ipynb) |
| Kalman | Kalman filter explained visually: how robots decide what to believe | [watch](https://youtu.be/LWrMkpEPY3U) · [FR](https://youtu.be/BEUVAKuUDGc) | – | [ipynb](episodes/kalman-filter/notebook.ipynb) |
| PID | PID tuning explained: why this drone hits the ceiling | video coming soon | – | [ipynb](episodes/pid-drone/notebook.ipynb) |
| MPC | Model predictive control explained: why this robot drives off the edge | video coming soon | – | [ipynb](episodes/mpc/notebook.ipynb) |

## Solved problems

Python code that checks every answer in the solved-problem videos.

| Topic | Video | Code |
|---|---|---|
| DH parameters: 5 solved problems (2R, SCARA, 3R, RRRP, 6-axis) | [watch](https://youtu.be/HPoo4ixoUxc) · [FR](https://youtu.be/dVgeco2BBqQ) | [dh_solutions.py](solved-problems/dh-parameters-5-problems/dh_solutions.py) |
| LQR control: balancing an inverted pendulum | [watch](https://youtu.be/xyXekRr8J1g) · [FR](https://youtu.be/wy6sQ6T4g9g) | [lqr_solutions.py](solved-problems/lqr-inverted-pendulum/lqr_solutions.py) |

## Exam Pack (50 extra problems with full solutions)

Want more practice before an exam? The **[Robotics Exam Pack](https://payhip.com/b/42U3X)** has 50 new exam-style problems (DOF, rotations, quaternions, transforms, DH, product of exponentials, IK, Jacobians, PID, LQR) with step-by-step solutions, every answer checked in Python. There is a free 5-problem preview on the page. It also supports the channel, which keeps everything in this repository free. You can also [buy us a coffee](https://buymeacoffee.com/framebyframerobotics).

## Run the notebooks

**In the browser:** open any notebook on GitHub and click "Open in Colab" (or upload it to [Google Colab](https://colab.research.google.com/)). Nothing to install.

**Locally:**
```bash
pip install -r requirements.txt
jupyter notebook
```

## Found a mistake? Have a question?

Open an issue here, or ask in the comments under the video. We answer there.

## License

- Notebook code: [MIT](LICENSE): use it anywhere, including in your own projects.
- Formula sheets (PDF): [CC BY-NC 4.0](LICENSE-sheets.md): share and print them freely for learning and teaching, with credit; please don't sell them.

---

### En français

Fiches de formules et notebooks Python gratuits pour la chaîne **Frame by Frame Robotics** : un cours de robotique animé pour la licence et le master. Chaque dossier `episodes/` contient la fiche (`sheet.pdf`) et le notebook (`notebook.ipynb`) de l'épisode. Les vidéos françaises sont dans la playlist [Niveau 1](https://www.youtube.com/playlist?list=PLB-TOQq2H9tw). Fiches en anglais pour l'instant. Pour s'entraîner davantage : le [Pack d'examen](https://payhip.com/b/53LHo), 50 exercices corrigés pas à pas, en français (aperçu gratuit).
