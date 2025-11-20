import numpy as np
import math
import matplotlib.pyplot as plt

U_max = 100.0  # В
f = 50.0  # Гц
R1 = 5.0  # Ом
R2 = 4.0  # Ом
R3 = 7.0  # Ом
L1 = 0.01  # Гн
C1 = 300e-6  # Ф
C2 = 150e-6  # Ф

t_total = 0.2
h = 0.00001

omega = 2 * math.pi * f


def get_U1(t):
    return U_max * math.sin(omega * t)


def get_derivatives(X, t):
    uC1, uC2, iL1 = X

    U1_val = get_U1(t)

    i2 = iL1

    numerator = U1_val - uC1 - i2 * R1
    denominator = R1 + R2 + R3
    i3 = numerator / denominator

    i1 = i2 + i3

    uL1 = (i3 * (R2 + R3)) - uC2

    duC1_dt = i1 / C1
    duC2_dt = i2 / C2
    diL1_dt = uL1 / L1

    return np.array([duC1_dt, duC2_dt, diL1_dt])


def solve_implicit_euler():
    t_values = np.arange(0, t_total, h)
    num_steps = len(t_values)

    X_history = np.zeros((num_steps, 3))

    U2_history = np.zeros(num_steps)

    X_curr = np.array([0.0, 0.0, 0.0])
    X_history[0] = X_curr

    print(f"Розрахунок {num_steps} точок...")

    for i in range(num_steps - 1):
        t_next = t_values[i + 1]

        X_new = X_curr.copy()

        for _ in range(10):
            derivatives = get_derivatives(X_new, t_next)
            X_new = X_curr + h * derivatives

        X_history[i + 1] = X_new
        X_curr = X_new

        uC1, uC2, iL1 = X_curr
        U1_val = get_U1(t_next)

        i3_val = (U1_val - uC1 - iL1 * R1) / (R1 + R2 + R3)
        U2_history[i + 1] = i3_val * R3

    return t_values, U2_history


t, u2 = solve_implicit_euler()

plt.figure(figsize=(10, 6))
plt.plot(t, u2, label="Вихідна напруга $U_2(t)$", color="blue", linewidth=1.5)

u1_plot = [get_U1(ti) for ti in t]
plt.plot(
    t, u1_plot, label="Вхідна напруга $U_1(t)$", color="gray", linestyle="--", alpha=0.5
)

plt.title("Неявний метод Ейлера)")
plt.xlabel("Час (с)")
plt.ylabel("Напруга (В)")
plt.legend()
plt.grid(True)

plt.savefig("graph_var11.png")
plt.show()
