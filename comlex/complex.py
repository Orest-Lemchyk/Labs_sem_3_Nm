import numpy as np
import matplotlib.pyplot as plt

C1 = 0.15e-6  # Ф
C2 = 0.17e-6  # Ф
R1 = 1.1  # Ом
R2 = 2.1  # Ом
R3 = 50.0  # Ом

L_MAX = 15.0  # Гн
L_MIN = 1.5  # Гн
I_MIN = 1.0  # А
I_MAX = 2.0  # А

a_param = 0.003
T_period = 2 * a_param
U_AMPLITUDE = 10.0


A_COEFFS = []

def gauss_solve(A_in, B_in):
    A = np.array(A_in, dtype=float)
    B = np.array(B_in, dtype=float)
    n = len(B)

    for k in range(n):
        max_index = k + np.argmax(np.abs(A[k:, k]))
        if A[max_index, k] == 0:
            raise ValueError("Матриця вироджена!")

        A[[k, max_index]] = A[[max_index, k]]
        B[[k, max_index]] = B[[max_index, k]]

        for i in range(k + 1, n):
            factor = A[i, k] / A[k, k]
            B[i] -= factor * B[k]
            A[i, k:] -= factor * A[k, k:]

    X = np.zeros(n)
    for i in range(n - 1, -1, -1):
        sum_ax = np.sum(A[i, i + 1 :] * X[i + 1 :])
        X[i] = (B[i] - sum_ax) / A[i, i]

    return X


def calculate_coefficients():
    global A_COEFFS
    A_mat = [
        [1, I_MIN, I_MIN**2, I_MIN**3],
        [1, I_MAX, I_MAX**2, I_MAX**3],
        [0, 1, 2 * I_MIN, 3 * I_MIN**2],
        [0, 1, 2 * I_MAX, 3 * I_MAX**2],
    ]
    B_vec = [L_MAX, L_MIN, 0, 0]

    A_COEFFS = gauss_solve(A_mat, B_vec)
    print(f"Коефіцієнти апроксимації: {A_COEFFS}")


def get_L(i_val):
    i_abs = abs(i_val)
    if i_abs <= I_MIN:
        return L_MAX
    elif i_abs >= I_MAX:
        return L_MIN
    else:
        a0, a1, a2, a3 = A_COEFFS
        return a0 + a1 * i_abs + a2 * (i_abs**2) + a3 * (i_abs**3)


def get_u1(t):
    t_local = t % T_period
    if t_local < a_param:
        return U_AMPLITUDE
    else:
        return -U_AMPLITUDE


def derivatives(t, Y):
    uC1 = Y[0]
    uC2 = Y[1]
    i2 = Y[2]

    u1 = get_u1(t)

    i3 = (u1 - uC1 - i2 * R1) / (R1 + R3)
    i1 = i2 + i3

    duC1_dt = i1 / C1
    duC2_dt = i2 / C2

    uL2 = i3 * R3 - i2 * R2 - uC2
    L_val = get_L(i2)
    di2_dt = uL2 / L_val

    return np.array([duC1_dt, duC2_dt, di2_dt])


def rk4_step(t, Y, h):
    k1 = derivatives(t, Y)
    k2 = derivatives(t + 0.5 * h, Y + 0.5 * h * k1)
    k3 = derivatives(t + 0.5 * h, Y + 0.5 * h * k2)
    k4 = derivatives(t + h, Y + h * k3)

    return Y + (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def main():
    calculate_coefficients()

    periods = 5
    t_end = periods * T_period
    points_per_period = 400
    h = T_period / points_per_period

    Y = np.array([0.0, 0.0, 0.0])

    t_values = []
    u1_values = []
    uC1_values = []
    uC2_values = []
    i2_values = []

    t = 0.0
    print("Початок розрахунку перехідних процесів...")
    while t <= t_end:
        t_values.append(t)
        u1_values.append(get_u1(t))
        uC1_values.append(Y[0])
        uC2_values.append(Y[1])
        i2_values.append(Y[2])

        Y = rk4_step(t, Y, h)
        t += h
    print("Розрахунок динаміки завершено.")

    print("Розрахунок характеристики L(i)...")
    i_static_vals = []
    L_static_vals = []

    current_i = 0.0
    while current_i <= (I_MAX + 0.2):
        i_static_vals.append(current_i)
        L_static_vals.append(get_L(current_i))
        current_i += 0.01

    plt.figure(figsize=(14, 10))

    plt.subplot(2, 2, 1)
    plt.plot(
        t_values,
        u1_values,
        label="u1 (Вхід)",
        color="blue",
        linestyle="--",
        linewidth=1,
    )
    plt.plot(t_values, uC2_values, label="u2 (Вихід)", color="red", linewidth=1.5)
    plt.title("Напруги: Вхідна u1 та Вихідна u2")
    plt.xlabel("Час (с)")
    plt.ylabel("Напруга (В)")
    plt.grid(True)
    plt.legend()

    plt.subplot(2, 2, 2)
    plt.plot(t_values, i2_values, label="i2 (Струм L2)", color="green")
    plt.axhline(y=I_MIN, color="gray", linestyle=":", alpha=0.7, label="i_min")
    plt.axhline(y=I_MAX, color="gray", linestyle=":", alpha=0.7, label="i_max")
    plt.axhline(y=-I_MIN, color="gray", linestyle=":", alpha=0.7)
    plt.axhline(y=-I_MAX, color="gray", linestyle=":", alpha=0.7)
    plt.title("Струм індуктивності i2")
    plt.xlabel("Час (с)")
    plt.ylabel("Струм (А)")
    plt.grid(True)
    plt.legend()

    plt.subplot(2, 2, 3)
    plt.plot(t_values, uC1_values, label="uC1", color="magenta")
    plt.title("Напруга на конденсаторі C1")
    plt.xlabel("Час (с)")
    plt.ylabel("Напруга (В)")
    plt.grid(True)
    plt.legend()

    plt.subplot(2, 2, 4)
    plt.plot(i_static_vals, L_static_vals, label="L(i)", color="purple", linewidth=2)
    plt.axvline(x=I_MIN, color="orange", linestyle="--", label="i_min")
    plt.axvline(x=I_MAX, color="orange", linestyle="--", label="i_max")
    plt.title("Апроксимація індуктивності L(i)")
    plt.xlabel("Струм i (А)")
    plt.ylabel("Індуктивність L (Гн)")
    plt.grid(True)
    plt.legend()

    plt.tight_layout(rect=[0, 0.03, 1, 0.95])
    plt.show()


if __name__ == "__main__":
    main()
