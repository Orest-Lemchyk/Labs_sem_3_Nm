def f1(x1, x2):
    return x1**2 + x2**2 + 0.1 - x1

def f2(x1, x2):
    return 2*x1*x2 + 0.1 - x2

def jacobian(x1, x2):
    return [
        [2*x1 - 1, 2*x2],
        [2*x2, 2*x1 - 1]
    ]

def gauss_solve(A, b):
    n = len(A)
    A = [row[:] for row in A]
    b = b[:]
    ind = list(range(n))

    for k in range(n):
        max_val = 0
        i_max = j_max = k
        for i in range(k, n):
            for j in range(k, n):
                if abs(A[i][j]) > max_val:
                    max_val = abs(A[i][j])
                    i_max, j_max = i, j

        if i_max != k:
            A[k], A[i_max] = A[i_max], A[k]
            b[k], b[i_max] = b[i_max], b[k]

        if j_max != k:
            for i in range(n):
                A[i][k], A[i][j_max] = A[i][j_max], A[i][k]
            ind[k], ind[j_max] = ind[j_max], ind[k]

        for i in range(k+1, n):
            if A[k][k] == 0:
                raise ValueError("Нульовий головний елемент!")
            m = A[i][k] / A[k][k]
            for j in range(k, n):
                A[i][j] -= m * A[k][j]
            b[i] -= m * b[k]

    x = [0]*n
    for i in reversed(range(n)):
        s = sum(A[i][j] * x[j] for j in range(i+1, n))
        x[i] = (b[i] - s) / A[i][i]

    x_final = [0]*n
    for i in range(n):
        x_final[ind[i]] = x[i]
    return x_final

def newton_method(x1_0, x2_0, eps=1e-8, max_iter=50):
    x1, x2 = x1_0, x2_0
    for k in range(max_iter):
        F = [f1(x1, x2), f2(x1, x2)]
        J = jacobian(x1, x2)
        dx = gauss_solve(J, [-F[0], -F[1]])

        x1_new = x1 + dx[0]
        x2_new = x2 + dx[1]

        print(f"Ітерація {k+1}: x1={x1_new:.8f}, x2={x2_new:.8f}, Delta x={max(abs(dx[0]), abs(dx[1])):.2e}")

        if max(abs(dx[0]), abs(dx[1])) < eps:
            return x1_new, x2_new

        x1, x2 = x1_new, x2_new

    raise ValueError("Метод не збігся за задану кількість ітерацій!")


x1_0, x2_0 = 0.0, 0.0
x1, x2 = newton_method(x1_0, x2_0)

print("\nРезультат:")
print(f"x1 = {x1:.10f}")
print(f"x2 = {x2:.10f}")

r1 = f1(x1, x2)
r2 = f2(x1, x2)
print("\nПеревірка:")
print(f"f1(x1,x2) = {r1:.2e}")
print(f"f2(x1,x2) = {r2:.2e}")
