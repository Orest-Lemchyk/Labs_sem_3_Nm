def f(x):
    return x**3 - x**2 + 3

def bisection(a, b, tol=1e-6, max_iter=100):
    if f(a) * f(b) > 0:
        raise ValueError("На кінцях інтервалу функція має однаковий знак!")

    print(f"{'k':>3} | {'a':>10} | {'b':>10} | {'c':>12} | {'f(c)':>12}")
    print("-"*60)

    for k in range(1, max_iter+1):
        c = (a + b) / 2
        fc = f(c)

        print(f"{k:3d} | {a:10.6f} | {b:10.6f} | {c:12.8f} | {fc:12.8f}")

        if abs(fc) < tol or (b - a) < tol*2:
            return c

        if f(a) * fc < 0:
            b = c
        else:
            a = c

    raise RuntimeError("Метод не збігся за вказану кількість ітерацій")

a, b = -2, 0
root = bisection(a, b)
fc = f(root)
print(f"\nНаближений корінь: x ≈ {root:.8f}")
print("перевірка x**3 - x**2 + 3=", fc)
