import math

def f(x):
    return x * math.sqrt(9 - x**2)

def F(x):
    return -((9 - x**2)**1.5) / 3

a = 1
b = 2

m = 10
n = 2 * m
h = (b - a) / n

sum_odd = 0
sum_even = 0

for i in range(1, n, 2):
    x = a + i * h
    sum_odd += f(x)

for i in range(2, n-1, 2):
    x = a + i * h
    sum_even += f(x)

I_simpson = (h / 3) * (f(a) + 4 * sum_odd + 2 * sum_even + f(b))

I_exact = F(b) - F(a)

print(f"Інтеграл методом Сімпсона: {I_simpson:.6f}")
print(f"Пепевірка:  {I_exact:.6f}")
print(f"Похибка: {abs(I_simpson - I_exact):.6e}")
