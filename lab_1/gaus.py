def gauss(A):
    n = len(A)
    aug = [row[:] + [1 if i == j else 0 for j in range(n)] for i, row in enumerate(A)]
    col_swaps = list(range(n))

    for i in range(n):
        max_col = i
        for k in range(i + 1, n):
            if abs(aug[i][k]) > abs(aug[i][max_col]):
                max_col = k
        if max_col != i:
            for row in aug:
                row[i], row[max_col] = row[max_col], row[i]
            col_swaps[i], col_swaps[max_col] = col_swaps[max_col], col_swaps[i]

        pivot = aug[i][i]
        if pivot == 0:
            raise ValueError("0")
        aug[i] = [x / pivot for x in aug[i]]

        for j in range(n):
            if j != i:
                factor = aug[j][i]
                aug[j] = [a - factor * b for a, b in zip(aug[j], aug[i])]

    inverse = [row[n:] for row in aug]
    restored_inverse = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            restored_inverse[i][col_swaps[j]] = inverse[i][j]

    return restored_inverse


A = [
    [8.3, 2.62, 4.1, 1.9],
    [3.92, 8.45, 7.78, 2.46],
    [3.77, 7.21, 8.04, 2.28],
    [2.21, 3.65, 1.69, 6.69]
]

inv_A = gauss(A)

I = [[sum(a*b for a,b in zip(row_a, col_b)) for col_b in zip(*inv_A)] for row_a in A]


for row in inv_A:
    print([round(x, 4) for x in row])

print("A * A**-1 =")

for row in I:
    print([round(x, 4) for x in row])
