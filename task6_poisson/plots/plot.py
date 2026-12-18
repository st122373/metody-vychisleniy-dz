"""Графики ДЗ 6 (невязка, число итераций, профили ψ и линии тока) по CSV из results/ (сначала запустить программу задания).

Запуск из папки task6_poisson:  python3 plots/plot.py
NixOS:   nix-shell -p 'python3.withPackages(p: [p.matplotlib])' --run 'python3 plots/plot.py'
"""
import csv
import math
import os

import matplotlib

# Рисуем без окна (в файлы) — бэкенд Agg работает и без графической среды.
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# Папка задания — на уровень выше папки plots.
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Откуда читать CSV.
RES = os.path.join(ROOT, "results")
# Куда сохранять картинки.
OUT = os.path.join(ROOT, "plots")


# read — читает CSV из results/ и возвращает словарь {имя столбца: список чисел}.
def read(name):
    # Открываем файл,
    with open(os.path.join(RES, name)) as f:
        # читаем все строки как словари {столбец: строка-значение}.
        rows = list(csv.DictReader(f))
    # Транспонируем: для каждого столбца — список значений, переведённых во float.
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


# save — сохраняет фигуру в plots/<name> и закрывает её.
def save(fig, name):
    # Подгоняем поля, чтобы подписи не обрезались.
    fig.tight_layout()
    # Пишем PNG.
    fig.savefig(os.path.join(OUT, name), dpi=130)
    # Освобождаем память.
    plt.close(fig)
    # Сообщаем, какой файл создан.
    print("plots/" + name)


# finite — оставляет только точки с конечным y и |y| < limit (отбрасывает "взорвавшиеся" значения).
def finite(xs, ys, limit=1e3):
    # Пары (x, y), прошедшие фильтр.
    pts = [(x, y) for x, y in zip(xs, ys) if math.isfinite(y) and abs(y) < limit]
    # Раздельно списки x и y.
    return [p[0] for p in pts], [p[1] for p in pts]



# ---------- Задание 6: уравнение Пуассона ----------
# task6 — история невязки, число итераций от N, профили psi при разных N и картина линий тока.
def task6():
    # Два графика невязки: для N = 40 и N = 80.
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5))
    for ax, N in zip(axs, (40, 80)):
        # По линии на каждый метод.
        for m in ("Jacobi", "Gauss-Seidel", "SOR"):
            d = read(f"poisson_residual_N{N}_{m}.csv")
            # Невязка от номера итерации, ось y логарифмическая.
            ax.semilogy(d["k"], d["residual"], label=m)
        ax.set_title(f"Невязка ||r^(k)||∞, N = {N}")
        ax.set_xlabel("номер итерации k")
        ax.grid(alpha=0.3, which="both")
        ax.legend()
    save(fig, "task6_residual.png")

    # Число итераций от N (log-log) для трёх методов.
    d = read("poisson_iterations.csv")
    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.loglog(d["N"], d["jacobi"], "o-", label="Якоби")
    ax.loglog(d["N"], d["gauss_seidel"], "s-", label="Гаусс-Зейдель")
    ax.loglog(d["N"], d["sor"], "^-", label="SOR (ω_opt)")
    ax.set_xlabel("N")
    ax.set_ylabel("число итераций (ε = 1e-6)")
    ax.set_title("Число итераций от размера сетки")
    ax.legend()
    ax.grid(alpha=0.3, which="both")
    save(fig, "task6_iterations.png")

    # Профили psi(x, 0.5) на разных сетках.
    fig, ax = plt.subplots(figsize=(6, 4.5))
    for N in (20, 40, 80, 160):
        d = read(f"poisson_profile_N{N}.csv")
        ax.plot(d["x"], d["psi"], label=f"N = {N}")
    # Подсветка области, где omega = omega0.
    ax.axvspan(0.3, 0.7, color="orange", alpha=0.1, label="ω = ω₀")
    ax.set_xlabel("x")
    ax.set_ylabel("ψ(x, 0.5)")
    ax.set_title("Профиль функции тока при разных N")
    ax.legend()
    ax.grid(alpha=0.3)
    save(fig, "task6_profiles.png")

    # Поле течения N = 80 (плоский список узлов).
    d = read("poisson_field_N80.csv")
    # Число узлов по стороне (поле квадратное: n * n строк).
    n = int(round(math.sqrt(len(d["x"]))))
    # grid(key) — превращает столбец key в двумерный список [j][i].
    grid = lambda key: [[d[key][j * n + i] for i in range(n)] for j in range(n)]  # noqa: E731
    # Двумерные массивы координат, функции тока и скоростей.
    X, Y, P, U, V = (grid(k) for k in ("x", "y", "psi", "u", "v"))
    fig, ax = plt.subplots(figsize=(6.5, 6))
    # Изолинии psi = линии тока.
    cs = ax.contour(X, Y, P, levels=15, cmap="viridis")
    # Подписи значений на изолиниях.
    ax.clabel(cs, fontsize=7, fmt="%.2f")
    # Стрелки скорости рисуем в каждом 4-м узле, чтобы не было каши.
    step = 4
    # sub(A) — прореживание массива с шагом step по обоим направлениям.
    sub = lambda A: [row[::step] for row in A[::step]]  # noqa: E731
    # Поле скоростей стрелками.
    ax.quiver(sub(X), sub(Y), sub(U), sub(V), color="tab:red", scale=25, width=0.003)
    # Контур квадрата завихренности.
    ax.add_patch(plt.Rectangle((0.3, 0.3), 0.4, 0.4, fill=False, ls="--", color="gray"))
    # Одинаковый масштаб по осям.
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title("Линии тока ψ и поле скорости (u, v), N = 80")
    save(fig, "task6_streamlines.png")


# Точка входа: при запуске скрипта строим графики задания.
if __name__ == "__main__":
    task6()
