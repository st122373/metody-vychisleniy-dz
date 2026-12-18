"""Графики ДЗ 2 (узел фермы (прощёлкивание) и обусловленность) по CSV из results/ (сначала запустить программу задания).

Запуск из папки task2_newton_system:  python3 plots/plot.py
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



# ---------- Задание 2: ферма и обусловленность ----------
# task2 — два графика: кривая нагрузка-прогиб фермы и зависимость ошибки от невязки при разной обусловленности.
def task2():
    # Данные пошагового нагружения.
    d = read("truss_load_path.csv")
    fig, ax = plt.subplots(figsize=(6, 4))
    # Прогиб -u_y по оси x, нагрузка |P_y| по оси y.
    ax.plot([-u for u in d["uy"]], [-p for p in d["Py"]], "o-", ms=3)
    ax.set_xlabel("прогиб $-u_y$, м")
    ax.set_ylabel("нагрузка $|P_y|$, Н")
    ax.set_title("Узел фермы: нагружение по шагам (прощёлкивание)")
    ax.grid(alpha=0.3)
    save(fig, "task2_truss_load_path.png")

    # Данные эксперимента с обусловленностью.
    d = read("conditioning.csv")
    fig, ax = plt.subplots(figsize=(6, 4))
    # Отдельная линия для каждого значения kappa.
    for kappa in sorted(set(d["kappa"])):
        # Индексы строк с этим kappa.
        idx = [i for i, k in enumerate(d["kappa"]) if k == kappa]
        # Ошибка от невязки в логарифмическом масштабе.
        ax.loglog([d["residual"][i] for i in idx], [d["error"][i] for i in idx], "o-", label=f"κ = {kappa:g}")
    ax.set_xlabel("||F(x)||")
    ax.set_ylabel("||x − x*||")
    ax.set_title("Ошибка и невязка при разной обусловленности")
    ax.legend()
    ax.grid(alpha=0.3, which="both")
    save(fig, "task2_conditioning.png")


# Точка входа: при запуске скрипта строим графики задания.
if __name__ == "__main__":
    task2()
