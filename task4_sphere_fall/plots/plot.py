"""Графики ДЗ 4 (падение стального шара и всплытие шарика для пинг-понга) по CSV из results/ (сначала запустить программу задания).

Запуск из папки task4_sphere_fall:  python3 plots/plot.py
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



# ---------- Задание 4: падение шара ----------
# task4 — графики v(t), z(t) для стального шара и v(t) для пинг-понга тремя способами (устойчивость).
def task4():
    # Траектория стального шара.
    d = read("steel_rk4.csv")
    # Терминальная скорость (из вывода программы задания 4).
    vt = 41.3932
    # Два графика рядом.
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    # Слева: скорость RK4,
    axs[0].plot(d["t"], d["v"], label="RK4, h = 0.1 с")
    # скорость без сопротивления для сравнения,
    axs[0].plot(d["t"], d["v_vacuum"], "--", label="без сопротивления, v = g t")
    # уровень терминальной скорости.
    axs[0].axhline(vt, color="gray", ls=":", label=f"$v_t$ = {vt:.2f} м/с ($c_d$ = 0.5)")
    axs[0].set_ylim(0, 60)
    axs[0].set_xlabel("t, с")
    axs[0].set_ylabel("v, м/с")
    axs[0].legend()
    # Справа: путь RK4 и путь в вакууме g t^2 / 2.
    axs[1].plot(d["t"], d["z"], label="RK4")
    axs[1].plot(d["t"], [0.5 * 9.8 * t * t for t in d["t"]], "--", label="g t²/2")
    axs[1].set_xlabel("t, с")
    axs[1].set_ylabel("z, м")
    axs[1].legend()
    # Сетка на обоих графиках.
    for a in axs:
        a.grid(alpha=0.3)
    fig.suptitle("Сценарий 1: стальной шар в воздухе")
    save(fig, "task4_steel.png")

    # Терминальная скорость всплытия пинг-понга.
    vtp = -0.96936
    # Три расчёта: файл и подпись.
    runs = [("pingpong_rk4_h0.1.csv", "RK4, h = 0.1 (неустойчиво)"),
            ("pingpong_rk4_h0.01.csv", "RK4, h = 0.01"),
            ("pingpong_implicit_h0.1.csv", "неявный Эйлер, h = 0.1")]
    # Три графика с общей осью y.
    fig, axs = plt.subplots(1, 3, figsize=(14, 4), sharey=True)
    for ax, (f, title) in zip(axs, runs):
        d = read(f)
        # v(t) без "взорвавшихся" точек.
        ax.plot(*finite(d["t"], d["v"]), "o-", ms=4)
        # Уровень терминальной скорости.
        ax.axhline(vtp, color="gray", ls=":", label=f"$v_t$ = {vtp:.3f} м/с")
        # Линия v = 0.
        ax.axhline(0, color="black", lw=0.5)
        ax.set_title(title)
        ax.set_xlabel("t, с")
        ax.grid(alpha=0.3)
        ax.legend()
    axs[0].set_ylabel("v, м/с (v < 0 — всплытие)")
    fig.suptitle("Сценарий 2: шарик для пинг-понга в воде")
    save(fig, "task4_pingpong.png")


# Точка входа: при запуске скрипта строим графики задания.
if __name__ == "__main__":
    task4()
