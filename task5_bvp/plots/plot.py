"""Графики ДЗ 5 (профили Φ, U и сходимость МКР) по CSV из results/ (сначала запустить программу задания).

Запуск из папки task5_bvp:  python3 plots/plot.py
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



# ---------- Задание 5: краевая задача ----------
# task5 — профили Phi(R), U(R) (численные и точные) и график сходимости ошибок от h.
def task5():
    # Профиль при N = 40.
    d = read("bvp_profile_N40.csv")
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    # Слева Phi: точное — линия, численное — точки.
    axs[0].plot(d["R"], d["phi_exact"], "-", label="точное")
    axs[0].plot(d["R"], d["phi"], "o", ms=3, label="МКР, N = 40")
    axs[0].set_ylabel("Φ(R)")
    # Справа U аналогично.
    axs[1].plot(d["R"], d["U_exact"], "-", label="точное")
    axs[1].plot(d["R"], d["U"], "o", ms=3, label="МКР, N = 40")
    axs[1].set_ylabel("U(R) = dΦ/dR")
    # Общие подписи и сетка.
    for a in axs:
        a.set_xlabel("R")
        a.legend()
        a.grid(alpha=0.3)
    save(fig, "task5_profiles.png")

    # Таблица сходимости.
    d = read("bvp_convergence.csv")
    fig, ax = plt.subplots(figsize=(6, 4.5))
    # Ошибки Phi и U от h в log-log.
    ax.loglog(d["h"], d["err_phi"], "o-", label="$E_Φ$")
    ax.loglog(d["h"], d["err_U"], "s-", label="$E_U$")
    # Опорная прямая наклона 2 через первую точку E_Phi.
    h0, e0 = d["h"][0], d["err_phi"][0]
    ax.loglog(d["h"], [e0 * (h / h0) ** 2 for h in d["h"]], "k--", lw=0.8, label="∝ h²")
    ax.set_xlabel("h")
    ax.set_ylabel("max |ошибка|")
    ax.set_title("Сходимость МКР (наклон 2)")
    ax.legend()
    ax.grid(alpha=0.3, which="both")
    save(fig, "task5_convergence.png")


# Точка входа: при запуске скрипта строим графики задания.
if __name__ == "__main__":
    task5()
