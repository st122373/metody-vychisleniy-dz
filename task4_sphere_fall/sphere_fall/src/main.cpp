// =====================================================================================
// Задание 4. Падение сферического тела в жидкости: RK4, жёсткость, неявный метод Эйлера.
//
// Условие: Metody_Vychisleniy_Zanyatie_4_DZ.pdf, стр. 1-2.
// Теория:  Metody_Vychisleniy_Zanyatie_4.pdf
//            §7-9   Метод Рунге-Кутты 4-го порядка, реализация на C++ ....... стр. 7-10
//            §19.1  Неявный метод Эйлера ......................................... стр. 20
//            §21    Реализация неявных методов на C++ ........................ стр. 22-23
//            §23    Устойчивость, жёсткие системы и выбор метода .............. стр. 24-26
//          Metody_Vychisleniy_Zanyatie_1.pdf, §2.7 — метод Ньютона для неявного шага, стр. 13-14
// =====================================================================================
#include <cmath>
#include <cstdio>
#include <string>

#include "sphere_fall.h"

// maxAbsV — максимум |v| по траектории (INFINITY, если встретился NaN/inf — решение "взорвалось").
static double maxAbsV(const std::vector<State>& tr) {
    double m = 0.0;
    for (const State& s : tr) m = std::isfinite(s.v) ? std::max(m, std::fabs(s.v)) : INFINITY;
    return m;
}

// main — точка входа: часть А (сталь в воздухе, RK4) и часть Б (пинг-понг в воде, жёсткость).
int main() {
    // ---------- Часть А: стальной шар в воздухе ----------
    // Параметры.
    const SphereParams steel = steelInAir();
    // RK4 с шагом 0.1 до 10 с.
    const std::vector<State> tr = integrateRK4(steel, 0.1, 10.0);
    // Сохраняем для графика.
    writeCsv(std::string(RESULTS_DIR) + "/steel_rk4.csv", tr, steel);
    // Оценка терминальной скорости при c_d = 0.5.
    const double vtEst = terminalVelocityConstCd(steel);
    // Точная терминальная скорость (Ньютон).
    const double vt = terminalVelocity(steel);
    std::printf("=== Часть А: сталь в воздухе, RK4, h = 0.1 с ===\n");
    // Шапка таблицы.
    std::printf("%6s %12s %12s %12s %10s\n", "t, с", "v, м/с", "z, м", "g t, м/с", "Re");
    // Каждую секунду (каждые 10 шагов): t, v, z, скорость в вакууме g t, число Рейнольдса.
    for (std::size_t i = 0; i < tr.size(); i += 10)
        std::printf("%6.1f %12.5f %12.4f %12.3f %10.0f\n", tr[i].t, tr[i].v, tr[i].z, 9.8 * tr[i].t,
                    std::fabs(tr[i].v) * steel.d / steel.nu);
    // Сравнение аналитической оценки и точной терминальной скорости.
    std::printf("Терминальная скорость: аналитически (c_d = 0.5) v_t = sqrt(4 (rho - rho_f) g d / (3 rho_f c_d))"
                " = %.4f м/с,\n  корень F(v) = 0: %.4f м/с, Re_t = %.0f (режим c_d = 0.5 подтверждается).\n",
                vtEst, vt, vt * steel.d / steel.nu);
    // За 10 с терминальная скорость ещё не достигнута.
    std::printf("За 10 с v(10) = %.3f м/с = %.1f%% от v_t: шар ещё разгоняется (характерное время v_t/g ~ %.1f с).\n",
                tr.back().v, 100.0 * tr.back().v / vt, vt / 9.8);
    // Контрольный расчёт до 60 с.
    const std::vector<State> trLong = integrateRK4(steel, 0.1, 60.0);
    std::printf("Контроль: RK4 до t = 60 с даёт v = %.4f м/с (|v - v_t| = %.1e).\n", trLong.back().v,
                std::fabs(trLong.back().v - vt));

    // ---------- Часть Б: пинг-понг в воде ----------
    // Параметры.
    const SphereParams pp = pingPongInWater();
    // Терминальная скорость всплытия.
    const double vtp = terminalVelocity(pp);
    // "Собственное число" lambda = F'(v_t) — определяет жёсткость.
    const double lambda = rhsDerivative(vtp, pp);
    std::printf("\n=== Часть Б: шарик для пинг-понга в воде (всплытие, v < 0) ===\n");
    // Печать характеристик: v_t, F'(v_t), время релаксации, начальное ускорение.
    std::printf("v_t = %.5f м/с, F'(v_t) = %.2f 1/с, время релаксации 1/|F'| = %.4f с, F(0) = %.2f м/с^2\n", vtp,
                lambda, 1.0 / std::fabs(lambda), rhs(0.0, pp));
    std::printf("Область устойчивости RK4 на вещественной оси: -2.785 < h*lambda < 0.\n");

    // Один расчёт: подпись, файл CSV, траектория, шаг.
    struct Run {
        const char* name = nullptr;
        const char* file = nullptr;  // имя CSV внутри папки results
        std::vector<State> traj;
        double h = 0.0;
    };
    // Сюда неявный Эйлер запишет число итераций Ньютона.
    int newtonIters = 0;
    // Четыре расчёта до T = 0.5 с: RK4 с тремя шагами и неявный Эйлер с крупным шагом.
    Run runs[] = {
        {"RK4, h = 0.1", "pingpong_rk4_h0.1.csv", integrateRK4(pp, 0.1, 0.5), 0.1},
        {"RK4, h = 0.05", "pingpong_rk4_h0.05.csv", integrateRK4(pp, 0.05, 0.5), 0.05},
        {"RK4, h = 0.01", "pingpong_rk4_h0.01.csv", integrateRK4(pp, 0.01, 0.5), 0.01},
        {"неявный Эйлер, h = 0.1", "pingpong_implicit_h0.1.csv",
         integrateImplicitEuler(pp, 0.1, 0.5, 0.0, 0.0, &newtonIters), 0.1},
    };
    // Шапка таблицы.
    std::printf("%-24s %8s %12s %12s %12s\n", "метод", "h*lambda", "v(0.5)", "max|v|", "|v(0.5)-v_t|");
    // Для каждого расчёта: пишем CSV и строку таблицы (h lambda, конечная v, max|v|, ошибка).
    for (Run& r : runs) {
        writeCsv(std::string(RESULTS_DIR) + "/" + r.file, r.traj, pp);
        std::printf("%-24s %8.2f %12.5f %12.5f %12.2e\n", r.name, r.h * lambda, r.traj.back().v, maxAbsV(r.traj),
                    std::fabs(r.traj.back().v - vtp));
    }
    // Сколько итераций Ньютона понадобилось неявному методу.
    std::printf("Неявный Эйлер: всего %d итераций Ньютона на 5 шагов.\n", newtonIters);
    // Пошаговая распечатка неустойчивого RK4.
    std::printf("\nRK4, h = 0.1, по шагам (знак v меняется — шарик то всплывает, то \"тонет\"):\n");
    for (const State& s : runs[0].traj) std::printf("  t = %.1f  v = %+.5f\n", s.t, s.v);

    // Вывод.
    std::printf("\nВывод: при h|F'(v)| ~ 4 явный RK4 выходит из области устойчивости (|h lambda| < 2.785):\n"
                "решение осциллирует с растущей амплитудой и не выходит на v_t. Уменьшение шага до h = 0.01\n"
                "(h lambda = -0.4) делает схему устойчивой, но требует в 10 раз больше шагов. Неявный метод\n"
                "Эйлера абсолютно устойчив (A-устойчив) и даёт монотонное, физически верное решение даже при\n"
                "h = 0.1, хотя и с ошибкой первого порядка на переходном участке. Для жёстких задач шаг явного\n"
                "метода ограничен устойчивостью, а не точностью.\n");
    return 0;
}
