// =====================================================================================
// Задание 6. Уравнение Пуассона для функции тока: методы Якоби и Гаусса-Зейделя (+ SOR).
//
// Условие: Metody_Vychisleniy_Zanyatie_6_DZ_1.pdf, стр. 1-2.
// Теория:  Metody_Vychisleniy_Zanyatie_6_1.pdf
//            §3-5   Аппроксимация, устойчивость, сходимость разностных схем ........ стр. 3-6
//            §11    Эллиптические уравнения: схема для Пуассона, матричный вид ..... стр. 12-15
//            §13    Итерационные методы решения сеточных уравнений (Якоби) ......... стр. 20
//            §15    Реализация на C++ ................................................. стр. 23-26
//            §16    Сравнение методов решения эллиптических уравнений ................ стр. 26
//          Metody_Vychisleniy_Zanyatie_3__1__1.pdf, §8 — Якоби, Гаусс-Зейдель, SOR, omega_opt (68),
//          стр. 16-25.
// =====================================================================================
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <string>

#include "poisson.h"

// problem — задача по умолчанию на квадратной сетке N x N.
static PoissonProblem problem(int N) {
    PoissonProblem p;
    p.Nx = p.Ny = N;
    return p;
}

// main — точка входа: 1) сравнение числа итераций методов, 2) сеточная сходимость,
// 3) поле течения для N = 80; всё печатается и пишется в CSV для графиков.
int main() {
    const double tol = 1e-6;  // критерий из условия: ||psi^(k+1) - psi^(k)||_inf < 1e-6

    // ---------- 1. Сходимость итерационных методов ----------
    std::printf("=== 1. Число итераций до ||psi^(k+1) - psi^(k)||_inf < 1e-6 ===\n");
    // Шапка таблицы: итерации трёх методов, omega_opt, отношение Якоби/Зейдель, реальные ошибки.
    std::printf("%5s %10s %14s %10s %8s %8s | %12s %12s %12s\n", "N", "Jacobi", "Gauss-Seidel", "SOR", "omega",
                "J/GS", "err Jacobi", "err GS", "err SOR");
    // CSV для графика.
    std::ofstream itCsv(std::string(RESULTS_DIR) + "/poisson_iterations.csv");
    itCsv << "N,jacobi,gauss_seidel,sor,err_jacobi,err_gs,err_sor\n";
    // Четыре сетки.
    for (int N : {20, 40, 80, 100}) {
        // Задача.
        const PoissonProblem p = problem(N);
        // Решаем тремя методами с допуском из условия.
        const PoissonResult rJ = solvePoisson(p, IterMethod::Jacobi, tol);
        const PoissonResult rG = solvePoisson(p, IterMethod::GaussSeidel, tol);
        const PoissonResult rS = solvePoisson(p, IterMethod::SOR, tol);
        // Точное решение СЛАУ (до округления) — для оценки реальной ошибки итераций.
        const PoissonResult ref = solvePoisson(p, IterMethod::SOR, 1e-14);
        // err(g) — max |g - ref| по всем узлам.
        std::function<double(const Grid&)> err = [&](const Grid& g) {
            double e = 0.0;
            for (std::size_t k = 0; k < g.v.size(); ++k) e = std::max(e, std::fabs(g.v[k] - ref.psi.v[k]));
            return e;
        };
        // Строка таблицы.
        std::printf("%5d %10d %14d %10d %8.4f %8.2f | %12.3e %12.3e %12.3e\n", N, rJ.iterations, rG.iterations,
                    rS.iterations, optimalOmega(p), double(rJ.iterations) / rG.iterations, err(rJ.psi), err(rG.psi),
                    err(rS.psi));
        // Строка CSV.
        itCsv << N << "," << rJ.iterations << "," << rG.iterations << "," << rS.iterations << "," << err(rJ.psi)
              << "," << err(rG.psi) << "," << err(rS.psi) << "\n";
    }

    // История невязки для N = 40 и N = 80.
    for (int N : {40, 80}) {
        const PoissonProblem p = problem(N);
        // Для каждого метода:
        for (IterMethod m : {IterMethod::Jacobi, IterMethod::GaussSeidel, IterMethod::SOR}) {
            // решаем с записью невязки на каждой итерации,
            const PoissonResult r = solvePoisson(p, m, tol, 1000000, 0.0, true);
            // файл вида results/poisson_residual_N40_Jacobi.csv,
            std::ofstream csv(std::string(RESULTS_DIR) + "/poisson_residual_N" + std::to_string(N) + "_" + toString(m) + ".csv");
            csv << "k,residual,diff\n";
            // по строке на итерацию: номер, невязка, изменение (для k = 0 изменения нет).
            for (std::size_t k = 0; k < r.residualHistory.size(); ++k)
                csv << k << "," << r.residualHistory[k] << "," << (k == 0 ? 0.0 : r.diffHistory[k - 1]) << "\n";
            // Для N = 40 печатаем начальную и конечную невязку.
            if (N == 40)
                std::printf("N = 40, %-12s: ||r^(0)|| = %.2e, ||r|| в конце = %.2e (%d итераций)\n",
                            toString(m).c_str(), r.residualHistory.front(), r.residualHistory.back(), r.iterations);
        }
    }

    // ---------- 2. Влияние размера сетки ----------
    std::printf("\n=== 2. Профили psi(x, 0.5) и сеточная сходимость (SOR, tol = 1e-12) ===\n");
    // Два способа задания правой части.
    for (bool avg : {false, true}) {
        std::printf("%s\n", avg ? "omega, усреднённая по ячейке:" : "omega в узлах (как в условии):");
        // Эталон — очень мелкая сетка N = 320.
        PoissonProblem pf = problem(320);
        pf.averageVorticity = avg;
        const PoissonResult fine = solvePoisson(pf, IterMethod::SOR, 1e-12);
        // Шапка таблицы.
        std::printf("%5s %14s %22s %10s\n", "N", "psi(0.5, 0.5)", "max|psi_N - psi_320|", "отношение");
        // Отличие на предыдущей сетке (для отношения).
        double prev = 0.0;
        // Последовательность сеток.
        for (int N : {20, 40, 80, 160}) {
            // Задача и её решение.
            PoissonProblem p = problem(N);
            p.averageVorticity = avg;
            const PoissonResult r = solvePoisson(p, IterMethod::SOR, 1e-12);
            // Для узлового варианта сохраняем профиль psi(x, 0.5) в CSV.
            if (!avg) {
                std::ofstream csv(std::string(RESULTS_DIR) + "/poisson_profile_N" + std::to_string(N) + ".csv");
                csv << "x,psi\n";
                for (int i = 0; i <= N; ++i) csv << i * p.hx() << "," << r.psi(i, N / 2) << "\n";
            }
            double d = 0.0;  // в общих узлах x, y = k/20
            // Сравниваем с эталоном в узлах сетки 20 x 20, общих для всех сеток (320 / 20 = 16).
            for (int a = 0; a <= 20; ++a)
                for (int c = 0; c <= 20; ++c)
                    d = std::max(d, std::fabs(r.psi(a * N / 20, c * N / 20) - fine.psi(a * 16, c * 16)));
            // Строка таблицы; со второй сетки — отношение отличий (~2 для порядка 1, ~4 для порядка 2).
            if (prev > 0.0)
                std::printf("%5d %14.8f %22.3e %10.2f\n", N, r.psi(N / 2, N / 2), d, prev / d);
            else
                std::printf("%5d %14.8f %22.3e %10s\n", N, r.psi(N / 2, N / 2), d, "-");
            prev = d;
        }
    }

    // ---------- 3. Поле течения для N = 80 ----------
    // Задача и точное решение СЛАУ.
    const PoissonProblem p80 = problem(80);
    const PoissonResult r80 = solvePoisson(p80, IterMethod::SOR, 1e-12);
    // Скорости.
    Grid u, v;
    velocities(p80, r80.psi, u, v);
    // CSV для линий тока.
    std::ofstream field(std::string(RESULTS_DIR) + "/poisson_field_N80.csv");
    field << "x,y,psi,u,v\n";
    // Максимальная скорость и её узел.
    double umax = 0.0;
    int imax = 0, jmax = 0;
    for (int j = 0; j <= 80; ++j)
        for (int i = 0; i <= 80; ++i) {
            // Строка CSV: координаты, psi, u, v.
            field << i * p80.hx() << "," << j * p80.hy() << "," << r80.psi(i, j) << "," << u(i, j) << "," << v(i, j)
                  << "\n";
            // Модуль скорости |V|.
            const double sp = std::hypot(u(i, j), v(i, j));
            // Обновляем максимум.
            if (sp > umax) {
                umax = sp;
                imax = i;
                jmax = j;
            }
        }
    std::printf("\n=== 3. Поле течения, N = 80 ===\n");
    // Значение функции тока в центре.
    std::printf("psi_max = psi(0.5, 0.5) = %.6f\n", r80.psi(40, 40));
    // Скорости в характерных точках (показывают направление вращения).
    std::printf("u(0.5, 0.1) = %+.4f, u(0.5, 0.9) = %+.4f, v(0.1, 0.5) = %+.4f, v(0.9, 0.5) = %+.4f\n", u(40, 8),
                u(40, 72), v(8, 40), v(72, 40));
    // Максимум скорости и где он достигается.
    std::printf("max |V| = %.4f в точке (%.3f, %.3f)\n", umax, imax * p80.hx(), jmax * p80.hy());
    // Скорость на стенке: касательная ненулевая, нормальная ~0.
    std::printf("на стенке y = 0: u(0.5, 0) = %+.4f (касательная), v(0.5, 0) = %+.1e (нормальная)\n", u(40, 0),
                v(40, 0));

    // Анализ и выводы.
    std::printf("\n=== Анализ ===\n"
        "1) Сходимость итераций. Гаусс-Зейдель требует в ~1.8 раза меньше итераций, чем Якоби\n"
        "   (теория: rho_GS = rho_J^2, т.е. в 2 раза асимптотически). Число итераций Якоби и Зейделя\n"
        "   растёт примерно как N^1.7 (1 - rho_J ~ pi^2 h^2 / 2 даёт N^2, но и сами приращения малы\n"
        "   ~h^2, поэтому критерий срабатывает чуть раньше), у SOR с omega_opt — линейно по N. Невязка убывает\n"
        "   линейно (геометрическая прогрессия) — прямая на графике в полулогарифмическом масштабе.\n"
        "   Важно: критерий ||psi^(k+1) - psi^(k)|| < 1e-6 при rho -> 1 не гарантирует точности:\n"
        "   реальная ошибка ~ ||dpsi|| / (1 - rho), у Якоби при N = 100 она ~2e-3 (в 2000 раз больше tol).\n"
        "2) Сетка. При узловой omega (как в условии) psi сходится лишь с порядком ~1: площадь\n"
        "   квадрата завихренности на сетке отличается от 0.16 на O(h). При усреднении omega по\n"
        "   ячейке восстанавливается порядок 2 (отношение ошибок ~4) и уже при N = 40 решение\n"
        "   отличается от N = 320 на ~2e-4 (0.06%%). С узловой omega изменение < 1%% достигается только\n"
        "   к N ~ 160; для практических целей (линии тока) достаточно N = 40-80.\n"
        "3) Физика. omega0 > 0 — один вихрь с центром в (0.5, 0.5), вращение против часовой стрелки\n"
        "   (внизу u > 0, вверху u < 0, справа v > 0, слева v < 0). Максимум скорости — на краю\n"
        "   квадрата завихренности (~0.29 / 0.71), внутри квадрата течение близко к твердотельному\n"
        "   вращению, снаружи скорость убывает к стенкам. На стенках psi = 0 => нормальная скорость 0\n"
        "   (непротекание), касательная — ненулевая (скольжение: невязкая модель без условия прилипания).\n"
        "Выводы: для этой СЛАУ Якоби проще и параллелится, но Гаусс-Зейдель вдвое быстрее; оба\n"
        "медленны на мелких сетках (~N^3.7 операций). SOR с omega_opt быстрее Зейделя в 7-27 раз\n"
        "(N = 20...100) и при том же критерии остановки даёт ошибку в 14-60 раз меньше.\n");
    return 0;
}
