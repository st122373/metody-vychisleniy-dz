// =====================================================================================
// Задание 2 (тема 2). Системы нелинейных уравнений: многомерный Ньютон и метод Бройдена.
// Задача 1 — узел фермы, задача 2 — обратная кинематика 2R-манипулятора, эксперименты п. 13.8.
//
// Условие и теория: Metody_Vychisleniy_Zanyatie_2.pdf
//            §1       Задача 1: узел фермы (условие, решение, якобиан (18)) ........ стр. 1-4
//            §2       Задача 2: 2R-манипулятор ......................................... стр. 4-5
//            §6-9     Топологическая степень, интервальный Ньютон (обзор) ........... стр. 7-9
//            §11      Многомерные простые итерации, Эйткен ........................ стр. 10-12
//            §12.1    Многомерный метод Ньютона ........................................ стр. 13
//            §12.4-5  Метод Бройдена, алгоритм и глобализация ......................... стр. 14
//            §13      Критерии остановки, нормы, обусловленность .................. стр. 14-19
//            §13.8    Самостоятельные эксперименты ...................................... стр. 18
// Замечание о знаке: здесь R(u) = -sum N_i n_i - P (внутренние минус внешние силы); именно для
// такой невязки якобиан совпадает с формулой (18) лекции (в (15) знаки при N_i противоположны).
// =====================================================================================
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>

#include "linear_solvers.h"
#include "newton.h"
#include "newton_system.h"

// trussDemo — задача 1: равновесие узла фермы. Решает Ньютоном и Бройденом, показывает, почему нельзя
// решать уравнения по отдельности, и проводит пошаговое нагружение с поиском прощёлкивания (CSV).
static void trussDemo() {
    std::printf("=== Задача 1: узел фермы, L = 2, C0 = (0.8, 1), k = 1000, alpha = 1e4, P = (100, -300) ===\n");
    // Ферма с параметрами из условия:
    Truss t;
    // узел в x0 = 0.8,
    t.x0 = 0.8;
    // сила P = (100, -300).
    t.Px = 100.0;
    t.Py = -300.0;
    // Невязка как функция перемещения u.
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> F = [&](const Eigen::VectorXd& u) {
        return t.residual(u);
    };
    // Аналитический якобиан.
    std::function<Eigen::MatrixXd(const Eigen::VectorXd&)> J = [&](const Eigen::VectorXd& u) { return t.jacobian(u); };

    // Решение Ньютоном из u0 = 0.
    const SystemResult rn = newtonSystem(F, J, Eigen::Vector2d(0.0, 0.0));
    // Решение Бройденом из u0 = 0.
    const SystemResult rb = broyden(F, J, Eigen::Vector2d(0.0, 0.0));
    // Усилия в стержнях при найденном перемещении.
    const Eigen::VectorXd N = t.forces(rn.x);
    // Печать результатов Ньютона,
    std::printf("Ньютон : u = (%.10f, %.10f), итераций %d, ||F|| = %.2e\n", rn.x[0], rn.x[1], rn.iterations,
                rn.fx.norm());
    // Бройдена,
    std::printf("Бройден: u = (%.10f, %.10f), итераций %d, ||F|| = %.2e\n", rb.x[0], rb.x[1], rb.iterations,
                rb.fx.norm());
    // и усилий.
    std::printf("Усилия: N1 = %.4f, N2 = %.4f (отрицательные — сжатие)\n", N[0], N[1]);

    // Требование 5: "решаем первое уравнение относительно u_x, считая u_y = 0".
    // Скалярная функция: x-компонента невязки при u_y = 0.
    std::function<double(double)> Fx = [&](double ux) { return t.residual(Eigen::Vector2d(ux, 0.0))[0]; };
    // Решаем скалярным Ньютоном из задания 1 (численная производная).
    const NewtonResult r1 = newton(Fx, 0.0);
    // Усилия при таком (неверном) решении.
    const Eigen::VectorXd N1 = t.forces(Eigen::Vector2d(r1.x, 0.0));
    // Показываем, что y-уравнение при этом не выполнено.
    std::printf("Ошибочное разделение (u_y = 0): u_x = %.6f (верно %.6f), N1 = %.3f, N2 = %.3f,\n"
                "  невязка по y: F_y = %.3f Н — равновесия нет, усилия неверны.\n",
                r1.x, rn.x[0], N1[0], N1[1], t.residual(Eigen::Vector2d(r1.x, 0.0))[1]);

    // Нагружение по шагам (продолжение по параметру) вертикальной силой: кривая P_y(u_y) и прощёлкивание.
    // Файл для графика.
    std::ofstream csv(std::string(RESULTS_DIR) + "/truss_load_path.csv");
    // Заголовок CSV.
    csv << "Py,ux,uy,iterations,detJ\n";
    // Копия фермы, у которой будем менять нагрузку,
    Truss tl = t;
    // без горизонтальной силы.
    tl.Px = 0.0;
    // Невязка этой фермы.
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> Fl = [&](const Eigen::VectorXd& v) {
        return tl.residual(v);
    };
    // Якобиан этой фермы.
    std::function<Eigen::MatrixXd(const Eigen::VectorXd&)> Jl = [&](const Eigen::VectorXd& v) { return tl.jacobian(v); };
    // Текущее перемещение (используется как старт для следующего шага нагрузки).
    Eigen::VectorXd u = Eigen::VectorXd::Zero(2);
    // Последняя устойчивая нагрузка, нагрузка прощёлкивания, прогиб до и после прощёлкивания.
    double lastStable = 0.0, snapLoad = 0.0, uyBefore = 0.0, uyAfter = 0.0;
    // 201 шаг нагрузки: |P_y| = 0, 10, ..., 2000 Н.
    for (int step = 0; step <= 200; ++step) {
        // Текущая вертикальная сила.
        tl.Py = -10.0 * step;
        // Решаем, стартуя с предыдущего равновесия.
        SystemResult r = newtonSystem(Fl, Jl, u);
        // Не сошлось, и прощёлкивание ещё не зафиксировано:
        if (r.status != SystemStatus::Converged && snapLoad == 0.0) {
            // За предельной точкой равновесия на текущей ветви нет: узел прощёлкивает под линию
            // опор. Новое начальное приближение — зеркальное положение узла: y0 + u_y -> -(y0 + u_y).
            r = newtonSystem(Fl, Jl, Eigen::Vector2d(u[0], -2.0 * tl.y0 - u[1]));
            // Нашли равновесие на новой ветви — запоминаем параметры прощёлкивания.
            if (r.status == SystemStatus::Converged) {
                snapLoad = -tl.Py;
                uyBefore = u[1];
                uyAfter = r.x[1];
            }
        }
        // Всё равно не сошлось — сообщаем и пропускаем шаг.
        if (r.status != SystemStatus::Converged) {
            std::printf("  шаг |P_y| = %.0f Н: решение не найдено (%s)\n", -tl.Py, toString(r.status).c_str());
            continue;
        }
        // Пока прощёлкивания не было — обновляем последнюю устойчивую нагрузку.
        if (snapLoad == 0.0) lastStable = -tl.Py;
        // Новое равновесие — старт для следующего шага.
        u = r.x;
        // Якобиан в равновесии (для det J).
        const Eigen::MatrixXd Jm = tl.jacobian(u);
        // Строка CSV: нагрузка, перемещения, итерации, det J.
        csv << tl.Py << "," << u[0] << "," << u[1] << "," << r.iterations << ","
            << Jm(0, 0) * Jm(1, 1) - Jm(0, 1) * Jm(1, 0) << "\n";
    }
    // Итоговое сообщение: было ли прощёлкивание и при какой нагрузке.
    if (snapLoad > 0.0)
        std::printf("Нагружение по шагам (P_x = 0): последнее равновесие исходной ветви при |P_y| = %.0f Н,\n"
                    "  при %.0f Н узел прощёлкивает: u_y %.3f -> %.3f м (det J -> 0 у предельной точки).\n"
                    "  Кривая нагрузка-прогиб: results/truss_load_path.csv\n",
                    lastStable, snapLoad, uyBefore, uyAfter);
    else
        std::printf("Нагружение по шагам: прощёлкивания до |P_y| = 2000 Н нет (results/truss_load_path.csv)\n");
}

// manipulatorDemo — задача 2: обратная кинематика манипулятора для нескольких целей.
// Печатает таблицу: число аналитических решений, сами решения и результат Ньютона.
static void manipulatorDemo() {
    std::printf("\n=== Задача 2: 2R-манипулятор L1 = 1, L2 = 0.7 ===\n");
    // Манипулятор с параметрами по умолчанию.
    Manipulator m;
    // Невязка по углам.
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> F = [&](const Eigen::VectorXd& th) {
        return m.residual(th);
    };
    // Якобиан по углам.
    std::function<Eigen::MatrixXd(const Eigen::VectorXd&)> J = [&](const Eigen::VectorXd& th) { return m.jacobian(th); };
    // Пояснение про особые точки.
    std::printf("Сингулярности: det J = L1 L2 sin(theta2) = 0 при theta2 = 0 (рука вытянута, r = L1 + L2)\n"
                "и theta2 = pi (рука сложена, r = |L1 - L2|): теряется подвижность вдоль звена.\n");
    // Шапка таблицы.
    std::printf("%-22s %4s %28s %28s %22s\n", "цель (xd, yd)", "N", "elbow down (theta1, theta2)",
                "elbow up (theta1, theta2)", "Ньютон из (0.5, 0.5)");
    // Число целей.
    const int nTargets = 6;
    // Цели: внутри кольца, на внешней/внутренней границе, внутри "дыры", снаружи.
    const double targets[nTargets][2] = {{1.0, 0.8}, {0.0, 1.2}, {1.7, 0.0}, {0.3, 0.0}, {0.1, 0.1}, {2.0, 1.0}};
    // Для каждой цели:
    for (int k = 0; k < nTargets; ++k) {
        const double* tg = targets[k];  // tg[0] = xd, tg[1] = yd
        // устанавливаем цель,
        m.xd = tg[0];
        m.yd = tg[1];
        // аналитические решения,
        Eigen::VectorXd down, up;
        const int n = m.analyticSolutions(down, up);
        // решение Ньютоном из (0.5, 0.5),
        const SystemResult r = newtonSystem(F, J, Eigen::Vector2d(0.5, 0.5));
        // строки для ячеек таблицы ("-" — решения нет).
        char a[64] = "-", b[64] = "-", c[64];
        // Если аналитические решения есть — форматируем их.
        if (n > 0) {
            std::snprintf(a, sizeof a, "(%.6f, %.6f)", down[0], down[1]);
            std::snprintf(b, sizeof b, "(%.6f, %.6f)", up[0], up[1]);
        }
        // Ньютон нашёл настоящее решение (малая невязка) — форматируем углы, приведённые к (-pi, pi].
        if (r.converged() && r.fx.norm() < 1e-8)
            std::snprintf(c, sizeof c, "(%.4f, %.4f)", wrapAngle(r.x[0]), wrapAngle(r.x[1]));
        else
            std::snprintf(c, sizeof c, "нет решения");
        // Печать строки таблицы.
        std::printf("(%5.2f, %5.2f)          %4d %28s %28s %22s\n", tg[0], tg[1], n, a, b, c);
    }
    // Вывод.
    std::printf("Область достижимости — кольцо |L1 - L2| <= r <= L1 + L2: внутри 2 решения,\n"
                "на границе 1, вне кольца 0. theta2 > 0 — elbow down, theta2 < 0 — elbow up.\n");
}

// Эксперимент 1: F(x) = A x + alpha ||x||^2 x - b при разных ||b||.
// Проверяет, как комбинированные допуски работают на задачах разного масштаба.
static void experimentScale() {
    std::printf("\n=== Эксперимент 1: F(x) = A x + ||x||^2 x - b, xtol = 1e-8, ftol = 1e-10 ===\n");
    // Симметричная положительно определённая матрица 3x3.
    Eigen::MatrixXd A(3, 3);
    // Заполнение по строкам (comma-инициализатор Eigen).
    A << 4, 1, 0,
         1, 3, 1,
         0, 1, 2;
    // Шапка таблицы.
    std::printf("%8s %6s %10s %14s %14s %14s\n", "||b||", "iter", "||x||", "||x - x*||", "rel. error", "||F||");
    // Три масштаба правой части.
    for (double scale : {1e-6, 1.0, 1e6}) {
        // Правая часть данного масштаба.
        const Eigen::VectorXd b = Eigen::Vector3d(scale, -0.5 * scale, 0.25 * scale);
        // F(x) = A x + ||x||^2 x - b.
        std::function<Eigen::VectorXd(const Eigen::VectorXd&)> F = [&](const Eigen::VectorXd& x) {
            // A x + ||x||^2 x - b (squaredNorm = ||x||^2).
            return Eigen::VectorXd(A * x + x.squaredNorm() * x - b);
        };
        // J(x) = A + 2 x x^T + ||x||^2 I.
        std::function<Eigen::MatrixXd(const Eigen::VectorXd&)> J = [&](const Eigen::VectorXd& x) {
            // 2 x x^T — внешнее произведение, ||x||^2 I — на диагонали.
            return Eigen::MatrixXd(A + 2.0 * x * x.transpose() + x.squaredNorm() * Eigen::MatrixXd::Identity(3, 3));
        };
        // Старт: при ||b|| >> 1 доминирует кубический член, ||x||^2 x ~ b => x0 = ||b||^{1/3} b/||b||.
        // Из x0 = 0 первый шаг Ньютона (x = A^{-1} b ~ 1e6) уводит в область огромной невязки.
        const double nb = b.norm();
        // По умолчанию старт из нуля,
        Eigen::VectorXd x0 = Eigen::VectorXd::Zero(3);
        // при большой правой части — по кубической оценке.
        if (nb > 1.0) x0 = (std::cbrt(nb) / nb) * b;
        // Эталонное решение с очень жёсткими допусками.
        SystemSettings ref;
        ref.xtol = 1e-15;
        ref.ftol = 1e-16;
        ref.maxIter = 500;
        const Eigen::VectorXd xRef = newtonSystem(F, J, x0, ref).x;
        // Решение с обычными допусками.
        SystemSettings s;
        s.xtol = 1e-8;
        s.ftol = 1e-10;
        const SystemResult r = newtonSystem(F, J, x0, s);
        // Ошибка относительно эталона.
        const double err = (r.x - xRef).norm();
        // Строка таблицы.
        std::printf("%8.0e %6d %10.3e %14.3e %14.3e %14.3e  %s\n", scale, r.iterations, r.x.norm(), err,
                    err / xRef.norm(), r.fx.norm(), toString(r.status).c_str());
    }
    // Вывод.
    std::printf("Комбинированные допуски дают относительную точность <= 1e-15 на всех масштабах (от 1e-6\n"
                "до 1e6). Масштаб влияет не на критерий, а на выбор старта: при ||b|| = 1e6 решение лежит\n"
                "в кубическом режиме (||x|| ~ 1e2), и из x0 = 0 первый шаг Ньютона (x = A^-1 b ~ 1e6) уводит\n"
                "в область огромной невязки, где backtracking не спасает; старт по оценке ||b||^(1/3)\n"
                "сходится за 2 итерации.\n");
}

// Эксперимент 3: обусловленность. J = Q diag(1, ..., 1/kappa) Q^T, F(x) = J x - b.
// Показывает, что малая невязка не гарантирует малую ошибку: ошибка ~ kappa * невязка.
static void experimentConditioning() {
    std::printf("\n=== Эксперимент 3: связь невязки и ошибки при разной обусловленности ===\n");
    // Файл для графика.
    std::ofstream csv(std::string(RESULTS_DIR) + "/conditioning.csv");
    csv << "kappa,residual,error\n";
    // Размерность.
    const int n = 4;
    // Ортогональная Q — матрица Хаусхолдера I - 2 v v^T / (v^T v).
    const Eigen::VectorXd v = Eigen::Vector4d(1.0, 2.0, -1.0, 0.5);
    const Eigen::MatrixXd Q = Eigen::MatrixXd::Identity(n, n) - 2.0 * v * v.transpose() / v.dot(v);
    // Шапка таблицы.
    std::printf("%8s %14s %14s %14s\n", "kappa", "||F||", "||x - x*||", "error/residual");
    // Три числа обусловленности.
    for (double kappa : {1.0, 1e3, 1e6}) {
        // D — диагональ собственных чисел от 1 до 1/kappa (геометрически).
        // (Eigen не обнуляет матрицу при создании, поэтому явно Zero.)
        Eigen::MatrixXd D = Eigen::MatrixXd::Zero(n, n);
        for (int i = 0; i < n; ++i) D(i, i) = std::pow(kappa, -double(i) / (n - 1));
        // J = Q D Q^T с числом обусловленности kappa.
        const Eigen::MatrixXd Jm = Q * D * Q.transpose();
        // Возмущение вдоль собственного вектора с наименьшим собственным числом (последний столбец Q).
        for (double eps : {1e-12, 1e-9, 1e-6, 1e-3}) {
            // Ошибка dx длины eps.
            const Eigen::VectorXd dx = eps * Q.col(n - 1);
            // Соответствующая невязка ||J dx||.
            const double res = (Jm * dx).norm();
            // В CSV — все пары.
            csv << kappa << "," << res << "," << eps << "\n";
            // В таблицу — только eps = 1e-6.
            if (eps == 1e-6) std::printf("%8.0e %14.3e %14.3e %14.3e\n", kappa, res, eps, eps / res);
        }
    }
    // Вывод.
    std::printf("Ошибка/невязка ~ ||J^{-1}|| = kappa: при kappa = 1e6 невязка 1e-12 соответствует ошибке 1e-6.\n");
}

// main — точка входа: обе прикладные задачи и два эксперимента.
int main() {
    trussDemo();
    manipulatorDemo();
    experimentScale();
    experimentConditioning();
    return 0;
}
