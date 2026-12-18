// Тесты задания 6: уравнение Пуассона для функции тока psi_xx + psi_yy = -omega в единичном квадрате,
// psi = 0 на границе. Проверяются порядок схемы, согласие и скорость Якоби/Зейделя/SOR,
// симметрия и физический смысл решения (вихрь), оптимальный omega и сеточная сходимость.
#include <gtest/gtest.h>

#include "poisson.h"

#include <cmath>
#include <functional>

// Погрешность аппроксимации пятиточечного лапласиана на psi = sin(pi x) sin(pi y) — O(h^2).
// Проверяет саму формулу схемы (без решателя): при удвоении N ошибка падает в 4 раза.
TEST(Poisson, FivePointStencilIsSecondOrder) {
    // Пробная функция; её точный лапласиан = -2 pi^2 psi.
    std::function<double(double, double)> exact = [](double x, double y) {
        return std::sin(M_PI * x) * std::sin(M_PI * y);
    };
    // Ошибка на предыдущей сетке (0 — ещё не было).
    double prevErr = 0.0;
    // Три сетки: 20, 40, 80.
    for (int N : {20, 40, 80}) {
        // Задача (здесь используется только для единообразия, решатель не вызывается).
        PoissonProblem p;
        p.Nx = p.Ny = N;
        // Шаг сетки.
        const double h = 1.0 / N;
        // Максимум ошибки аппроксимации по внутренним узлам.
        double err = 0.0;
        for (int j = 1; j < N; ++j)
            for (int i = 1; i < N; ++i) {
                // Координаты узла.
                const double x = i * h, y = j * h;
                // Пятиточечный лапласиан: (сумма 4 соседей - 4 * центр) / h^2.
                const double lap = (exact(x - h, y) + exact(x + h, y) + exact(x, y - h) + exact(x, y + h) -
                                    4.0 * exact(x, y)) / (h * h);
                // |лапласиан_h - точный лапласиан| (точный = -2 pi^2 psi, отсюда "+").
                err = std::max(err, std::fabs(lap + 2.0 * M_PI * M_PI * exact(x, y)));
            }
        // Начиная со второй сетки: log2(e(2h) / e(h)) ~ 2.
        if (prevErr > 0.0) {
            EXPECT_NEAR(std::log2(prevErr / err), 2.0, 0.05);
        }
        // Запоминаем ошибку для следующей сетки.
        prevErr = err;
    }
}

// Проверяет: три итерационных метода дают одно и то же решение, и оно действительно решает
// разностную задачу (малая невязка).
TEST(Poisson, AllMethodsAgree) {
    // Сетка 20x20.
    PoissonProblem p;
    p.Nx = p.Ny = 20;
    // Якоби.
    const PoissonResult j = solvePoisson(p, IterMethod::Jacobi, 1e-10);
    // Зейдель.
    const PoissonResult g = solvePoisson(p, IterMethod::GaussSeidel, 1e-10);
    // SOR (omega подбирается оптимальный).
    const PoissonResult s = solvePoisson(p, IterMethod::SOR, 1e-10);
    // Все три сошлись.
    ASSERT_TRUE(j.converged && g.converged && s.converged);
    // d1 = max |Якоби - Зейдель|, d2 = max |SOR - Зейдель|.
    double d1 = 0.0, d2 = 0.0;
    for (std::size_t k = 0; k < j.psi.v.size(); ++k) {
        d1 = std::max(d1, std::fabs(j.psi.v[k] - g.psi.v[k]));
        d2 = std::max(d2, std::fabs(s.psi.v[k] - g.psi.v[k]));
    }
    // Решения совпадают.
    EXPECT_LT(d1, 1e-7);
    EXPECT_LT(d2, 1e-7);
    // Невязка разностного уравнения мала.
    EXPECT_LT(residualInf(p, g.psi), 1e-6);
}

// Проверяет теорию для модельной задачи: Зейдель ~ в 2 раза быстрее Якоби (rho_GS = rho_J^2),
// а SOR с оптимальным omega быстрее Зейделя более чем в 5 раз.
TEST(Poisson, GaussSeidelAboutTwiceFasterThanJacobi) {
    // Сетка 40x40.
    PoissonProblem p;
    p.Nx = p.Ny = 40;
    // Решаем тремя методами с tol = 1e-8.
    const PoissonResult j = solvePoisson(p, IterMethod::Jacobi, 1e-8);
    const PoissonResult g = solvePoisson(p, IterMethod::GaussSeidel, 1e-8);
    const PoissonResult s = solvePoisson(p, IterMethod::SOR, 1e-8);
    // Все сошлись.
    ASSERT_TRUE(j.converged && g.converged && s.converged);
    // Отношение числа итераций Якоби / Зейдель.
    const double ratio = double(j.iterations) / g.iterations;
    // Оно в диапазоне (1.6, 2.4), т.е. ~2.
    EXPECT_GT(ratio, 1.6);
    EXPECT_LT(ratio, 2.4);
    // SOR требует более чем в 5 раз меньше итераций, чем Зейдель.
    EXPECT_LT(s.iterations * 5, g.iterations);
}

// Проверяет: граничные условия psi = 0, симметрию решения (задача симметрична) и то, что
// максимум psi > 0 находится в центре.
TEST(Poisson, BoundaryAndSymmetry) {
    // Сетка 40x40.
    PoissonProblem p;
    p.Nx = p.Ny = 40;
    // Точное (tol = 1e-12) решение SOR.
    const PoissonResult r = solvePoisson(p, IterMethod::SOR, 1e-12);
    // Короткое имя для сетки решения.
    const Grid& psi = r.psi;
    // По всем граничным узлам:
    for (int k = 0; k <= 40; ++k) {
        // нижняя стенка y = 0,
        EXPECT_NEAR(psi(k, 0), 0.0, 0.0);
        // левая стенка x = 0,
        EXPECT_NEAR(psi(0, k), 0.0, 0.0);
        // верхняя стенка y = 1,
        EXPECT_NEAR(psi(k, 40), 0.0, 0.0);
        // правая стенка x = 1 — везде ровно 0.
        EXPECT_NEAR(psi(40, k), 0.0, 0.0);
    }
    // Задача симметрична относительно x = 0.5, y = 0.5 и диагонали.
    for (int j = 0; j <= 40; ++j)
        for (int i = 0; i <= 40; ++i) {
            // Зеркально относительно x = 0.5.
            EXPECT_NEAR(psi(i, j), psi(40 - i, j), 1e-10);
            // Зеркально относительно диагонали x = y.
            EXPECT_NEAR(psi(i, j), psi(j, i), 1e-10);
        }
    // omega > 0 => psi > 0 внутри, максимум в центре.
    double mx = 0.0;
    // Максимум psi по всей сетке.
    for (double v : psi.v) mx = std::max(mx, v);
    // Он достигается в центральном узле (20, 20),
    EXPECT_NEAR(psi(20, 20), mx, 0.0);
    // и положителен.
    EXPECT_GT(psi(20, 20), 0.0);
}

// Проверяет физику: поле скоростей u = psi_y, v = -psi_x образует вихрь против часовой стрелки,
// в центре скорость нулевая, на стенках выполнено непротекание.
TEST(Poisson, CounterClockwiseVortex) {
    // Сетка 40x40.
    PoissonProblem p;
    p.Nx = p.Ny = 40;
    // Решение SOR.
    const PoissonResult r = solvePoisson(p, IterMethod::SOR, 1e-12);
    // Компоненты скорости на сетке.
    Grid u, v;
    // Вычисляем скорости по psi.
    velocities(p, r.psi, u, v);
    EXPECT_GT(u(20, 5), 0.0);   // внизу течение вправо
    EXPECT_LT(u(20, 35), 0.0);  // вверху влево
    EXPECT_GT(v(35, 20), 0.0);  // справа вверх
    EXPECT_LT(v(5, 20), 0.0);   // слева вниз
    // В центре вихря горизонтальная скорость равна нулю.
    EXPECT_NEAR(u(20, 20), 0.0, 1e-10);
    // Непротекание: нормальная скорость на стенках равна нулю.
    for (int k = 0; k <= 40; ++k) {
        // на нижней стенке v = 0,
        EXPECT_NEAR(v(k, 0), 0.0, 1e-12);
        // на левой стенке u = 0.
        EXPECT_NEAR(u(0, k), 0.0, 1e-12);
    }
}

// Проверяет: формула оптимального omega SOR для квадрата 2 / (1 + sin(pi h)).
TEST(Poisson, OptimalOmegaForSquare) {
    // Сетка 100x100, h = 0.01.
    PoissonProblem p;
    p.Nx = p.Ny = 100;
    // optimalOmega совпадает с аналитической формулой.
    EXPECT_NEAR(optimalOmega(p), 2.0 / (1.0 + std::sin(M_PI / 100.0)), 1e-12);
}

// Узловая omega (разрывная) даёт сеточную сходимость ~O(h), усреднённая по ячейке — O(h^2).
// Проверяет: порядок сеточной сходимости значения psi в центре по трём сеткам (20, 40, 80)
// для обоих способов задания правой части.
TEST(Poisson, GridConvergenceOrder) {
    // Вспомогательная функция: psi в центре квадрата при сетке N и способе задания omega avg.
    std::function<double(int, bool)> center = [](int N, bool avg) {
        PoissonProblem p;
        p.Nx = p.Ny = N;
        // false — omega в узлах, true — среднее по ячейке.
        p.averageVorticity = avg;
        // Решаем очень точно, чтобы итерационная ошибка не мешала сеточной.
        const PoissonResult r = solvePoisson(p, IterMethod::SOR, 1e-13);
        // Значение в центральном узле.
        return r.psi(N / 2, N / 2);
    };
    // Для обоих вариантов правой части:
    for (bool avg : {false, true}) {
        // psi в центре на сетках 20, 40, 80.
        const double a = center(20, avg), b = center(40, avg), c = center(80, avg);
        // Порядок по Рунге: log2(|a - b| / |b - c|) (точное решение не нужно).
        const double order = std::log2(std::fabs(a - b) / std::fabs(b - c));
        // С усреднением — второй порядок,
        if (avg) {
            EXPECT_NEAR(order, 2.0, 0.3);
        } else {
            // без усреднения — первый (из-за разрыва omega).
            EXPECT_NEAR(order, 1.0, 0.3);
        }
    }
}

