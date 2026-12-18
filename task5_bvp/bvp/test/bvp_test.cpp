// Тесты задания 5: краевая задача Phi'' + Phi'/R = alpha R на [1, 4] методом конечных разностей
// (прогонка). Точное решение Phi = R^3 - 24 ln R, U = Phi' = 3R^2 - 24/R.
#include <gtest/gtest.h>

#include "bvp.h"

#include <cmath>

// Проверяет: само "точное" решение верно — удовлетворяет граничным условиям и уравнению.
// (Иначе все остальные сравнения с ним бессмысленны.)
TEST(Bvp, ExactSolutionSatisfiesProblem) {
    // Задача с параметрами по умолчанию.
    const BvpProblem p;
    // Phi(1) = phiA.
    EXPECT_NEAR(phiExact(1.0), p.phiA, 1e-14);
    // Phi(4) = phiB.
    EXPECT_NEAR(phiExact(4.0), p.phiB, 1e-12);
    // В нескольких точках отрезка:
    for (double R : {1.0, 2.3, 4.0}) {
        // Phi'' = 6R + 24/R^2, Phi' = 3R^2 - 24/R  =>  Phi'' + Phi'/R = 9R
        const double d2 = 6.0 * R + 24.0 / (R * R);
        // Подставляем в уравнение: Phi'' + U/R = alpha R.
        EXPECT_NEAR(d2 + uExact(R) / R, p.alpha * R, 1e-12);
    }
}

// Проверяет: численное решение точно выполняет граничные условия Дирихле в крайних узлах.
TEST(Bvp, BoundaryValuesAreExact) {
    // Решение на сетке из 10 отрезков.
    const BvpSolution s = solveFiniteDifference(10);
    // Phi(1) = 1 ровно (допуск 0).
    EXPECT_NEAR(s.phi(0), 1.0, 0.0);
    // Phi(4) = 64 - 24 ln 4.
    EXPECT_NEAR(s.phi(s.phi.size() - 1), 64.0 - 24.0 * std::log(4.0), 1e-13);
}

// Проверяет: схема имеет второй порядок — при уменьшении h вдвое ошибка Phi и U падает в 4 раза.
TEST(Bvp, SecondOrderConvergence) {
    // Для U на грубых сетках порядок предасимптотический (максимум ошибки на границе R = 1,
    // где |Phi'''| = 42 велико), поэтому проверяем на сетках N >= 160.
    const std::vector<ConvergenceRow> rows = convergenceStudy({160, 320, 640, 1280});
    // Для каждой строки, начиная со второй (у первой порядок не определён):
    for (std::size_t i = 1; i < rows.size(); ++i) {
        // порядок для Phi ~ 2,
        EXPECT_NEAR(rows[i].orderPhi, 2.0, 0.02);
        // порядок для U ~ 2.
        EXPECT_NEAR(rows[i].orderU, 2.0, 0.05);
    }
}

// Проверяет: абсолютная точность на мелкой сетке N = 640.
TEST(Bvp, AccuracyOnFineGrid) {
    // Одна строка исследования сходимости.
    const std::vector<ConvergenceRow> rows = convergenceStudy({640});
    // Максимальная ошибка Phi меньше 1e-4.
    EXPECT_LT(rows[0].errPhi, 1e-4);
    // Максимальная ошибка U меньше 1e-3.
    EXPECT_LT(rows[0].errU, 1e-3);
}

// Проверяет: решатель работает и для другой задачи (не "подогнан" под основную) — однородное уравнение.
TEST(Bvp, HomogeneousProblemLogSolution) {
    // alpha = 0, Phi(1) = 0, Phi(4) = ln 4: точное решение Phi = ln R (поле точечного источника).
    BvpProblem p;
    // Правая часть нулевая,
    p.alpha = 0.0;
    // Phi(1) = 0,
    p.phiA = 0.0;
    // Phi(4) = ln 4.
    p.phiB = std::log(4.0);
    // Решаем на сетке из 200 отрезков.
    const BvpSolution s = solveFiniteDifference(200, p);
    // Максимальная ошибка относительно ln R по всем узлам.
    double err = 0.0;
    for (Eigen::Index i = 0; i < s.R.size(); ++i) err = std::max(err, std::fabs(s.phi(i) - std::log(s.R(i))));
    // Ошибка меньше 1e-5.
    EXPECT_LT(err, 1e-5);
}

// Проверяет: численная производная второго порядка точна для квадратичной функции
// (включая односторонние формулы на концах).
TEST(Bvp, DifferentiateIsExactForQuadratics) {
    // Шаг сетки.
    const double h = 0.1;
    // 11 узлов на [0, 1].
    Eigen::VectorXd f(11);
    // f(x) = 2 + 3x - 5x^2.
    for (int i = 0; i <= 10; ++i) f(i) = 2.0 + 3.0 * (i * h) - 5.0 * (i * h) * (i * h);
    // Численная производная.
    const Eigen::VectorXd df = differentiate(f, h);
    // Совпадает с точной f'(x) = 3 - 10x во всех узлах.
    for (int i = 0; i <= 10; ++i) EXPECT_NEAR(df(i), 3.0 - 10.0 * (i * h), 1e-12);
}

