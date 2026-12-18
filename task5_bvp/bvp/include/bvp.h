// ДЗ 5. Краевая задача  Phi'' + Phi'/R = alpha R,  1 <= R <= 4,
//        Phi(1) = 1,  Phi(4) = 64 - 24 ln 4,  alpha = 9.
// Точное решение Phi = R^3 - 24 ln R, скорость U = Phi' = 3 R^2 - 24 / R.
//
// Метод: конечные разности 2-го порядка (центральные разности) на равномерной сетке из N отрезков,
// трёхдиагональная система решается прогонкой (задание 3). Скорость — центральная разность внутри
// и односторонняя разность 2-го порядка на границах (согласована по порядку со схемой).
// Защита от повторного включения заголовка.
#pragma once

#include <vector>

#include <Eigen/Dense>

// Параметры краевой задачи.
struct BvpProblem {
    double a = 1.0, b = 4.0;    // отрезок [a, b]
    double alpha = 9.0;         // коэффициент правой части alpha R
    double phiA = 1.0;          // Phi(a)
    double phiB = 64.0 - 24.0 * 2.0 * 0.69314718055994530942;  // 64 - 24 ln 4
};

// Точное решение Phi(R).
double phiExact(double R);
// Точная скорость U(R) = Phi'(R).
double uExact(double R);

// Численное решение на сетке.
struct BvpSolution {
    Eigen::VectorXd R;    // узлы сетки
    Eigen::VectorXd phi;  // Phi в узлах
    Eigen::VectorXd U;    // U = Phi' в узлах
};

// N — число отрезков сетки (N + 1 узлов, h = (b - a) / N).
BvpSolution solveFiniteDifference(int N, const BvpProblem& p = {});

// Численная производная 2-го порядка на равномерной сетке.
Eigen::VectorXd differentiate(const Eigen::VectorXd& f, double h);

// Строка таблицы сходимости для одной сетки.
struct ConvergenceRow {
    int N = 0;              // число отрезков
    double h = 0.0;         // шаг
    double errPhi = 0.0;    // max |Phi - Phi_exact|
    double errU = 0.0;      // max |U - U_exact|
    double orderPhi = 0.0;  // log2(E(2h)/E(h)), 0 для первой строки
    double orderU = 0.0;    // то же для U
};

// Решает задачу на всех сетках Ns и возвращает ошибки и экспериментальные порядки.
std::vector<ConvergenceRow> convergenceStudy(const std::vector<int>& Ns, const BvpProblem& p = {});
