// Тема 3. Прямые и итерационные методы решения СЛАУ A x = b.
// Матрицы и векторы — типы библиотеки Eigen (Eigen::MatrixXd, Eigen::VectorXd); сами методы
// реализованы вручную (готовые решатели Eigen вроде A.lu().solve(b) не используются).
// Защита от повторного включения заголовка.
#pragma once

#include <vector>

#include <Eigen/Dense>

// ---------- Прямые методы ----------

// Метод Гаусса с выбором главного элемента по столбцу. A и b не изменяются (передаются копиями).
// Возвращает false, если матрица вырождена (|главный элемент| < 1e-14 * ||A||).
bool solveGauss(Eigen::MatrixXd A, Eigen::VectorXd b, Eigen::VectorXd& x);

// Метод прогонки для системы в каноническом виде лекции:
//   a_i x_{i-1} - b_i x_i + c_i x_{i+1} = d_i,  a_0 = 0, c_{n-1} = 0.
// det (если не nullptr) — определитель матрицы с диагональю -b_i, формула (18).
bool solveThomas(const Eigen::VectorXd& a, const Eigen::VectorXd& b, const Eigen::VectorXd& c,
                 const Eigen::VectorXd& d, Eigen::VectorXd& x, double* det = nullptr);

// LU-разложение Дулиттла "на месте": U в верхнем треугольнике, L (без единичной диагонали) — в нижнем.
bool luDecompose(Eigen::MatrixXd& A);
// Решение A x = b по готовому LU (прямая + обратная подстановка).
Eigen::VectorXd luSolve(const Eigen::MatrixXd& LU, const Eigen::VectorXd& b);

// LU-разложение с перестановками строк P A = L U (perm[i] — исходный номер i-й строки).
bool luDecomposePivot(Eigen::MatrixXd& A, std::vector<int>& perm);
// Решение по разложению с перестановками: переставляет b и вызывает luSolve.
Eigen::VectorXd luSolvePivot(const Eigen::MatrixXd& LU, const std::vector<int>& perm, const Eigen::VectorXd& b);

// Разложение Холецкого A = L L^T для симметричной положительно определённой матрицы
// (L записывается в нижний треугольник A).
bool choleskyDecompose(Eigen::MatrixXd& A);
// Решение A x = b по L: L y = b, L^T x = y.
Eigen::VectorXd choleskySolve(const Eigen::MatrixXd& L, const Eigen::VectorXd& b);

// ---------- Итерационные методы ----------

// Результат итерационного метода.
struct IterativeResult {
    int iterations = 0;       // -1, если не сошлось за maxIter
    double lastDiff = 0.0;    // ||x^(k+1) - x^(k)||_inf на последней итерации
    std::vector<double> diffHistory;  // ||x^(k+1) - x^(k)||_inf на каждой итерации
    // converged — true, если метод сошёлся.
    bool converged() const { return iterations >= 0; }
};

// Остановка: ||x^(k+1) - x^(k)||_inf < tol. x — начальное приближение, на выходе решение.
// Метод Якоби.
IterativeResult solveJacobi(const Eigen::MatrixXd& A, const Eigen::VectorXd& b, Eigen::VectorXd& x,
                            double tol, int maxIter);
// Метод Гаусса-Зейделя.
IterativeResult solveGaussSeidel(const Eigen::MatrixXd& A, const Eigen::VectorXd& b, Eigen::VectorXd& x,
                                 double tol, int maxIter);
// Метод верхней релаксации с параметром omega.
IterativeResult solveSOR(const Eigen::MatrixXd& A, const Eigen::VectorXd& b, Eigen::VectorXd& x, double omega,
                         double tol, int maxIter);

// Коэффициент диагонального преобладания q (59); q < 1 — достаточное условие сходимости Якоби/Зейделя.
double diagonalDominance(const Eigen::MatrixXd& A);

// Оценка спектрального радиуса итерационной матрицы Якоби степенным методом
// и оптимальный параметр SOR (68).
double jacobiSpectralRadius(const Eigen::MatrixXd& A, int iterations = 2000);
double optimalSorOmega(double rhoJacobi);

// Матрица жёсткости цепочки пружин (4): n узлов, k.size() == n + 1.
Eigen::MatrixXd springChainMatrix(const Eigen::VectorXd& k);
