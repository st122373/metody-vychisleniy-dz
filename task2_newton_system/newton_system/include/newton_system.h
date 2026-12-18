// Тема 2. Многомерный метод Ньютона (с глобализацией backtracking) и метод Бройдена
// для систем F(x) = 0, F: R^n -> R^n. Прикладные задачи: узел фермы и 2R-манипулятор.
// Векторы и матрицы — Eigen::VectorXd / Eigen::MatrixXd.
// Защита от повторного включения заголовка.
#pragma once

#include <functional>
#include <string>

#include <Eigen/Dense>

// Какую норму векторов использовать в критериях остановки.
enum class NormType { L2, LInf };

// Настройки решателей систем (значения по умолчанию заданы).
struct SystemSettings {
    double xtol = 1e-10;          // ||dx|| < xtol (1 + ||x||)      (51)
    double ftol = 1e-12;          // ||F|| < ftol (1 + ||F(x0)||)   (52)
    int maxIter = 100;            // максимум итераций
    double minLambda = 1.0 / 1024.0;  // минимальный множитель шага при backtracking
    bool useLineSearch = true;    // включить backtracking
    NormType norm = NormType::L2; // норма для критериев
    bool verbose = false;         // печатать ход итераций
};

// Статус завершения: сошёлся, сошёлся только по x, лимит итераций, вырожденный якобиан, провал line search.
enum class SystemStatus { Converged, ConvergedWithWarning, MaxIterations, SingularJacobian, LineSearchFailed };

// Результат решения системы.
struct SystemResult {
    Eigen::VectorXd x;        // найденное решение
    Eigen::VectorXd fx;       // F(x) в нём
    int iterations = 0;           // число итераций
    int dampedSteps = 0;          // число укороченных шагов
    int regularizedSteps = 0;     // число шагов с регуляризацией J + mu I
    bool xConverged = false;      // выполнен x-критерий
    bool fConverged = false;      // выполнен f-критерий
    SystemStatus status = SystemStatus::MaxIterations;  // итоговый статус
    // converged — true, если метод сошёлся (в том числе с предупреждением).
    bool converged() const {
        return status == SystemStatus::Converged || status == SystemStatus::ConvergedWithWarning;
    }
};

// toString — текстовое описание статуса.
std::string toString(SystemStatus s);
// vectorNorm — норма вектора выбранного типа.
double vectorNorm(const Eigen::VectorXd& v, NormType type);

// Метод Ньютона: J(x_s) dx = -F(x_s), x_{s+1} = x_s + lambda dx (41) + backtracking (п. 12.5).
// При вырожденном J применяется регуляризация J + mu I.
SystemResult newtonSystem(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& F,
                          const std::function<Eigen::MatrixXd(const Eigen::VectorXd&)>& J,
                          const Eigen::VectorXd& x0,
                          const SystemSettings& s = {});

// Метод Бройдена с обновлением обратной матрицы по Шерману-Моррисону (46)-(47).
// Начальное приближение якобиана — J(x0) (если J пустой — конечные разности).
SystemResult broyden(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& F,
                     const std::function<Eigen::MatrixXd(const Eigen::VectorXd&)>& J,
                     const Eigen::VectorXd& x0,
                     const SystemSettings& s = {});

// Якобиан центральными разностями.
Eigen::MatrixXd finiteDifferenceJacobian(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& F,
                                const Eigen::VectorXd& x);

// ---------- Задача 1: узел фермы с двумя нелинейными стержнями ----------
struct Truss {
    double L = 2.0;           // опоры A = (0, 0), B = (L, 0)
    double x0 = 1.0, y0 = 1.0;  // отсчётное положение узла
    double k1 = 1000.0, alpha1 = 1e4;  // стержень 1: N = k1 d + alpha1 d^3
    double k2 = 1000.0, alpha2 = 1e4;  // стержень 2: N = k2 d + alpha2 d^3
    double Px = 0.0, Py = -100.0;  // внешняя сила, приложенная к узлу

    // Невязка R(u) = (внутренние силы) - P = -sum N_i n_i - P, n_i — орт от узла к опоре i.
    // Её якобиан совпадает с формулой (18) лекции: J = sum [N'_i n_i n_i^T + N_i/l_i (I - n_i n_i^T)].
    Eigen::VectorXd residual(const Eigen::VectorXd& u) const;
    // Аналитический якобиан невязки по u.
    Eigen::MatrixXd jacobian(const Eigen::VectorXd& u) const;
    // Усилия в стержнях N_1, N_2 при перемещении u.
    Eigen::VectorXd forces(const Eigen::VectorXd& u) const;
};

// ---------- Задача 2: обратная кинематика 2R-манипулятора ----------
struct Manipulator {
    double L1 = 1.0, L2 = 0.7;  // длины звеньев
    double xd = 1.0, yd = 0.8;  // целевая точка

    Eigen::VectorXd forward(const Eigen::VectorXd& theta) const;    // (22)
    Eigen::VectorXd residual(const Eigen::VectorXd& theta) const;   // F(theta) = forward(theta) - (xd, yd)
    Eigen::MatrixXd jacobian(const Eigen::VectorXd& theta) const;   // det J = L1 L2 sin(theta2)  (23)

    // Аналитическое решение: число решений (0, 1 или 2), elbowDown: theta2 > 0, elbowUp: theta2 < 0.
    int analyticSolutions(Eigen::VectorXd& elbowDown, Eigen::VectorXd& elbowUp) const;
};

// Угол, приведённый к (-pi, pi].
double wrapAngle(double a);
