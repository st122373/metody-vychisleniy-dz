// Реализация задания 2: многомерный метод Ньютона с backtracking и регуляризацией, метод Бройдена,
// численный якобиан, а также модели узла фермы (Truss) и 2R-манипулятора (Manipulator).
#include "newton_system.h"

#include <cmath>
#include <iostream>
#include <limits>

#include "linear_solvers.h"

// toString — переводит статус завершения в строку для печати.
std::string toString(SystemStatus s) {
    switch (s) {
        case SystemStatus::Converged: return "converged";
        case SystemStatus::ConvergedWithWarning: return "converged (x only, large residual)";
        case SystemStatus::MaxIterations: return "max iterations reached";
        case SystemStatus::SingularJacobian: return "singular Jacobian";
        case SystemStatus::LineSearchFailed: return "line search failed";
    }
    // Некорректное значение enum.
    return "unknown";
}

// vectorNorm — норма вектора выбранного типа: евклидова (L2) или максимум модуля (LInf).
double vectorNorm(const Eigen::VectorXd& v, NormType type) {
    return type == NormType::L2 ? v.norm() : v.cwiseAbs().maxCoeff();
}

// Решает J dx = rhs. Если J вырожден (или шаг неадекватно велик), применяется регуляризация
// в форме Левенберга-Марквардта: (J^T J + mu I) dx = J^T rhs — шаг ограничен и при больших mu
// переходит в градиентный (п. 12.5b лекции 2).
// regularized (выход) — true, если пришлось регуляризовать. Возвращает false, если не помогло ничего.
static bool solveRegularized(const Eigen::MatrixXd& J, const Eigen::VectorXd& rhs, const Eigen::VectorXd& x,
                             Eigen::VectorXd& dx, bool& regularized) {
    // По умолчанию регуляризации не было.
    regularized = false;
    // Сначала пробуем обычный Гаусс (из задания 3); принимаем шаг, если он решён и не абсурдно велик.
    if (solveGauss(J, rhs, dx) && dx.norm() < 1e6 * (1.0 + x.norm())) return true;
    // J^T J.
    const Eigen::MatrixXd JtJ = J.transpose() * J;
    // J^T rhs.
    const Eigen::VectorXd Jtr = J.transpose() * rhs;
    // Масштаб матрицы (||J^T J||_inf), чтобы mu подбирать относительно него (не ноль, чтобы не делить на 0).
    const double scale = std::max(JtJ.cwiseAbs().rowwise().sum().maxCoeff(), 1e-300);
    // Единичная матрица того же размера.
    const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(JtJ.rows(), JtJ.cols());
    // Увеличиваем mu в 10 раз, начиная с 1e-6 * scale, пока система не станет решаемой.
    for (double mu = 1e-6 * scale; mu < 1e6 * scale; mu *= 10.0) {
        // A = J^T J + mu I. Получилось решить — отмечаем, что шаг регуляризованный.
        if (solveGauss(JtJ + mu * I, Jtr, dx)) {
            regularized = true;
            return true;
        }
    }
    // Ни одно mu не помогло.
    return false;
}

// Общий цикл для Ньютона и Бройдена.
//   direction(x, F(x), dx, regularized) — вычисляет шаг dx (false, если не удалось);
//   afterStep(x, F(x), xNew, F(xNew))  — вызывается после шага (Бройден обновляет матрицу),
//                                         может быть пустым.
// Внутри: backtracking по норме F, x- и f-критерии остановки, сбор статистики.
static SystemResult iterate(
    const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& F,
    const Eigen::VectorXd& x0, const SystemSettings& s,
    const std::function<bool(const Eigen::VectorXd&, const Eigen::VectorXd&,
                             Eigen::VectorXd&, bool&)>& direction,
    const std::function<void(const Eigen::VectorXd&, const Eigen::VectorXd&,
                             const Eigen::VectorXd&, const Eigen::VectorXd&)>& afterStep) {
    // Результат.
    SystemResult r;
    // Текущее приближение.
    Eigen::VectorXd x = x0;
    // Невязка в нём.
    Eigen::VectorXd f = F(x);
    // ||F(x0)||.
    const double f0 = vectorNorm(f, s.norm);
    // Порог f-критерия (52): ftol (1 + ||F(x0)||).
    const double fTol = s.ftol * (1.0 + f0);
    // Стартовое состояние в результат.
    r.x = x;
    r.fx = f;
    // Стартовая точка уже является решением.
    if (f0 == 0.0) {
        r.status = SystemStatus::Converged;
        r.fConverged = true;
        return r;
    }

    // Основной цикл.
    for (int iter = 1; iter <= s.maxIter; ++iter) {
        // Номер итерации.
        r.iterations = iter;
        // Шаг (направление).
        Eigen::VectorXd dx;
        // Был ли шаг регуляризован.
        bool regularized = false;
        // Вычисляем направление; не получилось — якобиан вырожден.
        if (!direction(x, f, dx, regularized)) {
            r.status = SystemStatus::SingularJacobian;
            return r;
        }
        // Статистика регуляризованных шагов.
        if (regularized) ++r.regularizedSteps;

        // ||F(x)|| в текущей точке.
        const double fNorm = vectorNorm(f, s.norm);
        // Множитель шага.
        double lambda = 1.0;
        // Пробная точка при полном шаге.
        Eigen::VectorXd xNew = x + dx;
        // Невязка в ней.
        Eigen::VectorXd fNew = F(xNew);
        // Шаг уже меньше x-допуска — backtracking не нужен.
        const bool tinyStep = vectorNorm(dx, s.norm) < s.xtol * (1.0 + vectorNorm(x, s.norm));
        // Backtracking (если включён и шаг не крошечный).
        if (s.useLineSearch && !tinyStep) {
            // Пока ||F|| не уменьшилась и lambda не слишком мала —
            while (!(vectorNorm(fNew, s.norm) < fNorm) && lambda > s.minLambda) {
                // делим шаг пополам,
                lambda *= 0.5;
                // пересчитываем точку
                xNew = x + lambda * dx;
                // и невязку.
                fNew = F(xNew);
            }
            // Статистика демпфированных шагов.
            if (lambda < 1.0) ++r.dampedSteps;
            // Уменьшить ||F|| так и не удалось — выходим.
            if (!(vectorNorm(fNew, s.norm) < fNorm)) {
                r.status = SystemStatus::LineSearchFailed;
                return r;
            }
        }

        // Фактическая длина шага.
        const double step = vectorNorm(xNew - x, s.norm);
        // x-критерий проверяется только по полному (не демпфированному) шагу: малый шаг из-за
        // backtracking ещё не означает сходимости.
        r.xConverged = lambda == 1.0 && step < s.xtol * (1.0 + vectorNorm(xNew, s.norm));
        // f-критерий.
        r.fConverged = vectorNorm(fNew, s.norm) < fTol;
        // Печать хода итераций.
        if (s.verbose)
            std::cout << "  iter " << iter << ": ||dx|| = " << step << ", ||F|| = " << vectorNorm(fNew, s.norm)
                      << ", lambda = " << lambda << "\n";

        // Колбэк после шага (для Бройдена — обновление матрицы H).
        if (afterStep) afterStep(x, f, xNew, fNew);
        // Принимаем новую точку.
        x = xNew;
        f = fNew;
        r.x = x;
        r.fx = f;
        // Сработал критерий — завершаем; если только x-критерий при большой невязке — с предупреждением.
        if (r.xConverged || r.fConverged) {
            r.status = (!r.fConverged && vectorNorm(f, s.norm) > 100.0 * fTol) ? SystemStatus::ConvergedWithWarning
                                                                               : SystemStatus::Converged;
            return r;
        }
    }
    // Лимит итераций исчерпан.
    r.status = SystemStatus::MaxIterations;
    return r;
}

// newtonSystem — метод Ньютона для системы F(x) = 0: на каждом шаге решается J(x) dx = -F(x)
// (с регуляризацией при вырождении), дальше — общий цикл iterate.
SystemResult newtonSystem(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& F,
                          const std::function<Eigen::MatrixXd(const Eigen::VectorXd&)>& J,
                          const Eigen::VectorXd& x0, const SystemSettings& s) {
    // Шаг Ньютона: J(x) dx = -F(x).
    std::function<bool(const Eigen::VectorXd&, const Eigen::VectorXd&, Eigen::VectorXd&, bool&)>
        direction = [&](const Eigen::VectorXd& x, const Eigen::VectorXd& f, Eigen::VectorXd& dx,
                        bool& regularized) {
            return solveRegularized(J(x), -f, x, dx, regularized);
        };
    return iterate(F, x0, s, direction, nullptr);  // nullptr: после шага ничего делать не нужно
}

// broyden — метод Бройдена: хранит приближение обратного якобиана H ~ J^{-1}, шаг dx = -H F,
// после шага H обновляется формулой Шермана-Моррисона (без пересчёта якобиана).
SystemResult broyden(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& F,
                     const std::function<Eigen::MatrixXd(const Eigen::VectorXd&)>& J,
                     const Eigen::VectorXd& x0, const SystemSettings& s) {
    // Размерность.
    const Eigen::Index n = x0.size();
    // Начальный якобиан: аналитический, если передан, иначе конечными разностями.
    const Eigen::MatrixXd J0 = J ? J(x0) : finiteDifferenceJacobian(F, x0);

    // H = J0^{-1} через LU с перестановками (из задания 3).
    Eigen::MatrixXd LU = J0;
    std::vector<int> perm;
    Eigen::MatrixXd H(n, n);
    // J0 вырожден — Бройден стартовать не может.
    if (!luDecomposePivot(LU, perm)) {
        SystemResult r;
        r.x = x0;
        r.fx = F(x0);
        r.status = SystemStatus::SingularJacobian;
        return r;
    }
    // Столбец j матрицы J0^{-1} — решение J0 col = e_j (e_j — j-й столбец единичной матрицы).
    for (Eigen::Index j = 0; j < n; ++j) H.col(j) = luSolvePivot(LU, perm, Eigen::VectorXd::Unit(n, j));

    // Шаг Бройдена (47): dx = -H F(x), H ~ J^{-1}.
    std::function<bool(const Eigen::VectorXd&, const Eigen::VectorXd&, Eigen::VectorXd&, bool&)>
        direction = [&](const Eigen::VectorXd&, const Eigen::VectorXd& f, Eigen::VectorXd& dx,
                        bool& regularized) {
            // Регуляризация здесь не применяется.
            regularized = false;
            // dx = -H f.
            dx = -(H * f);
            // Если в шаге NaN/inf — считаем, что шаг не удался.
            return dx.allFinite();
        };
    // Шерман-Моррисон для "хорошего" Бройдена: H+ = H + (p - H y) p^T H / (p^T H y).
    std::function<void(const Eigen::VectorXd&, const Eigen::VectorXd&, const Eigen::VectorXd&,
                       const Eigen::VectorXd&)>
        update = [&](const Eigen::VectorXd& x, const Eigen::VectorXd& f, const Eigen::VectorXd& xNew,
                     const Eigen::VectorXd& fNew) {
        // p = x_{k+1} - x_k (сделанный шаг).
        const Eigen::VectorXd p = xNew - x;
        // y = F_{k+1} - F_k (изменение невязки).
        const Eigen::VectorXd y = fNew - f;
        // H y.
        const Eigen::VectorXd Hy = H * y;
        // Строка p^T H (храним как столбец H^T p).
        const Eigen::VectorXd HTp = H.transpose() * p;
        // Знаменатель p^T H y.
        const double denom = p.dot(Hy);
        // Почти ноль — обновление неустойчиво, пропускаем его.
        if (std::fabs(denom) < 1e-300) return;
        // H += (p - H y) (p^T H) / denom — обновление ранга 1 (внешнее произведение столбца на строку).
        H += (p - Hy) * HTp.transpose() / denom;
    };
    // Запускаем общий цикл с направлением Бройдена и обновлением H.
    return iterate(F, x0, s, direction, update);
}

// finiteDifferenceJacobian — якобиан F в точке x центральными разностями (по столбцу на переменную).
Eigen::MatrixXd finiteDifferenceJacobian(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& F,
                                         const Eigen::VectorXd& x) {
    // Размерность.
    const Eigen::Index n = x.size();
    // Кубический корень из eps — оптимальный порядок шага для центральной разности.
    const double eps = std::cbrt(std::numeric_limits<double>::epsilon());
    // Результат.
    Eigen::MatrixXd Jm(n, n);
    // По каждой переменной x_j:
    for (Eigen::Index j = 0; j < n; ++j) {
        // шаг, масштабированный по |x_j|,
        const double h = eps * (1.0 + std::fabs(x(j)));
        // точки x + h e_j и x - h e_j,
        Eigen::VectorXd xp = x;
        Eigen::VectorXd xm = x;
        xp(j) += h;
        xm(j) -= h;
        // столбец j: dF/dx_j ~ (F(x + h e_j) - F(x - h e_j)) / 2h.
        Jm.col(j) = (F(xp) - F(xm)) / (2.0 * h);
    }
    return Jm;
}

// ---------- Узел фермы ----------

// Truss::forces — усилия N_1, N_2 в стержнях при перемещении узла u (нелинейный закон N = k d + alpha d^3,
// d — удлинение стержня).
Eigen::VectorXd Truss::forces(const Eigen::VectorXd& u) const {
    // Начальные длины стержней (от опор A = (0,0) и B = (L,0) до узла (x0, y0)).
    const double l10 = std::hypot(x0, y0), l20 = std::hypot(L - x0, y0);
    // Текущая длина стержня 1 (узел сдвинут на u).
    const double l1 = std::hypot(x0 + u(0), y0 + u(1));
    // Текущая длина стержня 2.
    const double l2 = std::hypot(L - x0 - u(0), y0 + u(1));
    // Удлинения.
    const double d1 = l1 - l10, d2 = l2 - l20;
    // N_i = k_i d_i + alpha_i d_i^3.
    return Eigen::Vector2d(k1 * d1 + alpha1 * d1 * d1 * d1, k2 * d2 + alpha2 * d2 * d2 * d2);
}

// Truss::residual — невязка равновесия узла: внутренние силы стержней минус внешняя сила P.
Eigen::VectorXd Truss::residual(const Eigen::VectorXd& u) const {
    // Проекции стержней в текущем положении: cx1 — по x для стержня 1, cy — по y (общая), cx2 — по x для стержня 2.
    const double cx1 = x0 + u(0), cy = y0 + u(1), cx2 = L - x0 - u(0);
    // Текущие длины.
    const double l1 = std::hypot(cx1, cy), l2 = std::hypot(cx2, cy);
    // Усилия.
    const Eigen::VectorXd N = forces(u);
    // cos(phi1) = cx1/l1, sin(phi1) = cy/l1, cos(phi2) = cx2/l2, sin(phi2) = cy/l2  (12)-(13)
    // Проекции суммы сил на x и y минус внешняя нагрузка.
    return Eigen::Vector2d(N(0) * cx1 / l1 - N(1) * cx2 / l2 - Px, N(0) * cy / l1 + N(1) * cy / l2 - Py);
}

// Truss::jacobian — аналитический якобиан невязки по формуле (18):
// J = sum_i [N'_i n_i n_i^T + N_i / l_i (I - n_i n_i^T)] (материальная + геометрическая жёсткость).
Eigen::MatrixXd Truss::jacobian(const Eigen::VectorXd& u) const {
    // Проекции стержней.
    const double cx1 = x0 + u(0), cy = y0 + u(1), cx2 = L - x0 - u(0);
    // Текущие длины.
    const double l1 = std::hypot(cx1, cy), l2 = std::hypot(cx2, cy);
    // Начальные длины.
    const double l10 = std::hypot(x0, y0), l20 = std::hypot(L - x0, y0);
    // Удлинения обоих стержней.
    const double d[2] = {l1 - l10, l2 - l20};
    // Параметры стержней массивами (чтобы обработать оба в цикле).
    const double k[2] = {k1, k2}, a[2] = {alpha1, alpha2}, l[2] = {l1, l2};
    // Единичные векторы от узла к опорам (11).
    const Eigen::Vector2d n[2] = {Eigen::Vector2d(-cx1 / l1, -cy / l1), Eigen::Vector2d(cx2 / l2, -cy / l2)};
    // Единичная матрица 2x2.
    const Eigen::Matrix2d I = Eigen::Matrix2d::Identity();
    // Якобиан 2x2, изначально нулевой.
    Eigen::MatrixXd Jm = Eigen::MatrixXd::Zero(2, 2);
    // Вклад каждого стержня:
    for (int i = 0; i < 2; ++i) {
        // усилие N_i,
        const double N = k[i] * d[i] + a[i] * d[i] * d[i] * d[i];
        // касательная жёсткость dN/dd.
        const double dN = k[i] + 3.0 * a[i] * d[i] * d[i];  // (19)
        // n n^T — матрица 2x2 (внешнее произведение).
        const Eigen::Matrix2d nn = n[i] * n[i].transpose();
        // N' n n^T + N/l (I - n n^T).
        Jm += dN * nn + N / l[i] * (I - nn);  // (18)
    }
    return Jm;
}

// ---------- 2R-манипулятор ----------

// Manipulator::forward — прямая кинематика: по углам (theta1, theta2) координаты конца руки (22).
Eigen::VectorXd Manipulator::forward(const Eigen::VectorXd& t) const {
    // x = L1 cos t1 + L2 cos(t1 + t2), y = L1 sin t1 + L2 sin(t1 + t2).
    return Eigen::Vector2d(L1 * std::cos(t(0)) + L2 * std::cos(t(0) + t(1)),
                           L1 * std::sin(t(0)) + L2 * std::sin(t(0) + t(1)));
}

// Manipulator::residual — невязка обратной задачи: положение конца руки минус цель (xd, yd).
Eigen::VectorXd Manipulator::residual(const Eigen::VectorXd& t) const {
    // Положение конца руки минус цель.
    return forward(t) - Eigen::Vector2d(xd, yd);
}

// Manipulator::jacobian — аналитический якобиан прямой кинематики по углам.
Eigen::MatrixXd Manipulator::jacobian(const Eigen::VectorXd& t) const {
    // Синус и косинус theta1.
    const double s1 = std::sin(t(0)), c1 = std::cos(t(0));
    // Синус и косинус theta1 + theta2.
    const double s12 = std::sin(t(0) + t(1)), c12 = std::cos(t(0) + t(1));
    Eigen::MatrixXd Jm(2, 2);
    // dx/dt1.
    Jm(0, 0) = -L1 * s1 - L2 * s12;
    // dx/dt2.
    Jm(0, 1) = -L2 * s12;
    // dy/dt1.
    Jm(1, 0) = L1 * c1 + L2 * c12;
    // dy/dt2.
    Jm(1, 1) = L2 * c12;
    return Jm;
}

// Manipulator::analyticSolutions — точное решение обратной задачи по теореме косинусов.
// Записывает решения "локоть вниз" (theta2 > 0) и "локоть вверх" (theta2 < 0); возвращает их число (0, 1, 2).
int Manipulator::analyticSolutions(Eigen::VectorXd& elbowDown, Eigen::VectorXd& elbowUp) const {
    // Квадрат расстояния до цели.
    const double r2 = xd * xd + yd * yd;
    // cos(theta2) из теоремы косинусов.
    const double c2 = (r2 - L1 * L1 - L2 * L2) / (2.0 * L1 * L2);  // теорема косинусов
    // Допуск на попадание на границу рабочей зоны.
    const double tol = 1e-12;
    if (c2 > 1.0 + tol || c2 < -1.0 - tol) return 0;  // вне кольца достижимости
    // theta2 >= 0 (cos обрезаем в [-1, 1] против ошибок округления).
    const double t2 = std::acos(std::max(-1.0, std::min(1.0, c2)));
    // Полярный угол цели.
    const double phi = std::atan2(yd, xd);
    // По theta2 находит theta1 = phi - psi, где psi — угол между первым звеном и направлением на цель.
    std::function<Eigen::VectorXd(double)> solve = [&](double theta2) {
        const double psi = std::atan2(L2 * std::sin(theta2), L1 + L2 * std::cos(theta2));
        return Eigen::VectorXd(Eigen::Vector2d(wrapAngle(phi - psi), theta2));
    };
    // "Локоть вниз": theta2 > 0.
    elbowDown = solve(t2);
    // "Локоть вверх": theta2 < 0.
    elbowUp = solve(-t2);
    // На границе (r = L1 + L2 или r = |L1 - L2|) sin(theta2) = 0 и решения совпадают.
    return (std::fabs(std::fabs(c2) - 1.0) <= tol) ? 1 : 2;
}

// wrapAngle — приводит угол к диапазону (-pi, pi] (чтобы сравнивать углы по модулю 2pi).
double wrapAngle(double a) {
    // Сдвигаем на pi и берём остаток от деления на 2pi.
    a = std::fmod(a + M_PI, 2.0 * M_PI);
    // fmod может дать отрицательное значение — переводим в (0, 2pi].
    if (a <= 0.0) a += 2.0 * M_PI;
    // Сдвигаем обратно в (-pi, pi].
    return a - M_PI;
}
