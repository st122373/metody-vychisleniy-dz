// Тесты задания 2: многомерный метод Ньютона, метод Бройдена и две прикладные задачи
// (узел фермы Truss и 2R-манипулятор Manipulator). Фреймворк — GoogleTest, векторы — Eigen.
#include <gtest/gtest.h>

#include "newton_system.h"

#include <cmath>

#include "linear_solvers.h"

// Вспомогательная функция: максимум |A(i,j) - B(i,j)| по всем элементам (сравнение двух матриц).
static double maxDiff(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B) {
    // |A - B| поэлементно, затем максимум.
    return (A - B).cwiseAbs().maxCoeff();
}

// Пересечение окружности x^2 + y^2 = 4 и гиперболы xy = 1 (известное решение).
// Проверяет: базовый случай Ньютона для системы 2x2 с аналитическим якобианом — точность и скорость.
TEST(NewtonSystem, CircleAndHyperbola) {
    // F(x, y) = (x^2 + y^2 - 4, xy - 1)
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> F = [](const Eigen::VectorXd& v) {
        return Eigen::VectorXd(Eigen::Vector2d(v[0] * v[0] + v[1] * v[1] - 4.0, v[0] * v[1] - 1.0));
    };
    // Аналитический якобиан J = [[2x, 2y], [y, x]].
    std::function<Eigen::MatrixXd(const Eigen::VectorXd&)> J = [](const Eigen::VectorXd& v) {
        Eigen::MatrixXd m(2, 2);
        m << 2 * v[0], 2 * v[1],
             v[1],     v[0];
        return m;
    };
    // Запуск Ньютона из (2, 0.5).
    const SystemResult r = newtonSystem(F, J, Eigen::Vector2d(2.0, 0.5));
    // Метод сошёлся.
    ASSERT_TRUE(r.converged());
    // x = sqrt(2 + sqrt 3), y = 1/x
    const double x = std::sqrt(2.0 + std::sqrt(3.0));
    // Компонента x совпадает с точной до 1e-12.
    EXPECT_NEAR(r.x[0], x, 1e-12);
    // Компонента y = 1/x.
    EXPECT_NEAR(r.x[1], 1.0 / x, 1e-12);
    // Не более 8 итераций (квадратичная сходимость).
    EXPECT_LE(r.iterations, 8);
}

// Функция Розенброка в форме системы: F = (10 (y - x^2), 1 - x), решение (1, 1).
// Проверяет: сходимость из классической "далёкой" точки (-1.2, 1) с якобианом из конечных разностей.
TEST(NewtonSystem, RosenbrockFromFarStart) {
    // F(x, y) = (10 (y - x^2), 1 - x)
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> F = [](const Eigen::VectorXd& v) {
        return Eigen::VectorXd(Eigen::Vector2d(10.0 * (v[1] - v[0] * v[0]), 1.0 - v[0]));
    };
    // Якобиан передаём как численный (finiteDifferenceJacobian), старт (-1.2, 1).
    const SystemResult r = newtonSystem(F, [&](const Eigen::VectorXd& v) { return finiteDifferenceJacobian(F, v); },
                                        Eigen::Vector2d(-1.2, 1.0));
    // Метод сошёлся.
    ASSERT_TRUE(r.converged());
    // x = 1.
    EXPECT_NEAR(r.x[0], 1.0, 1e-9);
    // y = 1.
    EXPECT_NEAR(r.x[1], 1.0, 1e-9);
}

// Та же система "окружность + гипербола", но методом Бройдена.
// Проверяет: Бройден без аналитического якобиана (J = nullptr -> начальный якобиан по конечным разностям)
// сходится к тому же решению.
TEST(Broyden, CircleAndHyperbola) {
    // F(x, y) = (x^2 + y^2 - 4, xy - 1)
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> F = [](const Eigen::VectorXd& v) {
        return Eigen::VectorXd(Eigen::Vector2d(v[0] * v[0] + v[1] * v[1] - 4.0, v[0] * v[1] - 1.0));
    };
    // Бройден из (2, 0.5), якобиан не передаём.
    const SystemResult r = broyden(F, nullptr, Eigen::Vector2d(2.0, 0.5));
    // Метод сошёлся.
    ASSERT_TRUE(r.converged());
    // Точное решение x = sqrt(2 + sqrt 3).
    const double x = std::sqrt(2.0 + std::sqrt(3.0));
    // Сравниваем x (допуск мягче, чем у Ньютона: сходимость сверхлинейная).
    EXPECT_NEAR(r.x[0], x, 1e-9);
    // y = 1/x.
    EXPECT_NEAR(r.x[1], 1.0 / x, 1e-9);
}

// Проверяет: аналитический якобиан фермы Truss::jacobian совпадает с численным в нескольких точках
// (ловит ошибки в выводе формулы якобиана).
TEST(Truss, AnalyticJacobianMatchesFiniteDifferences) {
    // Ферма с параметрами по умолчанию,
    Truss t;
    // узел сдвинут от середины (несимметричная конструкция),
    t.x0 = 0.7;
    // есть горизонтальная сила.
    t.Px = 30.0;
    // Точки (перемещения узла u), в которых сравниваем якобианы.
    const Eigen::Vector2d points[3] = {Eigen::Vector2d(0.0, 0.0), Eigen::Vector2d(0.05, -0.1), Eigen::Vector2d(-0.2, 0.15)};
    // Невязка фермы как функция F(u) — для численного якобиана.
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> F = [&](const Eigen::VectorXd& v) {
        return t.residual(v);
    };
    // Для каждой точки:
    for (const Eigen::Vector2d& u : points) {
        // аналитический якобиан,
        const Eigen::MatrixXd Ja = t.jacobian(u);
        // численный якобиан,
        const Eigen::MatrixXd Jn = finiteDifferenceJacobian(F, u);
        // их разность мала относительно нормы якобиана.
        EXPECT_NEAR(maxDiff(Ja, Jn), 0.0, 1e-5 * Ja.cwiseAbs().rowwise().sum().maxCoeff());
    }
}

// Проверяет физику: симметричная ферма под вертикальной силой смещается строго вниз,
// а усилия в стержнях одинаковы и сжимающие.
TEST(Truss, SymmetricStructureVerticalLoad) {
    Truss t;  // x0 = L/2, одинаковые стержни, вертикальная сила -> u_x = 0
    // Решаем R(u) = 0 Ньютоном с аналитическим якобианом из u0 = (0, 0).
    const SystemResult r = newtonSystem([&](const Eigen::VectorXd& u) { return t.residual(u); },
                                        [&](const Eigen::VectorXd& u) { return t.jacobian(u); }, Eigen::Vector2d(0.0, 0.0));
    // Метод сошёлся.
    ASSERT_TRUE(r.converged());
    // Горизонтальное перемещение равно нулю (симметрия).
    EXPECT_NEAR(r.x[0], 0.0, 1e-12);
    // Вертикальное — вниз (отрицательное).
    EXPECT_LT(r.x[1], 0.0);
    // Усилия в стержнях при найденном перемещении.
    const Eigen::VectorXd N = t.forces(r.x);
    // Усилия равны (симметрия).
    EXPECT_NEAR(N[0], N[1], 1e-9);
    EXPECT_LT(N[0], 0.0);  // под вертикальной нагрузкой вниз оба стержня сжаты
}

// Проверяет: при малой нагрузке нелинейное решение совпадает с линейной теорией K0 u = P,
// где K0 — якобиан в нуле (матрица жёсткости).
TEST(Truss, SmallLoadMatchesLinearTheory) {
    Truss t;
    // Несимметричное положение узла,
    t.x0 = 0.6;
    // очень маленькая горизонтальная сила,
    t.Px = 1e-3;
    // и маленькая вертикальная.
    t.Py = -2e-3;
    // Линейная матрица жёсткости — якобиан в недеформированном состоянии.
    const Eigen::MatrixXd K0 = t.jacobian(Eigen::Vector2d(0.0, 0.0));
    // Линейное решение.
    Eigen::VectorXd uLin;
    // Решаем K0 uLin = P методом Гаусса (из задания 3).
    ASSERT_TRUE(solveGauss(K0, Eigen::Vector2d(t.Px, t.Py), uLin));
    // Нелинейное решение методом Ньютона.
    const SystemResult r = newtonSystem([&](const Eigen::VectorXd& u) { return t.residual(u); },
                                        [&](const Eigen::VectorXd& u) { return t.jacobian(u); }, Eigen::Vector2d(0.0, 0.0));
    // Ньютон сошёлся.
    ASSERT_TRUE(r.converged());
    // u_x совпадает с линейным с относительной точностью 1e-5.
    EXPECT_NEAR(r.x[0], uLin[0], 1e-5 * std::fabs(uLin[0]));
    // u_y совпадает с линейным.
    EXPECT_NEAR(r.x[1], uLin[1], 1e-5 * std::fabs(uLin[1]));
}

// Проверяет: при большой (существенно нелинейной) нагрузке Ньютон и Бройден находят одно и то же
// равновесие, и невязка в нём действительно нулевая.
TEST(Truss, LargeLoadNewtonAndBroydenAgree) {
    Truss t;
    // Несимметричный узел,
    t.x0 = 0.8;
    // большая горизонтальная сила,
    t.Px = 100.0;
    t.Py = -300.0;  // ниже предельной нагрузки (прощёлкивание см. в main)
    // Невязка как функция.
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> F = [&](const Eigen::VectorXd& u) {
        return t.residual(u);
    };
    // Аналитический якобиан как функция.
    std::function<Eigen::MatrixXd(const Eigen::VectorXd&)> J = [&](const Eigen::VectorXd& u) { return t.jacobian(u); };
    // Решение Ньютоном.
    const SystemResult rn = newtonSystem(F, J, Eigen::Vector2d(0.0, 0.0));
    // Решение Бройденом (J используется только как начальное приближение якобиана).
    const SystemResult rb = broyden(F, J, Eigen::Vector2d(0.0, 0.0));
    // Оба метода сошлись.
    ASSERT_TRUE(rn.converged() && rb.converged());
    // Невязка в решении Ньютона ~ 0.
    EXPECT_NEAR(t.residual(rn.x).norm(), 0.0, 1e-8);
    // u_x Ньютона = u_x Бройдена.
    EXPECT_NEAR(rn.x[0], rb.x[0], 1e-7);
    // u_y Ньютона = u_y Бройдена.
    EXPECT_NEAR(rn.x[1], rb.x[1], 1e-7);
}

// Проверяет: якобиан манипулятора удовлетворяет формуле (23) лекции det J = L1 L2 sin(theta2).
TEST(Manipulator, JacobianDeterminant) {
    // Манипулятор с параметрами по умолчанию (L1 = 1, L2 = 0.7).
    Manipulator m;
    // Перебираем несколько значений угла theta2 (включая 0 — вырожденный случай).
    for (double t2 : {-2.0, -0.3, 0.0, 0.9, 2.5}) {
        // Якобиан при theta1 = 0.4 и данном theta2.
        const Eigen::MatrixXd J = m.jacobian(Eigen::Vector2d(0.4, t2));
        // Определитель 2x2.
        const double det = J(0, 0) * J(1, 1) - J(0, 1) * J(1, 0);
        // Совпадает с L1 L2 sin(theta2).
        EXPECT_NEAR(det, m.L1 * m.L2 * std::sin(t2), 1e-12);
    }
}

// Проверяет: Ньютон из разных стартов находит обе аналитические конфигурации ("локоть вниз/вверх").
TEST(Manipulator, NewtonFindsAnalyticSolutions) {
    Manipulator m;
    // Аналитические решения: down (theta2 > 0) и up (theta2 < 0).
    Eigen::VectorXd down, up;
    // Целевая точка по умолчанию достижима двумя способами.
    ASSERT_EQ(m.analyticSolutions(down, up), 2);
    // У "локтя вниз" theta2 > 0,
    EXPECT_GT(down[1], 0.0);
    // у "локтя вверх" theta2 < 0.
    EXPECT_LT(up[1], 0.0);
    // Невязка F(theta) = forward(theta) - цель.
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> F = [&](const Eigen::VectorXd& t) {
        return m.residual(t);
    };
    // Аналитический якобиан.
    std::function<Eigen::MatrixXd(const Eigen::VectorXd&)> J = [&](const Eigen::VectorXd& t) { return m.jacobian(t); };
    // Старт "в локоть вниз" и "в локоть вверх" приводит к соответствующим ветвям.
    const SystemResult r1 = newtonSystem(F, J, Eigen::Vector2d(0.0, 1.0));
    const SystemResult r2 = newtonSystem(F, J, Eigen::Vector2d(1.5, -1.0));
    // Оба запуска сошлись.
    ASSERT_TRUE(r1.converged() && r2.converged());
    // r1 совпадает с "локтем вниз" (углы сравниваем по модулю 2pi через wrapAngle):
    EXPECT_NEAR(wrapAngle(r1.x[0] - down[0]), 0.0, 1e-9);
    EXPECT_NEAR(wrapAngle(r1.x[1] - down[1]), 0.0, 1e-9);
    // r2 совпадает с "локтем вверх".
    EXPECT_NEAR(wrapAngle(r2.x[0] - up[0]), 0.0, 1e-9);
    EXPECT_NEAR(wrapAngle(r2.x[1] - up[1]), 0.0, 1e-9);
}

// Проверяет: число аналитических решений обратной задачи для точек вне/на границе/внутри рабочей зоны
// (кольцо |L1 - L2| <= r <= L1 + L2 = 0.3 ... 1.7).
TEST(Manipulator, ReachabilityCount) {
    Manipulator m;
    // Буферы под решения (значения здесь не проверяются).
    Eigen::VectorXd d, u;
    m.xd = 2.0; m.yd = 0.0;  // вне кольца (r > L1 + L2)
    // Решений нет.
    EXPECT_EQ(m.analyticSolutions(d, u), 0);
    m.xd = 1.7; m.yd = 0.0;  // на внешней границе
    // Одно решение (рука вытянута).
    EXPECT_EQ(m.analyticSolutions(d, u), 1);
    m.xd = 0.3; m.yd = 0.0;  // на внутренней границе r = |L1 - L2|
    // Одно решение (рука сложена).
    EXPECT_EQ(m.analyticSolutions(d, u), 1);
    m.xd = 0.1; m.yd = 0.1;  // внутри "дыры" r < |L1 - L2|
    // Решений нет.
    EXPECT_EQ(m.analyticSolutions(d, u), 0);
}

// Проверяет: для недостижимой цели Ньютон не сообщает ложно "решено" с нулевой невязкой.
TEST(Manipulator, UnreachableTargetIsNotReportedAsSolved) {
    Manipulator m;
    // Цель на расстоянии ~2.55 > L1 + L2 = 1.7.
    m.xd = 2.5;
    m.yd = 0.5;
    // Запуск Ньютона из (0.1, 0.5).
    const SystemResult r = newtonSystem([&](const Eigen::VectorXd& t) { return m.residual(t); },
                                        [&](const Eigen::VectorXd& t) { return m.jacobian(t); }, Eigen::Vector2d(0.1, 0.5));
    // Недопустимо: одновременно "сошлось" и невязка почти ноль.
    EXPECT_FALSE(r.converged() && r.fx.norm() < 1e-6);
}

// Проверяет: старт в особой точке (det J = 0) не ломает метод — срабатывает регуляризация J + mu I,
// и решение всё равно находится.
TEST(Manipulator, SingularStartIsRegularized) {
    Manipulator m;  // theta2 = 0: вытянутая рука, det J = 0
    // Старт с theta2 = 0 — якобиан вырожден.
    const SystemResult r = newtonSystem([&](const Eigen::VectorXd& t) { return m.residual(t); },
                                        [&](const Eigen::VectorXd& t) { return m.jacobian(t); }, Eigen::Vector2d(0.3, 0.0));
    // Метод всё равно сошёлся.
    ASSERT_TRUE(r.converged());
    // Был хотя бы один регуляризованный шаг.
    EXPECT_GT(r.regularizedSteps, 0);
    // Невязка в найденной точке ~ 0 (цель действительно достигнута).
    EXPECT_NEAR(m.residual(r.x).norm(), 0.0, 1e-9);
}

