// Реализация задания 4: модель падения/всплытия сферы (c_d(Re), правая часть ОДУ и её производная),
// терминальная скорость, интеграторы RK4 и неявный Эйлер, запись траектории в CSV.
#include "sphere_fall.h"

#include <cmath>
#include <fstream>
#include <stdexcept>

#include "newton.h"

// steelInAir — параметры сценария 1: стальной шар d = 1 см, rho = 8000, в воздухе (rho_f = 1.22, nu = 1.49e-5).
SphereParams steelInAir() { return {0.01, 8000.0, 1.22, 1.49e-5}; }
// pingPongInWater — параметры сценария 2: шарик для пинг-понга d = 3.6 см, rho = 1.22, в воде.
SphereParams pingPongInWater() { return {0.036, 1.22, 1000.0, 1.0e-6}; }

// Участок формулы (2): c_d = A Re^p. Границы: Re <= 1 | 1 < Re < 400 | 400 <= Re < 3e5 | ...
// dragLaw — по Re выбирает участок и возвращает его коэффициенты A и p (через ссылки).
static void dragLaw(double Re, double& A, double& p) {
    // Стоксовский режим: c_d = 24 / Re.
    if (Re <= 1.0) {
        A = 24.0;
        p = -1.0;
    // Промежуточный режим: c_d = 24 / Re^0.646.
    } else if (Re < 400.0) {
        A = 24.0;
        p = -0.646;
    // Ньютоновский режим: c_d = 0.5.
    } else if (Re < 3e5) {
        A = 0.5;
        p = 0.0;
    // Кризис сопротивления: c_d = 0.000366 Re^0.4275.
    } else if (Re < 2e6) {
        A = 0.000366;
        p = 0.4275;
    // Закритический режим: c_d = 0.18.
    } else {
        A = 0.18;
        p = 0.0;
    }
}

// dragCoefficient — коэффициент сопротивления c_d(Re) = A Re^p (бросает исключение при Re <= 0).
double dragCoefficient(double Re) {
    // При Re <= 0 формула не определена.
    if (Re <= 0.0) throw std::invalid_argument("c_d is undefined for Re <= 0");
    // Коэффициенты участка.
    double A = 0.0;
    double p = 0.0;
    dragLaw(Re, A, p);
    // c_d = A Re^p.
    return A * std::pow(Re, p);
}

// Множитель присоединённой массы и коэффициент при v|v|c_d.
// massFactor = 1 / (1 + 0.5 rho_f / rho) — учитывает, что вместе с телом разгоняется часть жидкости.
static double massFactor(const SphereParams& s) { return 1.0 / (1.0 + 0.5 * s.rhoF / s.rho); }
// dragFactor = 3 rho_f / (4 rho d) — коэффициент при v|v| c_d в уравнении.
static double dragFactor(const SphereParams& s) { return 3.0 * s.rhoF / (4.0 * s.rho * s.d); }

// rhs — правая часть ОДУ dv/dt = F(v): тяжесть с Архимедом минус сопротивление, умножить на massFactor.
double rhs(double v, const SphereParams& s) {
    // |v|.
    const double av = std::fabs(v);
    double drag = 0.0;  // v|v| c_d(Re) = A (d/nu)^p sign(v) |v|^{2+p}
    // При v = 0 сопротивление нулевое (и Re = 0 не подставляем в c_d).
    if (av > 0.0) {
        // Коэффициенты участка для текущего Re = |v| d / nu.
        double A = 0.0;
        double p = 0.0;
        dragLaw(av * s.d / s.nu, A, p);
        // Сопротивление со знаком v (copysign).
        drag = std::copysign(A * std::pow(s.d / s.nu, p) * std::pow(av, 2.0 + p), v);
    }
    // F(v) = massFactor * [(1 - rho_f/rho) g - dragFactor * drag].
    return massFactor(s) * ((1.0 - s.rhoF / s.rho) * s.g - dragFactor(s) * drag);
}

// rhsDerivative — аналитическая производная dF/dv (нужна методу Ньютона в неявном Эйлере
// и для оценки жёсткости h F').
double rhsDerivative(double v, const SphereParams& s) {
    // d/dv [A (d/nu)^p sign(v)|v|^{2+p}] = A (d/nu)^p (2 + p) |v|^{1+p}   (внутри участка)
    const double av = std::fabs(v);
    // Коэффициенты участка.
    double A = 0.0;
    double p = 0.0;
    dragLaw(av * s.d / s.nu, A, p);  // при v = 0 — закон Стокса, |v|^0 = 1
    // Производная сопротивления по v.
    const double dDrag = A * std::pow(s.d / s.nu, p) * (2.0 + p) * std::pow(av, 1.0 + p);
    // dF/dv = -massFactor * dragFactor * dDrag (всегда <= 0).
    return -massFactor(s) * dragFactor(s) * dDrag;
}

// terminalVelocityConstCd — оценка терминальной скорости в предположении c_d = const:
// (1 - rho_f/rho) g = dragFactor c_d v^2  =>  v = sqrt(|a| / (dragFactor c_d)) со знаком a.
double terminalVelocityConstCd(const SphereParams& s, double cd) {
    const double a = (1.0 - s.rhoF / s.rho) * s.g;  // плавучесть с учётом знака
    // Знак: вниз (> 0) для тяжёлого тела, вверх (< 0) для лёгкого.
    return std::copysign(std::sqrt(std::fabs(a) / (dragFactor(s) * cd)), a);
}

// terminalVelocity — точная терминальная скорость: корень F(v) = 0 методом Ньютона из задания 1.
double terminalVelocity(const SphereParams& s) {
    // Начальное приближение — оценка при c_d = 0.5.
    const double guess = terminalVelocityConstCd(s);
    // Настройки Ньютона:
    NewtonSettings ns;
    // изолирующий отрезок от 0 до 10 * оценки (newton сам упорядочит концы, если оценка < 0),
    ns.hasBracket = true;
    ns.a = 0.0;
    ns.b = 10.0 * guess;  // F(0) и F(10 v_est) разных знаков
    // жёсткие допуски.
    ns.xtol = 1e-14;
    ns.ftol = 1e-14;
    // Решаем F(v) = 0 с аналитической производной и возвращаем корень.
    return newton([&](double v) { return rhs(v, s); }, [&](double v) { return rhsDerivative(v, s); }, guess, ns).x;
}

// integrateRK4 — классический метод Рунге-Кутты 4-го порядка для системы dv/dt = F(v), dz/dt = v
// на [0, T] с шагом h. Возвращает траекторию (t, v, z) во всех узлах.
std::vector<State> integrateRK4(const SphereParams& s, double h, double T, double v0, double z0) {
    // Число шагов (округляем T/h до целого).
    const int n = static_cast<int>(std::lround(T / h));
    // Траектория.
    std::vector<State> traj;
    // Резервируем память заранее.
    traj.reserve(n + 1);
    // Текущее состояние.
    double v = v0, z = z0;
    // Начальная точка.
    traj.push_back({0.0, v, z});
    // Шаги по времени.
    for (int i = 1; i <= n; ++i) {
        // y = (v, z), f(y) = (F(v), v)
        // k1 — наклон в начале шага.
        const double k1v = rhs(v, s), k1z = v;
        // k2 — в середине шага по k1.
        const double k2v = rhs(v + 0.5 * h * k1v, s), k2z = v + 0.5 * h * k1v;
        // k3 — в середине шага по k2.
        const double k3v = rhs(v + 0.5 * h * k2v, s), k3z = v + 0.5 * h * k2v;
        // k4 — в конце шага по k3.
        const double k4v = rhs(v + h * k3v, s), k4z = v + h * k3v;
        // Взвешенное среднее наклонов (1, 2, 2, 1) / 6.
        v += h / 6.0 * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);
        z += h / 6.0 * (k1z + 2.0 * k2z + 2.0 * k3z + k4z);
        // Сохраняем точку.
        traj.push_back({i * h, v, z});
    }
    return traj;
}

// integrateImplicitEuler — неявный метод Эйлера: на каждом шаге решается нелинейное уравнение
// v_{n+1} = v_n + h F(v_{n+1}) методом Ньютона, затем z_{n+1} = z_n + h v_{n+1}.
// newtonIterations (если не nullptr) — суммарное число итераций Ньютона.
std::vector<State> integrateImplicitEuler(const SphereParams& s, double h, double T, double v0, double z0,
                                          int* newtonIterations) {
    // Число шагов.
    const int n = static_cast<int>(std::lround(T / h));
    // Траектория.
    std::vector<State> traj;
    traj.reserve(n + 1);
    // Текущее состояние.
    double v = v0, z = z0;
    // Начальная точка.
    traj.push_back({0.0, v, z});
    // Счётчик итераций Ньютона.
    int totalIter = 0;
    // Шаги по времени.
    for (int i = 1; i <= n; ++i) {
        // Скорость на начало шага.
        const double vn = v;
        // G(w) = w - v_n - h F(w) = 0,  G'(w) = 1 - h F'(w) >= 1, т.к. F'(w) <= 0.
        std::function<double(double)> G = [&](double w) { return w - vn - h * rhs(w, s); };
        std::function<double(double)> dG = [&](double w) { return 1.0 - h * rhsDerivative(w, s); };
        // Изолирующий отрезок: между v_n и явным шагом Эйлера v_n + h F(v_n) (F убывает).
        const double vExplicit = vn + h * rhs(vn, s);
        // Настройки Ньютона: жёсткие абсолютные допуски.
        NewtonSettings ns;
        ns.xtol = 1e-13;
        ns.ftol = 1e-14;
        ns.fCriterion = FCriterion::Absolute;
        // Результат решения на этом шаге.
        NewtonResult r;
        // Обычный случай: v_n — не стационарная точка.
        if (vExplicit != vn) {
            // Задаём отрезок [min, max] между v_n и явным шагом.
            ns.hasBracket = true;
            ns.a = std::min(vn, vExplicit);
            ns.b = std::max(vn, vExplicit);
            // Ньютон из явного шага.
            r = newton(G, dG, vExplicit, ns);
            if (r.status == NewtonStatus::InvalidBracket) {  // F не монотонна (кризис сопротивления)
                // Повторяем без отрезка.
                ns.hasBracket = false;
                r = newton(G, dG, vExplicit, ns);
            }
        } else {
            r.x = vn;  // F(v_n) = 0: стационарное состояние
        }
        // Копим итерации.
        totalIter += r.iterations;
        // Новая скорость.
        v = r.x;
        // Новая координата (тоже неявно: по v_{n+1}).
        z += h * v;
        // Сохраняем точку.
        traj.push_back({i * h, v, z});
    }
    // Возвращаем число итераций, если просили.
    if (newtonIterations) *newtonIterations = totalIter;
    return traj;
}

// writeCsv — записывает траекторию в CSV (t, v, z) и для сравнения скорость без сопротивления a0 t.
void writeCsv(const std::string& path, const std::vector<State>& traj, const SphereParams& s) {
    // Открываем файл.
    std::ofstream out(path);
    // Заголовок.
    out << "t,v,z,v_vacuum\n";
    const double a0 = massFactor(s) * (1.0 - s.rhoF / s.rho) * s.g;  // ускорение без сопротивления
    // По строке на каждую точку траектории.
    for (const State& st : traj) out << st.t << "," << st.v << "," << st.z << "," << a0 * st.t << "\n";
}
