// ДЗ 4. Падение (всплытие) сферического тела в жидкости:
//   dv/dt = F(v) = 1/(1 + 0.5 rho_f/rho) [ (1 - rho_f/rho) g - 3 rho_f/(4 rho d) v|v| c_d(Re) ],
//   dz/dt = v,  Re = |v| d / nu.
// Защита от повторного включения заголовка.
#pragma once

#include <string>
#include <vector>

// Физические параметры тела и среды.
struct SphereParams {
    double d = 0.0;      // диаметр, м
    double rho = 0.0;    // плотность тела, кг/м^3
    double rhoF = 0.0;   // плотность среды, кг/м^3
    double nu = 0.0;     // кинематическая вязкость, м^2/с
    double g = 9.8;      // ускорение свободного падения, м/с^2
};

SphereParams steelInAir();       // Сценарий 1
SphereParams pingPongInWater();  // Сценарий 2

// c_d(Re) по формуле (2). Каждый участок имеет вид c_d = A Re^p.
double dragCoefficient(double Re);

// Правая часть ОДУ и её аналитическая производная dF/dv.
// Сопротивление записано как A (d/nu)^p sign(v) |v|^{2+p}, поэтому при v = 0 деления на ноль нет.
double rhs(double v, const SphereParams& p);
double rhsDerivative(double v, const SphereParams& p);

// Оценка терминальной скорости для c_d = const (по умолчанию 0.5): F(v) = 0.
double terminalVelocityConstCd(const SphereParams& p, double cd = 0.5);
// Точная (для модели (2)) терминальная скорость — корень F(v) = 0 методом Ньютона.
double terminalVelocity(const SphereParams& p);

// Состояние в момент времени: время, скорость, координата (ось вниз).
struct State {
    double t = 0.0;  // время, с
    double v = 0.0;  // скорость, м/с (> 0 — вниз)
    double z = 0.0;  // смещение, м
};

// Классический метод Рунге-Кутты 4-го порядка для системы (v, z).
std::vector<State> integrateRK4(const SphereParams& p, double h, double T, double v0 = 0.0, double z0 = 0.0);

// Неявный метод Эйлера: v_{n+1} = v_n + h F(v_{n+1}) решается методом Ньютона (задание 1),
// z_{n+1} = z_n + h v_{n+1}. newtonIterations (если не nullptr) — суммарное число итераций Ньютона.
std::vector<State> integrateImplicitEuler(const SphereParams& p, double h, double T, double v0 = 0.0,
                                          double z0 = 0.0, int* newtonIterations = nullptr);

// Запись траектории в CSV (t, v, z, скорость без сопротивления).
void writeCsv(const std::string& path, const std::vector<State>& traj, const SphereParams& p);
