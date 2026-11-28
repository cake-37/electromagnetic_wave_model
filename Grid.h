#ifndef GRID_H
#define GRID_H
#include <vector>
#include "constants.h"

class Grid1D {
    std::vector<double> arr_E;
    std::vector<double> arr_H;
    std::vector<double> c1;
    std::vector<double> c2; //коэффициенты для обновления E
    double S; //число куранта(проверка на устойчивость)
    double dx; //расстояние между соседними узлами
    double dt;
public:
    //конструктор
    Grid1D(int n, double S_, double dx_): arr_E(n, 0), arr_H(n, 0), c1(n, 1.0), c2(n, 0.0), S(S_), dx(dx_), dt((S*dx)/c0) {
        for (int j = 0; j < n; j++) c2[j] = dt / eps0;
    }
    void material(int n1, int n2, double sigma) {
        double a = sigma * dt / (2 * eps*eps0);
        for (int j = n1; j < n2; j++) {
            c1[j] = (1 - a) / (1 + a);
            c2[j] = (dt / (eps*eps0)) / (1 + a);
        }
    }
    //обновление полей
    void update_E() {
        for(int j = 1; j < arr_E.size()-1; j++) {
            arr_E[j] = c1[j] * arr_E[j] + c2[j] / dx * (arr_H[j] - arr_H[j - 1]);
        }
    }

    void update_H() {
        for(int j = 0; j < arr_E.size()-1; j++) {
            arr_H[j] += dt / (mu0 * dx) * (arr_E[j + 1] - arr_E[j]);
        }
    }
    
    void start(double E_0) {arr_E[0] = E_0;}

    const std::vector<double>& E() {
        return arr_E;
    }

    const std::vector<double>& H() {
        return arr_H;
    }

    double dT() {
        return dt;
    }
};

#endif