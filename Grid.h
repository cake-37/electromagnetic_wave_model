#ifndef GRID_H
#define GRID_H

#include <cmath>
#include <vector>
#include "constants.h"

class Grid1D {
    std::vector<double> arr_E;
    std::vector<double> arr_H;
    std::vector<double> c1, c2; // коэффициенты для E
    std::vector<double> d1, d2; // коэффициенты для H

    double S;
    double dx;
    double dt;

public:
    Grid1D(int n, double S_, double dx_)
        : arr_E(n, 0.0),
        arr_H(n, 0.0),
        c1(n, 1.0),
        c2(n, 0.0),
        d1(n, 1.0),
        d2(n, 0.0),
        S(S_),
        dx(dx_),
          dt((S * dx) / c0) {
        for (int j = 0; j < n; j++) {
            c2[j] = dt / eps0;
            d2[j] = dt / mu0;
        }
    }

    // задание материала с резкой границей на участке [n1, n2)
    void material(int n1, int n2, double sigma) {
        double a = sigma * dt / (2.0 * eps * eps0);
        for (int j = n1; j < n2; j++) {
            c1[j] = (1.0 - a) / (1.0 + a);
            c2[j] = (dt / (eps * eps0)) / (1.0 + a);
        }
    }

    // обновление полей
    void update_E() {
        for (size_t j = 1; j < arr_E.size() - 1; j++) {
            arr_E[j] = c1[j] * arr_E[j] + c2[j] / dx * (arr_H[j] - arr_H[j - 1]);
        }
    }

    void update_H() {
        for (size_t j = 0; j < arr_E.size() - 1; j++) {
            arr_H[j] = d1[j] * arr_H[j] + (d2[j] / dx) * (arr_E[j + 1] - arr_E[j]);
        }
    }


    void pml(int pml_size) {
        int n = arr_E.size();
        // условие отсутствия отражений от границ, максимальное значение проводимости в PML
        double sigma_max = 0.8 * (3.0 + 1.0) / (dx * std::sqrt(mu0 / eps0));

        for (int i = 0; i < pml_size; i++) {
            double norm_dist = static_cast<double>(pml_size - i) / pml_size;
            double sigma_e = sigma_max * std::pow(norm_dist, 3);
            double sigma_m = sigma_e * (mu0 / eps0); // условие согласования импедансов

            double ae = sigma_e * dt / (2.0 * eps0);
            double am = sigma_m * dt / (2.0 * mu0);

            // левая граница PML
            c1[i] = (1.0 - ae) / (1.0 + ae);
            c2[i] = (dt / eps0) / (1.0 + ae);
            d1[i] = (1.0 - am) / (1.0 + am);
            d2[i] = (dt / mu0) / (1.0 + am);

            // правая граница PML
            int right_idx = n - 1 - i;
            c1[right_idx] = (1.0 - ae) / (1.0 + ae);
            c2[right_idx] = (dt / eps0) / (1.0 + ae);
            d1[right_idx] = (1.0 - am) / (1.0 + am);
            d2[right_idx] = (dt / mu0) / (1.0 + am);
        }
    }

    // мягкий источник, чтобы волны накладывались друг на друга, а не отражались от границы
    void add_soft_source(int pos, double E_val) {
        arr_E[pos] += E_val;
    }

    const std::vector<double>& E() const { return arr_E; }
    const std::vector<double>& H() const { return arr_H; }
    double dT() const { return dt; }
};


#endif
