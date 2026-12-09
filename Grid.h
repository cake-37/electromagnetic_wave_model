#ifndef GRID_H
#define GRID_H

#include <cmath>
#include <vector>
#include "constants.h"

//класс для подсчета энергии
struct Energy {
    double W_vac = 0.0;
    double W_metal = 0.0;
    double step_heat = 0.0;
};

class Grid1D {
    std::vector<double> arr_E;
    std::vector<double> arr_H;
    std::vector<double> max_E;
    std::vector<double> c1, c2; // коэффициенты для E
    std::vector<double> d1, d2; // коэффициенты для H

    double S;
    double dx;
    double dt;

public:
    Grid1D(int n, double S_, double dx_)
        : arr_E(n, 0.0),
        arr_H(n, 0.0),
        max_E(n, 0.0),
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

    //вычисляем максимальное значение E в каждой точке сетки для построения огибающей кривой
    void calc_max_E() {
        for (size_t j = 0; j < arr_E.size(); j++) {
            double abs_val = std::abs(arr_E[j]);
            if (abs_val > max_E[j]) {
                max_E[j] = abs_val;
            }
        }
    }

    // линейная аппроксимация огибающей кривой для вычисления скин-слоя
    double calc_skin_depth(int j_m, int pml_size, double delta_cells) const {
        double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_xx = 0.0;
        int count = 0;

        int n = static_cast<int>(arr_E.size());
        int fit_end = std::min(n - pml_size - 3, j_m + static_cast<int>(3.0 * delta_cells));

        for (int j = j_m; j < fit_end; j++) {
            if (max_E[j] > 1e-9) {
                double x = (j - j_m) * dx;
                double y = std::log(max_E[j]);
                sum_x += x;
                sum_y += y;
                sum_xy += x * y;
                sum_xx += x * x;
                count++;
            }
        }

        if (count < 2) return 0.0;

        double denom = count * sum_xx - sum_x * sum_x;
        if (std::abs(denom) < 1e-24) return 0.0;

        double slope = (count * sum_xy - sum_x * sum_y) / denom;
        return (slope < 0.0) ? (-1.0 / slope) : 0.0;
    }

    // Расчет коэффициента отражения |R|
    double calc_reflection(int src_pos, int j_m) const {
        
        int start = src_pos + 15;
        int end = j_m - 15;

        if (end <= start) return 0.0;

        double E_max = 0.0;
        double E_min = 1e30;

        for (int j = start; j < end; j++) {
            if (max_E[j] > E_max) E_max = max_E[j];
            if (max_E[j] < E_min) E_min = max_E[j];
        }

        if (E_max + E_min < 1e-12) return 0.0;
        return (E_max - E_min) / (E_max + E_min);
    }

    // расчет энергии в вакууме и металле, а также джоулевых потерь за один шаг dt
    Energy calc_energy(int src_pos, int j_m, int pml_size, double sigma) const {
        Energy stats;
        int n = static_cast<int>(arr_E.size());

        // энергия в вакууме 
        for (int j = src_pos + 1; j < j_m; j++) {
            stats.W_vac += 0.5 * (eps0 * arr_E[j] * arr_E[j] + mu0 * arr_H[j] * arr_H[j]) * dx;
        }

        // энергия и джоулевы потери за один шаг dt внутри металла
        for (int j = j_m; j < n - pml_size; j++) {
            stats.W_metal += 0.5 * (eps * eps0 * arr_E[j] * arr_E[j] + mu0 * arr_H[j] * arr_H[j]) * dx;
            stats.step_heat += sigma * arr_E[j] * arr_E[j] * dx * dt;
        }

        return stats;
    }


    const std::vector<double>& E() const { return arr_E; }
    const std::vector<double>& H() const { return arr_H; }
    double dT() const { return dt; }
    const std::vector<double>& envelope() const { return max_E; }
};


#endif
