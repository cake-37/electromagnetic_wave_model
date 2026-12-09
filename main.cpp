#include <iostream>
#include "constants.h"
#include "Grid.h"
#include <fstream>
#include <cmath>

int main() {
    int n = 1000;
    int N = 70;
    int steps = 10000;
    double dx = c0 / N / f;
    Grid1D grid(n, 0.4, dx);

    const double delta = 30.0 * dx; // скин-слой
    double T = 1.0 / f;
    double omega = 2.0 * PI / T;
    const double sigma = 2.0 / (omega * mu0 * delta * delta);

    int pml_size = 40;          // толщина поглощающего слоя
    int src_pos = pml_size + 5; // позиция источника, чтобы он не был слишком близко к границе
    grid.pml(pml_size);

    // задаём материал с резкой границей от j_m до конца сетки n
    grid.material(j_m, n - pml_size, sigma);

    std::ofstream out("out.txt");
    double E0 = 40.0;

    int i = 0;
    double t = 0.0;
    
    //вычисление энергии в вакууме и в металле
    std::ofstream energy_out("energy.txt");
    double total_heat = 0.0;


    while (i < steps) {
        t += grid.dT();
        grid.update_H();
        grid.update_E();
        grid.add_soft_source(src_pos, E0 * (1.0 - std::exp(-std::pow(t / T, 2))) * std::sin(omega * t));
        if (i > steps - 200) {
            grid.calc_max_E();
        }

        double W_vac = 0.0;
        double W_metal = 0.0;
        double step_heat = 0.0;

        //вычисление энергии в вакууме
        for (int j = src_pos + 1; j < j_m; j++) {
            W_vac += 0.5 * (eps0 * grid.E()[j] * grid.E()[j] + mu0 * grid.H()[j] * grid.H()[j]) * dx;
        }

        //тепловые потери в металле
        for (int j = j_m; j < n - pml_size; j++) {
            W_metal += 0.5 * (eps * eps0 * grid.E()[j] * grid.E()[j] + mu0 * grid.H()[j] * grid.H()[j]) * dx;
            step_heat += sigma * grid.E()[j] * grid.E()[j] * dx * grid.dT();
        }
        total_heat += step_heat;

        if (i % 5 == 0) {
            for (int j = 0; j < n - 2; j++) {
                out << grid.E()[j] << ", " << grid.H()[j] << " ";
            }
            out << "\n";
            energy_out << t << " " << W_vac << " " << W_metal << " " << total_heat << " " << step_heat / (5 * grid.dT()) << "\n";
        }
        i++;
    }

    energy_out.close();
    out.close();
    //сравнение теоретического и численного значений скин-слоя
    double delta_num = grid.calc_skin_depth(j_m, pml_size, delta / dx);
    double error_pct = std::abs(delta_num - delta) / delta * 100.0;

    std::cout << "Teor. delta: " << delta << " m (" << delta / dx << " dx)\n";
    std::cout << "Num.  delta: " << delta_num << " m (" << delta_num / dx << " dx)\n";
    std::cout << "Error      : " << error_pct << " %\n";

    std::ofstream env_out("envelope.txt");
    for (int j = 0; j < n - 2; j++) {
        env_out << grid.envelope()[j] << "\n";
    }
    env_out.close();


    std::ofstream config("config.txt");
    config << N << "\n";
    config << n << "\n";
    config << f << "\n";
    config << c0 << "\n";
    config << j_m << "\n";
    config << delta << "\n";
    config << delta_num << "\n";
    config << n-pml_size << "\n";
    config.close();

    return 0;
}




