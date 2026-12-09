#include <iostream>
#include "constants.h"
#include "Grid.h"
#include <fstream>
#include <cmath>
#include <complex>

int main() {
    int n = 1000;
    int N = 70;
    int steps = 10000;
    double dx = c0 / N / f;
    Grid1D grid(n, 0.4, dx);
    double E0 = 40.0;

    const double delta = 20.0 * dx; // скин-слой
    double T = 1.0 / f;
    double omega = 2.0 * PI / T;
    const double sigma = 2.0 / (omega * mu0 * delta * delta);

    int pml_size = 40;          // толщина поглощающего слоя
    int src_pos = pml_size + 5; // позиция источника, чтобы он не был слишком близко к границе
    grid.pml(pml_size);

    // задаём материал с резкой границей от j_m до конца сетки n
    grid.material(j_m, n - pml_size, sigma);

    std::ofstream out("out.txt");
    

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

        Energy energy = grid.calc_energy(src_pos, j_m, pml_size, sigma);
        total_heat += energy.step_heat;

        if (i % 5 == 0) {
            for (int j = 0; j < n - 2; j++) {
                out << grid.E()[j] << ", " << grid.H()[j] << " ";
            }
            out << "\n";
            energy_out << t << " " << energy.W_vac << " " << energy.W_metal << " " << total_heat << " " << energy.step_heat / (5 * grid.dT()) << "\n";
        }
        i++;
    }

    energy_out.close();
    out.close();
    //расчет численного коэффициента отражения |R|
    double R_num = grid.calc_reflection(src_pos, j_m);

    // теоретический расчет коэффициент отражения 
    std::complex<double> i_unit(0.0, 1.0);
    std::complex<double> eps_complex = 1.0 - i_unit * (sigma / (omega * eps0));
    std::complex<double> n_complex = std::sqrt(eps_complex);
    double R_th = std::abs((1.0 - n_complex) / (1.0 + n_complex));

    double R_err = std::abs(R_num - R_th) / R_th * 100.0;

    std::cout << "Theoretical |R|   : " << R_th << " (Power R^2: " << R_th * R_th * 100.0 << " %)\n";
    std::cout << "Numerical   |R|   : " << R_num << " (Power R^2: " << R_num * R_num * 100.0 << " %)\n";
    std::cout << "Error  : " << R_err << " %\n";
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
    config << E0 << "\n";
    config << pml_size << "\n";
    config << src_pos << "\n";
    config.close();

    return 0;
}




