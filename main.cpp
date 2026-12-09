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

    const double delta = 50.0 * dx; // скин-слой
    double T = 1.0 / f;
    double omega = 2.0 * PI / T;
    const double sigma = 2.0 / (omega * mu0 * delta * delta);

    int pml_size = 40;          // толщина поглощающего слоя
    int src_pos = pml_size + 5; // позиция источника, чтобы он не был слишком близко к границе
    grid.pml(pml_size);

    // задаём материал с резкой границей от j_m до конца сетки n
    grid.material(j_m, n - pml_size, sigma);

    std::ofstream out("out.txt");
    double E0 = 70.0;

    int i = 0;
    double t = 0.0;

    while (i < steps) {
        t += grid.dT();
        grid.update_H();
        grid.update_E();
        grid.add_soft_source(src_pos, E0 * (1.0 - std::exp(-std::pow(t / T, 2))) * std::sin(omega * t));


        if (i % 5 == 0) {
            for (int j = 0; j < n - 2; j++) {
                out << grid.E()[j] << ", " << grid.H()[j] << " ";
            }
            out << "\n";
        }
        i++;
    }

    std::ofstream config("config.txt");
    config << N << "\n";
    config << f << "\n";
    config << c0 << "\n";
    config << j_m << "\n";
    config.close();

    return 0;
}




