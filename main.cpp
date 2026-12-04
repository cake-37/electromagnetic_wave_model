#include <iostream>
#include "constants.h"
#include "Grid.h"
#include <fstream>
#include <cmath>

int main() {
    int n = 800;
    int N = 400;
    int steps = 1000;
    double dx = c0/N/f;
    Grid1D grid(n, 0.4, dx);
    const double delta = 5.0 * dx; //скин-слой
    const double sigma = 1.127;
    grid.material(j_m, n, sigma);
    std::ofstream out("out.txt");
    double T = 1/f;
    double E0 = 1;
    double omega = 2*PI/T;

    int i = 0;
    double t = 0;

    while(i < steps){
        t += grid.dT();
        grid.start(E0*(1.0 - std::exp(-std::pow(t / T, 2)))*std::sin(omega*t)); //экспоненциальный рост при включении
        grid.update_H();
        grid.update_E();
        if (i % 5 == 0) {
            for (int j = 0; j < n-2; j++) {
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



