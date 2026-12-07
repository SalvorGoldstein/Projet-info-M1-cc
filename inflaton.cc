#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <fstream>
#include <string>
#include <filesystem>


//############################ Constant definition ##################################
const double Mpl    = 1.0;
const double m      = 1.0;
const double Lambda = 0.05 * Mpl;
const double alpha  = 0.15;
//###################################################################################


//############################ Function definition ##################################
double Vphi(double phi){
    return 0.5 / alpha * m * m * Lambda * Lambda
         * (std::pow(1.0 + phi * phi / (Lambda * Lambda), alpha) - 1.0);
}

double dVphi(double phi){
    return m * m * phi * std::pow(1.0 + phi * phi / (Lambda * Lambda), alpha - 1.0);
}
//###################################################################################


//############################ Class definition ##################################
class Lattice {
private:
    int N;
    double dx;
    std::vector<double> a;
    std::vector<double> phi;
    std::vector<double> dphi;

    int idx(int i, int j, int k) const {
        return (((i + N) % N) * N + ((j + N) % N)) * N + ((k + N) % N);
    }

public:
    Lattice(int N_, double dx_, double a_ = 1.0) {
        N  = N_;
        dx = dx_;
        phi.resize(N * N * N, 0.0);
        dphi.resize(N * N * N, 0.0);
        a.resize(N * N * N, a_);
    }

    void initstate(double phi_i, double sigma, unsigned seed) {
        std::mt19937 gen(seed);
        std::normal_distribution<double> noise(0.0, sigma);
        for (auto& v : phi)  v = phi_i + noise(gen);
        for (auto& v : dphi) v = 0.0;
    }

    int size() const { return N; }
    void setvalue(int i, int j, int k, double value) { phi[idx(i, j, k)] = value; }
    double getvalue(int i, int j, int k) const       { return phi[idx(i, j, k)]; }
    double geta(int i, int j, int k) const           { return a[idx(i, j, k)]; }

    double laplacian(int i, int j, int k) const {
        double c = phi[idx(i, j, k)];
        double s = phi[idx(i+1, j, k)] + phi[idx(i-1, j, k)]
                 + phi[idx(i, j+1, k)] + phi[idx(i, j-1, k)]
                 + phi[idx(i, j, k+1)] + phi[idx(i, j, k-1)];
        return (s - 6.0 * c) / (dx * dx);
    }

    // (grad phi)^2 / a^2, average of forward and backward differences
    // (consistent with the 7-point laplacian)
    double grad2(int i, int j, int k) const {
        int c = idx(i, j, k);
        const int nb[6] = { idx(i+1, j, k), idx(i-1, j, k),
                            idx(i, j+1, k), idx(i, j-1, k),
                            idx(i, j, k+1), idx(i, j, k-1) };
        double sum = 0.0;
        for (int n : nb) sum += (phi[n] - phi[c]) * (phi[n] - phi[c]);
        return sum / (2.0 * dx * dx * a[c] * a[c]);
    }

    double rho(int i, int j, int k) const {
        int c = idx(i, j, k);
        return 0.5 * dphi[c] * dphi[c] + 0.5 * grad2(i, j, k) + Vphi(phi[c]);
    }

    friend double H(const Lattice& s, int i, int j, int k);
    friend void system(const Lattice& s, Lattice& d);
    friend void rk4(Lattice& s, double dt, void (*f)(const Lattice&, Lattice&));
};
//###################################################################################


//############################ Function definition ##################################
double H(const Lattice& s, int i, int j, int k){
    return std::sqrt(s.rho(i, j, k) / (3.0 * Mpl * Mpl));
}

void system(const Lattice& s, Lattice& d){
    for (int i = 0; i < s.N; ++i)
        for (int j = 0; j < s.N; ++j)
            for (int k = 0; k < s.N; ++k) {
                int c = s.idx(i, j, k);
                double h = H(s, i, j, k);
                d.phi[c]  = s.dphi[c];
                d.dphi[c] = -3.0 * h * s.dphi[c]
                          + s.laplacian(i, j, k) / (s.a[c] * s.a[c])
                          - dVphi(s.phi[c]);
                d.a[c]    = s.a[c] * h;
            }
}

void rk4(Lattice& s, double dt, void (*f)(const Lattice&, Lattice&)){
    Lattice k1 = s, k2 = s, k3 = s, k4 = s, tmp = s;
    const size_t n = s.phi.size();

    // out = s + h * k
    auto stage = [&](Lattice& out, const Lattice& k, double h) {
        for (size_t c = 0; c < n; ++c) {
            out.phi[c]  = s.phi[c]  + h * k.phi[c];
            out.dphi[c] = s.dphi[c] + h * k.dphi[c];
            out.a[c]    = s.a[c]    + h * k.a[c];
        }
    };

    f(s, k1);
    stage(tmp, k1, 0.5 * dt);
    f(tmp, k2);
    stage(tmp, k2, 0.5 * dt);
    f(tmp, k3);
    stage(tmp, k3, dt);
    f(tmp, k4);

    for (size_t c = 0; c < n; ++c) {
        s.phi[c]  += dt / 6.0 * (k1.phi[c]  + 2.0 * k2.phi[c]  + 2.0 * k3.phi[c]  + k4.phi[c]);
        s.dphi[c] += dt / 6.0 * (k1.dphi[c] + 2.0 * k2.dphi[c] + 2.0 * k3.dphi[c] + k4.dphi[c]);
        s.a[c]    += dt / 6.0 * (k1.a[c]    + 2.0 * k2.a[c]    + 2.0 * k3.a[c]    + k4.a[c]);
    }
}
//###################################################################################


int main(){
    const double dx = 0.25;
    const double dt = 0.2 * dx;
    const int size = 64;
    const int STEPS = 12000;
    Lattice inflaton(size, dx);
    inflaton.initstate(2.0 * Lambda, 0.1 * Lambda, 42);

    std::filesystem::create_directories("data");
    std::ofstream timefile("data/time.dat");

    for (int step = 0; step <= STEPS; ++step) {
        double t = step * dt;
        if (step % 100 == 0) {
            std::cout << "etapes: " << step << " sur " << STEPS << std::endl;
            std::ofstream phi("data/phi" + std::to_string(step) + ".dat");
            double Hsum = 0.0, asum = 0.0;
            for (int i = 0; i < size; ++i)
                for (int j = 0; j < size; ++j)
                    for (int k = 0; k < size; ++k) {
                        phi << i << " " << j << " " << k << " " << inflaton.getvalue(i, j, k)
                            << " " << inflaton.rho(i, j, k) << "\n";
                        Hsum += H(inflaton, i, j, k);
                        asum += inflaton.geta(i, j, k);
                    }
            const double V = static_cast<double>(size) * size * size;
            timefile << t << " " << Hsum / V << " " << asum / V << std::endl;
        }
        if (step < STEPS) rk4(inflaton, dt, system);
    }
}