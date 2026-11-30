#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <fstream>
#include <string>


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
    double a;
    std::vector<double> phi;
    std::vector<double> dphi;

    int idx(int i, int j, int k) const {
        return (((i + N) % N) * N + ((j + N) % N)) * N + ((k + N) % N);
    }

public:
    Lattice(int N_, double dx_) {
        N  = N_;
        dx = dx_;
        a  = 1.0;
        phi.resize(N * N * N, 0.0);
        dphi.resize(N * N * N, 0.0);
    }

    void initstate(double phi_i, double sigma, unsigned seed) {
        std::mt19937 gen(seed);
        std::normal_distribution<double> noise(0.0, sigma);
        for (auto& v : phi)  v = phi_i + noise(gen);
        for (auto& v : dphi) v = 0.0;
        a = 1.0;
    }

    void setvalue(int i, int j, int k, double value) { phi[idx(i, j, k)] = value; }
    double getvalue(int i, int j, int k) const       { return phi[idx(i, j, k)]; }
    double geta() const                              { return a; }   // added: scale factor, written to time.dat

    double laplacian(int i, int j, int k) const {
        double c = phi[idx(i, j, k)];
        double s = phi[idx(i+1, j, k)] + phi[idx(i-1, j, k)]
                 + phi[idx(i, j+1, k)] + phi[idx(i, j-1, k)]
                 + phi[idx(i, j, k+1)] + phi[idx(i, j, k-1)];
        return (s - 6.0 * c) / (dx * dx);
    }

    double grad2(int i, int j, int k) const {
        double gx = (phi[idx(i+1, j, k)] - phi[idx(i-1, j, k)]) / (2.0 * dx);
        double gy = (phi[idx(i, j+1, k)] - phi[idx(i, j-1, k)]) / (2.0 * dx);
        double gz = (phi[idx(i, j, k+1)] - phi[idx(i, j, k-1)]) / (2.0 * dx);
        return gx * gx + gy * gy + gz * gz;
    }

    // added: energy density at one site, paper Eq. (4), written to the data files
    double rho(int i, int j, int k) const {
        int c = idx(i, j, k);
        return 0.5 * dphi[c] * dphi[c] + 0.5 * grad2(i, j, k) + Vphi(phi[c]);
    }

    friend double H(const Lattice& s);
    friend void system(const Lattice& s, Lattice& d);
    friend void rk4(Lattice& s, double dt, void (*f)(const Lattice&, Lattice&));
};
//###################################################################################


//############################ Function definition ##################################
double H(const Lattice& s){
    double sum = 0.0;
    for (int i = 0; i < s.N; ++i)
        for (int j = 0; j < s.N; ++j)
            for (int k = 0; k < s.N; ++k) {
                int c = s.idx(i, j, k);
                sum += 0.5 * s.dphi[c] * s.dphi[c]
                     + 0.5 * s.grad2(i, j, k)
                     + Vphi(s.phi[c]);
            }
    return std::sqrt(sum / (double(s.N) * s.N * s.N) / (3.0 * Mpl * Mpl));
}

void system(const Lattice& s, Lattice& d){
    double Hnow = H(s);
    for (int i = 0; i < s.N; ++i)
        for (int j = 0; j < s.N; ++j)
            for (int k = 0; k < s.N; ++k) {
                int c = s.idx(i, j, k);
                d.phi[c] = -3.0 * Hnow * s.dphi[c] + s.laplacian(i, j, k) / (s.a * s.a) - dVphi(s.phi[c]);
            }
    d.a = s.a * Hnow;
}

void rk4(Lattice& s, double dt, void (*f)(const Lattice&, Lattice&)){ //made with claude I refuse to tauch this or to think about this.
    Lattice k1(s.N, s.dx), k2(s.N, s.dx), k3(s.N, s.dx), k4(s.N, s.dx);
    Lattice t2(s.N, s.dx), t3(s.N, s.dx), t4(s.N, s.dx);
    size_t n = s.phi.size();

    f(s, k1);
    for (size_t c = 0; c < n; ++c) {
        t2.phi[c]  = s.phi[c]  + 0.5 * dt * s.dphi[c];
        t2.dphi[c] = s.dphi[c] + 0.5 * dt * k1.phi[c];
    }
    t2.a = s.a + 0.5 * dt * k1.a;

    f(t2, k2);
    for (size_t c = 0; c < n; ++c) {
        t3.phi[c]  = s.phi[c]  + 0.5 * dt * t2.dphi[c];
        t3.dphi[c] = s.dphi[c] + 0.5 * dt * k2.phi[c];
    }
    t3.a = s.a + 0.5 * dt * k2.a;

    f(t3, k3);
    for (size_t c = 0; c < n; ++c) {
        t4.phi[c]  = s.phi[c]  + dt * t3.dphi[c];
        t4.dphi[c] = s.dphi[c] + dt * k3.phi[c];
    }
    t4.a = s.a + dt * k3.a;

    f(t4, k4);
    for (size_t c = 0; c < n; ++c) {
        s.phi[c]  += dt / 6.0 * (s.dphi[c] + 2.0 * t2.dphi[c] + 2.0 * t3.dphi[c] + t4.dphi[c]);
        s.dphi[c] += dt / 6.0 * (k1.phi[c] + 2.0 * k2.phi[c] + 2.0 * k3.phi[c] + k4.phi[c]);
    }
    s.a += dt / 6.0 * (k1.a + 2.0 * k2.a + 2.0 * k3.a + k4.a);
}
//###################################################################################


int main(){
    const double dx = 0.25;
    const double dt = 0.2 * dx;
    const int size = 64;
    double t = 300.0;
    int STEPS = 12000 ;
    Lattice inflaton(size, dx);
    inflaton.initstate(2.0 * Lambda, 0.1 * Lambda, 42);

    std::ofstream timefile("data/time.dat");

    for (int step = 0; step <= STEPS; ++step) {
        if (step % 100 == 0)                                                       // changed: print only when saving (was every step, with endl)
            std::cout << "etapes: " << step << " sur " << STEPS << "\n";
        t = step * dt;
        if (step % 100 == 0) {
            std::ofstream phi("data/phi" + std::to_string(step) + ".dat");
            for (int i = 0; i < size; ++i)
                for (int j = 0; j < size; ++j)
                    for (int k = 0; k < size; ++k)
                        phi << i << " " << j << " " << k << " " << inflaton.getvalue(i, j, k)
                            << " " << inflaton.rho(i, j, k) << "\n";              // changed: 5th column = rho, "\n" instead of endl
            phi.close();
            timefile << t << " " << H(inflaton) << " " << inflaton.geta() << "\n"; // changed: 3rd column = a, "\n" instead of endl
        }
        rk4(inflaton, dt, system);
    }
    timefile.close();
}