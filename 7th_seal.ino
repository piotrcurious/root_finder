/*
 * "The 7th Seal" Septic Solver
 *
 * This sketch implements a 2D Newton-Raphson method to solve the septic equation:
 * x^7 + px + q = 0
 *
 * We represent the root as x = a + b*zeta, where zeta = exp(2*pi*i / 7).
 * By treating a and b as real parameters, we solve the complex equation
 * f(a, b) = (a + b*zeta)^7 + p(a + b*zeta) + q = 0
 * for its real and imaginary parts.
 */

#include <math.h>

#ifndef ARDUINO
#include <iostream>
struct {
    void begin(int b) {}
    void print(const char* s) { std::cout << s; }
    void print(double d, int p) { std::cout << d; }
    void println(const char* s) { std::cout << s << std::endl; }
    operator bool() { return true; }
} Serial;
#define M_PI 3.14159265358979323846
#endif

struct Complex {
    double r, i;
    Complex(double r = 0, double i = 0) : r(r), i(i) {}

    Complex operator+(const Complex& o) const { return Complex(r + o.r, i + o.i); }
    Complex operator-(const Complex& o) const { return Complex(r - o.r, i - o.i); }
    Complex operator*(const Complex& o) const { return Complex(r * o.r - i * o.i, r * o.i + i * o.r); }
    Complex operator*(double s) const { return Complex(r * s, i * s); }
};

Complex power(Complex base, int exp_val) {
    Complex res(1, 0);
    for (int i = 0; i < exp_val; i++) res = res * base;
    return res;
}

void solve_septic(double p_val, double q_val) {
    const double zeta_r = cos(2.0 * M_PI / 7.0);
    const double zeta_i = sin(2.0 * M_PI / 7.0);
    const Complex zeta(zeta_r, zeta_i);

    // Initial guess for a and b
    double a = 1.0;
    double b = 0.5;

    for (int iter = 0; iter < 100; iter++) {
        Complex z = Complex(a, 0) + zeta * b;
        Complex f_z = power(z, 7) + z * p_val + Complex(q_val, 0);

        if (sqrt(f_z.r * f_z.r + f_z.i * f_z.i) < 1e-12) break;

        Complex df_dz = power(z, 6) * 7.0 + Complex(p_val, 0);

        // Jacobian matrix J = [ Re(df/da) Re(df/db) ]
        //                    [ Im(df/da) Im(df/db) ]
        // df/da = df/dz * dz/da = df/dz * 1
        // df/db = df/dz * dz/db = df/dz * zeta

        double j11 = df_dz.r;
        double j21 = df_dz.i;

        Complex df_db = df_dz * zeta;
        double j12 = df_db.r;
        double j22 = df_db.i;

        double det = j11 * j22 - j12 * j21;
        if (fabs(det) < 1e-15) break;

        double da = (f_z.r * j22 - f_z.i * j12) / det;
        double db = (j11 * f_z.i - j21 * f_z.r) / det;

        a -= da;
        b -= db;
    }

    Complex root = Complex(a, 0) + zeta * b;
    Serial.print("Root found: ");
    Serial.print(root.r, 10);
    Serial.print(" + ");
    Serial.print(root.i, 10);
    Serial.println("i");
}

void setup() {
    Serial.begin(9600);
    if (!Serial) return;

    Serial.println("Solving x^7 - x - 1 = 0");
    solve_septic(-1.0, -1.0);
}

void loop() {
    // Nothing to do here
}

#ifndef ARDUINO
int main() {
    setup();
    return 0;
}
#endif
