#include <iostream>
#include <vector>
#include <complex>
#include <algorithm>
#include <cmath>
#include <iomanip>

using namespace std;

typedef complex<double> Complex;

// Evaluate polynomial P(z) = coeffs[n]*z^n + ... + coeffs[1]*z + coeffs[0]
Complex eval_poly(const vector<Complex>& coeffs, Complex z) {
    Complex res(0, 0);
    Complex p(1, 0);
    for (const auto& c : coeffs) {
        res += c * p;
        p *= z;
    }
    return res;
}

// Durand-Kerner method for finding all roots of a polynomial with complex coefficients
vector<Complex> find_roots(const vector<Complex>& coeffs) {
    int n = coeffs.size() - 1;
    if (n <= 0) return {};

    vector<Complex> roots(n);

    // Initial guesses using a variation of Aberth's method
    // roots are placed on a circle in the complex plane
    double radius = 1.0 + abs(*max_element(coeffs.begin(), coeffs.end(), [](Complex a, Complex b) {
        return abs(a) < abs(b);
    })) / abs(coeffs.back());

    for (int i = 0; i < n; ++i) {
        double theta = 2.0 * M_PI * i / n + 0.5; // Offset to avoid symmetry
        roots[i] = polar(radius, theta);
    }

    Complex lead = coeffs.back();

    for (int iter = 0; iter < 2000; ++iter) {
        vector<Complex> next_roots = roots;
        double max_diff = 0;

        for (int i = 0; i < n; ++i) {
            Complex p_z = eval_poly(coeffs, roots[i]);
            Complex denom = lead;
            for (int j = 0; j < n; ++j) {
                if (i != j) {
                    denom *= (roots[i] - roots[j]);
                }
            }
            Complex delta = p_z / denom;
            next_roots[i] = roots[i] - delta;
            max_diff = max(max_diff, abs(delta));
        }
        roots = next_roots;
        if (max_diff < 1e-14) break;
    }

    return roots;
}

int main() {
    // Example: P(x) = (x - (1+i))(x - (1-i))(x - 2) = (x^2 - 2x + 2)(x - 2) = x^3 - 4x^2 + 6x - 4
    // Coefficients (low to high): -4, 6, -4, 1
    vector<Complex> coeffs = {Complex(-4, 0), Complex(6, 0), Complex(-4, 0), Complex(1, 0)};

    cout << fixed << setprecision(10);
    cout << "Finding roots for x^3 - 4x^2 + 6x - 4 = 0" << endl;
    cout << "Expected roots: (1, 1), (1, -1), (2, 0)" << endl << endl;

    vector<Complex> roots = find_roots(coeffs);

    for (int i = 0; i < (int)roots.size(); ++i) {
        cout << "Root " << i + 1 << ": " << roots[i] << endl;
        cout << "  P(root) = " << eval_poly(coeffs, roots[i]) << endl;
    }

    return 0;
}
