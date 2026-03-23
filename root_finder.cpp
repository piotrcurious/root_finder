#include <iostream>
#include <vector>
#include <complex>
#include <algorithm>

using namespace std;

typedef complex<double> Complex;

// Evaluate polynomial P(z) = coeffs[n]*z^n + ... + coeffs[1]*z + coeffs[0]
Complex eval_poly(const vector<double>& coeffs, Complex z) {
    Complex res(0, 0);
    Complex p(1, 0);
    for (double c : coeffs) {
        res += c * p;
        p *= z;
    }
    return res;
}

// Durand-Kerner method to find all roots of a polynomial
vector<Complex> find_roots(const vector<double>& coeffs) {
    int n = coeffs.size() - 1;
    vector<Complex> roots(n);

    // Initial guesses: use z_j = (0.4 + 0.9i)^j
    Complex z0(0.4, 0.9);
    Complex p(1, 0);
    for (int i = 0; i < n; ++i) {
        roots[i] = p;
        p *= z0;
    }

    double lead = coeffs.back();

    for (int iter = 0; iter < 1000; ++iter) {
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
        if (max_diff < 1e-12) break;
    }

    return roots;
}

int main() {
    // Example: x^6 + x^4 - 2x^2 - 3 = 0
    // Coefficients from low to high: -3, 0, -2, 0, 1, 0, 1
    vector<double> coeffs = {-3, 0, -2, 0, 1, 0, 1};

    cout << "Finding roots for x^6 + x^4 - 2x^2 - 3 = 0" << endl;
    vector<Complex> roots = find_roots(coeffs);

    for (int i = 0; i < roots.size(); ++i) {
        cout << "Root " << i + 1 << ": " << roots[i] << " , P(root) = " << eval_poly(coeffs, roots[i]) << endl;
    }

    return 0;
}
