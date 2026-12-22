// Independent reference digits for the TPU port's extension check.
// Gauss-Legendre (AGM) with GMP mpf at extra precision, like pi_recover.cpp.
// g++ -O3 -std=c++17 ref_digits.cpp -lgmpxx -lgmp -o ref_digits
// ./ref_digits 11000 > pi-11000.txt   (prints 3. and the requested places,
// truncated, not rounded)
#include <gmpxx.h>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

int main(int argc, char **argv) {
    if (argc != 2) { std::cerr << "usage: ./ref_digits places\n"; return 1; }
    const unsigned long d = std::strtoul(argv[1], nullptr, 10);
    if (d < 10 || d > 20000000) { std::cerr << "places out of range\n"; return 1; }
    const unsigned long bits = std::ceil((d + 40) * std::log2(10.0)) + 256;
    mpf_set_default_prec(bits);
    mpf_class a = 1, b = sqrt(mpf_class(1) / 2), t = mpf_class(1) / 4;
    mpf_class p = 1;
    // Quadratic convergence: about 2^i correct digits after i steps.
    const unsigned long iterations = std::ceil(std::log2(double(d) + 40)) + 2;
    for (unsigned long i = 0; i < iterations; ++i) {
        mpf_class next = (a + b) / 2;
        mpf_class delta = a - next;
        t -= delta * delta * p;
        b = sqrt(a * b);
        a = next;
        p *= 2;
    }
    mpf_class sum = a + b;
    mpf_class pi = (sum * sum) / (4 * t);
    mpz_class scale;
    mpz_ui_pow_ui(scale.get_mpz_t(), 10, d);
    mpz_class digits(pi * mpf_class(scale));
    std::string s = digits.get_str();
    std::cout << s[0] << '.' << s.substr(1) << '\n';
    return 0;
}
