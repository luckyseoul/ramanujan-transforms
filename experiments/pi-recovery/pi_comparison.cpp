// Single-thread GMP comparison of Ramanujan's 1103 series, its quadratic
// transforms, and the Chudnovsky series. This is a local implementation.
// Build: g++ -std=c++17 -O3 -Wall -Wextra pi_comparison.cpp -lgmpxx -lgmp -o pi_comparison
// Run:   ./pi_comparison    (or ./pi_comparison --certify to skip timed trials)
// Print certified digits: ./pi_comparison --digits 1000000 > pi.txt
// The --digits option accepts 10000, 100000 or 1000000 decimal places.
// Needs GMP C++ bindings and a 64-bit unsigned long. Fixed targets up to 1M.
// Compare with https://github.com/luckyseoul/ramanujan-transforms/tree/e82720c01927494dedcc35fb4c38730b5234d40e
// Binary splitting formulas: https://www.numberworld.org/y-cruncher/internals/binary-splitting-library.html
// Times include setup, summation and inversion. Validation and formatting are
// excluded. Agreement with extra-precision AGM is a numerical cross-check.
// The count estimator is only for this test. A separate exact integer interval
// calculation checks the full truncation against Gauss-Legendre for each target.
// Its runtime is reported separately. In --digits mode, only the integer
// interval calculation and decimal conversion run.
#include <functional>
#include <utility>
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using Real = mpf_class;
using Int = mpz_class;
using Word = unsigned long;
static_assert(std::numeric_limits<Word>::digits >= 64);
constexpr Word denominator = 396UL * 396 * 396 * 396 / 8;
constexpr Word cube(Word n) { return n * n * n; }
static_assert(std::numeric_limits<Word>::max()/72 >= cube(126000));

// The common ratio of factorial factors is 8 * numerator(n) / n^3.
Word numerator(Word n) { return (4*n-3) * (2*n-1) * (4*n-1); }

// The shifted coefficient c = a + b*x/2 makes the update linear.
// At the seed, c = sqrt(58)/4 - 37*sqrt(2)/33 and t = sqrt(1-x).
// These expressions avoid a large division and a third square root.
Real transformed(Word terms, Word steps, bool c_only = false) {
    const Real root2 = sqrt(Real(2));
    const Real root29 = sqrt(Real(29));
    Real b = root2 * root29;
    Real c = b/4 - (37*root2)/33;
    Real t = (70*root2 + 13*b)/198;
    const Real inv_x0 = 19602*(9801+1820*root29);
    Real x = 0;
    for (Word i = 0; i < steps; ++i) {
        // Use 1/s = 4*(1+t)/x - 3 at the first step to avoid cancellation.
        // Later steps use (1+t)(1+3t) = 4(1+t)-3x for stability.
        Real s;
        if (i == 0) s = 1/(4*(1+t)*inv_x0-3);
        else {
            t = sqrt(1-x);
            s = x/(4*(1+t)-3*x);
        }
        c += (3*c - b) * s;
        if (c_only && i + 1 == steps) return 1/c;
        x = s*s;
        b *= 2;
    }
    const Real bx = b*x;
    const Real a = c - bx/2;
    if (terms == 1) return 1/a;

    // Sum f and n*f separately to avoid large coefficient products.
    const Real ratio = x*(1-x)/8;
    Real f = 3*ratio, sum = 1 + f, moment = f;
    for (Word n = 2; n < terms; ++n) {
        f *= ratio;
        f *= numerator(n);
        f /= cube(n);
        sum += f;
        moment += n*f;
    }
    return 1 / (a*sum + (b - 2*bx)*moment);
}


// Exact splits. Products involving denominator constants are GMP integers.
// At these sizes n is below 126000 for both series, so n^3 and both
// numerator polynomials fit into a 64-bit unsigned long.
struct Block { Int p, q, total; };
template<bool chud> Block split(Word lo, Word hi) {
    if (hi == lo + 1) {
        if (!lo) return {1, 1, chud ? 13591409UL : 1103UL};
        const Word p = chud ? (6*lo-5)*(2*lo-1)*(6*lo-1) : numerator(lo);
        const Word q = chud ? 10939058860032000UL : denominator;
        Int total = Int(p)*(chud ? 13591409UL + 545140134UL*lo : 1103UL + 26390UL*lo);
        if (chud && lo%2) total = -total;
        return {p, Int(q)*cube(lo), std::move(total)};
    }
    const Word mid = (lo+hi)/2;
    const Block l = split<chud>(lo,mid), r = split<chud>(mid,hi);
    return {l.p*r.p, l.q*r.q, l.total*r.q + l.p*r.total};
}
template<bool chud> Real binary(Word terms) {
    const Block all = split<chud>(0,terms);
    if (chud) return (426880 * sqrt(Real(10005)) * Real(all.q)) / Real(all.total);
    return 9801 * Real(all.q) / (2 * sqrt(Real(2)) * Real(all.total));
}

// Independent Gauss-Legendre check at extra precision.
Real agm(Word iterations) {
    Real a = 1, b = sqrt(Real(1)/2), t = Real(1)/4;
    for (Word i = 0, p = 1; i < iterations; ++i, p *= 2) {
        const Real next = (a+b)/2;
        const Real delta = a - next;
        t -= (delta*delta)*p;
        b = sqrt(a*b);
        a = next;
    }
    const Real sum = a+b;
    return (sum*sum)/(4*t);
}

// Division-free iteration. In exact arithmetic Y/X = sqrt(1-x),
// C = X*c/sqrt(58), where c = a + b*x/2 and b = 2^k sqrt(58).
// Then X' = (X + 3Y)/4, s = delta/X', X'^2 - Y'^2 = delta^2.
// The output 1/c is the shifted approximation, distinct from 1/a.
Real scaled(Word steps) {
    const Real root2 = sqrt(Real(2)), root29 = sqrt(Real(29));
    Real X = 198*root29, Y = root2*(377 + 70*root29), C = (X>>2) - 222;
    for (Word k=0; k<steps; ++k) {
        const Real delta = (X-Y)>>2;
        C -= delta<<k;
        X = Y + delta;
        if (k+1 < steps) Y = sqrt(Y*(X+delta));
    }
    return X/((root2*root29)*C);
}

// Integer interval certificate for the truncated digits, outside the time trials.
// At each step delta=(X-Y)/4>0. Since X'=Y+delta, Y'^2=Y(Y+2 delta),
// delta'=delta^2/[4(X'+Y')]<delta/4. Summing geometric bounds gives
// X-4 delta <= X_inf <= X and C-2^(k+1) delta <= C_inf <= C.
// Here X_inf>0 as the first lower bound is Y>0. The transformed identity
// gives pi=X_inf/(sqrt(58)*C_inf). Indeed x=1-(Y/X)^2 vanishes and
// 2^k x tends to zero, so all n>=1 terms and b*x/2 vanish in the limit.
// Equivalently the n>=1 tail is at most T_1/(1-z) by Lemma 3.
//
// All capital bounds below are scaled by Q. Using floor square roots and
// rounding each upper bound outward by one unit is safe even at equality.
Int certify(Word steps, Word bits, const Int &decimal_scale) {
    const Int Q = Int(1)<<bits;
    auto root = [&](Word n) -> Int { return sqrt(Int(n)<<(2*bits)); };
    const Int root2=root(2), root29=root(29), root58=root(58);
    Int xl=198*root29, xh=xl+198;
    Int yl=377*root2+70*root58, yh=yl+447;
    Int cl=(xl>>2)-222*Q, ch=(xh>>2)+1-222*Q;
    for (Word k=0; k<steps; ++k) {
        const Int dl = xl>yh ? Int((xl-yh)>>2) : Int(0);
        const Int dh = ((xh-yl)>>2)+1;
        cl -= dh<<k;
        ch -= dl<<k;
        const Int nxlo = (xl+3*yl)>>2, nxhi = ((xh+3*yh)>>2)+1;
        yl = sqrt((yl*(xl+yl))>>1);
        yh = sqrt((yh*(xh+yh))>>1)+1;
        xl=nxlo;
        xh=nxhi;
    }
    const Int dh=((xh-yl)>>2)+1;
    const Int xlo=xl-4*dh, clo=cl-(dh<<(steps+1));
    if (clo<=0 || xlo<=0 || dh<=0) throw std::runtime_error("interval too wide");
    const Int lower = ((xlo*decimal_scale)<<bits)/((root58+1)*ch);
    const Int upper = ((xh*decimal_scale)<<bits)/(root58*clo);
    if (lower!=upper) throw std::runtime_error("decimal boundary unresolved");
    return lower;
}

struct Method {
    std::string name;
    Word terms;
    std::function<Real()> compute;
    std::vector<double> times;
};

int main(int argc, char **argv) {
    const bool cert_only = argc == 2 && std::string(argv[1])=="--certify";
    if (argc==3 && std::string(argv[1])=="--digits") {
        const std::string requested=argv[2];
        for (Word d : {10000UL,100000UL,1000000UL}) {
            if (requested!=std::to_string(d)) continue;
            const Word steps = d==10000 ? 10 : d==100000 ? 14 : 17;
            const Word bits = std::ceil((d+40)*std::log2(10.0));
            Int scale;
            mpz_ui_pow_ui(scale.get_mpz_t(),10,d);
            std::string out = certify(steps,bits,scale).get_str();
            if (out.size()!=d+1) throw std::runtime_error("unexpected digit count");
            std::cout << out[0] << "." << out.substr(1) << '\n';
            return 0;
        }
    }
    if (!cert_only && argc!=1) {
        std::cerr << "Usage: ./pi_comparison [--certify | --digits {10000|100000|1000000}]\n";
        return 2;
    }
    using Clock = std::chrono::steady_clock;
    for (Word digits: {10000UL,100000UL,1000000UL}) {
        const Word bits = std::ceil((digits+40)*std::log2(10.0));
        const int runs = digits == 10000 ? 21 : digits == 100000 ? 9 : 5;
        mpf_set_default_prec(bits+256);
        const Word ref_iters = std::ceil(std::log2(digits)) + 1;
        Int scale;
        mpz_ui_pow_ui(scale.get_mpz_t(),10,digits);
        const Int expected(Real(agm(ref_iters)*scale));
        mpf_set_default_prec(bits);
        std::cout << digits << " decimal places, " << (cert_only ? std::string() : "median of "+std::to_string(runs)+" runs, ")
                  << mpf_get_default_prec() << " bits, GMP " << gmp_version << std::endl;
        std::vector<Method> methods;
        const Word cn = std::ceil((digits+1)/14.181647462725477);
        const Word rn = std::ceil((digits+1)/(4*std::log10(99.0)));
        methods.push_back({"Chudnovsky split",cn,[=]{return binary<true>(cn);},{}});
        methods.push_back({"Ramanujan split",rn,[=]{return binary<false>(rn);},{}});
        // Estimate -log10(z_k) without forming extremely small powers.
        // With D=4(1+sqrt(1-x))-3x, u=(x/D)^2 and z=4x(1-x),
        // z^2/z_next = 4 D^2 (1-x)^2/(1-u). Once x underflows, use D=8.
        double x = 1/(19602.0*(9801+1820*std::sqrt(29.0)));
        double rate = 4*std::log10(99.0);
        Word certificate_steps=0;
        for (Word k = 1; k <= 24; ++k) {
            const double D = 4*(1+std::sqrt(1-x))-3*x;
            const double u = (x/D)*(x/D);
            rate = 2*rate + std::log10(4*D*D*(1-x)*(1-x)/(1-u));
            x = u;
            const Word terms = std::ceil((digits+12)/rate);
            if (terms <= 16) {
                methods.push_back({"Transformed k="+std::to_string(k),terms,
                                    [=]{return transformed(terms,k);},{}});
            }
            if (terms == 1) {
                certificate_steps=k;
                methods.push_back({"Scaled 1/c k="+std::to_string(k),0,
                                    [=]{return scaled(k);},{}});
                break;
            }
        }
        const auto start_cert = Clock::now();
        const Int certified = certify(certificate_steps,bits,scale);
        const auto end_cert = Clock::now();
        if (certified!=expected) throw std::runtime_error("integer interval and AGM disagree");
        std::cout << "Interval check and AGM agree, k=" << certificate_steps
                  << ", certificate alone " << std::chrono::duration<double,std::milli>(end_cert-start_cert).count()
                  << " ms (single run). Last 12 decimal digits: " << std::setfill('0') << std::setw(12)
                  << Int(certified%1000000000000UL) << std::setfill(' ') << std::endl;
        if (cert_only) continue;
        // Warm each method, then rotate the order of methods between runs.
        for (int run = -1; run < runs; ++run) {
            for (size_t i=0; i<methods.size(); ++i) {
                Method &m = methods[(i+run+1)%methods.size()];
                auto start = Clock::now();
                const Real result = m.compute();
                auto end = Clock::now();
                if (Int(Real(result*scale)) != expected)
                    throw std::runtime_error(m.name+" disagrees with higher-precision AGM");
                if (run>=0) m.times.push_back(std::chrono::duration<double,std::milli>(end-start).count());
            }
        }
        for (Method &m : methods) {
            std::sort(m.times.begin(),m.times.end());
            std::cout << std::left << std::setw(22) << m.name << std::right
                      << std::setw(7) << (m.terms ? std::to_string(m.terms) : "-") << " terms " << std::setw(12)
                      << std::fixed << std::setprecision(4) << m.times[runs/2] << " ms  PASS\n";
        }
        std::cout.flush();
    }
}

/* Sample measurements on an AMD EPYC 9V74 VM with GCC 14.2.0, -O3.
The timing trials and certificates were run separately with the kernels above.

10000 decimal places, median of 21 runs, 33408 bits, GMP 6.3.0
Chudnovsky split          706 terms       0.5853 ms  PASS
Ramanujan split          1253 terms       0.9108 ms  PASS
Transformed k=6            16 terms       2.3597 ms  PASS
Transformed k=7             8 terms       2.1148 ms  PASS
Transformed k=8             4 terms       2.1964 ms  PASS
Transformed k=9             2 terms       2.2694 ms  PASS
Transformed k=10            1 terms       2.3705 ms  PASS
Scaled 1/c k=10             - terms       1.1966 ms  PASS
100000 decimal places, median of 9 runs, 332352 bits, GMP 6.3.0
Chudnovsky split         7052 terms      16.1356 ms  PASS
Ramanujan split         12528 terms      26.0550 ms  PASS
Transformed k=10           10 terms      71.4448 ms  PASS
Transformed k=11            5 terms      68.1958 ms  PASS
Transformed k=12            3 terms      71.8738 ms  PASS
Transformed k=13            2 terms      75.1913 ms  PASS
Transformed k=14            1 terms      77.4424 ms  PASS
Scaled 1/c k=14             - terms      42.3919 ms  PASS
1000000 decimal places, median of 5 runs, 3322112 bits, GMP 6.3.0
Chudnovsky split        70514 terms     350.9369 ms  PASS
Ramanujan split        125274 terms     580.2681 ms  PASS
Transformed k=13           12 terms    1355.3145 ms  PASS
Transformed k=14            6 terms    1457.5597 ms  PASS
Transformed k=15            3 terms    1439.1926 ms  PASS
Transformed k=16            2 terms    1526.9965 ms  PASS
Transformed k=17            1 terms    1619.8823 ms  PASS
Scaled 1/c k=17             - terms     852.2861 ms  PASS

Integer certificates for the same three targets, in order
Interval check and AGM agree, k=10, certificate alone 2.46698 ms (single run). Last 12 decimal digits: 655256375678
Interval check and AGM agree, k=14, certificate alone 91.254 ms (single run). Last 12 decimal digits: 655493624646
Interval check and AGM agree, k=17, certificate alone 1688.09 ms (single run). Last 12 decimal digits: 105779458151
*/
