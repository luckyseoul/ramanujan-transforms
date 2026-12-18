// Recover a reusable Chudnovsky state from trusted decimal digits of pi.
// g++ -std=c++17 -O3 -Wall -Wextra pi_recover.cpp -lgmpxx -lgmp -o pi_recover
// ./pi_recover pi.txt
// To export the state alone without summing the prefix for comparison:
// ./pi_recover pi.txt --save new-state.bin
// ./pi_recover --check-state new-state.bin
// The file must be new. The four GMP mpz_out_raw integers are N, P, Q, T.
// To append terms, use join({P,Q,T}, split(N,new_N)) within tested limits.
// The saved ratios are P/Q = M_(N-1)/C^(N-1) and T/Q = S_(N-1).
// State export assumes trusted digits. The rounding test cannot authenticate input.
// The input file contains 3. followed by 10000, 100000 or 1000000 decimal
// places. Newlines and spaces are allowed. For example, generate it using
// ./pi_comparison --digits 1000000 > pi.txt
// The program rebuilds an exact state, extends by 10%, and cross-checks
// against a from-scratch computation and Gauss-Legendre. No stored partial
// sums are used. This is a small-scale mathematical test with fixed limits,
// not a y-cruncher checkpoint decoder or record-scale software.
// Formula and split convention: https://www.craig-wood.com/nick/articles/pi-chudnovsky/
#include <cstdio>
#include <fstream>
#include <string>
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <utility>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using Real = mpf_class;
using Int = mpz_class;
using Word = unsigned long;
static_assert(std::numeric_limits<Word>::digits >= 64);
constexpr Word cube(Word n) { return n * n * n; }
static_assert(std::numeric_limits<Word>::max()/72 >= cube(126000));

// Adjacent exact partial sums combine associatively. Save the three integers
// before evaluating pi, so a later run can append terms to the right.
// Machine-word products here are safe only for the sizes in this example.
struct Block { Int p, q, total; };
Block split(Word lo, Word hi) {
    if (hi == lo + 1) {
        if (!lo) return {1, 1, 13591409UL};
        const Word p = (6*lo-5)*(2*lo-1)*(6*lo-1);
        const Word q = 10939058860032000UL;
        Int total = Int(p)*(13591409UL + 545140134UL*lo);
        if (lo%2) total = -total;
        return {p, Int(q)*cube(lo), std::move(total)};
    }
    const Word mid = (lo+hi)/2;
    const Block l = split(lo,mid), r = split(mid,hi);
    return {l.p*r.p, l.q*r.q, l.total*r.q + l.p*r.total};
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

// C = 640320^3.  M_k = (6k)! / ((3k)! k!^3).
// Define S_j = sum_{k=0}^j (-1)^k M_k (A+B k)/C^k, S_inf = K/pi,
// K = 426880 sqrt(10005).  Since M_k is a multinomial, U=C^m S_m
// is an integer. An exact block for [0,m+1) thus has (M_m, C^m, U).
// Multiplying all three entries by the same nonzero factor does not
// change either of the ratios or affect later binary-splitting merges.
constexpr Word C = 262537412640768000UL;
static_assert(C == 640320UL*640320UL*640320UL);
constexpr Word A=13591409, B=545140134, G=4096;
struct Run { Word digits, m, terms, target_terms; };
// m = floor((d-12)/log10 C), N = ceil((d+20)/log10(C/1728)).
// The precision inequalities are checked with integers during recovery.
constexpr Run cases[] = {{10000,573,707,778}, {100000,5740,7053,7759},
                         {1000000,57407,70516,77567}};

void check(bool ok, const char *why) {
    if(!ok) throw std::runtime_error(why);
}
Int power(Word base, Word exp) {
    Int x;
    mpz_ui_pow_ui(x.get_mpz_t(),base,exp);
    return x;
}
Int choose(Word n,Word k) {
    Int x;
    mpz_bin_uiui(x.get_mpz_t(),n,k);
    return x;
}
Int floor_div(const Int& n, const Int& d) {
    Int x;
    mpz_fdiv_q(x.get_mpz_t(),n.get_mpz_t(),d.get_mpz_t());
    return x;
}
Block join(const Block &l,const Block &r) {
    return {l.p*r.p,l.q*r.q,l.total*r.q+l.p*r.total};
}

Block recover(const Run &run,const std::string &digits) {
    const Word d=run.digits, m=run.m, n=run.terms;
    const Int a(digits,10), base=power(10,d), z=power(C,m);
    check(a>=3*base && a<4*base, "bad prefix");
    // Assume |pi-a/base| <= 1/base. Since K/9 < 5e6, replacing pi by
    // a/base moves G*z*S_inf by <1 under the following test.
    check(G*5000000*z < base, "insufficient known precision");
    // y = floor(G*z*K). Two floors and the input error give
    // |v-G*z*S_inf| < 3 since base/a <= 1/3.
    const Int s=G*426880*z;
    const Int y=sqrt(10005*(s*s));
    const Int v=(y*base)/a;
    const Int M=choose(6*m,3*m)*choose(3*m,m)*choose(2*m,m);
    const Block r=split(m+1,n);
    const Int P=M*r.p, T=M*r.total;
    // M_{k+1}/M_k < 1728. The alternating terms decrease even at k=0.
    // G*z*|S_inf-S_(n-1)| <= G*P*(A+B*n)*1728/(C*r.q) < 1.
    check(G*P*(A+B*n)<(C/1728)*r.q, "insufficient suffix");
    // T/r.q = z*(S_(n-1)-S_m). Round the resulting estimate of U.
    // Error in G*U is < 3+1+1 = 5, much less than half the grid G.
    const Int estimate=v-floor_div(G*T,r.q);
    const Int U=(estimate+G/2)/G;
    check(abs(estimate-G*U)<5, "inconsistent digit prefix");
    return {P,z*r.q,U*r.q+T};
}

Real evaluate(const Block &b) {
    return (426880*sqrt(Real(10005))*Real(b.q))/Real(b.total);
}
using Clock=std::chrono::steady_clock;
double ms(Clock::time_point start) {
    return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
}
void check_ratios(const Block &state, Word terms) {
    const Block direct=split(0,terms);
    check(state.q>0 && state.p*direct.q==direct.p*state.q
          && state.total*direct.q==direct.total*state.q, "recovered rational state mismatch");
}

// The four mpz_out_raw integers in this demo are positive. Bound the
// big-endian byte counts before allocating memory for the magnitudes.
void check_export(const char *path) {
    std::ifstream in(path,std::ios::binary);
    check(in.is_open(),"state unavailable");
    Int n;
    Block state;
    for (Int *out : {&n,&state.p,&state.q,&state.total}) {
        unsigned char header[4];
        check(bool(in.read(reinterpret_cast<char*>(header),4)),"missing state header");
        Word bytes=0;
        for (auto c : header) bytes=bytes*256+c;
        check(bytes>0 && bytes<=1024*1024, "invalid size for demo state");
        std::vector<char> data(bytes);
        check(bool(in.read(data.data(),bytes)) && data.front()!=0,"invalid state integer");
        mpz_import(out->get_mpz_t(),bytes,1,1,1,0,data.data());
    }
    check(in.peek()==std::char_traits<char>::eof() && !in.bad(),"trailing data or read error");
    for (const Run &run : cases) if (n==run.terms) {
        check_ratios(state,run.terms);
        check_ratios(join(state,split(run.terms,run.target_terms)),run.target_terms);
        std::cout<<"Verified both exact ratios at "<<n<<" terms and after extension to "
                 <<run.target_terms<<" terms.\n";
        return;
    }
    throw std::runtime_error("unknown state length");
}

void compare(const Run &run, const std::string &digits) {
    const Word n=run.terms, n2=run.target_terms, d=run.digits, d2=d+d/10;
    std::cout << d << " -> " << d2 << " places. Recovery sums "
              << n-1-run.m << " of " << n << " terms, extension adds " << n2-n << ".\n";
    // Recover the first state before computing anything for validation.
    const Block state=recover(run,digits);
    check_ratios(state,n);
    std::cout<<"Exact state verified by integer cross products.\n";
    const Word bits=std::ceil((d2+40)*std::log2(10.0));
    mpf_set_default_prec(bits+256);
    const Int scale=power(10,d2);
    const Int expected(Real(agm(22)*scale));
    mpf_set_default_prec(bits);
    const int repeats=9;
    const char *names[]={"Fresh direct", "Fresh then extend", "Recover then extend"};
    std::vector<double> build[3], times[3];
    // Rotate trial order, one warm-up each, input text in RAM. Recovery
    // includes decimal parsing, binomial products and all exact bounds.
    // Every trial includes the final square root and division. Decimal
    // output conversion, verification, and disk transfers are excluded.
    for (int i=-1;i<repeats;++i) for (int j=0;j<3;++j) {
        const int mode=(i+j+1)%3;
        auto start=Clock::now();
        Block b=mode==2 ? recover(run,digits) : split(0,mode==0?n2:n);
        const double built=ms(start);
        if(mode!=0) b=join(b,split(n,n2));
        const Real value=evaluate(b);
        const double end=ms(start);
        check(Int(Real(value*scale))==expected,"extended digits do not match AGM");
        if (i>=0) { build[mode].push_back(built); times[mode].push_back(end); }
    }
    double median[3];
    for(int mode=0;mode<3;++mode) {
        std::sort(build[mode].begin(),build[mode].end());
        std::sort(times[mode].begin(),times[mode].end());
        median[mode]=times[mode][repeats/2];
        std::cout<<names[mode]<<" total "<<median[mode]<<" ms";
        if(mode!=0) std::cout<<", of which original-length state "<<build[mode][repeats/2]<<" ms";
        std::cout<<".\n";
    }
    std::cout<<"All extended digits agree with higher precision AGM. Median of "
             <<repeats<<" runs, direct / recovered "<<median[0]/median[2]<<"x.\n";
}
int main(int argc, char **argv) try {
    if (argc==3 && std::string(argv[1])=="--check-state") {
        check_export(argv[2]);
        return 0;
    }
    const bool export_only = argc==4 && std::string(argv[2])=="--save";
    check(argc==2 || export_only,"usage: ./pi_recover pi.txt [--save new-state.bin] or ./pi_recover --check-state state.bin");
    std::ifstream in(argv[1]);
    check(in.is_open(),"input unavailable");
    std::string input, part;
    while (in>>part) input+=part;
    check(!in.bad() && input.substr(0,2)=="3." && input.find_first_not_of("0123456789",2)==std::string::npos,
          "expected 3. followed by trusted digits");
    input.erase(1,1);
    for(const Run &run:cases) if (input.size()==run.digits+1) {
        if (export_only) {
            const Block state=recover(run,input);
            FILE *fp=std::fopen(argv[3],"wbx");
            check(fp!=nullptr,"could not create a new state file");
            const Int count=run.terms;
            const bool ok=mpz_out_raw(fp,count.get_mpz_t()) && mpz_out_raw(fp,state.p.get_mpz_t())
                       && mpz_out_raw(fp,state.q.get_mpz_t()) && mpz_out_raw(fp,state.total.get_mpz_t());
            const int closed=std::fclose(fp);
            check(ok && !closed,"write failed, discard incomplete file");
            std::cout<<"Saved "<<run.terms<<"-term state from "<<run.digits<<" places.\n";
        } else compare(run,input);
        return 0;
    }
    throw std::runtime_error("use 10000, 100000 or 1000000 decimal places");
} catch(const std::exception &err) {
    std::cerr<<"ERROR: "<<err.what()<<'\n';
    return 1;
}

/* Timings before adding the optional standalone save path.
AMD EPYC 9V74 virtual CPU, GMP 6.3.0, GCC 14.2, one thread.
10000 -> 11000 places. Recovery sums 133 of 707 terms, extension adds 71.
Exact state verified by integer cross products.
Fresh direct total 0.748126 ms.
Fresh then extend total 0.755897 ms, of which original-length state 0.462005 ms.
Recover then extend total 0.767565 ms, of which original-length state 0.474454 ms.
All extended digits agree with higher precision AGM. Median of 9 runs, direct / recovered 0.974674x.
100000 -> 110000 places. Recovery sums 1312 of 7053 terms, extension adds 706.
Exact state verified by integer cross products.
Fresh direct total 20.2888 ms.
Fresh then extend total 22.9058 ms, of which original-length state 13.6142 ms.
Recover then extend total 19.2136 ms, of which original-length state 11.1154 ms.
All extended digits agree with higher precision AGM. Median of 9 runs, direct / recovered 1.05596x.
1000000 -> 1100000 places. Recovery sums 13108 of 70516 terms, extension adds 7051.
Exact state verified by integer cross products.
Fresh direct total 397.362 ms.
Fresh then extend total 428.106 ms, of which original-length state 293.398 ms.
Recover then extend total 317.311 ms, of which original-length state 200.265 ms.
All extended digits agree with higher precision AGM. Median of 9 runs, direct / recovered 1.25228x.
*/
