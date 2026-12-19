// Recovery A/B, C++ side: the same steps as rattle/src/main.rs.
// g++ -O3 -std=c++17 ab_cpp.cpp -lgmpxx -lgmp -o ab_cpp
// ./ab_cpp DIGITS_FILE STATE_OUT [REPEATS]
// recover() and split() are those of ../pi-recovery/pi_recover.cpp. Each timed run parses the
// digits, recovers the state and extends it by 10%. The recovered state goes to STATE_OUT, which
// must not exist, as four mpz_out_raw integers N, P, Q, T.
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using Int = mpz_class;
using Word = unsigned long;
static_assert(std::numeric_limits<Word>::digits >= 64);
constexpr Word cube(Word n) { return n * n * n; }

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
Block join(const Block &l,const Block &r) {
    return {l.p*r.p,l.q*r.q,l.total*r.q+l.p*r.total};
}

constexpr Word C = 262537412640768000UL;
constexpr Word A=13591409, B=545140134, G=4096;
struct Run { Word digits, m, terms, target_terms; };
constexpr Run cases[] = {{10000,573,707,778}, {100000,5740,7053,7759},
                         {1000000,57407,70516,77567}};

void check(bool ok, const char *why) { if(!ok) throw std::runtime_error(why); }
Int power(Word base, Word exp) { Int x; mpz_ui_pow_ui(x.get_mpz_t(),base,exp); return x; }
Int choose(Word n,Word k) { Int x; mpz_bin_uiui(x.get_mpz_t(),n,k); return x; }
Int floor_div(const Int& n, const Int& d) {
    Int x; mpz_fdiv_q(x.get_mpz_t(),n.get_mpz_t(),d.get_mpz_t()); return x;
}

Block recover(const Run &run,const std::string &digits) {
    const Word d=run.digits, m=run.m, n=run.terms;
    const Int a(digits,10), base=power(10,d), z=power(C,m);
    check(a>=3*base && a<4*base, "bad prefix");
    check(G*5000000*z < base, "insufficient known precision");
    const Int s=G*426880*z;
    const Int y=sqrt(10005*(s*s));
    const Int v=(y*base)/a;
    const Int M=choose(6*m,3*m)*choose(3*m,m)*choose(2*m,m);
    const Block r=split(m+1,n);
    const Int P=M*r.p, T=M*r.total;
    check(G*P*(A+B*n)<(C/1728)*r.q, "insufficient suffix");
    const Int estimate=v-floor_div(G*T,r.q);
    const Int U=(estimate+G/2)/G;
    check(abs(estimate-G*U)<5, "inconsistent digit prefix");
    return {P,z*r.q,U*r.q+T};
}

int main(int argc, char **argv) try {
    check(argc==3 || argc==4, "usage: ab_cpp DIGITS_FILE STATE_OUT [REPEATS]");
    const int repeats = argc==4 ? std::atoi(argv[3]) : 9;
    check(repeats>=1 && repeats<=1000, "REPEATS must be 1 to 1000");
    std::ifstream in(argv[1]);
    check(in.is_open(),"input unavailable");
    std::string input, part;
    while (in>>part) input+=part;
    check(!in.bad() && input.substr(0,2)=="3." && input.find_first_not_of("0123456789",2)==std::string::npos,
          "expected 3. followed by trusted digits");
    input.erase(1,1);
    const Run *run=nullptr;
    for (const Run &r:cases) if (input.size()==r.digits+1) run=&r;
    check(run!=nullptr, "use 10000, 100000 or 1000000 decimal places");
    std::vector<double> times;
    for (int i=0;i<=repeats;++i) {
        const auto start=std::chrono::steady_clock::now();
        const Block state=recover(*run,input);
        const Block extended=join(state,split(run->terms,run->target_terms));
        const double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
        check(extended.q>0, "empty extension");
        if (i>0) times.push_back(ms);
    }
    std::sort(times.begin(),times.end());
    const Block state=recover(*run,input);
    FILE *fp=std::fopen(argv[2],"wbx");
    check(fp!=nullptr,"could not create a new state file");
    const Int count=run->terms;
    const bool ok=mpz_out_raw(fp,count.get_mpz_t()) && mpz_out_raw(fp,state.p.get_mpz_t())
               && mpz_out_raw(fp,state.q.get_mpz_t()) && mpz_out_raw(fp,state.total.get_mpz_t());
    const int closed=std::fclose(fp);
    check(ok && !closed,"write failed, discard incomplete file");
    std::printf("%lu places: recover + 10%% extension, median of %d runs, %.3f ms\n",
                run->digits, repeats, times[times.size()/2]);
    return 0;
} catch(const std::exception &err) {
    std::cerr<<"ERROR: "<<err.what()<<'\n';
    return 1;
}
