// Recovery A/B, Rattle side: the same steps as ../../ab_cpp.cpp, with GMP for the big integers.
//
// This file is plain Rust, so rustc can build it too, and it is in Rattle's Rust dialect because its
// name ends in .rs. Overflow and bad indices panic. GMP's functions are declared below; their link
// names are GMP's exported symbols, since mpz_* are macros in gmp.h. The program calls foreign code,
// so Rattle builds it with `proved = False`, and no theorem covers this executable.
//
// Usage: pi_recover_ab DIGITS_FILE STATE_OUT [REPEATS]
// DIGITS_FILE holds "3." and then 10000, 100000 or 1000000 decimal places.
// STATE_OUT must not exist. It receives N, P, Q, T in GMP's mpz_out_raw format, as
// ../pi-recovery/pi_recover --check-state reads.

use std::time::Instant;

#[repr(C)]
struct MpzRaw {
    alloc: i32,
    size: i32,
    d: *mut u64,
}

unsafe extern "C" {
    #[link_name = "__gmpz_init"]
    fn mpz_init(x: *mut MpzRaw);
    #[link_name = "__gmpz_clear"]
    fn mpz_clear(x: *mut MpzRaw);
    #[link_name = "__gmpz_set_ui"]
    fn mpz_set_ui(r: *mut MpzRaw, v: u64);
    #[link_name = "__gmpz_set_str"]
    fn mpz_set_str(r: *mut MpzRaw, s: *const u8, base: i32) -> i32;
    #[link_name = "__gmpz_add"]
    fn mpz_add(r: *mut MpzRaw, a: *const MpzRaw, b: *const MpzRaw);
    #[link_name = "__gmpz_add_ui"]
    fn mpz_add_ui(r: *mut MpzRaw, a: *const MpzRaw, b: u64);
    #[link_name = "__gmpz_sub"]
    fn mpz_sub(r: *mut MpzRaw, a: *const MpzRaw, b: *const MpzRaw);
    #[link_name = "__gmpz_mul"]
    fn mpz_mul(r: *mut MpzRaw, a: *const MpzRaw, b: *const MpzRaw);
    #[link_name = "__gmpz_mul_ui"]
    fn mpz_mul_ui(r: *mut MpzRaw, a: *const MpzRaw, b: u64);
    #[link_name = "__gmpz_ui_pow_ui"]
    fn mpz_ui_pow_ui(r: *mut MpzRaw, base: u64, exp: u64);
    #[link_name = "__gmpz_bin_uiui"]
    fn mpz_bin_uiui(r: *mut MpzRaw, n: u64, k: u64);
    #[link_name = "__gmpz_sqrt"]
    fn mpz_sqrt(r: *mut MpzRaw, a: *const MpzRaw);
    #[link_name = "__gmpz_tdiv_q"]
    fn mpz_tdiv_q(r: *mut MpzRaw, n: *const MpzRaw, d: *const MpzRaw);
    #[link_name = "__gmpz_fdiv_q"]
    fn mpz_fdiv_q(r: *mut MpzRaw, n: *const MpzRaw, d: *const MpzRaw);
    #[link_name = "__gmpz_cmp"]
    fn mpz_cmp(a: *const MpzRaw, b: *const MpzRaw) -> i32;
    #[link_name = "__gmpz_cmpabs_ui"]
    fn mpz_cmpabs_ui(a: *const MpzRaw, b: u64) -> i32;
    #[link_name = "__gmpz_sizeinbase"]
    fn mpz_sizeinbase(a: *const MpzRaw, base: i32) -> usize;
    #[link_name = "__gmpz_export"]
    fn mpz_export(out: *mut u8, count: *mut usize, order: i32, size: usize, endian: i32,
                  nails: usize, a: *const MpzRaw) -> *mut u8;
}

// One GMP integer. GMP keeps no pointer to the struct itself, so moving it is safe.
struct Int {
    z: MpzRaw,
}

impl Drop for Int {
    fn drop(&mut self) {
        unsafe { mpz_clear(&mut self.z) }
    }
}

impl Int {
    fn new() -> Int {
        let mut z = MpzRaw { alloc: 0, size: 0, d: std::ptr::null_mut() };
        unsafe { mpz_init(&mut z) };
        Int { z }
    }
    fn ui(v: u64) -> Int {
        let mut x = Int::new();
        unsafe { mpz_set_ui(&mut x.z, v) };
        x
    }
    fn pow(base: u64, exp: u64) -> Int {
        let mut x = Int::new();
        unsafe { mpz_ui_pow_ui(&mut x.z, base, exp) };
        x
    }
    fn choose(n: u64, k: u64) -> Int {
        let mut x = Int::new();
        unsafe { mpz_bin_uiui(&mut x.z, n, k) };
        x
    }
    fn decimal(text: &[u8]) -> Int {
        let mut owned: Vec<u8> = Vec::new();
        for &c in text {
            owned.push(c);
        }
        owned.push(0);
        let mut x = Int::new();
        let status = unsafe { mpz_set_str(&mut x.z, owned.as_ptr(), 10) };
        check(status == 0, "bad decimal digits");
        x
    }
    fn add(&self, o: &Int) -> Int {
        let mut x = Int::new();
        unsafe { mpz_add(&mut x.z, &self.z, &o.z) };
        x
    }
    fn add_ui(&self, o: u64) -> Int {
        let mut x = Int::new();
        unsafe { mpz_add_ui(&mut x.z, &self.z, o) };
        x
    }
    fn sub(&self, o: &Int) -> Int {
        let mut x = Int::new();
        unsafe { mpz_sub(&mut x.z, &self.z, &o.z) };
        x
    }
    fn mul(&self, o: &Int) -> Int {
        let mut x = Int::new();
        unsafe { mpz_mul(&mut x.z, &self.z, &o.z) };
        x
    }
    fn mul_ui(&self, o: u64) -> Int {
        let mut x = Int::new();
        unsafe { mpz_mul_ui(&mut x.z, &self.z, o) };
        x
    }
    fn neg(&self) -> Int {
        Int::new().sub(self)
    }
    fn sqrt(&self) -> Int {
        let mut x = Int::new();
        unsafe { mpz_sqrt(&mut x.z, &self.z) };
        x
    }
    // Truncating quotient, as C++'s operator/ on mpz_class.
    fn tdiv(&self, o: &Int) -> Int {
        let mut x = Int::new();
        unsafe { mpz_tdiv_q(&mut x.z, &self.z, &o.z) };
        x
    }
    fn fdiv(&self, o: &Int) -> Int {
        let mut x = Int::new();
        unsafe { mpz_fdiv_q(&mut x.z, &self.z, &o.z) };
        x
    }
    fn lt(&self, o: &Int) -> bool {
        unsafe { mpz_cmp(&self.z, &o.z) < 0 }
    }
    fn ge(&self, o: &Int) -> bool {
        unsafe { mpz_cmp(&self.z, &o.z) >= 0 }
    }
    fn abs_lt_ui(&self, o: u64) -> bool {
        unsafe { mpz_cmpabs_ui(&self.z, o) < 0 }
    }
    // The big-endian magnitude, with no leading zero byte. Zero gives an empty vector.
    fn magnitude(&self) -> Vec<u8> {
        if self.z.size == 0 {
            return Vec::new();
        }
        let bytes = unsafe { (mpz_sizeinbase(&self.z, 2) + 7) / 8 };
        let mut out: Vec<u8> = vec![0u8; bytes];
        let mut count: usize = 0;
        unsafe { mpz_export(out.as_mut_ptr(), &mut count, 1, 1, 1, 0, &self.z) };
        check(count == bytes, "export size mismatch");
        out
    }
}

fn check(ok: bool, why: &str) {
    if !ok {
        eprintln!("ERROR: {}", why);
        std::process::exit(1);
    }
}

struct Block {
    p: Int,
    q: Int,
    total: Int,
}

const C: u64 = 262537412640768000;
const A: u64 = 13591409;
const B: u64 = 545140134;
const G: u64 = 4096;
const Q1: u64 = 10939058860032000; // C / 24

// Binary splitting with the convention of ../pi-recovery/pi_recover.cpp.
// The machine-word leaf products are safe for lo <= 126000, the limit of these tests.
fn split(lo: u64, hi: u64) -> Block {
    if hi == lo + 1 {
        if lo == 0 {
            return Block { p: Int::ui(1), q: Int::ui(1), total: Int::ui(A) };
        }
        let p = (6 * lo - 5) * (2 * lo - 1) * (6 * lo - 1);
        let mut total = Int::ui(p).mul_ui(A + B * lo);
        if lo % 2 == 1 {
            total = total.neg();
        }
        return Block { p: Int::ui(p), q: Int::ui(Q1).mul_ui(lo * lo * lo), total };
    }
    let mid = (lo + hi) / 2;
    let l = split(lo, mid);
    let r = split(mid, hi);
    join(&l, &r)
}

fn join(l: &Block, r: &Block) -> Block {
    Block { p: l.p.mul(&r.p), q: l.q.mul(&r.q), total: l.total.mul(&r.q).add(&l.p.mul(&r.total)) }
}

struct Run {
    digits: u64,
    m: u64,
    terms: u64,
    target_terms: u64,
}

const CASES: [Run; 3] = [
    Run { digits: 10000, m: 573, terms: 707, target_terms: 778 },
    Run { digits: 100000, m: 5740, terms: 7053, target_terms: 7759 },
    Run { digits: 1000000, m: 57407, terms: 70516, target_terms: 77567 },
];

// The steps and tests of recover() in ../pi-recovery/pi_recover.cpp, in the same order.
fn recover(run: &Run, digits: &[u8]) -> Block {
    let (d, m, n) = (run.digits, run.m, run.terms);
    let a = Int::decimal(digits);
    let base = Int::pow(10, d);
    let z = Int::pow(C, m);
    check(a.ge(&base.mul_ui(3)) && a.lt(&base.mul_ui(4)), "bad prefix");
    check(z.mul_ui(G * 5000000).lt(&base), "insufficient known precision");
    let s = z.mul_ui(G * 426880);
    let y = s.mul(&s).mul_ui(10005).sqrt();
    let v = y.mul(&base).tdiv(&a);
    let mm = Int::choose(6 * m, 3 * m).mul(&Int::choose(3 * m, m)).mul(&Int::choose(2 * m, m));
    let r = split(m + 1, n);
    let p = mm.mul(&r.p);
    let t = mm.mul(&r.total);
    check(p.mul_ui(G).mul_ui(A + B * n).lt(&r.q.mul_ui(C / 1728)), "insufficient suffix");
    let estimate = v.sub(&t.mul_ui(G).fdiv(&r.q));
    let u = estimate.add_ui(G / 2).tdiv(&Int::ui(G));
    check(estimate.sub(&u.mul_ui(G)).abs_lt_ui(5), "inconsistent digit prefix");
    Block { q: z.mul(&r.q), total: u.mul(&r.q).add(&t), p }
}

fn push_raw(out: &mut Vec<u8>, x: &Int) {
    let bytes = x.magnitude();
    check(x.z.size > 0 && bytes.len() < (1usize << 31), "state integers must be positive");
    let len = bytes.len() as u32;
    out.push((len >> 24) as u8);
    out.push((len >> 16) as u8);
    out.push((len >> 8) as u8);
    out.push(len as u8);
    for b in bytes {
        out.push(b);
    }
}

fn median(times: &mut Vec<f64>) -> f64 {
    // Insertion sort keeps to operators that both compilers support.
    let n = times.len();
    for i in 1..n {
        let mut j = i;
        while j > 0 && times[j] < times[j - 1] {
            times.swap(j, j - 1);
            j -= 1;
        }
    }
    times[n / 2]
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    check(args.len() == 3 || args.len() == 4, "usage: pi_recover_ab DIGITS_FILE STATE_OUT [REPEATS]");
    let repeats: usize = if args.len() == 4 {
        match args[3].parse::<usize>() {
            Ok(r) => r,
            Err(_) => 0,
        }
    } else {
        9
    };
    check(repeats >= 1 && repeats <= 1000, "REPEATS must be 1 to 1000");
    let text = match std::fs::read_to_string(&args[1]) {
        Ok(t) => t,
        Err(_) => {
            check(false, "input unavailable");
            String::new()
        }
    };
    // Keep the digits, drop whitespace, and check the "3." prefix as pi_recover does.
    let mut digits: Vec<u8> = Vec::new();
    let raw = text.as_bytes();
    let mut seen_point = false;
    for &c in raw {
        if c == b' ' || c == b'\n' || c == b'\r' || c == b'\t' {
            continue;
        }
        if digits.len() == 1 && !seen_point {
            check(c == b'.', "expected 3. followed by trusted digits");
            seen_point = true;
            continue;
        }
        check(c >= b'0' && c <= b'9', "expected 3. followed by trusted digits");
        digits.push(c);
    }
    check(seen_point && digits.len() >= 1 && digits[0] == b'3', "expected 3. followed by trusted digits");
    let mut chosen: Option<&Run> = None;
    for run in CASES.iter() {
        if digits.len() as u64 == run.digits + 1 {
            chosen = Some(run);
        }
    }
    let run = match chosen {
        Some(r) => r,
        None => {
            check(false, "use 10000, 100000 or 1000000 decimal places");
            &CASES[0]
        }
    };
    // One warm-up, then the timed runs. Each run parses the digits, recovers the state and
    // extends it by 10% (the extension's split and join), as ab_cpp does.
    let mut times: Vec<f64> = Vec::new();
    for i in 0..repeats + 1 {
        let start = Instant::now();
        let state = recover(run, &digits);
        let extended = join(&state, &split(run.terms, run.target_terms));
        let elapsed = start.elapsed().as_secs_f64() * 1000.0;
        check(extended.q.z.size > 0, "empty extension");
        if i > 0 {
            times.push(elapsed);
        }
    }
    let state = recover(run, &digits);
    let mut out: Vec<u8> = Vec::new();
    push_raw(&mut out, &Int::ui(run.terms));
    push_raw(&mut out, &state.p);
    push_raw(&mut out, &state.q);
    push_raw(&mut out, &state.total);
    let file = std::fs::OpenOptions::new().write(true).create_new(true).open(&args[2]);
    match file {
        Ok(mut f) => {
            use std::io::Write;
            check(f.write_all(&out).is_ok(), "write failed, discard incomplete file");
        }
        Err(_) => check(false, "could not create a new state file"),
    }
    println!("{} places: recover + 10% extension, median of {} runs, {:.3} ms",
             run.digits, repeats, median(&mut times));
}
