// External model controls. These series are finite diagnostics, not
// ingredients of the inequality verifier.
#include "../continuum.hpp"
#include "../tail.hpp"
using namespace torus;

void contains(const I& a, const Q& x) {
    need(a.valid() && mpfr_cmp_q(a.l.x, x.get_mpq_t()) <= 0 &&
             mpfr_cmp_q(a.h.x, x.get_mpq_t()) >= 0,
         "interval lost an exact rational");
}
void arithmetic() {
    vector<Q> fixed{Q(-3), frac(-2, 3), Q(0), frac(4, 9), Q(5)};
    for (auto& a : fixed)
        for (auto& b : fixed)
            if (a <= b)
                for (auto& c : fixed)
                    for (auto& d : fixed)
                        if (c <= d) {
                            I x = span(a, b), y = span(c, d);
                            for (auto p : {a, b})
                                for (auto q : {c, d}) {
                                    contains(x - y, p - q);
                                    contains(x + y, p + q);
                                    contains(x * y, p * q);
                                    if (c > 0)
                                        contains(x / y, p / q);
                                }
                        }
    for (auto& a : fixed)
        for (auto& b : fixed)
            for (auto& c : fixed)
                contains(evaluate(translated({I(2), I(-1), I(c), I(1)}, I(b)), I(a)),
                         2 - (a + b) + (c + a + b) * (a + b) * (a + b));
    clean_flags();
    std::cout << "Directed operations and polynomial translation passed.\n";
}

void troughs() {
    // Both functions are positive at the endpoints even with the negative
    // perturbation. The well is much narrower than a uniform 10^-6 grid.
    Z denom;
    mpz_ui_pow_ui(denom.get_mpz_t(), 10, 26);
    Q delta(1, denom);
    Poly rates{I(0), I(1), I(2)};
    for (int sign : {1, -1})
        for (bool thermal : {true, false}) {
            Continuum test(rates);
            Form f(3);
            Q m = frac(13, 23);
            f.add(0, 0, I(m * m + delta * sign));
            if (thermal) {
                f.add(1, 0, I(-2 * m));
                f.add(2, 0, I(1));
            } else {
                f.add(0, 1, I(-2 * m));
                f.add(0, 2, I(1));
            }
            for (int i = 0; i <= 16; i++)
                need(f.at(rates, I(frac(i, 16))).l.sign() > 0, "coarse grid is not blind");
            bool passed = true;
            try {
                test.positive(f, 0, 1);
            } catch (const std::runtime_error& err) {
                passed = false;
                need(string(err.what()).find("uncertified residual") != string::npos, err.what());
            }
            need(passed == (sign > 0), "wrong sign in narrow well");
            R lo = test.support(f, 0, 1, R(Q(1, denom * denom), down));
            need(mpfr_cmp_q(lo.x, Q(delta * sign).get_mpq_t()) <= 0 && lo.sign() == sign,
                 "wrong minimum in narrow well");
            clean_flags();
        }
    std::cout << "Resolved both signs of the polynomial and exponential wells.\n";
}

using Lines = std::map<std::tuple<int, int, Q>, Q>; // label, spin numerator, shifted energy
Lines boson(const Theory& T, int cutoff) {
    // theta lattice with integer momentum n and winding p/N. R^2=N
    // for a self-gauging. The pair uses R^2=3, away from self-duality.
    Lines answer;
    int N = T.den, R2 = T.name == "zpair" ? 3 : N;
    int limit = 3 * N * cutoff;
    for (int n = -limit; n <= limit; ++n)
        for (int p = -limit; p <= limit; ++p) {
            int j = n * p;
            if (j < 0)
                continue;
            Q u = frac(n * n, 2 * R2) + frac(R2 * p * p, 2 * N * N);
            if (u > cutoff)
                continue;
            if (N == 1) {
                answer[{1, j, u}] += 1;
                continue;
            }
            auto r = std::make_pair((p % N + N) % N, (n % N + N) % N);
            int orbit = 0;
            for (auto& group : T.ch)
                for (auto& member : group.orbit)
                    if (member == r) {
                        answer[{group.id, j, u}] += frac(1, group.orbit.size());
                        ++orbit;
                    }
            need(orbit == 1, "wrong number of lattice orbits");
        }
    return answer;
}

using SeriesZ = std::map<int, Z>;
// 36 times the exponent in eta*chi_l at level seven.
SeriesZ affine(int l, int cap) {
    vector<Z> partitions(cap + 1);
    partitions[0] = 1;
    for (int n = 1; n <= cap; ++n)
        for (int color = 0; color < 2; ++color)
            for (int k = n; k <= cap; ++k)
                partitions[k] += partitions[k - n];
    SeriesZ result;
    for (int n = -cap; n <= cap; ++n) {
        int j = l + 1 + 18 * n;
        for (int k = 0; k <= cap && j * j - 3 + 36 * k <= 36 * cap; ++k)
            result[j * j - 3 + 36 * k] += partitions[k] * j;
    }
    return result;
}
Lines wzw(const Theory& T, int cutoff) {
    Lines answer;
    vector<SeriesZ> chars;
    for (int l = 0; l < 8; ++l)
        chars.push_back(affine(l, cutoff + 1));
    // Integer-spin blocks together with their simple-current images.
    for (auto& g : T.ch)
        for (bool image : {false, true}) {
            auto rep = [image](int a) { return image ? 7 - 2 * a : 2 * a; };
            for (const auto& [x, a] : chars[rep(g.a)])
                for (const auto& [y, b] : chars[rep(g.b)]) {
                    if (x < y || x + y > 36 * cutoff)
                        continue;
                    need((x - y) % 4 == 0, "bad conformal spins");
                    answer[{g.id, (x - y) / 4, frac(x + y, 36)}] += Q(a * b);
                }
        }
    return answer;
}

Witness experiment(const Theory& t, int variant) {
    Witness w;
    w.type = "move";
    w.orders = {4 + variant, 3 + variant};
    for (auto& group : w.selection)
        for (auto& g : t.ch)
            group.push_back(g.id);
    int k = 0;
    for (int point : {0, 1}) {
        for (int l = 0; l <= w.orders[point]; ++l)
            for (int r = 0; r <= l && l + r <= w.orders[point]; ++r) {
                if (t.invariant())
                    k += point ? (l - r) % 3 != 0 : (l + r) % 2 != 0;
                else
                    k += int(t.ch.size()) - (point && l == r && t.den == 2);
            }
    }
    for (int j = 0; j < k; ++j)
        w.weights.push_back(frac(((j + 13) * (j + 7 + variant) + 19 * variant) % 101 - 50, 61));
    // Place the slow rate closer to the angular rates in the second
    // experiment to exercise a different cancellation pattern.
    w.beta = variant ? vector<Q>{frac(11, 2), Q(6)} : vector<Q>{frac(29, 10), frac(89, 20)};
    w.weights.push_back(frac(5, 9));
    w.weights.push_back(frac(-3, 7));
    return w;
}
void models() {
    const int cutoff = 47;
    for (string family : {"ordinary", "zpair", "z2", "pf5", "so37"}) {
        Theory t(family);
        Lines spectrum = t.den == 9 ? wzw(t, cutoff) : boson(t, cutoff);
        for (int test : {0, 1}) {
            Witness w = experiment(t, test);
            Functional f(t, w);
            I error, omitted;
            int used = 0;
            for (auto& [where, mult] : spectrum) {
                if (mult == 0)
                    continue;
                const auto& [g, j, u] = where;
                int i = t.index(g);
                need(t.legal(j, i), "model in wrong sector");
                I value = I(mult) * f.state(j, i).at(f.rate, I(u - frac(j, t.den)));
                error += value;
                if (j == 0 && g == 1 && (u == 0 || u == frac(-1, 9)))
                    omitted += value;
                ++used;
            }
            std::cout << family << " variant " << test << " terms " << used << " response "
                      << error.str() << std::endl;
            Z minimum;
            mpz_ui_pow_ui(minimum.get_mpz_t(), 10, 30);
            need(error.valid() && error.absmax() < R(Q(1, minimum), down),
                 "truncated model crossing residual too large");
            need((error - omitted).l.sign() > 0 || (error - omitted).h.sign() < 0,
                 "missing vacuum went undetected");
            clean_flags();
        }
    }
}

void nulls() {
    // Isolate the n=1, m=0 row and a thermal row in an invariant trace.
    Theory t("ordinary");
    Witness w;
    w.type = "move";
    w.orders = {1, 1};
    w.weights = {1, 0, 1};
    w.beta = {2};
    Functional f(t, w);
    auto single = [](const Q& u) {
        I a(u), b = pi() * 2;
        return (I(frac(1, 2)) - b * a) * ex(-b * a) + ex(a * (-2)) -
               pi() * ex(-pi() * pi() * a * 2);
    };
    for (int k = 1; k <= 3; ++k) {
        Q v = frac(-k, 70);
        I vac = single(v) - single(v + 1) * 2 + single(v + 2);
        I difference = f.vacuum().at(f.rate, I(v)) - vac;
        contains(difference, 0);
        for (int j = 1; j < 9; ++j) {
            I expected = (single(v + j) - single(v + j + 1)) * 2;
            contains(f.current(j, 0).at(f.rate, I(v)) - expected, 0);
        }
    }
    for (string family : {"zpair", "z2", "pf5", "so37"}) {
        Theory a(family);
        Witness test = experiment(a, 0);
        Functional y(a, test);
        bool used = false;
        for (int i = 0; i < int(a.ch.size()); ++i) {
            int j = (a.ch[i].lift % a.den + a.den) % a.den;
            if (j == 0)
                continue;
            // A chiral field with spin j/d < 1 acquires negative spin
            // after the level-one subtraction in the opposite chirality.
            Q J = frac(j, a.den), v = frac(-1, 80);
            int mirror = a.ch[i].conjugate;
            I exact = y.state(j, i).at(y.rate, I(v)) -
                      y.state(a.den - j, mirror).at(y.rate, I(v + 2 * J));
            contains(y.current(j, i).at(y.rate, I(v)) - exact, 0);
            used = true;
        }
        need(used, "no fractional current tested");
    }
    std::cout << "Vacuum, integer and fractional current null multiplicities passed.\n";
}

int main() {
    try {
        mpfr_set_default_prec(384);
        mpfr_clear_flags();
        arithmetic();
        troughs();
        nulls();
        models();
        clean_flags();
        std::cout << "Passed all independent model controls." << std::endl;
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Failed control. " << e.what() << "\n";
        return 1;
    }
}
