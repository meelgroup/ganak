// Bonferroni bounds and, if all levels complete, exact model counts
// for two implication-only components with a one-way interface.
#define FAST_COUNTER_LIBRARY
#include <memory>
#include "fast.cpp"
template <int W> struct Side {
    using B = Bits<W>;
    Binary formula;
    vector<int> order;
    unique_ptr<Fast<W>> cpu;
    vector<B> force;
    Side(string path, string plan, int bits, bool value) : formula(path) {
        if (formula.unsat || formula.n > 64 * W || int(formula.live.size()) != formula.n)
            throw Unsupported{"components must be unpinned"};
        for (auto [i, j] : formula.clauses)
            if ((i & 1) == (j & 1))
                throw Unsupported{"not pure implications"};
        ifstream f(plan);
        int x;
        vector<bool> used(formula.n);
        while (f >> x) {
            if (x < 1 || x > formula.n || used[x - 1])
                throw Unsupported{"bad permutation"};
            order.push_back(x);
            used[x - 1] = true;
        }
        if (int(order.size()) != formula.n)
            throw Unsupported{"incomplete permutation"};
        cpu = make_unique<Fast<W>>(formula, bits, 0, order);
        force.resize(formula.n + 1);
        for (int i = 0; i < formula.n; i++)
            force[order[i]] = value ? cpu->reach0[i] : cpu->reach1[i];
    }
    U query(B forced) { return cpu->template count<0>(cpu->all - forced); }
};
static mpz_class as_mpz(U x) {
    mpz_class a = u(x >> 64);
    a <<= 64;
    a += u(x);
    return a;
}
static auto initial = chrono::steady_clock::now();
static double elapsed() { return chrono::duration<double>(chrono::steady_clock::now() - initial).count(); }
using B = Bits<3>;
struct Eval {
    Side<3> a, b;
    vector<pair<int, int>> links;
    uint64_t queries = 0;
    mpz_class sum = 0;
    Eval(int bits) : a("a.cnf", "a.order", bits, true), b("b.cnf", "b.order", bits, false) {
        ifstream edges("bridges");
        int x, y;
        while (edges >> x >> y) {
            if (x < 1 || x > a.formula.n || y < 1 || y > b.formula.n)
                throw Unsupported{"interface out of range"};
            links.emplace_back(x, y);
        }
    }
    void visit(int i, int left, B L, B R) {
        if (left == 0) {
            U x = a.query(L), y = b.query(R);
            queries++;
            sum += as_mpz(x) * as_mpz(y);
            return;
        }
        for (int j = i; j <= int(links.size()) - left; j++) {
            auto [x, y] = links[j];
            visit(j + 1, left - 1, L | a.force[x], R | b.force[y]);
        }
    }
    void run(int maxdepth) {
        mpz_class prefix = 0, lo = 0, hi = 0;
        cout << "left " << a.formula.n << " right " << b.formula.n << " edges " << links.size() << endl;
        for (int k = 0; k <= min(maxdepth, int(links.size())); k++) {
            sum = 0;
            queries = 0;
            visit(0, k, B{}, B{});
            if (k & 1) {
                prefix -= sum;
                if (prefix > lo)
                    lo = prefix;
            } else {
                prefix += sum;
                if (!k || prefix < hi)
                    hi = prefix;
            }
            if (k == int(links.size()))
                lo = hi = prefix;
            struct rusage ru;
            getrusage(RUSAGE_SELF, &ru);
            cout << "k " << k << " queries " << queries << " mass " << sum << " lower " << lo << " upper "
                 << hi << " cached_a " << a.cpu->caches << " cached_b " << b.cpu->caches << " wall "
                 << elapsed() << " rss_kib " << ru.ru_maxrss << endl;
            if (lo == hi)
                break;
        }
    }
};
int main(int argc, char **argv) {
    try {
        if (argc != 3)
            return 2;
        int bits = stoi(argv[1]);
        if (bits < 0 || bits > 23)
            return 2;
        Eval obj(bits);
        obj.run(stoi(argv[2]));
    } catch (const Unsupported &x) {
        cerr << x.why << endl;
        return 2;
    }
}
