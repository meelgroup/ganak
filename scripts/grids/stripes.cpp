// Complete rectangular box grids, arbitrary cell lists. Factor a rectangular
// grid into row partitions and column partitions of the alphabet per box.
// Compatible pairs have a unique symbol at every intersection.
#include <cstdint>
#include <array>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <iostream>
#include <sstream>
#include <chrono>
#include <sys/resource.h>
using namespace std;
using u = uint64_t;
using U = __uint128_t;
using List = array<int, 9>;
using Matrix = array<List, 9>;
using Part = array<u, 4>;
using Scores = array<int, 4>;
using Parts = vector<Part>;
int n;
chrono::steady_clock::time_point started;
double tick() { return chrono::duration<double>(chrono::steady_clock::now() - started).count(); }
void must(bool x, const char *reason) {
    if (!x)
        throw runtime_error(reason);
}
string show(U x) {
    if (x < 10)
        return to_string(int(x));
    return show(x / 10) + to_string(int(x % 10));
}
int pop(int x) { return __builtin_popcount(x); }
int idx(int v) { return __builtin_ctz(v); }
int get(u partition, int group) { return (partition >> (9 * group)) & 511; }
struct Generate {
    int a, b, start;
    Part current{};
    vector<Scores> options[9];
    Parts result;
    int order[9];
    u visits = 0;
    void rec(int d) {
        if (++visits > 20000000)
            throw runtime_error("proposal budget");
        if (d == n) {
            result.push_back(current);
            must(result.size() <= 500000, "too many stripe proposals");
            return;
        }
        int s = order[d];
        for (auto &plan : options[s]) {
            bool ok = true;
            for (int j = 0; j < a; j++)
                if (pop(get(current[j], plan[j])) >= b) {
                    ok = false;
                    break;
                }
            if (!ok)
                continue;
            for (int j = 0; j < a; j++)
                current[j] |= u(1) << (9 * plan[j] + s);
            rec(d + 1);
            for (int j = 0; j < a; j++)
                current[j] ^= u(1) << (9 * plan[j] + s);
        }
    }
    Generate(int h, int w, int stripe, const Matrix &allow) : a(h), b(w), start(stripe * h) {
        for (int s = 0; s < n; s++) {
            Scores perm = {0, 1, 2, 3};
            do {
                bool ok = true;
                for (int box = 0; box < a; box++) {
                    bool possible = false;
                    for (int i = 0; i < a; i++)
                        for (int j = 0; j < b; j++) {
                            int mask = allow[start + i][box * b + j];
                            if (i == perm[box] && (mask & (1 << s)))
                                possible = true;
                            if (i != perm[box] && mask == (1 << s))
                                ok = false;
                        }
                    if (!possible)
                        ok = false;
                }
                if (ok)
                    options[s].push_back(perm);
            } while (next_permutation(perm.begin(), perm.begin() + a));
            order[s] = s;
        }
        sort(order, order + n, [&](int i, int j) { return options[i].size() < options[j].size(); });
        rec(0);
    }
};
using Collection = vector<Parts>;
struct Transfer {
    int a, b;
    Matrix allow;
    Collection rows, cols;
    vector<vector<vector<u>>> levels;
    vector<vector<Scores>> index;
    vector<vector<uint32_t>> f;
    u cells = 0, work = 1, updates = 0;
    Transfer(int h, int w, const Matrix &m, const Collection &r, const Collection &c)
        : a(h), b(w), allow(m), rows(r), cols(c), levels(b, vector<vector<u>>(a)), index(a), f(b) {
        // a row slots per band, a stacks. b column slots per stack, b bands.
        for (int j = 0; j < a; j++) {
            unordered_map<u, int> ids[4];
            for (auto &proposal : cols[j]) {
                Scores local{};
                for (int i = 0; i < b; i++) {
                    u key = proposal[i];
                    auto [it, inserted] = ids[i].emplace(key, ids[i].size());
                    if (inserted)
                        levels[i][j].push_back(key);
                    local[i] = it->second;
                }
                index[j].push_back(local);
            }
            if (work > 10000000000ull / max<size_t>(1, cols[j].size()))
                work = 10000000001ull;
            else
                work *= cols[j].size();
        }
        for (int i = 0; i < b; i++) {
            u total = 1;
            for (auto &domain : levels[i]) {
                if (total > 140000000ull / max<size_t>(1, domain.size())) {
                    total = 140000001;
                    break;
                }
                total *= domain.size();
            }
            cells += total;
        }
    }
    bool fits() const { return cells <= 140000000 && work <= 10000000000ull; }
    bool compatible(int i, int j, u r, u c) {
        for (int y = 0; y < a; y++)
            for (int x = 0; x < b; x++) {
                int t = get(r, y) & get(c, x);
                if (pop(t) != 1 || !(allow[i * a + y][j * b + x] & t))
                    return false;
            }
        return true;
    }
    using Candidates = array<const vector<int> *, 4>;
    void update(uint32_t *table, const Candidates &choices, int j, int offset) {
        if (j == a - 1) {
            for (int x : *choices[j])
                table[offset + x]++;
        } else
            for (int x : *choices[j])
                update(table, choices, j + 1, offset + x);
    }
    void prepare(int i) {
        unordered_map<u, vector<int>> ok[4];
        int stride[4], total = 1;
        for (int j = a - 1; j >= 0; j--) {
            stride[j] = total;
            total *= levels[i][j].size();
        }
        f[i].resize(total);
        for (const auto &proposal : rows[i]) {
            Candidates next{};
            bool possible = true;
            u filled = 1;
            for (int j = 0; j < a; j++) {
                auto [it, inserted] = ok[j].try_emplace(proposal[j]);
                if (inserted) {
                    auto &choices = it->second;
                    for (size_t k = 0; k < levels[i][j].size(); k++)
                        if (compatible(i, j, proposal[j], levels[i][j][k]))
                            choices.push_back(k * stride[j]);
                }
                next[j] = &it->second;
                if (it->second.empty()) {
                    possible = false;
                    break;
                }
                filled *= it->second.size();
            }
            if (possible) {
                updates += filled;
                must(updates <= 10000000000ull, "update budget");
                update(f[i].data(), next, 0, 0);
            }
        }
        for (int j = 0; j < a; j++)
            for (auto &slot : index[j])
                slot[i] *= stride[j];
    }
    U join(int j, Scores offset) {
        U sum = 0;
        if (j == a - 1) {
            for (auto &entry : index[j]) {
                U weight = 1;
                for (int i = 0; i < b; i++) {
                    weight *= f[i][offset[i] + entry[i]];
                    if (!weight)
                        break;
                }
                sum += weight;
            }
        } else
            for (auto &entry : index[j]) {
                auto next = offset;
                for (int i = 0; i < b; i++)
                    next[i] += entry[i];
                sum += join(j + 1, next);
            }
        return sum;
    }
    U evaluate() {
        must(fits(), "transfer budget");
        if (!work)
            return 0;
        for (int i = 0; i < b; i++) {
            prepare(i);
            cerr << "prepared " << i << " size " << f[i].size() << " updates " << updates << " wall "
                 << tick() << endl;
        }
        return join(0, Scores{});
    }
};
int main(int argc, char **argv) {
    started = chrono::steady_clock::now();
    try {
        must(argc >= 3, "usage: stripes height width [row.column.mask ...]");
        int h = stoi(argv[1]), w = stoi(argv[2]);
        n = h * w;
        must(2 <= h && h <= 4 && 2 <= w && w <= 4 && n <= 9, "dimensions");
        Matrix m = {}, t = {};
        for (auto &row : m)
            row.fill((1 << n) - 1);
        for (int k = 3; k < argc; k++) {
            int r, c, mask;
            char p, q;
            istringstream input(argv[k]);
            must(bool(input >> r >> p >> c >> q >> mask) && p == '.' && q == '.' && r >= 0 && r < n &&
                     c >= 0 && c < n && mask >= 0 && mask < (1 << n),
                 "list syntax");
            m[r][c] &= mask;
        }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                t[i][j] = m[j][i];
        Collection rows, cols;
        for (int i = 0; i < w; i++)
            rows.push_back(Generate(h, w, i, m).result);
        for (int j = 0; j < h; j++)
            cols.push_back(Generate(w, h, j, t).result);
        Transfer A(h, w, m, rows, cols), B(w, h, t, cols, rows);
        cerr << "orientations " << A.cells << " " << A.work << " / " << B.cells << " " << B.work << endl;
        must(A.fits() || B.fits(), "transfer budget");
        auto &selected = (!A.fits() || (B.fits() && B.work + 8 * B.cells < A.work + 8 * A.cells)) ? B : A;
        auto answer = selected.evaluate();
        struct rusage ru;
        getrusage(RUSAGE_SELF, &ru);
        cout << "count " << show(answer) << "\ntable_cells " << selected.cells << "\nouter_tuples "
             << selected.work << "\nupdates " << selected.updates << "\nwall " << tick() << "\ncpu "
             << double(clock()) / CLOCKS_PER_SEC << "\nmaxrss_kib " << ru.ru_maxrss << "\n";
    } catch (const exception &x) {
        cerr << "error " << x.what() << endl;
        return 2;
    }
}
