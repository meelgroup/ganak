// For each outer antichain of size <=k, count every legal subset of a
// fixed rank. These are disjoint families, hence a rigorous lower bound.
#include <cstdint>
#include <vector>
#include <array>
#include <chrono>
#include <algorithm>
#include <iostream>
#include <gmpxx.h>
using namespace std;
using B = __uint128_t;
using U = uint64_t;
struct Domain {
    int mask;
    B enters;
};
vector<Domain> other;
int available_count = 0;
U histogram[10][129]{};
int pop(B x) { return __builtin_popcountll(U(x)) + __builtin_popcountll(U(x >> 64)); }
int selected[10]{};
bool comparable(int x, int y) { return (x & y) == x || (x & y) == y; }
void visit(int from, int chosen, int target, B excluded) {
    if (chosen == target) {
        histogram[chosen][available_count - pop(excluded)]++;
        return;
    }
    for (int j = from; j <= int(other.size()) - target + chosen; j++) {
        int x = other[j].mask;
        int i = 0;
        while (i < chosen && !comparable(selected[i], x))
            i++;
        if (i != chosen)
            continue;
        selected[chosen] = x;
        visit(j + 1, chosen + 1, target, excluded | other[j].enters);
    }
}
int main(int argc, char **argv) {
    if (argc != 3)
        return 2;
    int rank = stoi(argv[1]), last = stoi(argv[2]);
    if (last < 0 || last > 6)
        return 2;
    auto start = chrono::steady_clock::now();
    vector<int> center;
    int x;
    while (cin >> x) {
        if (__builtin_popcount(x) == rank)
            center.push_back(x);
        else
            other.push_back({x, 0});
    }
    if (center.size() > 128 || other.size() > 512)
        return 2;
    available_count = center.size();
    for (auto &t : other)
        for (int j = 0; j < available_count; j++)
            if (comparable(t.mask, center[j]))
                t.enters |= B(1) << j;
    mpz_class sum = 0;
    for (int k = 0; k <= last; k++) {
        visit(0, 0, k, 0);
        mpz_class mass = 0;
        U states = 0;
        for (int q = 0; q <= available_count; q++) {
            mass += mpz_class(histogram[k][q]) << q;
            states += histogram[k][q];
        }
        sum += mass;
        cout << "k " << k << " events " << states << " mass " << mass << " lower " << sum << " wall "
             << chrono::duration<double>(chrono::steady_clock::now() - start).count() << endl;
    }
}
