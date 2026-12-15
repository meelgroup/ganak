// Count restricted grids with arbitrary symbol lists in a single row band
// (or a single stack by transposing). The table lives only for this call.
#define BANDS_LIBRARY
#include "bands.cpp"
#include <sstream>
struct OneBand {
    int a;
    Parts shape;
    vector<int> groups;
    vector<int> index;
    vector<vector<int>> maps;
    unordered_map<u, wide> completions;
    vector<G> allowed;
    G symbols = {}, choices = {}, taken = {};
    u rows = 0, feasible = 0;
    wide answer = 0, check_zero_clues = 0;
    unordered_map<u, u> repeats;
    OneBand(int d, Parts shape0) : a(d), shape(shape0), index(1 << n, -1), allowed(a) {
        int from = 0;
        for (int size : shape) {
            int mask = ((1 << size) - 1) << from;
            for (int j = 0; j < size; j++)
                groups.push_back(mask);
            from += size;
        }
        int rank = 0;
        for (int m = 0; m <= full; m++)
            if (pop(m) == a)
                index[m] = rank++;
        require(rank <= 128, "state key width");
        for (G &row : allowed)
            row.fill(full);
    }
    void restrict_cell(string desc) {
        int r, c, mask;
        char dot1, dot2;
        istringstream input(desc);
        require(bool(input >> r >> dot1 >> c >> dot2 >> mask) && dot1 == '.' && dot2 == '.' && r >= 0 &&
                    r < a && c >= 0 && c < n && mask >= 0 && mask <= full,
                "restriction must be row.column.mask");
        allowed[r][c] &= mask;
    }
    // A symbol occurs in a distinct column in each row. Its column set
    // has size a. Rank those sets, sort by rank, then pack the multiset
    // in <=63 bits. Equality means equality up to a symbol permutation.
    u key(const G &masks) const {
        G codes{};
        for (int i = 0; i < n; i++) {
            codes[i] = index[masks[i]];
            require(codes[i] >= 0, "irregular symbol degree");
        }
        sort(codes.begin(), codes.begin() + n);
        u code = 0;
        for (int i = 0; i < n; i++)
            code = (code << 7) | u(codes[i]);
        return code;
    }
    void store(int k, int unused, const Parts &source, const G &g, G &masks, wide count) {
        if (k == n) {
            auto [it, inserted] = completions.emplace(key(masks), count);
            require(inserted || it->second == count, "inconsistent orbit cache");
            require(completions.size() <= 3000000, "too many oriented states");
            return;
        }
        // Select a source stack of the correct size and send it into
        // the next fixed stack in every internal column order.
        int width = pop(groups[k]);
        for (int i = 0; i < int(source.size()); i++)
            if ((unused & (1 << i)) && pop(source[i]) == width) {
                G vertices{};
                int limit = 0;
                for (int q = source[i]; q; q &= q - 1)
                    vertices[limit++] = first(q);
                do {
                    for (int pos = 0; pos < width; pos++)
                        for (int q = g[vertices[pos]]; q; q &= q - 1)
                            masks[first(q)] |= 1 << (k + pos);
                    store(k + width, unused ^ (1 << i), source, g, masks, count);
                    for (int pos = 0; pos < width; pos++)
                        for (int q = g[vertices[pos]]; q; q &= q - 1)
                            masks[first(q)] ^= 1 << (k + pos);
                } while (next_permutation(vertices.begin(), vertices.begin() + width));
            }
    }
    u matching(G &allowed_symbols, int k, int available) {
        if (k == n)
            return 1;
        if (allowed_symbols[k] == full)
            return fac[n - k];
        u sum = 0;
        for (int x = available & allowed_symbols[k]; x; x &= x - 1)
            sum += matching(allowed_symbols, k + 1, available ^ (x & -x));
        return sum;
    }
    u number_labellings() {
        G masks = choices;
        // Put unrestricted domains last, enabling a falling-factorial tail.
        sort(masks.begin(), masks.begin() + n, [](int a, int b) { return pop(a) < pop(b); });
        // Fast path when every nontrivial restriction is a fixed symbol.
        int fixed = 0;
        for (int i = 0; i < n; i++) {
            if (!masks[i])
                return 0;
            if (masks[i] == full)
                return fac[n - i];
            if (pop(masks[i]) != 1)
                return matching(masks, 0, full);
            if (fixed & masks[i])
                return 0;
            fixed |= masks[i];
        }
        return 1;
    }
    void visit(int row, int column, int available) {
        if (row == a) {
            rows++;
            wide tail = completions.at(key(symbols));
            check_zero_clues += wide(fac[n]) * tail;
            u weight = number_labellings();
            if (weight)
                feasible++;
            answer += wide(weight) * tail;
            return;
        }
        if (column == n) {
            visit(row + 1, 0, full);
            return;
        }
        int start = column, t = 0;
        while (start && groups[start - 1] == groups[column])
            start--;
        for (int q = groups[column]; q; q &= q - 1)
            t |= taken[first(q)];
        int possible = available & ~t;
        if (row == 0)
            possible &= 1 << column; // quotient the alphabet once
        for (int q = possible; q; q &= q - 1) {
            int x = first(q), before = choices[x];
            choices[x] &= allowed[row][column];
            taken[column] |= 1 << x;
            symbols[x] |= 1 << column;
            visit(row, column + 1, available ^ (1 << x));
            taken[column] ^= 1 << x;
            symbols[x] ^= 1 << column;
            choices[x] = before;
        }
    }
};
int main(int argc, char **argv) {
    try {
        require(argc >= 3, "usage: oriented band-sizes stack-sizes [r.c.mask ...]");
        Parts row;
        for (char x : string(argv[1])) {
            require(x >= '1' && x <= '4', "row band");
            row.push_back(x - '0');
        }
        Parts col = parse_parts(argv[2]);
        n = accumulate(row.begin(), row.end(), 0);
        require(n >= 1 && n <= 9 && n == accumulate(col.begin(), col.end(), 0), "shape");
        require(row.size() >= 2 && row.size() <= 3 && *max_element(row.begin(), row.end()) * col.front() <= n,
                "bands");
        full = (1 << n) - 1;
        fac[0] = 1;
        for (int i = 1; i <= n; i++)
            fac[i] = i * fac[i - 1];
        int a = row[0], b = row[1], c = row.size() == 3 ? row[2] : 0, top = max({a, b, c});
        Parts temp;
        generate_parts(col, full, temp);
        auto cat = generate(top);
        vector<vector<u>> F(top + 1);
        for (int k = 1; k <= top; k++)
            for (const auto &g : cat[k].classes)
                F[k].push_back(factors(g.row));
        OneBand ob(a, col);
        for (int i = 3; i < argc; i++)
            ob.restrict_cell(argv[i]);
        Join join(b, c, cat, F);
        wide unrestricted = 0, possibilities = 0;
        vector<pair<int, int>> choices;
        for (size_t i = 0; i < cat[a].classes.size(); i++)
            for (size_t j = 0; j < allstack.size(); j++)
                if (valid(cat[a].classes[i].row, allstack[j])) {
                    choices.emplace_back(i, j);
                    possibilities += wide(F[a][i]) * cat[a].labelled[i];
                }
        require(possibilities % (allstack.size() * fac[n]) == 0, "orientation mass");
        possibilities /= allstack.size() * fac[n];
        require(possibilities <= 50000000, "normalized band search too large");
        for (auto [i, j] : choices) {
            const auto &g = cat[a].classes[i].row;
            const auto &p = allstack[j];
            wide tail = join.call(g, p);
            G masks{};
            ob.store(0, (1 << p.size()) - 1, p, g, masks, tail);
            unrestricted += tail * F[a][i] * cat[a].labelled[i];
        }
        ob.choices.fill(full);
        ob.visit(0, 0, full);
        require(ob.rows == possibilities, "normalized band count");
        require(ob.check_zero_clues * allstack.size() == unrestricted, "unrestricted recombination");
        struct rusage ru;
        getrusage(RUSAGE_SELF, &ru);
        cout << "count " << out(ob.answer) << "\nblank_count " << out(ob.check_zero_clues)
             << "\norientation_keys " << ob.completions.size() << "\nnormalized_rows " << ob.rows
             << "\nfeasible_rows " << ob.feasible << "\nwall " << elapsed() << "\ncpu "
             << double(clock()) / CLOCKS_PER_SEC << "\nmaxrss_kib " << ru.ru_maxrss << "\n";
    } catch (const exception &x) {
        cerr << "error " << x.what() << endl;
        return 2;
    }
}
