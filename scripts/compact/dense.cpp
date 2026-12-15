#include <algorithm>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
void require(bool b) {
    if (!b)
        throw runtime_error("declined: expected ordinary DIMACS with valid header and clauses");
}
int main(int argc, char **argv) {
    try {
        require(argc == 4);
        if (string(argv[1]) == "restore") {
            mpz_class v;
            require(bool(cin >> v) && v >= 0);
            cin >> ws;
            require(cin.eof());
            unsigned long z = stoul(argv[2]);
            require(z <= 1000000000);
            ofstream out(argv[3]);
            out << (v << z);
            out.close();
            require(bool(out));
            return 0;
        }
        require(string(argv[1]) == "compact");
        ifstream f(argv[2]);
        string s;
        int n = 0, c = 0;
        bool header = false;
        vector<int> lits, ids;
        vector<unsigned char> used;
        int nc = 0;
        while (getline(f, s)) {
            auto j = s.find_first_not_of(" \t\r");
            if (j == string::npos)
                continue;
            if (s[j] == 'c') {
                istringstream h(s.substr(j));
                string comment, kind, tag;
                h >> comment >> kind >> tag;
                require(comment == "c" && kind != "p" && kind != "ind" && kind != "weight" &&
                        kind != "project" && kind != "show" && kind != "projected" &&
                        (kind != "t" || tag == "mc"));
                continue;
            }
            if (s[j] == 'p') {
                istringstream h(s.substr(j));
                string p, k, rest;
                require(!header && bool(h >> p >> k >> n >> c) && p == "p" && k == "cnf" && !(h >> rest) &&
                        n >= 0 && n <= 100000000 && c >= 0);
                used.resize(n + 1);
                header = true;
                continue;
            }
            require(header);
            while (j < s.size()) {
                int v = 0;
                auto [q, e] = from_chars(s.data() + j, s.data() + s.size(), v);
                require(e == errc() && v >= -n && v <= n &&
                        (q == s.data() + s.size() || *q == ' ' || *q == '\t' || *q == '\r'));
                lits.push_back(v);
                if (v)
                    used[abs(v)] = 1;
                else {
                    require(nc < c);
                    ++nc;
                }
                j = s.find_first_not_of(" \t\r", q - s.data());
            }
        }
        require(f.eof() && header && c == nc && (lits.empty() || lits.back() == 0));
        ids.resize(n + 1);
        int m = 0;
        for (int i = 1; i <= n; i++)
            if (used[i])
                ids[i] = ++m;
        ofstream out(argv[3]);
        out << "p cnf " << m << " " << nc << "\n";
        for (int v : lits)
            if (!v)
                out << "0\n";
            else
                out << (v < 0 ? -ids[-v] : ids[v]) << " ";
        out.close();
        require(bool(out));
        cout << "{\"variables\":" << n << ",\"active\":" << m << ",\"free\":" << (n - m)
             << ",\"clauses\":" << c << "}\n";
    } catch (exception &e) {
        cerr << e.what() << endl;
        return 2;
    }
}
