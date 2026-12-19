// Exact independence of the projected return words in Section 6.
// Compile with c++ -std=c++17 -O3 returns.cpp -o returns
// Run ./returns for N=3,4,5 through degrees 2,10,16 respectively.
// Run ./returns 18 to add the longer degree-18 check for N=5.
//
// Rescale the N vectors so their sum is zero. At each position choose a
// functional supported on two of the letters (values +1 and -1). A word
// can be erased if it is the only remaining return in the product of these
// supports. All choices of supports are checked exactly. The fixed generator
// merely proposes candidates. If a run fails to erase all orbits, it exits
// with an error and does not infer a dependence.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

struct Check {
    static constexpr int limit = 18;
    using Word = array<unsigned char, limit>;
    using Key = uint64_t;
    struct Orbit { Word representative; bool erased = false; };

    int n, k;
    vector<Orbit> list;
    unordered_map<Key, int> orbit;
    Word w{}, path{}, alternative{};
    int support[limit]{};
    uint64_t count = 0;
    mt19937 gen{123};

    Check(int letters, int length) : n(letters), k(length) {
        if (k == 18) orbit.reserve(20500000);
    }

    // Normalize letter names by order of first appearance. The resulting
    // digits 1,...,5 take at most 3 * 18 bits, without hash ambiguities.
    Key key(const Word& a, int start = 0, int step = 1) const {
        int table[5]{}, used = 0;
        Key code = 0;
        for (int j = 0; j < k; ++j) {
            int c = a[start];
            if (!table[c]) table[c] = ++used;
            code = 8 * code + table[c];
            start += step;
            if (start == k) start = 0;
            if (start < 0) start = k - 1;
        }
        return code;
    }

    // Generate all returns up to changes of letters. 'path' is the reduced
    // prefix. Count all choices of names and store one word per orbit under
    // rotations, reversal and changes of letters.
    void generate(int pos, int depth, int used, int names) {
        if (depth > k - pos) return;
        if (pos == k) {
            count += names;
            if (orbit.count(key(w))) return;
            for (int d : {1, -1})
                for (int a = 0; a < k; ++a)
                    orbit.emplace(key(w, a, d), int(list.size()));
            list.push_back({w});
            return;
        }
        for (int c = 0; c <= used && c < n; ++c) {
            w[pos] = c;
            bool pop = depth && path[depth - 1] == c;
            if (!pop) path[depth] = c;
            generate(pos + 1, depth + (pop ? -1 : 1), used + (c == used),
                     names * (c == used ? n - used : 1));
            if (pop) path[depth - 1] = c;
        }
    }

    // A word is a return exactly when it has a noncrossing pairing of
    // equal letters. Pair the first open position in its current interval.
    // Previously chosen pairs separate intervals, so the partner must lie
    // before the next occupied position. Test every compatible labeling.
    bool separates(unsigned open) {
        if (!open)
            return alternative == w || list[orbit.at(key(alternative))].erased;
        int i = 0;
        while (!(open & (1u << i))) ++i;
        for (int j = i + 1; j < k && (open & (1u << (j - 1))) && (open & (1u << j)); j += 2) {
            int common = support[i] & support[j];
            for (int c = 0; c < n; ++c) if (common & (1 << c)) {
                alternative[i] = alternative[j] = c;
                if (!separates(open ^ (1u << i) ^ (1u << j))) return false;
            }
        }
        return true;
    }

    // Try alternating auxiliary letters, starting with the rarest.
    bool trial(int x, int y) {
        for (int j = 0; j < k; ++j) {
            int t = (j % 2 ? x : y);
            if (t == w[j]) {
                t = gen() % (n - 1);
                if (t >= w[j]) ++t;
            }
            support[j] = (1 << t) | (1 << w[j]);
        }
        return separates((1u << k) - 1);
    }

    bool erase() {
        int freq[5]{}, order[5]{0, 1, 2, 3, 4};
        for (int j = 0; j < k; ++j) ++freq[w[j]];
        stable_sort(order, order + n, [&](int a, int b) {
            return freq[a] < freq[b];
        });
        for (int b = 1; b < n; ++b)
            for (int a = 0; a < b; ++a)
                if (trial(order[a], order[b]) || trial(order[b], order[a]))
                    return true;
        return false;
    }

    void run() {
        generate(0, 0, 0, 1);
        cout << "N=" << n << ", k=" << k << ", " << count << " returns, "
             << list.size() << (list.size() == 1 ? " orbit" : " orbits") << endl;
        for (int pass = 1; pass <= 40; ++pass) {
            int left = 0;
            for (auto& o : list) if (!o.erased) {
                w = o.representative;
                o.erased = erase();
                if (!o.erased) ++left;
            }
            cout << "  Pass " << pass << " leaves " << left << " orbits." << endl;
            if (!left) return;
        }
        throw runtime_error("Incomplete elimination");
    }
};

int main(int argc, char** argv) {
    Check(3, 2).run();
    Check(4, 10).run();
    Check(5, 16).run();
    if (argc > 1 && string(argv[1]) == "18") Check(5, 18).run();
}
