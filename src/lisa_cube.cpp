#include "reader.hpp"

namespace cube {
using Matrix = vector<vector<int>>;
using Cost = int64_t;

// Recover bit coordinates even when DAT sites are in arbitrary order.
// The neighbours of site 0 are the unit words. A bit is set iff its
// neighbour is closer than 0. Check the entire embedding, including twins.
vector<int> coordinates(const Matrix& distance, int d) {
    const int size = distance.size();
    vector<int> units, word(size);
    for (int i = 0; i < size; ++i)
        if (distance[0][i] == 1) units.push_back(i);
    if (int(units.size()) != d) return {};
    vector<bool> seen(size);
    for (int i = 0; i < size; ++i) {
        for (int b = 0; b < d; ++b)
            if (distance[i][units[b]] < distance[i][0]) word[i] |= 1 << b;
        if (seen[word[i]]) return {};
        seen[word[i]] = true;
    }
    for (int i = 0; i < size; ++i)
        for (int j = 0; j < size; ++j)
            if (distance[i][j] != countbits(word[i] ^ word[j])) return {};
    return word;
}

// Price the cut directly. Membership is indexed by facility, so even a
// 512-element side never uses the 64-bit grid mask or workspace.
Cost line_price(const Matrix& flow, const vector<int>& side) {
    require(2*side.size() == flow.size(), "unbalanced axis");
    vector<bool> inside(flow.size());
    for (int i : side) inside[i] = true;
    Cost price = 0;
    for (int i : side)
        for (size_t j = 0; j < flow.size(); ++j)
            if (!inside[j]) price += flow[i][j];
    return price;
}

void solve(const string& path) {
    ifstream in(path);
    int size;
    require(bool(in >> size) && size >= 8 && size <= 1024 && !(size & (size-1)),
            "expected a 3..10 dimensional cube");
    const int d = __builtin_ctz(unsigned(size)), k = size/2;
    Matrix a[2] = {Matrix(size, vector<int>(size)), Matrix(size, vector<int>(size))};
    for (auto& matrix : a) for (auto& row : matrix) for (int& x : row)
        require(bool(in >> x) && x >= 0 && x <= 1023, "cube entry");
    in >> ws;
    require(in.eof() && !in.bad(), "trailing cube data");
    int t = 0;
    auto word = coordinates(a[0], d);
    if (word.empty()) word = coordinates(a[++t], d);
    require(!word.empty(), "no exact Hamming matrix");
    const auto& flow = a[1-t];
    // The prefix certificate requires the Harper flow in DAT order.
    // In particular neither shifted Hamming metrics nor arbitrary flows qualify.
    for (int i = 0; i < size; ++i)
        for (int j = 0; j < size; ++j)
            require(flow[i][j] == abs(i-j), "expected Harper flow");

    // For the m-th unit gap of |i-j|, let u of the first m facilities
    // lie on the first strip. The cut pays u(k-m+u)+(m-u)(k-u)
    // = mk-2u(m-u) >= mk-2 floor(m/2) ceil(m/2).
    Cost minimum = 0;
    for (Cost m = 1; m < size; ++m) minimum += m*k - 2*(m/2)*((m+1)/2);

    // Words w<k and their complements cover the cube once. Each consecutive
    // pair therefore splits on EVERY axis, attaining all prefix minima.
    vector<int> layout(size);
    vector<vector<int>> lines(d);
    vector<bool> used(size);
    for (int i = 0; i < size; ++i) {
        const int w = word[i];
        layout[i] = w < k ? 2*w : 2*((size-1)^w)+1;
        require(!used[layout[i]], "duplicate facility");
        used[layout[i]] = true;
        for (int b = 0; b < d; ++b)
            if (!(w & (1 << b))) lines[b].push_back(layout[i]);
    }
    Cost bound = 0, total = 0, raw = 0;
    vector<Cost> prices;
    for (const auto& side : lines) {
        const Cost p = line_price(flow, side);
        require(p >= minimum, "violated line minimum");
        prices.push_back(p);
        bound += 2*minimum;
        total += 2*p;
    }
    for (int i = 0; i < size; ++i)
        for (int j = 0; j < size; ++j)
            raw += Cost(a[t][i][j]) * flow[layout[i]][layout[j]];
    require(raw == bound, "root bound differs from incumbent");
    require(raw == total, "ordered price differs from line sum");
    require(3*bound == Cost(2)*d*k*(Cost(2)*k*k+1), "prefix bound differs from closed form");

    cout << "{\"n\":" << size << ",\"metric_matrix\":" << t+1
         << ",\"axes\":" << d << ",\"line_minimum\":" << minimum
         << ",\"root_bound\":" << bound << ",\"root_gap\":" << raw-bound
         << ",\"price\":" << raw << ",\"branches\":0,\"line_prices\":[";
    for (int b = 0; b < d; ++b) cout << (b ? "," : "") << prices[b];
    cout << "],\"layout\":[";
    for (int i = 0; i < size; ++i) cout << (i ? "," : "") << layout[i];
    cout << "]}\n";
}
} // namespace cube

int main(int argc, char** argv) {
    try {
        require(argc == 2, "usage: lisa_cube DAT");
        cube::solve(argv[1]);
    } catch (const exception& e) {
        cerr << e.what() << '\n';
        return 1;
    }
}
