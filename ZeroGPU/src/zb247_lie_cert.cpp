#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
static constexpr int P = 1009;
int a, dim;
vector<uint16_t> R; // row-major k x dim
vector<int> piv;
int k = 0;

static inline int modp(long long x) {
    x %= P;
    if (x < 0) x += P;
    return (int)x;
}

bool add_mat(const vector<int>& mat) {
    static vector<int> v;
    v = mat;
    if (k > 0) {
        // reduction: v -= v[pivots] @ R
        vector<long long> acc(dim, 0);
        for (int i = 0; i < k; ++i) {
            int c = v[piv[i]];
            if (c) {
                const uint16_t* row = &R[(size_t)i * dim];
                for (int j = 0; j < dim; ++j) acc[j] += (long long)c * row[j];
            }
        }
        for (int j = 0; j < dim; ++j) v[j] = modp((long long)v[j] - acc[j]);
    }
    int pv = -1;
    for (int j = 0; j < dim; ++j) if (v[j]) { pv = j; break; }
    if (pv < 0) return false;
    int inv = 1;
    {
        int e = P - 2, base = v[pv];
        long long r = 1, b = base;
        while (e) { if (e & 1) r = r * b % P; b = b * b % P; e >>= 1; }
        inv = (int)r;
    }
    for (int j = 0; j < dim; ++j) v[j] = (int)((long long)v[j] * inv % P);
    // eliminate pivot from existing rows
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < k; ++i) {
        uint16_t* row = &R[(size_t)i * dim];
        int c = row[pv];
        if (!c) continue;
        for (int j = 0; j < dim; ++j) {
            int val = (int)row[j] - c * v[j] % P;
            if (val < 0) val += P;
            row[j] = (uint16_t)val;
        }
    }
    uint16_t* nr = &R[(size_t)k * dim];
    for (int j = 0; j < dim; ++j) nr[j] = (uint16_t)v[j];
    piv.push_back(pv);
    ++k;
    return true;
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    if (argc < 3) { cerr << "usage: input seed [maxit]\n"; return 2; }
    ifstream fin(argv[1]);
    fin >> a; dim = a * a;
    vector<int> C(dim), B(dim);
    for (int i = 0; i < dim; ++i) fin >> C[i];
    for (int i = 0; i < dim; ++i) fin >> B[i];
    unsigned long long seed = stoull(argv[2]);
    long long maxit = argc > 3 ? stoll(argv[3]) : (long long)dim + 1000;
    R.resize((size_t)dim * dim);
    vector<int> I(dim, 0);
    for (int i = 0; i < a; ++i) I[i * a + i] = 1;
    add_mat(I); add_mat(C); add_mat(B);
    mt19937_64 rng(seed);
    vector<int> X(dim), Y(dim), Z(dim);
    long long it = 0;
    auto t0 = chrono::steady_clock::now();
    while (k < dim && it < maxit) {
        ++it;
        vector<int> c1(k), c2(k);
        for (int i = 0; i < k; ++i) { c1[i] = rng() % P; c2[i] = rng() % P; }
        fill(X.begin(), X.end(), 0);
        fill(Y.begin(), Y.end(), 0);
        for (int i = 0; i < k; ++i) {
            int x1 = c1[i], x2 = c2[i];
            if (!x1 && !x2) continue;
            const uint16_t* row = &R[(size_t)i * dim];
            if (x1) for (int j = 0; j < dim; ++j) X[j] += x1 * (int)row[j];
            if (x2) for (int j = 0; j < dim; ++j) Y[j] += x2 * (int)row[j];
        }
        for (int j = 0; j < dim; ++j) { X[j] %= P; Y[j] %= P; }
        // reshape and compute Z = XY - YX
        for (int i = 0; i < a; ++i)
            for (int j = 0; j < a; ++j) {
                long long s = 0;
                for (int l = 0; l < a; ++l)
                    s += (long long)X[i * a + l] * Y[l * a + j]
                       - (long long)Y[i * a + l] * X[l * a + j];
                Z[i * a + j] = modp(s);
            }
        add_mat(Z);
        if (it % 500 == 0) {
            cerr << "it " << it << " dim " << k << " t "
                 << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << "\n";
        }
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "dim " << k << " it " << it << " seconds " << dt << "\n";
    cout << (k == dim ? "PASS" : "FAIL") << "\n";
    return k == dim ? 0 : 1;
}
