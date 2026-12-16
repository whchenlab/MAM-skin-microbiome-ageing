// The reference run used GCC 8.5. Keep its bounded MT19937 draws and
// paired shuffle explicit, since std::shuffle can change between releases.
#include <algorithm>
#include <cstdint>
#include <random>
#include <vector>

static unsigned bounded(std::mt19937 &rng, unsigned count) {
    const unsigned scale = UINT32_MAX / count;
    const unsigned limit = count * scale;
    unsigned v;
    do { v = rng(); } while (v >= limit);
    return v / scale;
}

static void permute(std::vector<int> &p, std::mt19937 &rng) {
    unsigned i = 1;
    if (p.size() % 2 == 0) {
        std::swap(p[i], p[bounded(rng, 2)]);
        ++i;
    }
    while (i < p.size()) {
        const unsigned draw = bounded(rng, (i+1)*(i+2));
        std::swap(p[i], p[draw / (i+2)]);
        std::swap(p[i+1], p[draw % (i+2)]);
        i += 2;
    }
}

extern "C" void trade(unsigned char *a, int n, int p, int steps, unsigned seed) {
    if (n < 2 || p < 2 || p > 65535) return;
    std::mt19937 rng(seed);
    std::vector<int> pool;
    pool.reserve(p);
    for (int t=0; t<steps; ++t) {
        int i = bounded(rng,n);
        int j = bounded(rng,n-1);
        if (j >= i) ++j;
        pool.clear();
        int ni = 0;
        for (int k=0; k<p; ++k) {
            if (a[i*p+k] != a[j*p+k]) {
                pool.push_back(k);
                ni += a[i*p+k];
            }
        }
        if (ni == 0 || ni == int(pool.size())) continue;
        permute(pool, rng);
        for (int k=0; k<int(pool.size()); ++k) {
            a[i*p+pool[k]] = k < ni;
            a[j*p+pool[k]] = k >= ni;
        }
    }
}
