// Binary descriptor matching (dev_plan E7). No external code.
#include "vio/hamming.h"

#include <string.h>

namespace {

inline int popcount64(uint64_t x)
{
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcountll(x);
#else
    x = x - ((x >> 1) & 0x5555555555555555ull);
    x = (x & 0x3333333333333333ull) + ((x >> 2) & 0x3333333333333333ull);
    x = (x + (x >> 4)) & 0x0f0f0f0f0f0f0f0full;
    return (int)((x * 0x0101010101010101ull) >> 56);
#endif
}

}  // namespace

int vio_hamming256(const uint8_t a[32], const uint8_t b[32])
{
    uint64_t x[4], y[4];
    memcpy(x, a, 32);
    memcpy(y, b, 32);
    return popcount64(x[0] ^ y[0]) + popcount64(x[1] ^ y[1]) + popcount64(x[2] ^ y[2]) + popcount64(x[3] ^ y[3]);
}

void vio_match_nn2(int nq, const uint8_t *q, int nt, const uint8_t *t, int *best, int *d1, int *d2)
{
    for (int i = 0; i < nq; i++) {
        int b = -1, e1 = 257, e2 = 257;
        for (int j = 0; j < nt; j++) {
            const int d = vio_hamming256(q + 32 * i, t + 32 * j);
            if (d < e1) {
                e2 = e1;
                e1 = d;
                b = j;
            } else if (d < e2) {
                e2 = d;
            }
        }
        best[i] = b;
        d1[i] = b < 0 ? 256 : e1;
        d2[i] = e2 > 256 ? 256 : e2;
    }
}
