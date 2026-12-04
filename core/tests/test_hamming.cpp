// Hamming distance and nearest-neighbour search against a plain bit-by-bit reference.
#include <stdio.h>
#include <stdlib.h>

#include "vio/hamming.h"

static int ref(const uint8_t *a, const uint8_t *b)
{
    int d = 0;
    for (int i = 0; i < 32; i++)
        for (int k = 0; k < 8; k++) d += ((a[i] ^ b[i]) >> k) & 1;
    return d;
}

int main()
{
    srand(7);
    const int nq = 50, nt = 300;
    static uint8_t q[nq * 32], t[nt * 32];
    for (int i = 0; i < nq * 32; i++) q[i] = (uint8_t)rand();
    for (int i = 0; i < nt * 32; i++) t[i] = (uint8_t)rand();
    // plant near copies: query i matches train 3i with i flipped bits
    for (int i = 0; i < nq; i++) {
        for (int k = 0; k < 32; k++) t[32 * (3 * i) + k] = q[32 * i + k];
        for (int b = 0; b < i % 20; b++) t[32 * (3 * i) + (b * 7) % 32] ^= (uint8_t)(1 << (b % 8));
    }
    int fails = 0;
    for (int i = 0; i < nq; i++)
        for (int j = 0; j < nt; j++)
            if (vio_hamming256(q + 32 * i, t + 32 * j) != ref(q + 32 * i, t + 32 * j)) fails++;
    int best[nq], d1[nq], d2[nq];
    vio_match_nn2(nq, q, nt, t, best, d1, d2);
    for (int i = 0; i < nq; i++) {
        int b = -1, e1 = 999, e2 = 999;
        for (int j = 0; j < nt; j++) {
            const int d = ref(q + 32 * i, t + 32 * j);
            if (d < e1) e2 = e1, e1 = d, b = j;
            else if (d < e2) e2 = d;
        }
        if (d1[i] != e1 || d2[i] != e2 || (best[i] != b && d1[i] != d2[i])) fails++;
        if (best[i] != 3 * i) fails++;
    }
    printf("test_hamming: %s (%d failures)\n", fails ? "FAIL" : "ok", fails);
    return fails ? 1 : 0;
}
