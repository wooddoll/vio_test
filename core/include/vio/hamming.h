/* Binary descriptor matching for relocalization (dev_plan E7): 256-bit descriptors (ORB/BRIEF,
 * 32 bytes), Hamming distance by XOR + popcount, brute-force best / second-best search.
 * Integer only; DSPs have a popcount instruction. */
#ifndef VIO_HAMMING_H
#define VIO_HAMMING_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

int vio_hamming256(const uint8_t a[32], const uint8_t b[32]);

/* For each of the nq query descriptors (rows of 32 bytes), the nearest of the nt train
 * descriptors: best[i] index (-1 if nt == 0), d1[i] its distance, d2[i] the second-best
 * distance (256 if none). */
void vio_match_nn2(int nq, const uint8_t *q, int nt, const uint8_t *t, int *best, int *d1, int *d2);

#ifdef __cplusplus
}
#endif
#endif
