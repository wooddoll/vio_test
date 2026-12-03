/* Bump allocator for all hot-path work buffers (dev_plan 1.2 "메모리").
 * The caller owns the memory block; its size is the runtime budget. */
#ifndef VIO_ARENA_H
#define VIO_ARENA_H

#include <stddef.h>

typedef struct VioArena {
    unsigned char *base;
    size_t capacity;
    size_t used;
    size_t peak; /* high-water mark since init or vio_arena_reset_peak() */
} VioArena;

#ifdef __cplusplus
extern "C" {
#endif
void vio_arena_init(VioArena *a, void *mem, size_t capacity);
/* Returns NULL when the budget is exhausted. align must be a power of two. */
void *vio_arena_alloc(VioArena *a, size_t bytes, size_t align);
size_t vio_arena_mark(const VioArena *a);
void vio_arena_release(VioArena *a, size_t mark);
void vio_arena_reset_peak(VioArena *a);
#ifdef __cplusplus
}

#include "vio/config.h"

namespace vio {
/* n elements of T, padded to a multiple of LANES, 64-byte aligned. */
template <class T>
inline T *arena_array(VioArena *a, int n)
{
    return static_cast<T *>(vio_arena_alloc(a, sizeof(T) * static_cast<size_t>(pad_lanes(n)), 64));
}
}  // namespace vio
#endif

#endif
