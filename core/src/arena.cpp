#include "vio/arena.h"

#include <stdint.h>

extern "C" void vio_arena_init(VioArena *a, void *mem, size_t capacity)
{
    a->base = static_cast<unsigned char *>(mem);
    a->capacity = capacity;
    a->used = 0;
    a->peak = 0;
}

extern "C" void *vio_arena_alloc(VioArena *a, size_t bytes, size_t align)
{
    const uintptr_t p = reinterpret_cast<uintptr_t>(a->base) + a->used;
    const uintptr_t q = (p + align - 1) & ~(static_cast<uintptr_t>(align) - 1);
    const size_t need = static_cast<size_t>(q - p) + bytes;
    if (a->used + need > a->capacity) return nullptr;
    a->used += need;
    if (a->used > a->peak) a->peak = a->used;
    return reinterpret_cast<void *>(q);
}

extern "C" size_t vio_arena_mark(const VioArena *a) { return a->used; }
extern "C" void vio_arena_release(VioArena *a, size_t mark) { a->used = mark; }
extern "C" void vio_arena_reset_peak(VioArena *a) { a->peak = a->used; }
