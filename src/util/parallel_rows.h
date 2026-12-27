#pragma once

// Parallel loop over the box [x0, x1) x [y0, y1) x [z0, z1) of a grid, handed
// out as rows contiguous in memory: row(x, y, za, zb) does z = za .. zb - 1.
//
// The cells are split evenly between the threads, as by collapse(3) with a
// static schedule, so a grid thin along any axis still uses every thread and
// the threads keep the same cells from loop to loop. Unlike collapse(3), the
// loop over z is a plain one, and the row can hold pointers to its neighbours.
// `row` must not throw.

#include "config/config.h"

#include <omp.h>
#include <algorithm>
#include <cstddef>

namespace PIC {

template <class Row>
void parallel_rows(index_t x0, index_t x1, index_t y0, index_t y1, index_t z0, index_t z1, const Row& row)
{
    if (x1 <= x0 || y1 <= y0 || z1 <= z0) return;
    const std::size_t ny = y1 - y0, nz = z1 - z0;
    const std::size_t total = (x1 - x0) * ny * nz;

#pragma omp parallel
    {
        const std::size_t threads = omp_get_num_threads(), t = omp_get_thread_num();
        const std::size_t share = total / threads, rest = total % threads;
        std::size_t at = t * share + std::min(t, rest);
        const std::size_t end = at + share + (t < rest ? 1 : 0);
        while (at < end)
        {
            const std::size_t r = at / nz, z = at % nz;
            const std::size_t len = std::min(nz - z, end - at);
            row(static_cast<index_t>(x0 + r / ny), static_cast<index_t>(y0 + r % ny),
                static_cast<index_t>(z0 + z), static_cast<index_t>(z0 + z + len));
            at += len;
        }
    }
}

} // namespace PIC
