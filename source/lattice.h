// SPDX-License-Identifier: GPL-3.0-only
#ifndef INC_LATTICE_H
#define INC_LATTICE_H

#include "iohandler.h"

// One set of GLSM equations serves all negative supports of a divisor.
// TryCount returns false when the caller should use PolyLib instead.
class LatticeCounter
{
  public:
    LatticeCounter(const CInternalData &id, const i32vec64 &divisor);
    bool TryCount(uint64_t support, uint64_t &count) const;

  private:
    // The inequality a.x >= rhs, or equality during substitution.
    struct Row
    {
        std::vector<int64_t> a;
        int64_t rhs;
        void Negate();
        bool Combine(const Row &p, int64_t x, const Row &q, int64_t y);
    };

    struct Step
    {
        size_t variable;
        std::vector<Row> bounds;
    };

    static bool Lift(const std::vector<Step> &steps, size_t depth,
                     std::vector<int64_t> &point, uint64_t &count, size_t &visits);

    std::vector<Row> constraints;
    size_t variables = 0;
};

#endif
