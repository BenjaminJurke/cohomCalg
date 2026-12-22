// SPDX-License-Identifier: GPL-3.0-only
#ifndef INC_LATTICE_H
#define INC_LATTICE_H

#include <memory>
#include "iohandler.h"

// Adds unsigned numbers and returns false if the sum exceeds 64 bits.
inline bool AddChecked(uint64_t &sum, uint64_t value)
{
    sum += value;
    return sum >= value;
}

// One set of GLSM equations serves all negative supports of a divisor.
class LatticeCounter
{
  public:
    enum Result
    {
        COUNTED,      // count is exact and can be zero
        EMPTY,        // no solution, conflict explains why
        INFINITE,     // some exponent has no bound, so the fan is not complete
        TOO_LARGE,    // the exact count exceeds 64 bits
        UNSUPPORTED,  // the caller should use PolyLib instead
        STOPPED       // too many steps, not a result of Count
    };

    // With equivariant set, counts only the exponents with the characters that
    // follow the charges in divisor, one for each action.
    LatticeCounter(const CInternalData &id, const i32vec64 &divisor, bool equivariant = false);
    ~LatticeCounter();

    // After EMPTY, conflict contains coordinates whose signs alone rule out a
    // solution. Every support that agrees with this one there is empty as well.
    Result Count(uint64_t support, uint64_t &count, uint64_t &conflict);

    // Lists the exponents instead of counting them. Returns STOPPED after the
    // given number of steps.
    Result List(uint64_t support, size_t limit, std::vector<std::vector<int32_t> > &out);

  private:
    // The inequality a.x >= rhs, or equality during substitution. The origin
    // contains the coordinates whose signs were used to derive it.
    struct Row
    {
        std::vector<int64_t> a;
        int64_t rhs;
        uint64_t origin;
        double Norm() const;
        bool Combine(const Row &p, int64_t x, const Row &q, int64_t y);
    };

    // The same inequalities without an allocation for each of them. Threads
    // would have to wait for each other in the allocator of the C library.
    struct Table
    {
        size_t width;                  // number of variables
        std::vector<int64_t> a;        // one row after the other
        std::vector<int64_t> rhs;
        std::vector<uint64_t> origin;

        size_t Size() const { return rhs.size(); }
        const int64_t *operator[](size_t row) const { return a.data() + row * width; }
        int64_t *operator[](size_t row) { return a.data() + row * width; }
        void Clear(size_t w);
        void Add(const int64_t *row, int64_t r, uint64_t o);
        bool AddProjection(const Table &t, size_t lower, size_t upper, size_t variable);
    };

    struct Step
    {
        size_t variable;
        Table bounds;
    };

    // Inequalities that share no variables with those of other blocks.
    struct Block
    {
        Table rows;
        size_t variables;
    };
    typedef std::vector<Block> Form;

    class Points;

    static bool Solve(std::vector<Row> &equations, std::vector<Row> &constraints, bool change, bool &changed);
    void AddForm(const std::vector<Row> &constraints);

    // Elimination of the variables in this sequence, or with few inequalities
    // if it is empty. The variable last is restored first unless it is SIZE_MAX.
    Result Project(const Block &block, uint64_t support, const std::vector<size_t> &sequence, size_t last,
                   uint64_t &conflict, bool dropRedundant = true);
    void FindLongSequence(const Block &block, uint64_t support, std::vector<size_t> &sequence, uint64_t &conflict);
    Result CountForm(const Form &form, uint64_t support, size_t limit, bool longestFirst, bool &skipped,
                     uint64_t &count, uint64_t &conflict);

    // The same solutions in different variables. The first form can use an
    // arbitrary basis, the second one has the exponents as variables.
    std::vector<Form> forms;
    size_t numCoordinates;

    // Memory that is used again for each support
    Table rows, remaining;
    std::vector<size_t> order;
    std::vector<Step> steps;
    std::unique_ptr<Points> points;
};

#endif
