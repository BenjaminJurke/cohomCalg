// SPDX-License-Identifier: GPL-3.0-only
#ifndef INC_EXACTSEQ_H
#define INC_EXACTSEQ_H

#include <cstddef>
#include <map>
#include <stdint.h>
#include <string>
#include <vector>

// An exact fraction. Throws overflow_error instead of returning a wrong value.
class Rational
{
    int64_t num, den;    // den > 0, no common divisor

  public:
    Rational(int64_t value = 0) : num(value), den(1) {}
    Rational(int64_t n, int64_t d);

    int64_t Num() const { return num; }
    int64_t Den() const { return den; }
    int     Sign() const { return (num > 0) - (num < 0); }
    int64_t Floor() const { return num / den - (num % den < 0); }
    int64_t Ceil() const { return num / den + (num % den > 0); }

    friend Rational operator+(const Rational &a, const Rational &b);
    friend Rational operator-(const Rational &a) { return Rational(-a.num, a.den); }
    friend Rational operator-(const Rational &a, const Rational &b) { return a + -b; }
    friend Rational operator*(const Rational &a, const Rational &b);
    friend Rational operator/(const Rational &a, const Rational &b);
    friend bool operator==(const Rational &a, const Rational &b) { return a.num == b.num && a.den == b.den; }
    friend bool operator<(const Rational &a, const Rational &b) { return (a - b).Sign() < 0; }
};

// A number that can depend on unknown dimensions: constant + sum of terms.
struct LinearForm
{
    Rational constant;
    std::map<size_t, Rational> terms;    // no zeros

    LinearForm(int64_t value = 0) : constant(value) {}
    bool IsConstant() const { return terms.empty(); }
    bool IsZero() const { return terms.empty() && !constant.Sign(); }
    void Add(const LinearForm &other, const Rational &factor);

    friend LinearForm operator+(LinearForm a, const LinearForm &b) { a.Add(b, 1); return a; }
    friend LinearForm operator-(LinearForm a, const LinearForm &b) { a.Add(b, -1); return a; }
    friend LinearForm operator*(const Rational &x, const LinearForm &a) { LinearForm b; b.Add(a, x); return b; }
};

// Dimensions h^0, h^1, ... of the cohomology groups of a sheaf.
typedef std::vector<LinearForm> Cohomology;

// Unknown dimensions with everything that is known about them. All unknowns
// are nonnegative integers.
class LinearSystem
{
    std::vector<LinearForm> values;       // of each unknown, in terms of the free ones before it
    std::vector<bool> solved;
    std::vector<int64_t> limits;          // upper bounds of the unknowns, or INT64_MAX
    std::vector<LinearForm> positive;     // these are not negative
    bool consistent = true;
    mutable uint64_t budget = UINT64_MAX; // entries that the simplex method can still change

    int64_t Limit(const LinearForm &form) const;

  public:
    struct Range
    {
        int64_t low = 0, high = 0;
        bool bounded = false;             // without this, high has no meaning
    };

    LinearForm NewUnknown();
    LinearForm Reduce(const LinearForm &form) const;
    void RequireZero(const LinearForm &form);
    void RequireNonNegative(const LinearForm &form);

    // The long exact sequence of 0 -> A -> B -> C -> 0. Its maps have ranks
    // that are not negative, and that is all exactness says about dimensions.
    void RequireExact(const Cohomology &a, const Cohomology &b, const Cohomology &c);

    // Finds the equations that follow from the inequalities.
    void Simplify();

    // Results are weaker, but still true, if this is not sufficient.
    void SetBudget(uint64_t steps) { budget = steps; }

    bool IsConsistent() const { return consistent; }
    // The ranges of forms as they were built from the unknowns. If the numbers are
    // too large for the calculation, the range is weaker or has no upper bound.
    std::vector<Range> GetRanges(const std::vector<LinearForm> &forms) const;
};

#endif
