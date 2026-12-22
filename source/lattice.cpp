// SPDX-License-Identifier: GPL-3.0-only
// Integer projection and lifting, adapted from the cohomCalg WebAssembly
// solver. Eliminate unit pivots before choosing the signs of the exponents.
#include "lattice.h"
#include "main.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>

using namespace std;

namespace
{
    // These are thresholds for switching to PolyLib, not input limits.
    // Products in Combine are bounded by (coefficientLimit+1)^2. For points,
    // even 64 products of (coefficientLimit+1) * pointLimit fit in int64_t.
    constexpr int64_t coefficientLimit = 1000000000;
    constexpr int64_t pointLimit = 100000000;
    constexpr size_t rowLimit = 1024;

    // Smaller numbers do not come near these limits. Larger ones are reduced,
    // but only in steps that shorten a vector noticeably. There could be
    // millions of tiny ones.
    constexpr int64_t smallNumber = 1000;
    constexpr double enoughProgress = 0.99;

    // Small counts are finished before looking up partial counts pays off.
    // Later, a table with few successful lookups is not worth its memory.
    constexpr size_t visitsBeforeReuse = 1000;
    constexpr size_t lookupsBeforeCheck = 50000;
    constexpr size_t reuseLimit = 8000000;  // stored numbers, 64 MB

    // Try another sequence of the variables after so many steps at first.
    constexpr size_t firstVisitLimit = 50000;

    int64_t Gcd(int64_t a, int64_t b)
    {
        while (b)
        {
            const int64_t r = a % b;
            a = b;
            b = r;
        }
        return a;
    }

    int64_t FloorDiv(int64_t x, int64_t positive)
    {
        return x / positive - (x % positive < 0);
    }

    // The bound y <= (p + q*x) / m on the last coordinate, with m > 0.
    struct Line
    {
        int64_t p, q, m;
        int64_t Floor(int64_t x) const { return FloorDiv(p + q * x, m); }

        // Compare the real values. Remainders are smaller than coefficientLimit.
        bool Below(const Line &other, int64_t x) const
        {
            const int64_t f = Floor(x), g = other.Floor(x);
            if (f != g) return f < g;
            return (p + q * x - f * m) * other.m < (other.p + other.q * x - g * other.m) * m;
        }
    };

    // Sum of floor((a*i + b) / m) for 0 <= i < n with 0 <= a, b < m. Exchange
    // the coordinates of the triangle as in the Euclidean algorithm. All terms
    // are positive and the sum is at most n^2.
    int64_t TriangleSum(int64_t n, int64_t m, int64_t a, int64_t b)
    {
        int64_t sum = 0;
        for (;;)
        {
            sum += n * (n - 1) / 2 * (a / m) + n * (b / m);
            a %= m;
            b %= m;
            const int64_t top = a * n + b;
            if (top < m) return sum;
            n = top / m;
            b = top % m;
            swap(m, a);
        }
    }

    // Sum of the smallest floor over lo <= x <= hi. Follow the line that is
    // lowest at x to the last position where no other line is below it.
    // Returns false if a value exceeds pointLimit.
    bool SumOfMinima(const vector<Line> &lines, int64_t lo, int64_t hi, int64_t &sum)
    {
        while (lo <= hi)
        {
            // Among equal values the smallest slope stays lowest.
            const Line *low = &lines.front();
            for (const auto &line : lines)
                if (line.Below(*low, lo) ||
                    (!low->Below(line, lo) && line.q * low->m < low->q * line.m)) low = &line;
            int64_t last = hi;
            for (const auto &line : lines)
            {
                if (!line.Below(*low, last)) continue;
                int64_t good = lo;
                while (last - good > 1)
                {
                    const int64_t middle = good + (last - good) / 2;
                    (line.Below(*low, middle) ? last : good) = middle;
                }
                last = good;
            }

            // The value is linear, so its limits are attained at the ends.
            const int64_t first = low->Floor(lo);
            if (abs(first) > pointLimit || abs(low->Floor(last)) > pointLimit) return false;
            const int64_t n = last - lo + 1, slope = FloorDiv(low->q, low->m);
            sum += n * first + n * (n - 1) / 2 * slope +
                   TriangleSum(n, low->m, low->q - slope * low->m, low->p + low->q * lo - first * low->m);
            lo = last + 1;
        }
        return true;
    }
}

// The destination can be p. Discard the whole projection on overflow risk.
bool LatticeCounter::Row::Combine(const Row &p, int64_t x, const Row &q, int64_t y)
{
    rhs = p.rhs * x + q.rhs * y;
    if (abs(rhs) > coefficientLimit) return false;
    origin = p.origin | q.origin;
    a.resize(p.a.size());
    for (size_t j = 0; j < a.size(); ++j)
    {
        a[j] = p.a[j] * x + q.a[j] * y;
        if (abs(a[j]) > coefficientLimit) return false;
    }
    return true;
}

void LatticeCounter::Table::Clear(size_t w)
{
    width = w;
    a.clear();
    rhs.clear();
    origin.clear();
}

void LatticeCounter::Table::Add(const int64_t *row, int64_t r, uint64_t o)
{
    a.insert(a.end(), row, row + width);
    rhs.push_back(r);
    origin.push_back(o);
}

// Eliminates the variable from a lower and an upper bound of another table.
// Returns false on overflow risk.
bool LatticeCounter::Table::AddProjection(const Table &t, size_t lower, size_t upper, size_t variable)
{
    const int64_t *p = t[lower], *q = t[upper];
    const int64_t x = -q[variable], y = p[variable];
    const int64_t r = t.rhs[lower] * x + t.rhs[upper] * y;
    bool small = abs(r) <= coefficientLimit;
    for (size_t j = 0; j < width; ++j)
    {
        const int64_t v = p[j] * x + q[j] * y;
        small = small && abs(v) <= coefficientLimit;
        a.push_back(v);
    }
    rhs.push_back(r);
    origin.push_back(t.origin[lower] | t.origin[upper]);
    return small;
}

namespace
{
// Partial counts by the numbers they depend on. A hash table with open
// addressing that keeps its memory when it is cleared.
class PartialCounts
{
    size_t width = 0;
    vector<int64_t> keys;
    vector<uint64_t> counts;
    vector<size_t> slots;    // index + 1, or zero for a free slot

    size_t Slot(const int64_t *key) const
    {
        uint64_t hash = 0;
        for (size_t i = 0; i < width; ++i)
        {
            hash = (hash ^ uint64_t(key[i])) * 0x9E3779B97F4A7C15ULL;
            hash ^= hash >> 32;
        }
        size_t slot = hash & (slots.size() - 1);
        while (slots[slot] && !equal(key, key + width, &keys[(slots[slot] - 1) * width]))
            slot = (slot + 1) & (slots.size() - 1);
        return slot;
    }

  public:
    void Clear(size_t w)
    {
        width = w;
        keys.clear();
        counts.clear();
        slots.assign(64, 0);
    }

    const uint64_t *Find(const vector<int64_t> &key) const
    {
        const size_t index = slots[Slot(key.data())];
        return index ? &counts[index - 1] : nullptr;
    }

    void Add(const vector<int64_t> &key, uint64_t count)
    {
        if (2 * counts.size() >= slots.size())
        {
            slots.assign(4 * slots.size(), 0);
            for (size_t i = 0; i < counts.size(); ++i) slots[Slot(&keys[i * width])] = i + 1;
        }
        keys.insert(keys.end(), key.begin(), key.end());
        counts.push_back(count);
        slots[Slot(key.data())] = counts.size();
    }
};
}

// Real projection can introduce integer points with no integral lift.
// Intersect the actual integer bounds on the way back. The last two
// coordinates have a closed formula, so that no point is ever visited.
class LatticeCounter::Points
{
    // The partial counts and the key for each number of remaining steps
    struct Known
    {
        bool ready;
        size_t lookups, hits;
        vector<int64_t> key;
        PartialCounts counts;
    };

    const vector<Step> &steps;
    size_t size, visits, limit, stored;
    vector<int64_t> point;
    vector<Line> lines[2];
    vector<Known> known;

    // What the coordinates restored so far leave of a bound.
    int64_t Remainder(const Table &bounds, size_t row, size_t depth) const
    {
        const int64_t *a = bounds[row];
        int64_t c = bounds.rhs[row];
        for (size_t s = depth; s < size; ++s) c -= a[steps[s].variable] * point[steps[s].variable];
        return c;
    }

  public:
    explicit Points(const vector<Step> &s) : steps(s) {}

    // Returns STOPPED if more than maximum steps are necessary.
    Result CountAll(size_t variables, size_t maximum, uint64_t &count)
    {
        size = variables;
        limit = maximum;
        visits = stored = 0;
        point.resize(size);
        if (known.size() < size) known.resize(size);
        for (auto &k : known) k.ready = false;
        return Count(size, count);
    }

    // The length of the interval for the coordinate that is restored first.
    double FirstLength(size_t variables) const
    {
        const Step &step = steps[variables-1];
        double lo = -HUGE_VAL, hi = HUGE_VAL;
        for (size_t k = 0; k < step.bounds.Size(); ++k)
        {
            const double a = double(step.bounds[k][step.variable]), c = double(step.bounds.rhs[k]);
            if (a > 0) lo = max(lo, c / a);
            else hi = min(hi, c / a);
        }
        return max(hi - lo, 1.0);
    }

    // Adds the number of points for the given values of the coordinates
    // that were eliminated in the steps after the first depth ones.
    Result Count(size_t depth, uint64_t &count)
    {
        if (!depth) return AddChecked(count, 1) ? COUNTED : TOO_LARGE;
        const Step &step = steps[depth-1];
        int64_t lo, hi;
        const bool supported = GetRange(depth, lo, hi);
        if (hi < lo) return COUNTED;
        if (!supported) return UNSUPPORTED;
        if (depth == 1) return AddChecked(count, uint64_t(hi - lo + 1)) ? COUNTED : TOO_LARGE;
        if (depth == 2)
        {
            // Projection guarantees that the lower bounds do not exceed the
            // upper bounds between lo and hi. An interval without integers
            // then contributes floor(upper) + floor(-lower) + 1 = 0.
            const Step &last = steps[0];
            lines[0].clear();
            lines[1].clear();
            for (size_t k = 0; k < last.bounds.Size(); ++k)
            {
                const int64_t a = last.bounds[k][last.variable];
                lines[a > 0].push_back({-Remainder(last.bounds, k, depth), last.bounds[k][step.variable], abs(a)});
            }
            int64_t sum = hi - lo + 1;
            if (!SumOfMinima(lines[0], lo, hi, sum) || !SumOfMinima(lines[1], lo, hi, sum)) return UNSUPPORTED;
            return AddChecked(count, uint64_t(sum)) ? COUNTED : TOO_LARGE;
        }

        // The rest of the count depends only on the remaining bounds, which
        // are often the same for many values of the coordinates so far.
        Known *reuse = visits > visitsBeforeReuse && depth < size ? &known[depth] : nullptr;
        if (reuse && reuse->ready && reuse->lookups > lookupsBeforeCheck && 8 * reuse->hits < reuse->lookups)
            reuse = nullptr;
        if (reuse)
        {
            reuse->key.clear();
            for (size_t s = 0; s < depth; ++s)
                for (size_t k = 0; k < steps[s].bounds.Size(); ++k)
                    reuse->key.push_back(Remainder(steps[s].bounds, k, depth));
            if (!reuse->ready)
            {
                reuse->ready = true;
                reuse->lookups = reuse->hits = 0;
                reuse->counts.Clear(reuse->key.size());
            }
            ++reuse->lookups;
            const uint64_t *found = reuse->counts.Find(reuse->key);
            if (found)
            {
                ++reuse->hits;
                return AddChecked(count, *found) ? COUNTED : TOO_LARGE;
            }
        }
        uint64_t total = 0;
        for (int64_t v = lo; v <= hi; ++v)
        {
            if (++visits > limit) return STOPPED;
            point[step.variable] = v;
            const Result result = Count(depth - 1, total);
            if (result != COUNTED) return result;
        }
        // The calls for smaller depths have not changed the key.
        if (reuse && stored < reuseLimit)
        {
            stored += reuse->key.size() + 4;
            reuse->counts.Add(reuse->key, total);
        }
        return AddChecked(count, total) ? COUNTED : TOO_LARGE;
    }

    Result ListAll(size_t variables, size_t maximum, vector<vector<int64_t> > &out)
    {
        size = variables;
        limit = maximum;
        visits = 0;
        point.resize(size);
        return List(size, out);
    }

  private:
    // The range of the coordinate that is restored in the step before depth
    bool GetRange(size_t depth, int64_t &lo, int64_t &hi) const
    {
        const Step &step = steps[depth-1];
        lo = INT64_MIN;
        hi = INT64_MAX;
        for (size_t k = 0; k < step.bounds.Size(); ++k)
        {
            const int64_t c = Remainder(step.bounds, k, depth), a = step.bounds[k][step.variable];
            if (a > 0) lo = max(lo, -FloorDiv(-c, a));
            else hi = min(hi, FloorDiv(-c, -a));
        }
        return lo >= -pointLimit && hi <= pointLimit;
    }

    Result List(size_t depth, vector<vector<int64_t> > &out)
    {
        if (!depth)
        {
            out.push_back(point);
            return COUNTED;
        }
        int64_t lo, hi;
        const bool supported = GetRange(depth, lo, hi);
        if (hi < lo) return COUNTED;
        if (!supported) return UNSUPPORTED;
        for (int64_t v = lo; v <= hi; ++v)
        {
            if (++visits > limit) return STOPPED;
            point[steps[depth-1].variable] = v;
            const Result result = List(depth - 1, out);
            if (result != COUNTED) return result;
        }
        return COUNTED;
    }
};

// The square of the length. Only decides about steps that are exact anyway.
double LatticeCounter::Row::Norm() const
{
    double sum = 0;
    for (int64_t v : a) sum += double(v) * double(v);
    return sum;
}

// The rank modulo a prime cannot exceed the actual rank. In the very unlikely
// case that it is smaller, PolyLib counts the solutions.
static bool AreIndependent(vector<vector<int64_t> > rows)
{
    constexpr int64_t prime = 2147483647;
    size_t rank = 0;
    for (size_t j = 0; j < rows.front().size() && rank < rows.size(); ++j)
    {
        size_t pivot = rank;
        while (pivot < rows.size() && rows[pivot][j] % prime == 0) ++pivot;
        if (pivot == rows.size()) continue;
        swap(rows[rank], rows[pivot]);
        for (size_t i = rank + 1; i < rows.size(); ++i)
        {
            const int64_t x = rows[rank][j], y = rows[i][j];
            for (size_t k = j; k < rows[i].size(); ++k)
                rows[i][k] = (rows[i][k] * x % prime - rows[rank][k] * y % prime) % prime;
        }
        ++rank;
    }
    return rank == rows.size();
}

LatticeCounter::LatticeCounter(const CInternalData &id, const i32vec64 &divisor, bool equivariant)
{
    // Each action of order m adds the equation w.x - m*t = c with an integer t
    // that has no sign condition.
    const size_t coordinates = id.GetNumCoordinates(), charge = id.GetNumGLSMch();
    numCoordinates = coordinates;
    const size_t actions = equivariant ? id.GetActions().size() : 0, n = coordinates + actions;
    const Row zero{vector<int64_t>(n), 0, 0};
    vector<Row> equations(charge + actions, zero);
    for (size_t j = 0; j < actions; ++j)
    {
        const auto &action = id.GetActions()[j];
        for (size_t i = 0; i < coordinates; ++i) equations[charge+j].a[i] = action.weights[i];
        equations[charge+j].a[coordinates+j] = -int64_t(action.order);
        equations[charge+j].rhs = divisor.x[charge+j];
    }
    for (size_t j = 0; j < charge; ++j)
    {
        for (size_t i = 0; i < coordinates; ++i)
            equations[j].a[i] = id.GetInternalCoordData()[i].GLSMch.x[j];
        equations[j].rhs = divisor.x[j];
    }

    // The exponents do not depend on the basis of the charges. Subtract
    // multiples of the equations from each other while this shortens them.
    for (bool changed = true; changed; )
    {
        changed = false;
        for (auto &row : equations)
            for (const auto &other : equations)
            {
                double product = 0;
                for (size_t i = 0; i < n; ++i) product += double(row.a[i]) * double(other.a[i]);
                const double q = round(product / other.Norm());
                Row next;
                if (&row != &other && fabs(q) >= 1 && fabs(q) <= coefficientLimit &&
                    next.Combine(row, 1, other, -int64_t(q)) && next.Norm() < enoughProgress * row.Norm())
                {
                    row = next;
                    changed = true;
                }
            }
    }

    // Each of the first rows tests whether an original exponent is >= 0.
    // Keep these tests in the free variables as the equations are reduced.
    vector<Row> constraints(coordinates, zero);
    for (size_t i = 0; i < coordinates; ++i)
    {
        constraints[i].a[i] = 1;
        constraints[i].origin = id.GetInternalCoordData()[i].liVar;
    }

    // Leave dependent equations to the error path. Prefer the form with short
    // coefficients. If it has other variables than the exponents, equal partial
    // counts can be rare, so that both forms are needed.
    vector<vector<int64_t> > charges;
    for (const auto &row : equations) charges.push_back(row.a);
    if (!AreIndependent(charges)) return;
    bool changed = false;
    for (bool change : {true, false})
    {
        vector<Row> e = equations, c = constraints;
        if (Solve(e, c, change, changed))
        {
            AddForm(c);
            if (!changed) break;
        }
    }
    points.reset(new Points(steps));
}

// Eliminates the equations, so that the constraints describe all solutions in
// the remaining variables. Without a unit coefficient, either changes the
// variables or retains the equation. Returns false on overflow risk.
bool LatticeCounter::Solve(vector<Row> &equations, vector<Row> &constraints, bool change, bool &changed)
{
    const size_t n = constraints.front().a.size();
    vector<bool> active(n, true);
    bool solvable = true;

    // Changes the variables such that q times column k is subtracted from
    // column j, or from the right-hand sides for j = n. Returns false on
    // overflow risk.
    const auto subtract = [&](size_t j, size_t k, int64_t q)
    {
        for (auto *list : {&equations, &constraints})
            for (auto &row : *list)
            {
                int64_t &value = j < n ? row.a[j] : row.rhs;
                value -= q * row.a[k];
                if (abs(value) > coefficientLimit) return false;
            }
        return true;
    };
    while (!equations.empty())
    {
        // Without a common divisor of the coefficients an equation always has
        // integer solutions.
        for (auto &row : equations)
        {
            int64_t g = 0;
            for (int64_t a : row.a) g = Gcd(g, abs(a));
            if (!g) return false;
            solvable = solvable && row.rhs % g == 0;
            for (auto &a : row.a) a /= g;
            row.rhs /= g;
        }

        // Unit pivots give integral substitutions without congruence conditions.
        // Prefer a sparse column to limit fill during elimination.
        size_t best = n, index = 0, cost = equations.size() + 1;
        for (size_t k = 0; k < equations.size(); ++k)
            for (size_t i = 0; i < n; ++i)
                if (abs(equations[k].a[i]) == 1)
                {
                    size_t c = 0;
                    for (const auto &row : equations) c += row.a[i] != 0;
                    if (c < cost) { cost = c; best = i; index = k; }
                }
        if (best == n && !change)
        {
            // Retain the remaining equations as pairs of inequalities.
            for (auto &row : equations)
            {
                constraints.push_back(row);
                for (auto &a : row.a) a = -a;
                row.rhs = -row.rhs;
                constraints.push_back(row);
            }
            break;
        }
        if (best == n)
        {
            // Take the variable x_i with the smallest coefficient and replace it
            // by x_i - q*x_j for the others, as in the Euclidean algorithm. This
            // invertible change of the variables reduces the other coefficients
            // in its equation to at most half of the smallest one.
            changed = true;
            int64_t smallest = INT64_MAX;
            for (size_t k = 0; k < equations.size(); ++k)
                for (size_t i = 0; i < n; ++i)
                {
                    const int64_t a = abs(equations[k].a[i]);
                    if (a && a < smallest) { smallest = a; best = i; index = k; }
                }
            for (size_t j = 0; j < n; ++j)
            {
                const int64_t a = equations[index].a[j], b = equations[index].a[best];
                const int64_t q = FloorDiv(2 * (b > 0 ? a : -a) + smallest, 2 * smallest);
                if (j != best && q && !subtract(j, best, q)) return false;
            }
            continue;
        }
        const Row pivot = equations[index];
        equations.erase(equations.begin() + index);
        active[best] = false;
        for (auto *list : {&equations, &constraints})
            for (auto &row : *list)
                if (row.a[best] && !row.Combine(row, 1, pivot, -row.a[best] * pivot.a[best]))
                    return false;

        // The columns of the constraints are vectors of exponents, and the
        // right-hand sides are the origin. Shorten both if numbers are large.
        bool again = false;
        for (const auto &row : constraints)
        {
            again = again || abs(row.rhs) > smallNumber;
            for (int64_t a : row.a) again = again || abs(a) > smallNumber;
        }
        while (change && again)
        {
            again = false;
            for (size_t j = 0; j <= n; ++j)
                for (size_t k = 0; k < n; ++k)
                {
                    if (k == j || !active[k] || (j < n && !active[j])) continue;
                    double product = 0, norm = 0, old = 0, now = 0;
                    for (const auto &row : constraints)
                    {
                        const double v = double(j < n ? row.a[j] : row.rhs), w = double(row.a[k]);
                        product += v * w;
                        norm += w * w;
                        old += v * v;
                    }
                    const double q = round(product / norm);
                    if (!(fabs(q) >= 1 && fabs(q) <= coefficientLimit)) continue;
                    for (const auto &row : constraints)
                    {
                        const double v = double(j < n ? row.a[j] : row.rhs) - q * double(row.a[k]);
                        now += v * v;
                    }
                    if (now >= enoughProgress * old) continue;
                    if (!subtract(j, k, int64_t(q))) return false;
                    again = changed = true;
                }
        }
    }
    if (!solvable) constraints.assign(1, Row{vector<int64_t>(n), 1, 0});

    // Drop the eliminated variables.
    for (auto &row : constraints)
    {
        size_t dst = 0;
        for (size_t i = 0; i < n; ++i)
            if (active[i]) row.a[dst++] = row.a[i];
        row.a.resize(dst);
    }
    return true;
}

// Splits the variables into blocks that no inequality connects.
void LatticeCounter::AddForm(const vector<Row> &constraints)
{
    // Join the variables of each inequality. Inequalities without variables
    // only test constants.
    const size_t variables = constraints.front().a.size();
    vector<uint64_t> joined(1, 0);
    vector<uint64_t> used;
    for (const auto &row : constraints)
    {
        uint64_t mask = 0;
        for (size_t i = 0; i < variables; ++i)
            if (row.a[i]) mask |= 1ULL << i;
        used.push_back(mask);
        for (size_t i = joined.size(); mask && i-- > 1; )
            if (joined[i] & mask)
            {
                mask |= joined[i];
                joined.erase(joined.begin() + i);
            }
        if (mask) joined.push_back(mask);
    }
    forms.push_back(Form());
    for (uint64_t mask : joined)
    {
        forms.back().push_back(Block());
        Block &block = forms.back().back();
        block.variables = CBits::CountBits(mask);
        block.rows.Clear(block.variables);
        for (size_t k = 0; k < constraints.size(); ++k)
        {
            if ((used[k] & mask) != used[k] || !used[k] != !mask) continue;
            vector<int64_t> a;
            for (size_t i = 0; i < variables; ++i)
                if (mask >> i & 1) a.push_back(constraints[k].a[i]);
            block.rows.Add(a.data(), constraints[k].rhs, constraints[k].origin);
        }
        if (steps.size() < block.variables) steps.resize(block.variables);
    }
}

LatticeCounter::~LatticeCounter() {}

LatticeCounter::Result LatticeCounter::Count(uint64_t support, uint64_t &count, uint64_t &conflict)
{
    // The first attempt nearly always succeeds. A form or a sequence of the
    // variables can take very long though, while another one is fast. Take
    // turns with growing limits, which costs a constant factor at most.
    size_t limit = firstVisitLimit;
    for (;;)
    {
        size_t stopped = 0;
        for (const auto &form : forms)
            for (bool longestFirst : {false, true})
            {
                bool skipped = false;
                const Result result = CountForm(form, support, limit, longestFirst, skipped, count, conflict);
                if (skipped) continue;
                if (result == STOPPED) ++stopped;
                else if (result != UNSUPPORTED) return result;
            }
        if (!stopped) return UNSUPPORTED;
        // No need to interrupt the only attempt that is left.
        limit = stopped == 1 ? SIZE_MAX : 4 * limit;
    }
}

LatticeCounter::Result LatticeCounter::List(uint64_t support, size_t limit, vector<vector<int32_t> > &out)
{
    for (const auto &form : forms)
    {
        // Each block determines the exponents of some coordinates.
        out.assign(1, vector<int32_t>(numCoordinates, 0));
        Result result = COUNTED;
        for (size_t i = 0; i < form.size() && result == COUNTED; ++i)
        {
            const Table &constraints = form[i].rows;
            vector<vector<int64_t> > values;
            uint64_t conflict;
            result = Project(form[i], support, vector<size_t>(), SIZE_MAX, conflict);
            if (result == COUNTED) result = points->ListAll(form[i].variables, limit, values);
            vector<vector<int32_t> > longer;
            for (const auto &exponents : out)
                for (const auto &value : values)
                {
                    longer.push_back(exponents);
                    for (size_t k = 0; k < constraints.Size(); ++k)
                    {
                        int64_t exponent = -constraints.rhs[k];
                        for (size_t j = 0; j < value.size(); ++j) exponent += constraints[k][j] * value[j];
                        if (abs(exponent) > pointLimit) return UNSUPPORTED;
                        size_t coordinate = 0;
                        while (constraints.origin[k] >> coordinate > 1) ++coordinate;
                        longer.back()[coordinate] = int32_t(exponent);
                    }
                }
            swap(out, longer);
        }
        if (result != UNSUPPORTED) return result;
    }
    return UNSUPPORTED;
}

LatticeCounter::Result LatticeCounter::CountForm(const Form &form, uint64_t support, size_t limit, bool longestFirst,
                                                 bool &skipped, uint64_t &count, uint64_t &conflict)
{
    vector<vector<size_t> > sequences(form.size());
    skipped = longestFirst;
    for (size_t i = 0; longestFirst && i < form.size(); ++i)
        if (form[i].variables > 2)
        {
            FindLongSequence(form[i], support, sequences[i], conflict);
            skipped = skipped && sequences[i].empty();
        }
    if (skipped) return STOPPED;

    uint64_t total = 1;
    bool supported = true, finite = true, fits = true, stopped = false;
    for (size_t i = 0; i < form.size(); ++i)
    {
        // An empty block decides the result whatever happens in the others.
        uint64_t factor = 0;
        Result result = Project(form[i], support, sequences[i], SIZE_MAX, conflict);
        if (result == EMPTY) return EMPTY;
        if (result == COUNTED) result = points->CountAll(form[i].variables, limit, factor);
        if (result == COUNTED && !factor)
        {
            count = 0;
            return COUNTED;
        }
        supported = supported && result != UNSUPPORTED;
        stopped = stopped || result == STOPPED;
        finite = finite && result != INFINITE;
        fits = fits && result != TOO_LARGE && factor <= UINT64_MAX / total;
        if (result == COUNTED && fits) total *= factor;
    }
    if (!supported) return UNSUPPORTED;
    if (stopped) return STOPPED;
    if (!finite) return INFINITE;
    if (!fits) return TOO_LARGE;
    count = total;
    return COUNTED;
}

// The variables that are eliminated first do not cost any time, as they have a
// closed formula. The sequence begins with the longest ones. It remains empty
// if this does not promise much less work than the usual sequence.
void LatticeCounter::FindLongSequence(const Block &block, uint64_t support,
                                      vector<size_t> &sequence, uint64_t &conflict)
{
    const size_t n = block.variables;
    if (Project(block, support, sequence, SIZE_MAX, conflict) != COUNTED) return;
    const size_t first = steps[0].variable, second = steps[1].variable;
    vector<double> length(n);
    for (size_t i = 0; i < n; ++i)
    {
        if (Project(block, support, sequence, i, conflict) != COUNTED) return;
        length[i] = points->FirstLength(n);
    }
    vector<size_t> variables;
    for (size_t i = 0; i < n; ++i) variables.push_back(i);
    sort(variables.begin(), variables.end(), [&](size_t i, size_t j)
         { return length[i] != length[j] ? length[i] > length[j] : i < j; });
    if (length[variables[0]] * length[variables[1]] > 4 * length[first] * length[second]) sequence = variables;
}

// Fourier-Motzkin projection. Returns COUNTED if the bounds of all variables
// are ready in steps.
LatticeCounter::Result LatticeCounter::Project(const Block &block, uint64_t support,
                                               const vector<size_t> &sequence, size_t last,
                                               uint64_t &conflict, bool dropRedundant)
{
    // Complementing a.x >= rhs over integers gives -a.x >= 1-rhs.
    const size_t n = block.variables;
    rows = block.rows;
    for (size_t k = 0; k < rows.Size(); ++k)
        if (rows.origin[k] & support)
        {
            for (size_t j = 0; j < n; ++j) rows[k][j] = -rows[k][j];
            rows.rhs[k] = 1 - rows.rhs[k];
        }

    uint64_t active = ~0ULL;
    bool finite = true, dropped = false;
    for (size_t done = 0; ; ++done)
    {
        // Divide each inequality by its coefficient gcd, rounding the lower
        // bound up.
        bool contradiction = false;
        order.clear();
        for (size_t k = 0; k < rows.Size(); ++k)
        {
            int64_t *a = rows[k], g = 0;
            for (size_t j = 0; j < n && g != 1; ++j) g = Gcd(g, abs(a[j]));
            if (!g)
            {
                // The fewer signs a contradiction needs, the more it rules out.
                if (rows.rhs[k] > 0 && (!contradiction ||
                                        CBits::CountBits(rows.origin[k]) < CBits::CountBits(conflict)))
                {
                    contradiction = true;
                    conflict = rows.origin[k];
                }
                continue;
            }
            order.push_back(k);
            if (g == 1) continue;
            for (size_t j = 0; j < n; ++j) a[j] /= g;
            rows.rhs[k] = -FloorDiv(-rows.rhs[k], g);
        }
        if (contradiction) return EMPTY;
        if (done == n) break;

        // Keep only the strongest copy of parallel inequalities, and the one
        // from the fewest signs among equal copies.
        sort(order.begin(), order.end(), [&](size_t i, size_t j)
        {
            const int64_t *a = rows[i], *b = rows[j];
            for (size_t v = 0; v < n; ++v)
                if (a[v] != b[v]) return a[v] < b[v];
            if (rows.rhs[i] != rows.rhs[j]) return rows.rhs[i] > rows.rhs[j];
            const unsigned int c = CBits::CountBits(rows.origin[i]), d = CBits::CountBits(rows.origin[j]);
            return c != d ? c < d : i < j;
        });
        order.erase(unique(order.begin(), order.end(), [&](size_t i, size_t j)
                           { return equal(rows[i], rows[i] + n, rows[j]); }), order.end());

        // The projection forms one inequality for each pair of a lower and an
        // upper bound. Minimize the number of such pairs.
        size_t variable = 0, cost = SIZE_MAX;
        for (size_t i = 0; i < n; ++i)
        {
            if (!(active >> i & 1)) continue;
            size_t pos = 0, neg = 0;
            for (size_t k : order)
            {
                pos += rows[k][i] > 0;
                neg += rows[k][i] < 0;
            }
            if (!pos || !neg)
            {
                // Rounding can replace an inequality by a stronger one from
                // other signs, so that the rule below drops a bound that is
                // needed. Look for it once more without this rule.
                if (dropped) return Project(block, support, sequence, last, conflict, false);
                // The projection has no inequalities with this variable.
                finite = false;
            }
            if (i == last && done + 1 < n) continue;
            if (pos * neg < cost) { cost = pos * neg; variable = i; }
        }
        if (!sequence.empty()) variable = sequence[done];
        active &= ~(1ULL << variable);
        steps[done].variable = variable;
        Table &bounds = steps[done].bounds;
        bounds.Clear(n);
        remaining.Clear(n);
        for (size_t k : order)
            (rows[k][variable] ? bounds : remaining).Add(rows[k], rows.rhs[k], rows.origin[k]);

        // After k projections, an inequality derived from more than k+1 signs
        // follows from the others (Kohler 1967). Dropping it cannot change
        // the count, because every original inequality remains in some step.
        for (size_t p = 0; p < bounds.Size(); ++p)
            if (bounds[p][variable] > 0)
                for (size_t q = 0; q < bounds.Size(); ++q)
                {
                    if (bounds[q][variable] > 0) continue;
                    if (dropRedundant && CBits::CountBits(bounds.origin[p] | bounds.origin[q]) > done + 2)
                    {
                        dropped = true;
                        continue;
                    }
                    if (remaining.Size() == rowLimit ||
                        !remaining.AddProjection(bounds, p, q, variable)) return UNSUPPORTED;
                }
        swap(rows, remaining);
    }
    return finite ? COUNTED : INFINITE;
}
