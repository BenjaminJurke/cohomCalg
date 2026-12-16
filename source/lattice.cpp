// SPDX-License-Identifier: GPL-3.0-only
// Integer projection and lifting, adapted from the cohomCalg WebAssembly
// solver. Eliminate unit pivots before choosing the signs of the exponents.
#include "lattice.h"

#include <algorithm>
#include <cstdlib>
#include <map>

using namespace std;

namespace
{
    // These are thresholds for switching to PolyLib, not input limits.
    // Products in Combine are bounded by (coefficientLimit+1)^2. In Lift,
    // even 64 products of (coefficientLimit+1) * pointLimit fit in int64_t.
    constexpr int64_t coefficientLimit = 1000000000;
    constexpr int64_t pointLimit = 100000000;
    constexpr size_t rowLimit = 1024;
    constexpr size_t visitLimit = 4000000;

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
}

void LatticeCounter::Row::Negate()
{
    for (auto &v : a) v = -v;
    rhs = -rhs;
}

// The destination can be p. Discard the whole projection on overflow risk.
bool LatticeCounter::Row::Combine(const Row &p, int64_t x, const Row &q, int64_t y)
{
    rhs = p.rhs * x + q.rhs * y;
    if (abs(rhs) > coefficientLimit) return false;
    a.resize(p.a.size());
    for (size_t j = 0; j < a.size(); ++j)
    {
        a[j] = p.a[j] * x + q.a[j] * y;
        if (abs(a[j]) > coefficientLimit) return false;
    }
    return true;
}

LatticeCounter::LatticeCounter(const CInternalData &id, const i32vec64 &divisor)
{
    const size_t n = id.GetNumCoordinates();
    const Row zero{vector<int64_t>(n), 0};
    vector<Row> equations(id.GetNumGLSMch(), zero);
    for (size_t j = 0; j < equations.size(); ++j)
    {
        for (size_t i = 0; i < n; ++i)
            equations[j].a[i] = id.GetInternalCoordData()[i].GLSMch.x[j];
        equations[j].rhs = divisor.x[j];
    }

    // Each of the first n rows tests whether an original exponent is >= 0.
    // Keep these tests in the free variables as the equations are reduced.
    constraints.assign(n, zero);
    for (size_t i = 0; i < n; ++i) constraints[i].a[i] = 1;
    vector<bool> active(n, true);
    while (!equations.empty())
    {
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
        if (best == n) break;
        const Row pivot = equations[index];
        equations.erase(equations.begin() + index);
        active[best] = false;
        for (auto *list : {&equations, &constraints})
            for (auto &row : *list)
                if (row.a[best] && !row.Combine(row, 1, pivot, -row.a[best] * pivot.a[best]))
                    return;
    }

    // Retain every remaining equality as a pair of inequalities. Check
    // independence on a scratch copy so a singular GLSM matrix still follows
    // the native error path. Never divide by a non-unit pivot here.
    for (auto row : equations)
    {
        constraints.push_back(row);
        row.Negate();
        constraints.push_back(row);
    }
    for (size_t i = 0; i < equations.size(); ++i)
    {
        const Row &pivot = equations[i];
        size_t col = 0;
        while (col < n && !pivot.a[col]) ++col;
        if (col == n) return;
        for (size_t j = i + 1; j < equations.size(); ++j)
        {
            Row &row = equations[j];
            if (row.a[col] && !row.Combine(row, pivot.a[col], pivot, -row.a[col]))
                return;
        }
    }

    for (auto &row : constraints)
    {
        size_t dst = 0;
        for (size_t i = 0; i < n; ++i)
            if (active[i]) row.a[dst++] = row.a[i];
        row.a.resize(dst);
    }
    variables = constraints.front().a.size();
}

bool LatticeCounter::TryCount(uint64_t support, uint64_t &count) const
{
    if (!variables) return false;
    vector<Row> rows = constraints;
    // Complementing a.x >= rhs over integers gives -a.x >= 1-rhs.
    for (size_t i = 0; support; ++i, support >>= 1)
        if (support & 1)
        {
            rows[i].Negate();
            ++rows[i].rhs;
        }

    vector<Step> steps;
    vector<bool> active(variables, true);
    while (steps.size() < variables)
    {
        // Divide each inequality by its coefficient gcd, rounding the lower
        // bound up. Keep only the strongest copy of parallel inequalities.
        map<vector<int64_t>, int64_t> tight;
        for (auto &row : rows)
        {
            int64_t g = 0;
            for (int64_t a : row.a) g = Gcd(g, abs(a));
            if (!g)
            {
                if (row.rhs > 0) { count = 0; return true; }
                continue;
            }
            for (auto &a : row.a) a /= g;
            row.rhs = -FloorDiv(-row.rhs, g);
            auto it = tight.emplace(row.a, row.rhs).first;
            it->second = max(it->second, row.rhs);
        }

        // Fourier-Motzkin projection forms one inequality for each pair
        // of a lower and an upper bound. Minimize the number of such pairs.
        size_t variable = 0, cost = SIZE_MAX;
        for (size_t i = 0; i < variables; ++i)
        {
            if (!active[i]) continue;
            size_t pos = 0, neg = 0;
            for (const auto &row : tight)
            {
                pos += row.first[i] > 0;
                neg += row.first[i] < 0;
            }
            if (!pos || !neg) return false;
            if (pos * neg < cost) { cost = pos * neg; variable = i; }
        }
        if (tight.size() + cost > rowLimit) return false;
        rows.clear();
        steps.push_back({variable, {}});
        auto &bounds = steps.back().bounds;
        for (const auto &row : tight)
            (row.first[variable] ? bounds : rows).push_back({row.first, row.second});
        active[variable] = false;
        if (steps.size() == variables) break;

        for (const auto &p : bounds)
            if (p.a[variable] > 0)
                for (const auto &q : bounds)
                    if (q.a[variable] < 0)
                    {
                        rows.emplace_back();
                        if (!rows.back().Combine(p, -q.a[variable], q, p.a[variable]))
                            return false;
                    }
    }

    vector<int64_t> point(variables);
    uint64_t total = 0;
    size_t visits = 0;
    if (!Lift(steps, steps.size(), point, total, visits)) return false;
    count = total;
    return true;
}

// Real projection can introduce integer points with no integral lift.
// Intersect the actual integer bounds on the way back, counting the last
// coordinate as a whole interval instead of enumerating individual points.
bool LatticeCounter::Lift(const vector<Step> &steps, size_t depth,
                          vector<int64_t> &point, uint64_t &count, size_t &visits)
{
    const auto &step = steps[depth-1];
    const size_t i = step.variable;
    int64_t lo = INT64_MIN, hi = INT64_MAX;
    for (const auto &row : step.bounds)
    {
        int64_t c = row.rhs;
        for (size_t j = 0; j < point.size(); ++j)
            if (j != i) c -= row.a[j] * point[j];
        if (row.a[i] > 0) lo = max(lo, -FloorDiv(-c, row.a[i]));
        else hi = min(hi, FloorDiv(-c, -row.a[i]));
        if (hi < lo) return true;
    }
    if (lo < -pointLimit || hi > pointLimit) return false;
    if (depth == 1)
    {
        // At most visitLimit intervals of length <= 2*pointLimit + 1.
        count += uint64_t(hi - lo + 1);
        return true;
    }
    for (int64_t v = lo; v <= hi; ++v)
    {
        if (++visits > visitLimit) return false;
        point[i] = v;
        if (!Lift(steps, depth-1, point, count, visits)) return false;
    }
    return true;
}
