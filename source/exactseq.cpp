// SPDX-License-Identifier: GPL-3.0-only
// Exact linear algebra for the dimensions in long exact sequences.
#include "exactseq.h"

#include <algorithm>
#include <cstdlib>
#include <memory>
#include <set>
#include <stdexcept>

using namespace std;

namespace
{
    int64_t Gcd(int64_t a, int64_t b)
    {
        while (b)
        {
            const int64_t r = a % b;
            a = b;
            b = r;
        }
        return a < 0 ? -a : a;
    }

    // INT64_MIN is not used, so that every number has a negative.
    int64_t Add(int64_t a, int64_t b)
    {
        if (b > 0 ? a > INT64_MAX - b : a < -INT64_MAX - b) throw overflow_error("the numbers in the exact sequences are too large");
        return a + b;
    }

    int64_t Multiply(int64_t a, int64_t b)
    {
        if (a && b && abs(a) > INT64_MAX / abs(b)) throw overflow_error("the numbers in the exact sequences are too large");
        return a * b;
    }
}

Rational::Rational(int64_t n, int64_t d) : num(n), den(d)
{
    if (!den) throw overflow_error("division by zero");
    const int64_t g = den < 0 ? -Gcd(num, den) : Gcd(num, den);
    num /= g;
    den /= g;
}

Rational operator+(const Rational &a, const Rational &b)
{
    if (a.den == 1 && b.den == 1) return Rational(Add(a.num, b.num));
    const int64_t g = Gcd(a.den, b.den);
    return Rational(Add(Multiply(a.num, b.den / g), Multiply(b.num, a.den / g)), Multiply(a.den / g, b.den));
}

Rational operator*(const Rational &a, const Rational &b)
{
    if (a.den == 1 && b.den == 1) return Rational(Multiply(a.num, b.num));
    const Rational x(a.num, b.den), y(b.num, a.den);
    return Rational(Multiply(x.num, y.num), Multiply(x.den, y.den));
}

Rational operator/(const Rational &a, const Rational &b)
{
    return a * Rational(b.den, b.num);
}

void LinearForm::Add(const LinearForm &other, const Rational &factor)
{
    if (!factor.Sign()) return;
    constant = constant + factor * other.constant;
    for (const auto &term : other.terms)
    {
        Rational &value = terms[term.first];
        value = value + factor * term.second;
        if (!value.Sign()) terms.erase(term.first);
    }
}

namespace
{
// Linear programming with exact fractions. All variables are nonnegative.
// Bland's rule avoids cycles.
class Simplex
{
    uint64_t &budget;
    // Each row expresses a basic variable by the others: row[0] + sum row[j] * variable[j]
    vector<vector<Rational> > rows;
    vector<size_t> basic, others;    // others[0] is not used
    map<size_t, size_t> index;       // of the unknowns
    bool feasible = true;
    // The values at the solutions that have been found on the way
    vector<bool> positiveSomewhere;  // of the inequalities
    vector<int64_t> lowest, highest; // whole numbers between those of an unknown

    void NoteValues()
    {
        for (size_t j = 1; j < others.size(); ++j)
            if (others[j] < others.size()) NoteValue(others[j], 0);
        for (size_t i = 0; i < rows.size(); ++i)
            if (basic[i] < others.size())
                NoteValue(basic[i], rows[i][0]);
            else if (rows[i][0].Sign() > 0)
                positiveSomewhere[basic[i] - others.size()] = true;
    }

    void NoteValue(size_t variable, const Rational &value)
    {
        lowest[variable] = min(lowest[variable], value.Ceil());
        highest[variable] = max(highest[variable], value.Floor());
    }

    void Pivot(size_t r, size_t c, vector<Rational> &objective)
    {
        vector<Rational> &row = rows[r];
        const Rational a = row[c];
        const uint64_t steps = uint64_t(rows.size()) * others.size();
        if (steps > budget) throw overflow_error("the exact sequences need too much time");
        budget -= steps;
        for (size_t j = 0; j < row.size(); ++j) row[j] = j == c ? Rational(1) / a : -row[j] / a;
        const auto substitute = [&](vector<Rational> &other)
        {
            const Rational factor = other[c];
            if (!factor.Sign()) return;
            other[c] = 0;
            for (size_t j = 0; j < other.size(); ++j)
                if (row[j].Sign()) other[j] = other[j] + factor * row[j];
        };
        for (size_t i = 0; i < rows.size(); ++i)
            if (i != r) substitute(rows[i]);
        substitute(objective);
        swap(basic[r], others[c]);
    }

    // The first variable that increases the form, or 0
    size_t Choose(const vector<Rational> &form) const
    {
        size_t c = 0;
        for (size_t j = 1; j < form.size(); ++j)
            if (form[j].Sign() > 0 && (!c || others[j] < others[c])) c = j;
        return c;
    }

    // Increases this variable until the first basic variable becomes zero, and
    // exchanges them. Negative rows do not count, except for the given one,
    // which increases. Returns false if there is no limit.
    bool Increase(size_t c, size_t negative, vector<Rational> &objective)
    {
        size_t r = rows.size();
        Rational best;
        for (size_t i = 0; i < rows.size(); ++i)
        {
            if (i != negative && (rows[i][0].Sign() < 0 || rows[i][c].Sign() >= 0)) continue;
            const Rational limit = -rows[i][0] / rows[i][c];
            if (r == rows.size() || limit < best || (limit == best && basic[i] < basic[r])) { best = limit; r = i; }
        }
        if (r == rows.size()) return false;
        Pivot(r, c, objective);
        return true;
    }

  public:
    Simplex(const vector<LinearForm> &positive, uint64_t &steps) : budget(steps)
    {
        others.push_back(0);
        for (const auto &form : positive)
            for (const auto &term : form.terms)
                if (index.insert(make_pair(term.first, others.size())).second) others.push_back(others.size());
        // This also limits the memory.
        if (positive.size() > budget / 10 / others.size()) throw overflow_error("the exact sequences need too much time");
        for (const auto &form : positive)
        {
            vector<Rational> row(others.size());
            row[0] = form.constant;
            for (const auto &term : form.terms) row[index[term.first]] = term.second;
            basic.push_back(others.size() + rows.size());
            rows.push_back(row);
        }

        // Increase one negative row after the other. An additional variable that
        // makes all rows positive at once would leave few entries zero.
        vector<Rational> none(others.size());
        for (size_t r = 0; r < rows.size() && feasible; ++r)
            while (feasible && rows[r][0].Sign() < 0)
            {
                const size_t c = Choose(rows[r]);
                feasible = c && Increase(c, r, none);
            }
        if (!feasible) return;
        positiveSomewhere.resize(rows.size(), false);
        lowest.resize(others.size(), INT64_MAX);
        highest.resize(others.size(), INT64_MIN);
        NoteValues();
    }

    bool IsFeasible() const { return feasible; }

    // These can be true without a calculation of the maximum. Then the
    // inequality is not an equation and the unknown has several possible values.
    bool IsPositiveSomewhere(size_t inequality) const { return positiveSomewhere[inequality]; }
    bool HasSeveralValues(size_t unknown) const
    {
        const size_t variable = index.at(unknown);
        return highest[variable] > lowest[variable];
    }

    // Returns false without a maximum. Every unknown of the form has to
    // appear in the inequalities, or the maximum does not exist.
    bool Maximum(const LinearForm &form, Rational &out)
    {
        vector<Rational> objective(others.size());
        objective[0] = form.constant;
        for (const auto &term : form.terms)
        {
            const auto it = index.find(term.first);
            if (it == index.end())
            {
                if (term.second.Sign() > 0) return false;
                continue;    // zero is its best value
            }
            const size_t r = find(basic.begin(), basic.end(), it->second) - basic.begin();
            if (r < basic.size())
                for (size_t j = 0; j < objective.size(); ++j) objective[j] = objective[j] + term.second * rows[r][j];
            else
            {
                const size_t c = find(others.begin() + 1, others.end(), it->second) - others.begin();
                objective[c] = objective[c] + term.second;
            }
        }
        while (const size_t c = Choose(objective))
        {
            if (!Increase(c, rows.size(), objective)) return false;
            NoteValues();
        }
        out = objective[0];
        return true;
    }
};

// Finds inequalities by their unknowns. There can be very many independent parts.
class Connections
{
    const vector<LinearForm> &positive;
    map<size_t, vector<size_t> > places;    // of each unknown

  public:
    explicit Connections(const vector<LinearForm> &inequalities) : positive(inequalities)
    {
        for (size_t i = 0; i < positive.size(); ++i)
            for (const auto &term : positive[i].terms) places[term.first].push_back(i);
    }

    // The inequalities that share unknowns with the form, directly or through others.
    vector<LinearForm> Connected(const LinearForm &form) const
    {
        set<size_t> unknowns, used;
        vector<size_t> todo;
        const auto add = [&](const LinearForm &other)
        {
            for (const auto &term : other.terms)
                if (unknowns.insert(term.first).second) todo.push_back(term.first);
        };
        add(form);
        while (!todo.empty())
        {
            const auto place = places.find(todo.back());
            todo.pop_back();
            if (place == places.end()) continue;
            for (size_t i : place->second)
                if (used.insert(i).second) add(positive[i]);
        }
        // Begin with those that are next to the form.
        unknowns.clear();
        add(form);
        vector<LinearForm> out;
        while (!used.empty())
            for (auto it = used.begin(); it != used.end(); )
            {
                const auto &terms = positive[*it].terms;
                if (any_of(terms.begin(), terms.end(), [&](const pair<const size_t, Rational> &term) { return unknowns.count(term.first) > 0; }))
                {
                    add(positive[*it]);
                    out.push_back(positive[*it]);
                    it = used.erase(it);
                }
                else
                    ++it;
            }
        return out;
    }
};
}

LinearForm LinearSystem::NewUnknown()
{
    LinearForm form;
    form.terms[values.size()] = 1;
    values.push_back(form);
    solved.push_back(false);
    limits.push_back(INT64_MAX);
    return form;
}

int64_t LinearSystem::Limit(const LinearForm &form) const
{
    int64_t out = max(form.constant.Ceil(), int64_t(0));
    for (const auto &term : form.terms)
    {
        const int64_t factor = term.second.Ceil(), limit = limits[term.first];
        if (factor <= 0 || !limit) continue;
        if (limit == INT64_MAX || factor > (INT64_MAX - out) / limit) return INT64_MAX;
        out += factor * limit;
    }
    return out;
}

LinearForm LinearSystem::Reduce(const LinearForm &form) const
{
    LinearForm out = form;
    for (bool again = true; again; )
    {
        again = false;
        for (const auto &term : out.terms)
            if (solved[term.first])
            {
                const size_t unknown = term.first;
                const Rational factor = term.second;
                out.terms.erase(unknown);
                out.Add(values[unknown], factor);
                again = true;
                break;
            }
    }
    return out;
}

void LinearSystem::RequireZero(const LinearForm &form)
{
    const LinearForm f = Reduce(form);
    if (f.IsConstant())
    {
        consistent = consistent && f.IsZero();
        return;
    }
    // The last unknown depends on the others from now on.
    const size_t last = f.terms.rbegin()->first;
    LinearForm value = (Rational(-1) / f.terms.rbegin()->second) * f;
    value.terms.erase(last);
    values[last] = value;
    solved[last] = true;
}

void LinearSystem::RequireNonNegative(const LinearForm &form)
{
    const LinearForm f = Reduce(form);
    if (f.IsConstant())
        consistent = consistent && f.constant.Sign() >= 0;
    else
        positive.push_back(f);
}

void LinearSystem::RequireExact(const Cohomology &a, const Cohomology &b, const Cohomology &c)
{
    // Each group is at most as large as its two neighbors together.
    const auto limit = [&](const LinearForm &group, const LinearForm &before, const LinearForm &after)
    {
        if (group.terms.size() != 1 || group.constant.Sign() || !(group.terms.begin()->second == Rational(1))) return;
        const int64_t first = Limit(before), second = Limit(after);
        int64_t &old = limits[group.terms.begin()->first];
        if (first < INT64_MAX - second) old = min(old, first + second);
    };
    const LinearForm zero;
    for (size_t i = 0; i < a.size(); ++i)
    {
        limit(a[i], i ? c[i-1] : zero, b[i]);
        limit(b[i], a[i], c[i]);
        limit(c[i], b[i], i + 1 < a.size() ? a[i+1] : zero);
    }

    LinearForm rank;
    for (size_t i = 0; i < a.size(); ++i)
        for (const LinearForm *dimension : {&a[i], &b[i], &c[i]})
        {
            const LinearForm value = Reduce(*dimension);
            if (value.IsZero())
            {
                RequireZero(rank);
                rank = LinearForm();
                continue;
            }
            rank = Reduce(value - rank);
            RequireNonNegative(rank);
        }
    RequireZero(rank);
}

void LinearSystem::Simplify()
{
    set<size_t> finished;    // in parts without a new equation, which later ones do not change
    for (bool changed = true; changed && consistent; )
    {
        changed = false;

        // Of parallel inequalities only the strongest is needed.
        map<map<size_t, pair<int64_t, int64_t> >, LinearForm> strongest;
        set<size_t> unknowns;
        for (const auto &old : positive)
        {
            LinearForm form = Reduce(old);
            if (form.IsConstant())
            {
                consistent = consistent && form.constant.Sign() >= 0;
                continue;
            }
            Rational first = form.terms.begin()->second;
            form = Rational(1) / (first.Sign() < 0 ? -first : first) * form;
            map<size_t, pair<int64_t, int64_t> > key;
            for (const auto &term : form.terms)
            {
                key[term.first] = make_pair(term.second.Num(), term.second.Den());
                if (!finished.count(term.first)) unknowns.insert(term.first);
            }
            const auto entry = strongest.insert(make_pair(key, form));
            if (!entry.second && form.constant < entry.first->second.constant) entry.first->second = form;
        }
        positive.clear();
        for (const auto &entry : strongest) positive.push_back(entry.second);
        if (!consistent) return;

        // An inequality that can only hold as an equation, and an unknown
        // with only one possible value
        const Connections connections(positive);
        while (!unknowns.empty())
        {
            LinearForm start;
            start.terms[*unknowns.begin()] = 1;
            const vector<LinearForm> part = connections.Connected(start);
            set<size_t> own;
            own.insert(*unknowns.begin());
            for (const auto &form : part)
                for (const auto &term : form.terms) own.insert(term.first);
            for (size_t unknown : own) unknowns.erase(unknown);

            vector<LinearForm> zero;
            try
            {
                Simplex simplex(part, budget);
                if (!simplex.IsFeasible())
                {
                    consistent = false;
                    return;
                }
                Rational value;
                for (size_t i = 0; i < part.size(); ++i)
                    if (!simplex.IsPositiveSomewhere(i) && simplex.Maximum(part[i], value) && !value.Sign()) zero.push_back(part[i]);
                for (size_t unknown : own)
                {
                    if (simplex.HasSeveralValues(unknown)) continue;
                    LinearForm x;
                    x.terms[unknown] = 1;
                    Rational low;
                    if (!simplex.Maximum(x, value) || !simplex.Maximum(Rational(-1) * x, low)) continue;
                    if (value.Floor() < (-low).Ceil())
                    {
                        consistent = false;
                        return;
                    }
                    if (value.Floor() == (-low).Ceil()) zero.push_back(x - LinearForm(value.Floor()));
                }
            }
            catch (const overflow_error &)
            {
                // What has been found so far is true. The rest stays unknown.
            }
            for (const auto &form : zero) RequireZero(form);
            if (zero.empty()) finished.insert(own.begin(), own.end());
            changed = changed || !zero.empty();
        }
    }
}

vector<LinearSystem::Range> LinearSystem::GetRanges(const vector<LinearForm> &forms) const
{
    vector<Range> ranges;
    const Connections connections(positive);
    unique_ptr<Simplex> simplex;     // with the unknowns below, to be used again
    set<size_t> unknowns;
    for (const auto &form : forms)
    {
        const LinearForm f = Reduce(form);
        Range range;
        try
        {
            if (!simplex || any_of(f.terms.begin(), f.terms.end(),
                                   [&](const pair<const size_t, Rational> &term) { return !unknowns.count(term.first); }))
            {
                simplex.reset();
                unknowns.clear();
                const vector<LinearForm> part = connections.Connected(f);
                for (const auto &entry : part)
                    for (const auto &term : entry.terms) unknowns.insert(term.first);
                simplex.reset(new Simplex(part, budget));
            }
            Rational value;
            if (simplex->Maximum(Rational(-1) * f, value)) range.low = max(int64_t(0), (-value).Ceil());
            if (simplex->Maximum(f, value))
            {
                range.high = value.Floor();
                range.bounded = true;
            }
        }
        catch (const overflow_error &)
        {
            // The weaker range is true as well.
            simplex.reset();
        }
        const int64_t limit = Limit(form);
        if (!range.bounded && limit < INT64_MAX)
        {
            range.high = limit;
            range.bounded = true;
        }
        ranges.push_back(range);
    }
    return ranges;
}
