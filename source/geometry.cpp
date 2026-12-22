// SPDX-License-Identifier: GPL-3.0-only
// Checks of complete intersections in toric varieties.
#include "geometry.h"

#include <algorithm>
#include <cstdlib>
#include <functional>
#include <stdexcept>
#include "main.h"

using namespace std;

namespace
{
    // Products of two remainders fit into 64 bits.
    constexpr int64_t prime = 2147483647;
    // Even 63 products of these two and all sums of two squares do.
    constexpr int64_t coefficientLimit = 1 << 30, exponentLimit = 1 << 26;

    // About a second
    constexpr uint64_t workLimit = 300000000;

    struct NotChecked : runtime_error
    {
        explicit NotChecked(const string &reason) : runtime_error(reason) {}
    };
    const char *const invalid = "the charges and the Stanley-Reisner ideal do not describe a complete simplicial fan";
    const char *const tooLarge = "the numbers are too large";

    int64_t Mod(int64_t x, int64_t p)
    {
        return (x % p + p) % p;
    }

    int64_t Inverse(int64_t x, int64_t p)
    {
        int64_t out = 1;
        for (int64_t e = p - 2; e > 0; e >>= 1, x = x * x % p)
            if (e & 1) out = out * x % p;
        return out;
    }

    int64_t Gcd(int64_t a, int64_t b)
    {
        return b ? Gcd(b, a % b) : a;
    }

    int64_t FloorDiv(int64_t x, int64_t positive)
    {
        return x / positive - (x % positive < 0);
    }

    // Prefer examples with few coordinates.
    void Keep(uint64_t &example, uint64_t cone)
    {
        if (CBits::CountBits(cone) < CBits::CountBits(example)) example = cone;
    }
}

void CGeometry::Monomials::Add(const Monomials &other)
{
    if (first.empty())
    {
        *this = other;
        return;
    }
    for (size_t i = 0; i < sum.size(); ++i) sum[i] = (sum[i] + other.sum[i]) % prime;
    weight = (weight + other.weight) % prime;
}

CGeometry::Vector CGeometry::Monomials::Difference() const
{
    Vector out(sum);
    for (size_t i = 0; i < out.size(); ++i) out[i] = Mod(out[i] - weight * first[i] % prime, prime);
    return out;
}

void CGeometry::Spend(uint64_t count, uint64_t each)
{
    if (count > (workLimit - work) / each) throw NotChecked("there are too many cones or monomials");
    work += count * each;
}

vector<size_t> CGeometry::List(uint64_t coordinates) const
{
    vector<size_t> out;
    for (size_t i = 0; i < n; ++i)
        if (coordinates >> i & 1) out.push_back(i);
    return out;
}

// Gauss-Jordan elimination modulo a prime. The rows can be longer than the given
// number of columns. Returns the rank of these columns.
size_t CGeometry::Eliminate(vector<Vector> &rows, size_t columns, int64_t p, int64_t &determinant)
{
    size_t rank = 0;
    determinant = 1;
    for (size_t j = 0; j < columns && rank < rows.size(); ++j)
    {
        size_t pivot = rank;
        while (pivot < rows.size() && !rows[pivot][j]) ++pivot;
        if (pivot == rows.size()) continue;
        if (pivot != rank) determinant = p - determinant;
        swap(rows[rank], rows[pivot]);
        Vector &row = rows[rank];
        determinant = determinant * row[j] % p;
        const int64_t inverse = Inverse(row[j], p);
        for (size_t k = j; k < row.size(); ++k) row[k] = row[k] * inverse % p;
        Spend(rows.size() + row.size());
        for (size_t i = 0; i < rows.size(); ++i)
        {
            const int64_t factor = rows[i][j];
            if (i == rank || !factor) continue;
            Spend(row.size());
            for (size_t k = j; k < row.size(); ++k) rows[i][k] = (rows[i][k] + (p - factor) * row[k]) % p;
        }
        ++rank;
    }
    return rank;
}

bool CGeometry::AreIndependent(vector<Vector> rows)
{
    int64_t determinant;
    return Eliminate(rows, n + equations.size(), prime, determinant) == rows.size();
}

size_t CGeometry::RankOfCharges(uint64_t coordinates, int64_t p)
{
    vector<Vector> rows;
    for (size_t i : List(coordinates))
    {
        rows.push_back(Vector(r));
        for (size_t j = 0; j < r; ++j) rows.back()[j] = Mod(Charge(i, j), p);
    }
    int64_t determinant;
    return Eliminate(rows, r, p, determinant);
}

// The coordinates outside of a maximal cone are a minimal set that meets all
// generators of the Stanley-Reisner ideal.
void CGeometry::FindCones(uint64_t outside, uint64_t excluded)
{
    Spend(1 + id.GetNumSRgens());
    uint64_t next = 0, necessary = 0;
    for (uint64_t generator : id.GetSRgens())
    {
        const uint64_t common = generator & outside;
        if (!common && !next) next = generator;
        if (CBits::CountBits(common) == 1) necessary |= common;
    }
    if (necessary != outside) return;
    if (!next)
    {
        cones.push_back(id.GetCompleteUnion() & ~outside);
        return;
    }
    for (size_t i : List(next & ~excluded))
    {
        FindCones(outside | uint64_t(1) << i, excluded);
        excluded |= uint64_t(1) << i;
    }
}

// Finds the multiplicity of the cone and the monomial of each equation that does
// not vanish at the fixed point of the cone.
void CGeometry::CheckMaximalCone(uint64_t cone)
{
    const vector<size_t> outside = List(id.GetCompleteUnion() & ~cone);
    if (outside.size() != r) throw NotChecked(invalid);
    vector<Vector> rows(r, Vector(r + equations.size()));
    for (size_t j = 0; j < r; ++j)
    {
        for (size_t k = 0; k < r; ++k) rows[j][k] = Mod(Charge(outside[k], j), prime);
        for (size_t a = 0; a < equations.size(); ++a) rows[j][r+a] = Mod(equations[a][j], prime);
    }
    int64_t multiplicity;
    if (Eliminate(rows, r, prime, multiplicity) < r) throw NotChecked(invalid);
    multiplicity = min(multiplicity, prime - multiplicity);
    if (!bestMultiplicity || multiplicity < bestMultiplicity)
    {
        bestMultiplicity = multiplicity;
        bestCone = cone;
    }
    bool good = multiplicity == 1;
    for (int64_t q = 2, rest = multiplicity; rest > 1; ++q)
    {
        Spend(1);
        if (q * q > rest) q = rest;
        if (rest % q) continue;
        while (rest % q == 0) rest /= q;
        // This fails if the remainder is not the actual determinant.
        if (RankOfCharges(id.GetCompleteUnion() & ~cone, q) == r) throw NotChecked(tooLarge);
        primes.insert(q);
    }

    for (size_t a = 0; a < equations.size(); ++a)
    {
        // The remainders are the exponents if they solve the equations.
        Vector exponents(n);
        for (size_t k = 0; k < r; ++k) exponents[outside[k]] = rows[k][r+a];
        bool solved = HasCharacters(a, exponents);
        for (size_t j = 0; j < r; ++j)
        {
            int64_t sum = -equations[a][j];
            for (size_t k = 0; k < r; ++k) sum += rows[k][r+a] * Charge(outside[k], j);
            solved = solved && !sum;
        }
        if (!solved) basePointFree[a] = good = false;
        if (basePointFree[a]) AddMonomial(a, exponents);
    }
    if (!good) todo.push_back(cone);
}

bool CGeometry::HasCharacters(size_t equation, const Vector &exponents) const
{
    for (const auto &action : id.GetActions())
    {
        int64_t character = -action.equations[equation];
        for (size_t i = 0; i < n; ++i) character += exponents[i] % action.order * action.weights[i];
        if (equivariant && character % action.order) return false;
    }
    return true;
}

void CGeometry::AddMonomial(size_t equation, const Vector &exponents)
{
    Spend(10, n);
    Monomials monomial;
    monomial.first = exponents;
    monomial.first.resize(n + equations.size());
    // Needed for sums of several polynomials with a variable factor for each
    monomial.first[n+equation] = 1;
    monomial.weight = int64_t(random() % uint64_t(prime));
    for (int64_t x : monomial.first) monomial.sum.push_back(x % prime * monomial.weight % prime);
    uint64_t support = 0, ones = 0;
    for (size_t i = 0; i < n; ++i)
    {
        if (exponents[i]) support |= uint64_t(1) << i;
        if (exponents[i] == 1) ones |= uint64_t(1) << i;
    }
    polynomials[equation][make_pair(support, ones)].Add(monomial);
}

// Lists all monomials of an equation. The charges determine the exponents x of
// the coordinates outside of a maximal cone from the others, D*x = f - C*y.
void CGeometry::FindMonomials(size_t equation, uint64_t expected)
{
    Spend(expected, 10 * n);
    const vector<size_t> inside = List(bestCone), outside = List(id.GetCompleteUnion() & ~bestCone);
    const auto right = [&](size_t j, size_t k) -> int64_t
    {
        return k < dimX ? Charge(inside[k], j) : equations[equation][j];
    };
    vector<Vector> rows(r, Vector(r + dimX + 1));
    for (size_t j = 0; j < r; ++j)
    {
        for (size_t k = 0; k < r; ++k) rows[j][k] = Mod(Charge(outside[k], j), prime);
        for (size_t k = 0; k <= dimX; ++k) rows[j][r+k] = Mod(right(j, k), prime);
    }
    int64_t determinant;
    Eliminate(rows, r, prime, determinant);
    vector<Inequality> inequalities;
    for (size_t k = 0; k < r; ++k)
    {
        Inequality next{Vector(dimX + 1), 0, uint64_t(1) << k};
        for (size_t i = 0; i <= dimX; ++i)
        {
            next.a[i] = rows[k][r+i] * bestMultiplicity % prime;
            if (next.a[i] > prime / 2) next.a[i] -= prime;
        }
        inequalities.push_back(next);
    }
    for (size_t j = 0; j < r; ++j)
        for (size_t i = 0; i <= dimX; ++i)
        {
            int64_t sum = -bestMultiplicity * right(j, i);
            for (size_t k = 0; k < r; ++k) sum += inequalities[k].a[i] * Charge(outside[k], j);
            if (sum) throw NotChecked(tooLarge);
        }
    for (auto &row : inequalities)
    {
        row.bound = row.a.back();
        row.a.pop_back();
    }
    const vector<Inequality> solution = inequalities;
    for (size_t i = 0; i < dimX; ++i)
    {
        inequalities.push_back(Inequality{Vector(dimX), 0, uint64_t(1) << (r + i)});
        inequalities.back().a[i] = -1;
    }

    // Fourier-Motzkin elimination
    vector<Step> steps;
    vector<bool> eliminated(dimX);
    for (size_t done = 0; done < dimX; ++done)
    {
        Step step;
        size_t cost = SIZE_MAX;
        for (size_t i = 0; i < dimX; ++i)
        {
            size_t positive = 0, negative = 0;
            for (const auto &row : inequalities)
            {
                positive += row.a[i] > 0;
                negative += row.a[i] < 0;
            }
            if (eliminated[i] || positive * negative >= cost) continue;
            if (!positive || !negative) throw NotChecked(invalid);
            cost = positive * negative;
            step.variable = i;
        }
        const size_t v = step.variable;
        eliminated[v] = true;
        vector<Inequality> rest;
        for (const auto &row : inequalities) (row.a[v] ? step.bounds : rest).push_back(row);
        for (const auto &p : step.bounds)
            for (const auto &q : step.bounds)
            {
                // Skip those that follow from the others (Kohler 1967).
                if (p.a[v] < 0 || q.a[v] > 0 || CBits::CountBits(p.origin | q.origin) > done + 2) continue;
                Spend(10 + dimX);
                Inequality next{Vector(dimX), p.bound * -q.a[v] + q.bound * p.a[v], p.origin | q.origin};
                int64_t divisor = abs(next.bound);
                for (size_t i = 0; i < dimX; ++i)
                {
                    next.a[i] = p.a[i] * -q.a[v] + q.a[i] * p.a[v];
                    divisor = Gcd(divisor, abs(next.a[i]));
                }
                for (auto &x : next.a) x /= max<int64_t>(divisor, 1);
                next.bound /= max<int64_t>(divisor, 1);
                bool constant = true;
                for (int64_t x : next.a)
                {
                    if (abs(x) > coefficientLimit) throw NotChecked(tooLarge);
                    constant = constant && !x;
                }
                if (abs(next.bound) > coefficientLimit) throw NotChecked(tooLarge);
                if (constant && next.bound < 0) throw NotChecked(invalid);
                if (!constant) rest.push_back(next);
            }
        steps.push_back(step);
        inequalities = rest;
    }

    // Restore the variables in the opposite order.
    uint64_t count = 0;
    Vector y(dimX), exponents(n);
    const function<void(size_t)> visit = [&](size_t depth)
    {
        if (!depth)
        {
            Spend(r, dimX);
            for (size_t i = 0; i < dimX; ++i) exponents[inside[i]] = y[i];
            for (size_t k = 0; k < r; ++k)
            {
                int64_t x = solution[k].bound;
                for (size_t i = 0; i < dimX; ++i) x -= solution[k].a[i] * y[i];
                if (x % bestMultiplicity) return;
                exponents[outside[k]] = x / bestMultiplicity;
            }
            if (!HasCharacters(equation, exponents)) return;
            AddMonomial(equation, exponents);
            ++count;
            return;
        }
        const Step &step = steps[depth-1];
        int64_t low = 0, high = INT64_MAX;
        for (const auto &row : step.bounds)
        {
            int64_t rest = row.bound;
            for (size_t k = depth; k < dimX; ++k) rest -= row.a[steps[k].variable] * y[steps[k].variable];
            const int64_t a = row.a[step.variable];
            if (a > 0) high = min(high, FloorDiv(rest, a));
            else low = max(low, -FloorDiv(rest, -a));
        }
        Spend(step.bounds.size(), dimX);
        if (high > exponentLimit) throw NotChecked(tooLarge);
        for (y[step.variable] = low; y[step.variable] <= high; ++y[step.variable]) visit(depth - 1);
    };
    visit(dimX);
    if (count != expected) throw NotChecked(invalid);
}

void CGeometry::CheckOrbits()
{
    // Without base points and singularities of X, the general S is smooth by
    // Bertini's theorem, and it is empty if it does not meet the largest orbit.
    // If this holds at the fixed point of a maximal cone, it also holds on the
    // orbits of all its subsets. Start with the other maximal cones and remove
    // coordinates until it holds.
    empty = true;
    // Vectors are much faster to read than maps.
    vector<vector<pair<Polynomial::key_type, Monomials> > > entries;
    for (auto &polynomial : polynomials)
    {
        entries.emplace_back();
        for (auto &entry : polynomial) entries.back().emplace_back(entry.first, std::move(entry.second));
        polynomial.clear();
    }
    set<uint64_t> seen(todo.begin(), todo.end());
    if (seen.insert(0).second) todo.push_back(0);
    while (!todo.empty())
    {
        const uint64_t cone = todo.back();
        todo.pop_back();
        bool inSingularX = false;
        for (int64_t p : primes) inSingularX = inSingularX || RankOfCharges(id.GetCompleteUnion() & ~cone, p) < r;

        // On the orbit, an equation is a general polynomial with all monomials
        // that do not contain the coordinates of the cone. If there are none,
        // its derivatives by these coordinates still are such polynomials.
        const vector<size_t> coordinates = List(cone);
        vector<Vector> differences;
        vector<map<size_t, Monomials> > derivatives;
        for (const auto &polynomial : entries)
        {
            Monomials onOrbit;
            map<size_t, Monomials> derivative;
            Spend(polynomial.size());
            for (const auto &entry : polynomial)
            {
                const uint64_t vanishing = entry.first.first & cone;
                if (vanishing && (!onOrbit.first.empty() || CBits::CountBits(vanishing) > 1 || !(vanishing & entry.first.second)))
                    continue;
                Spend(n);
                if (vanishing) derivative[List(vanishing)[0]].Add(entry.second);
                else onOrbit.Add(entry.second);
            }
            if (onOrbit.first.empty()) derivatives.push_back(derivative);
            else differences.push_back(onOrbit.Difference());
        }
        const auto add = [&](uint64_t face)
        {
            Spend(100);
            if (seen.insert(face).second) todo.push_back(face);
        };
        if (!derivatives.empty())
            for (size_t i : coordinates) add(cone & ~(uint64_t(1) << i));
        else
            for (int64_t p : primes)
            {
                // S meets all singular orbits of subsets if it meets this one.
                // Remove as many coordinates as possible at once.
                const uint64_t outside = id.GetCompleteUnion() & ~cone;
                const size_t rank = RankOfCharges(outside, p);
                if (rank == r) continue;
                uint64_t face = cone;
                for (size_t i : coordinates)
                    if (RankOfCharges(outside | uint64_t(1) << i, p) == rank) face &= ~(uint64_t(1) << i);
                if (face != cone)
                    add(face);
                else if (rank + 1 < r)
                    for (size_t i : coordinates) add(cone & ~(uint64_t(1) << i));
            }
        if (!AreIndependent(differences)) continue;

        empty = false;
        if (inSingularX) Keep(singularX, cone);
        if (derivatives.size() > coordinates.size()) Keep(excess, cone);

        // S is smooth where the matrix of the derivatives has the full rank. If
        // not, a combination of its rows vanishes. Its nonzero coefficients are
        // additional variables. All of its entries are general polynomials.
        if (derivatives.size() >= 32) throw NotChecked("there are too many equations");
        for (uint64_t rows = 1; rows >> derivatives.size() == 0; ++rows)
        {
            map<size_t, Monomials> combination;
            for (size_t a = 0; a < derivatives.size(); ++a)
                if (rows >> a & 1)
                    for (const auto &entry : derivatives[a]) combination[entry.first].Add(entry.second);
            vector<Vector> all(differences);
            for (const auto &entry : combination) all.push_back(entry.second.Difference());
            Spend(1 + combination.size(), n);
            if (!AreIndependent(all)) continue;
            Keep(singular, cone);
            break;
        }
    }
}

CGeometry::CGeometry(const CInternalData &data, const vector<uint64_t> &numMonomials, bool withAction)
    : id(data), equivariant(withAction), equations(data.GetEquations()), n(data.GetNumCoordinates()), r(data.GetNumGLSMch()),
      dimX(data.GetDimension()), polynomials(equations.size()), basePointFree(equations.size(), true)
{
    try
    {
        FindCones(0, 0);
        for (uint64_t cone : cones) CheckMaximalCone(cone);
        for (int64_t p : primes)
            if (RankOfCharges(id.GetCompleteUnion(), p) < r)
                throw NotChecked("the charges of the coordinates only generate a sublattice, for example multiples of " + to_string(p));
        for (size_t a = 0; a < equations.size(); ++a)
        {
            if (basePointFree[a]) continue;
            polynomials[a].clear();
            FindMonomials(a, numMonomials[a]);
        }
        CheckOrbits();
    }
    catch (const NotChecked &e)
    {
        notChecked = e.what();
        empty = false;
    }
}

void CGeometry::PrintWarnings() const
{
    const auto where = [&](uint64_t cone) { return id.Int64ToCoordProduct(cone, "=") + "=0"; };
    const string given = equivariant ? "these charges and characters" : "these charges";
    bool needsSmooth = false;
    for (const auto &request : id.GetBundleRequests())
        needsSmooth = needsSmooth || (request.tangent && request.type != CInternalData::LINE_BUNDLE);

    if (empty) WARN_OUT("S is empty, as general equations with " << given << " have no common solution.");
    if (excess != NONE)
        WARN_OUT("S is not a complete intersection for any equations with " << given << ", because its dimension at " << where(excess)
                 << " is too large.");
    if (singularX != NONE && CBits::CountBits(singularX) == 1)
        WARN_OUT("The charges of the coordinates other than " << id.Int64ToCoordProduct(singularX) << " only generate a sublattice. The "
                 "results are those of an orbifold with a group that fixes all points at " << where(singularX) << ".");
    else if (singularX != NONE)
        WARN_OUT("The ambient space is singular at " << where(singularX) << (equations.empty() ? "" : ", and S contains such points")
                 << ". The results are those of the singular space without a resolution.");
    if (singular != NONE && excess == NONE && needsSmooth)
        WARN_OUT("S is singular at " << where(singular) << " for all equations with " << given << ". The results for the tangent bundle, "
                 "its dual, powers and endomorphisms and for Hodge numbers are only valid for a smooth S.");
    if (!notChecked.empty())
        WARN_OUT("The program did not completely check that "
                 << (equations.empty() ? "the ambient space is smooth" : needsSmooth ? "S is a smooth complete intersection" :
                     "S is a complete intersection") << ", because " << notChecked << ".");
}
