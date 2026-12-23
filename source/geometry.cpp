// SPDX-License-Identifier: GPL-3.0-only
// Checks of complete intersections in toric varieties.
#include "geometry.h"

#include <algorithm>
#include <cstdlib>
#include <new>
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

// The product with an additional variable
CGeometry::Monomials CGeometry::Monomials::Times(size_t variable, size_t size) const
{
    Monomials out(*this);
    out.first.resize(size);
    out.sum.resize(size);
    out.first[variable] = 1;
    out.sum[variable] = weight;
    return out;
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
    size_t columns = n;
    for (const auto &row : rows) columns = max(columns, row.size());
    for (auto &row : rows) row.resize(columns);
    int64_t determinant;
    return Eliminate(rows, columns, prime, determinant) == rows.size();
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
        MaximalCone cone{id.GetCompleteUnion() & ~outside, List(outside), {}, 0};
        if (cone.outside.size() != r) throw NotChecked(invalid);
        vector<Vector> rows(r, Vector(2 * r));
        for (size_t j = 0; j < r; ++j)
        {
            for (size_t k = 0; k < r; ++k) rows[j][k] = Mod(Charge(cone.outside[k], j), prime);
            rows[j][r+j] = 1;
        }
        if (Eliminate(rows, r, prime, cone.multiplicity) < r) throw NotChecked(invalid);
        cone.multiplicity = min(cone.multiplicity, prime - cone.multiplicity);
        cone.inverse.reserve(r * r);
        for (const auto &row : rows)
            for (size_t j = 0; j < r; ++j) cone.inverse.push_back(uint32_t(row[r+j]));
        cones.push_back(move(cone));
        return;
    }
    for (size_t i : List(next & ~excluded))
    {
        FindCones(outside | uint64_t(1) << i, excluded);
        excluded |= uint64_t(1) << i;
    }
}

// The points of X at a cone are singular if its multiplicity is not 1.
void CGeometry::CheckMultiplicity(const MaximalCone &cone)
{
    for (int64_t q = 2, rest = cone.multiplicity; rest > 1; ++q)
    {
        Spend(1);
        if (q * q > rest) q = rest;
        if (rest % q) continue;
        while (rest % q == 0) rest /= q;
        // This fails if the remainder is not the actual determinant.
        if (RankOfCharges(id.GetCompleteUnion() & ~cone.coordinates, q) == r) throw NotChecked(tooLarge);
        primes.insert(q);
    }
}

// The remainders of the exponents of the other coordinates for these charges
CGeometry::Vector CGeometry::Solve(const MaximalCone &cone, const Vector &right)
{
    Spend(r, r);
    Vector out(r);
    for (size_t k = 0; k < r; ++k)
        for (size_t j = 0; j < r; ++j) out[k] = (out[k] + cone.inverse[k*r+j] * Mod(right[j], prime)) % prime;
    return out;
}

bool CGeometry::HasCharacters(const Charges &charges, const Vector &exponents) const
{
    for (size_t k = 0; r + k < charges.size(); ++k)
    {
        const auto &action = id.GetActions()[k];
        int64_t character = -charges[r+k];
        for (size_t i = 0; i < n; ++i) character += exponents[i] % action.order * action.weights[i];
        if (character % action.order) return false;
    }
    return true;
}

// The exponents of the monomial that does not vanish at the fixed point of the
// cone, or nothing if there is none
CGeometry::Vector CGeometry::FindMonomial(const MaximalCone &cone, const Charges &charges)
{
    // The remainders are the exponents if they solve the equations.
    const Vector solution = Solve(cone, Vector(charges.begin(), charges.begin() + ptrdiff_t(r)));
    for (size_t j = 0; j < r; ++j)
    {
        int64_t sum = -charges[j];
        for (size_t k = 0; k < r; ++k) sum += solution[k] * Charge(cone.outside[k], j);
        if (sum) return Vector();
    }
    Vector exponents(n);
    for (size_t k = 0; k < r; ++k) exponents[cone.outside[k]] = solution[k];
    return HasCharacters(charges, exponents) ? exponents : Vector();
}

// General polynomials with these charges. Without base points, the monomials that
// do not vanish at the fixed points of the maximal cones are enough. Otherwise the
// cones where the polynomial vanishes at the fixed point are added to the set.
vector<CGeometry::Polynomial> CGeometry::Choose(const vector<Charges> &charges, set<uint64_t> &vanishing)
{
    vector<map<Polynomial::value_type::first_type, Monomials> > sorted(charges.size());
    map<Charges, vector<size_t> > same;
    for (size_t a = 0; a < charges.size(); ++a) same[charges[a]].push_back(a);
    for (const auto &entry : same)
    {
        // The same monomials, but independent combinations
        const auto add = [&](const Vector &exponents)
        {
            uint64_t support = 0, ones = 0;
            for (size_t i = 0; i < n; ++i)
            {
                if (exponents[i]) support |= uint64_t(1) << i;
                if (exponents[i] == 1) ones |= uint64_t(1) << i;
            }
            Spend(10 * entry.second.size(), n);
            for (size_t a : entry.second)
            {
                Monomials monomial;
                monomial.first = exponents;
                monomial.weight = int64_t(random() % uint64_t(prime));
                for (int64_t x : exponents) monomial.sum.push_back(x % prime * monomial.weight % prime);
                Monomials &sum = sorted[a][make_pair(support, ones)];
                if (sum.first.empty()) Spend(30, n);     // limits the memory
                sum.Add(monomial);
            }
        };
        bool basePointFree = true;
        for (const auto &cone : cones)
        {
            if (!FindMonomial(cone, entry.first).empty()) continue;
            basePointFree = false;
            vanishing.insert(cone.coordinates);
        }
        if (!basePointFree)
            FindMonomials(entry.first, add);
        else
            for (const auto &cone : cones) add(FindMonomial(cone, entry.first));
    }
    // Vectors are much faster to read than maps.
    vector<Polynomial> out;
    for (const auto &polynomial : sorted) out.emplace_back(polynomial.begin(), polynomial.end());
    return out;
}

// Lists all monomials with these charges. The charges determine the exponents x of
// the coordinates outside of a maximal cone from the others, D*x = f - C*y.
void CGeometry::FindMonomials(const Charges &charges, const function<void(const Vector &)> &add)
{
    const uint64_t expected = dimensions.at(charges)[0];
    if (!expected) return;
    Spend(expected, 10 * n);
    const MaximalCone &cone = *min_element(cones.begin(), cones.end(), [](const MaximalCone &a, const MaximalCone &b)
    {
        return a.multiplicity < b.multiplicity;
    });
    const vector<size_t> inside = List(cone.coordinates);
    vector<Inequality> inequalities;
    for (size_t k = 0; k < r; ++k) inequalities.push_back(Inequality{Vector(dimX + 1), 0, uint64_t(1) << k});
    for (size_t i = 0; i <= dimX; ++i)
    {
        Vector right(charges.begin(), charges.begin() + ptrdiff_t(r));
        for (size_t j = 0; j < r && i < dimX; ++j) right[j] = Charge(inside[i], j);
        const Vector solution = Solve(cone, right);
        for (size_t k = 0; k < r; ++k)
        {
            int64_t &x = inequalities[k].a[i];
            x = solution[k] * cone.multiplicity % prime;
            if (x > prime / 2) x -= prime;
        }
        for (size_t j = 0; j < r; ++j)
        {
            int64_t sum = -cone.multiplicity * right[j];
            for (size_t k = 0; k < r; ++k) sum += inequalities[k].a[i] * Charge(cone.outside[k], j);
            if (sum) throw NotChecked(tooLarge);
        }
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
                if (x % cone.multiplicity) return;
                exponents[cone.outside[k]] = x / cone.multiplicity;
            }
            if (!HasCharacters(charges, exponents)) return;
            add(exponents);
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

// The part of a polynomial without the coordinates of the cone, which vanish
CGeometry::Monomials CGeometry::OnOrbit(const Polynomial &polynomial, uint64_t cone)
{
    Monomials out;
    Spend(polynomial.size());
    for (const auto &entry : polynomial)
    {
        if (entry.first.first & cone) continue;
        Spend(n);
        out.Add(entry.second);
    }
    return out;
}

void CGeometry::CheckOrbits()
{
    // Without base points and singularities of X, the general S is smooth by
    // Bertini's theorem, and it is empty if it does not meet the largest orbit.
    // If this holds at the fixed point of a maximal cone, it also holds on the
    // orbits of all its subsets. Start with the other maximal cones and remove
    // coordinates until it holds.
    empty = true;
    vector<uint64_t> todo;
    for (const auto &cone : cones)
        if (cone.multiplicity != 1 || basePoints.count(cone.coordinates)) todo.push_back(cone.coordinates);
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
        for (const auto &equation : equations)
        {
            const Monomials onOrbit = OnOrbit(equation, cone);
            if (!onOrbit.first.empty())
            {
                differences.push_back(onOrbit.Difference());
                continue;
            }
            map<size_t, Monomials> derivative;
            for (const auto &entry : equation)
            {
                const uint64_t vanishing = entry.first.first & cone;
                if (CBits::CountBits(vanishing) > 1 || !(vanishing & entry.first.second)) continue;
                Spend(n);
                derivative[List(vanishing)[0]].Add(entry.second);
            }
            derivatives.push_back(derivative);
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
                    for (const auto &entry : derivatives[a])
                        combination[entry.first].Add(entry.second.Times(n + a, n + derivatives.size()));
            vector<Vector> all(differences);
            for (const auto &entry : combination) all.push_back(entry.second.Difference());
            Spend(1 + combination.size(), n);
            if (!AreIndependent(all)) continue;
            Keep(singular, cone);
            break;
        }
    }
}

bool CGeometry::IsDegenerate(const vector<Charges> &from, const vector<Charges> &to)
{
    if (!notChecked.empty()) throw NotChecked(notChecked);
    if (empty) return false;
    work = 0;
    const bool injective = from.size() < to.size();
    const vector<Charges> &shorter = injective ? from : to, &longer = injective ? to : from;
    const size_t columns = shorter.size();
    Spend(longer.size() * columns, 10 * n);
    vector<Charges> charges;
    for (const auto &row : longer)
        for (const auto &column : shorter) charges.push_back(id.CombineCharges(injective ? row : column, injective ? column : row, -1));
    set<uint64_t> first(basePoints);
    first.insert(0);
    const vector<Polynomial> entries = Choose(charges, first);

    // A combination of the columns vanishes at such a point. Its nonzero
    // coefficients are additional variables. Columns with the same charges can
    // be mixed, so that all of them or none have nonzero coefficients.
    vector<size_t> kind(columns);
    size_t kinds = 0;
    for (size_t j = 0; j < columns; ++j)
    {
        const size_t other = size_t(find(shorter.begin(), shorter.end(), shorter[j]) - shorter.begin());
        kind[j] = other < j ? kind[other] : kinds++;
    }
    if (kinds >= 32) throw NotChecked("there are too many different charges");
    for (uint64_t chosen = 1; chosen >> kinds == 0; ++chosen)
    {
        set<uint64_t> seen(first);
        vector<uint64_t> todo(first.rbegin(), first.rend());    // the largest orbit first
        while (!todo.empty())
        {
            const uint64_t cone = todo.back();
            todo.pop_back();
            Spend(1 + equations.size() + entries.size(), n);
            vector<Vector> differences;
            bool vanishes = false;             // a polynomial that is not zero everywhere
            for (const auto &equation : equations)
            {
                const Monomials onOrbit = OnOrbit(equation, cone);
                if (onOrbit.first.empty()) vanishes = true;
                else differences.push_back(onOrbit.Difference());
            }
            for (size_t i = 0; i < entries.size(); i += columns)
            {
                Monomials sum;
                bool zero = true;
                for (size_t j = 0; j < columns; ++j)
                {
                    if (!(chosen >> kind[j] & 1) || entries[i+j].empty()) continue;
                    zero = false;
                    const Monomials onOrbit = OnOrbit(entries[i+j], cone);
                    if (!onOrbit.first.empty()) sum.Add(onOrbit.Times(n + j, n + columns));
                }
                if (!sum.first.empty()) differences.push_back(sum.Difference());
                else if (!zero) vanishes = true;
            }
            if (AreIndependent(differences)) return true;

            // If this holds on an orbit where the same polynomials vanish as on
            // the largest one, it also holds on the largest one.
            if (!vanishes) continue;
            for (size_t i : List(cone))
            {
                Spend(100);
                const uint64_t face = cone & ~(uint64_t(1) << i);
                if (seen.insert(face).second) todo.push_back(face);
            }
        }
    }
    return false;
}

CGeometry::CGeometry(const CInternalData &data, const vector<Charges> &charges, const Dimensions &known)
    : id(data), dimensions(known), n(data.GetNumCoordinates()), r(data.GetNumGLSMch()), dimX(data.GetDimension()),
      equivariant(!charges.empty() && charges[0].size() > r)
{
    try
    {
        FindCones(0, 0);
        for (const auto &cone : cones) CheckMultiplicity(cone);
        for (int64_t p : primes)
            if (RankOfCharges(id.GetCompleteUnion(), p) < r)
                throw NotChecked("the charges of the coordinates only generate a sublattice, for example multiples of " + to_string(p));
        equations = Choose(charges, basePoints);
        CheckOrbits();
    }
    catch (const NotChecked &e)
    {
        notChecked = e.what();
    }
    catch (const bad_alloc &)
    {
        notChecked = "there is not enough memory";
    }
    if (notChecked.empty()) return;
    empty = false;
    vector<MaximalCone>().swap(cones);
    vector<Polynomial>().swap(equations);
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
    {
        // There are no results that the other warnings could be about.
        WARN_OUT("S is not a complete intersection for any equations with " << given << ", because its dimension at " << where(excess)
                 << " is too large." << (equivariant ? " Results of 'cohom' assume a complete intersection." : ""));
        return;
    }
    if (singularX != NONE && CBits::CountBits(singularX) == 1)
        WARN_OUT("The charges of the coordinates other than " << id.Int64ToCoordProduct(singularX) << " only generate a sublattice. The "
                 "results are those of an orbifold with a group that fixes all points at " << where(singularX) << ".");
    else if (singularX != NONE)
        WARN_OUT("The ambient space is singular at " << where(singularX) << (id.GetEquations().empty() ? "" : ", and S contains such points")
                 << ". The results are those of the singular space without a resolution.");
    if (singular != NONE && needsSmooth)
        WARN_OUT("S is singular at " << where(singular) << " for all equations with " << given << "."
                 << (equivariant ? " Results of 'cohom' for the tangent bundle and Hodge numbers assume a smooth S." : ""));
    if (!notChecked.empty())
        WARN_OUT("The program did not completely check that "
                 << (id.GetEquations().empty() ? "the ambient space is smooth" : needsSmooth ? "S is a smooth complete intersection" :
                     "S is a complete intersection") << ", because " << notChecked << ".");
}
