// SPDX-License-Identifier: GPL-3.0-only
// Bundles on complete intersections with random equations modulo a prime.
#include "generic.h"

#include <algorithm>
#include <string>
#include "lattice.h"
#include "main.h"

using namespace std;

namespace
{
    // Below 2^31, so that the sum of two products fits in 64 bits.
    const uint64_t primes[] = {2147483647, 2147483629};

    // The limits keep the memory below about 1 GB and the time below a few
    // minutes. A step takes about a nanosecond, and the number of steps is the
    // same on every computer.
    const size_t maxGenerators = 50000;
    const size_t maxRows = 50000;
    const size_t maxNumbers = 60000000;
    const size_t maxFaces = 1000;
    const uint64_t maxSteps = 100000000000;
    const size_t maxPoints = 10000000;
    const size_t maxEquations = 16;
    const int32_t maxExponent = 10000000;      // sums of up to 64 of them fit in 32 bits

    // SplitMix64 by Sebastiano Vigna, which gives the same numbers everywhere
    uint64_t NextRandom(uint64_t &state)
    {
        uint64_t z = state += 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }

    bool IsOdd(int64_t x) { return x % 2 != 0; }
}

uint64_t CGeneric::Residue(int64_t x) const
{
    const int64_t p = int64_t(prime);
    return uint64_t((x % p + p) % p);
}

uint64_t CGeneric::Inverse(uint64_t x) const
{
    uint64_t out = 1;
    for (uint64_t e = prime - 2; e; e >>= 1, x = x * x % prime)
        if (e & 1) out = out * x % prime;
    return out;
}

// Never zero
uint64_t CGeneric::Random()
{
    return NextRandom(random) % (prime - 1) + 1;
}

void CGeneric::CountSteps(uint64_t number)
{
    steps += number;
    if (steps > maxSteps) throw TooLarge("The calculation for general equations takes too long.");
}

void CGeneric::CountNumbers(size_t &sum, size_t number)
{
    sum += number;
    if (sum > maxNumbers) throw TooLarge("The calculation for general equations needs too much memory.");
}

// Adding exponents adds their hashes.
uint64_t CGeneric::Hash(const Exponents &exponents)
{
    uint64_t state = 0, hash = 0;
    for (int32_t e : exponents) hash += uint64_t(int64_t(e)) * NextRandom(state);
    return hash;
}

// The coordinates with negative exponents in a product of monomials
uint64_t CGeneric::Support(const Exponents &a, const Exponents &b)
{
    uint64_t support = 0;
    for (size_t i = 0; i < a.size(); ++i) support |= uint64_t(a[i] + b[i] < 0) << i;
    return support;
}

size_t CGeneric::LineBundle::Multiplicity(uint64_t support, size_t degree) const
{
    const auto found = cohomology.GetRationals().find(support);
    if (found == cohomology.GetRationals().end()) return 0;
    for (const auto &group : found->second.groups)
        if (group.nGroup == degree) return size_t(group.nFactor);
    return 0;
}

// Computes the dimensions for line bundles on X.
void CGeneric::Load(const set<Charges> &charges)
{
    vector<Charges> missing;
    vector<i32vec64> divisors;
    for (const auto &entry : charges)
    {
        if (bundles.count(entry)) continue;
        i32vec64 divisor;
        divisor.Clear();
        copy(entry.begin(), entry.end(), divisor.x);
        missing.push_back(entry);
        divisors.push_back(divisor);
    }
    if (missing.empty()) return;
    vector<CCohomology> cohomologies;
    if (!CRationals::ComputeCohomologies(id, ml, divisors, cohomologies, equivariant))
        throw runtime_error("no result for a line bundle on the ambient space");
    for (size_t i = 0; i < missing.size(); ++i) swap(bundles[missing[i]].cohomology, cohomologies[i]);
}

// Lists the monomials of a line bundle after Load.
const CGeneric::LineBundle &CGeneric::List(const Charges &charges)
{
    LineBundle &bundle = bundles.at(charges);
    if (bundle.listed) return bundle;
    const auto &dimensions = bundle.cohomology.GetDimensions();
    for (uint64_t dimension : dimensions)
        if (dimension > maxRows)
            throw TooLarge("The calculation for general equations needs a line bundle with a cohomology group of dimension " +
                           to_string(dimension) + ". The limit is " + to_string(maxRows) + ".");

    i32vec64 divisor;
    divisor.Clear();
    copy(charges.begin(), charges.end(), divisor.x);
    LatticeCounter counter(id, divisor, equivariant);
    vector<size_t> sizes(dimensions.size(), 0);
    bundle.positions.resize(dimensions.size());
    for (const auto &entry : bundle.cohomology.GetRationals())
    {
        if (!entry.second.nRationals) continue;  // only for the dual
        vector<Exponents> list;
        if (counter.List(entry.first, maxPoints, list) != LatticeCounter::COUNTED)
            throw TooLarge("The charges are too large for the calculation for general equations.");
        if (list.size() != entry.second.nRationals) throw runtime_error("wrong number of monomials");
        // The random coefficients should not depend on the order in the list.
        sort(list.begin(), list.end());
        for (const auto &exponents : list)
        {
            if (any_of(exponents.begin(), exponents.end(), [](int32_t x) { return x > maxExponent || x < -maxExponent; }))
                throw TooLarge("The charges are too large for the calculation for general equations.");
            const uint64_t hash = Hash(exponents);
            bundle.monomials.push_back(Monomial{exponents, entry.first, hash});
            for (const auto &group : entry.second.groups)
            {
                if (!bundle.positions[group.nGroup].insert(make_pair(hash, sizes[group.nGroup])).second)
                    throw runtime_error("two monomials with the same hash");
                sizes[group.nGroup] += size_t(group.nFactor);
            }
        }
    }
    bundle.listed = true;
    return bundle;
}

size_t CGeneric::AddRandomPolynomial(const Charges &charges)
{
    Load({charges});
    Polynomial polynomial;
    for (const auto &monomial : List(charges).monomials)
        if (!monomial.support) polynomial.push_back(Term{monomial.exponents, monomial.hash, Random()});
    polynomials.push_back(polynomial);
    return polynomials.size() - 1;
}

size_t CGeneric::AddDerivative(size_t polynomial, size_t coordinate)
{
    Polynomial derivative;
    for (Term term : polynomials[polynomial])
    {
        int32_t &exponent = term.exponents[coordinate];
        if (!exponent) continue;
        term.coefficient = term.coefficient * uint64_t(exponent) % prime;
        --exponent;
        term.hash = Hash(term.exponents);
        derivative.push_back(term);
    }
    polynomials.push_back(derivative);
    return polynomials.size() - 1;
}

// A line bundle can have sections on S that are not polynomials. They come from
// H^k on X of its products with k of the O(-F) and would lead to more general maps.
void CGeneric::RequirePolynomials(const Charges &charges)
{
    if (equations.size() > maxEquations)
        throw TooLarge("There are too many equations for the calculation for general maps.");
    vector<Charges> products(1, charges);          // by the set of the F, as bits
    for (const auto &equation : equations)
        for (size_t i = 0, size = products.size(); i < size; ++i)
            products.push_back(id.CombineCharges(products[i], equation, -1));
    Load(set<Charges>(products.begin(), products.end()));
    for (size_t forms = 1; forms < products.size(); ++forms)
        if (bundles.at(products[forms]).cohomology.GetDimensions()[CBits::CountBits(forms)])
            throw TooLarge("The maps of the monad can have entries on S that are not polynomials in the coordinates. "
                           "The calculation for general maps does not support this.");
}

// Whether all monomials vanish somewhere on X
bool CGeneric::HasBasePoints(const Polynomial &polynomial)
{
    for (const auto &cones : Faces((1ULL << id.GetNumCoordinates()) - 1))
        for (uint64_t cone : cones)
        {
            const auto vanishes = [&](const Term &term)
            {
                for (size_t i = 0; i < term.exponents.size(); ++i)
                    if (term.exponents[i] && cone >> i & 1) return true;
                return false;
            };
            if (all_of(polynomial.begin(), polynomial.end(), vanishes)) return true;
        }
    return false;
}

// By Bertini's theorem, general polynomials without common zeros define a smooth
// S and maps of full rank, if the rank of the bundle is large enough. Otherwise
// test the exterior power after the last one. It vanishes for a bundle, and has
// cohomology if S is singular or if the maps do not have the full rank.
void CGeneric::TestBundle(const Module &module)
{
    const size_t rank = monad.N.size() - monad.M.size() - size_t(monad.r), dimension = id.GetDimension() - equations.size();
    const bool isSum = monad.M.empty() && !monad.r;
    tested = false;
    try
    {
        // Without tangent, the polynomials are the equations and the maps.
        const size_t number = monad.tangent ? equations.size() : isSum ? 0 : polynomials.size();
        tested = monad.tangent || isSum || rank >= dimension;
        for (size_t i = 0; i < number && tested; ++i) tested = !HasBasePoints(polynomials[i]);
        if (tested) return;

        // The matrices are small if the charges are on average half of those of
        // the canonical bundle.
        const Module power = Power(Dual(module), rank + 1);
        Charges twist(canonical.size(), 0);
        for (size_t j = 0; j < id.GetNumGLSMch(); ++j)
        {
            int64_t sum = 0;
            for (const auto &generator : power) sum += generator.charges[j];
            twist[j] = int32_t(canonical[j] / 2 - sum / int64_t(power.size()));
        }
        int64_t euler;
        for (uint64_t x : Cohomology(power, twist, dimension + 1, euler))
            if (x) throw domain_error("General equations do not define a smooth complete intersection with this bundle.");
        tested = true;
    }
    catch (const TooLarge &) {}
}

// Chooses the maps of the monad. The first polynomials are the equations.
CGeneric::Module CGeneric::Bundle()
{
    const size_t r = size_t(monad.r), n = monad.N.size();
    const Charges zero(monad.N[0].size(), 0);
    Module out;
    for (size_t a = 0; a < r; ++a) out.push_back(Generator{-1, zero, {}});
    for (const auto &charges : monad.N) out.push_back(Generator{0, charges, {}});
    for (const auto &charges : monad.M) out.push_back(Generator{1, charges, {}});
    if (!monad.tangent)
    {
        for (size_t i = 0; i < n; ++i)
        {
            if (r) RequirePolynomials(monad.N[i]);
            for (const auto &charges : monad.M) RequirePolynomials(id.CombineCharges(charges, monad.N[i], -1));
            for (size_t a = 0; a < r; ++a)
                out[a].arrows.push_back(Arrow{r + i, 0, AddRandomPolynomial(monad.N[i]), 1});
            for (size_t j = 0; j < monad.M.size(); ++j)
            {
                const size_t polynomial = AddRandomPolynomial(id.CombineCharges(monad.M[j], monad.N[i], -1));
                out[r+i].arrows.push_back(Arrow{r + n + j, 0, polynomial, 1});
            }
        }
        return out;
    }

    // The Euler sequence of X and the derivatives of the equations. Their product
    // is not zero but the degree of f_j times f_j. The last arrow corrects this.
    polynomials.push_back(Polynomial{Term{Exponents(n, 0), 0, 1}});
    const size_t one = polynomials.size() - 1;
    for (size_t i = 0; i < n; ++i)
    {
        Exponents exponents(n, 0);
        exponents[i] = 1;
        polynomials.push_back(Polynomial{Term{exponents, Hash(exponents), 1}});
        const size_t coordinate = polynomials.size() - 1;
        for (size_t a = 0; a < r; ++a)
            if (monad.N[i][a]) out[a].arrows.push_back(Arrow{r + i, 0, coordinate, Residue(monad.N[i][a])});
        for (size_t j = 0; j < equations.size(); ++j)
            out[r+i].arrows.push_back(Arrow{r + n + j, 0, AddDerivative(j, i), 1});
    }
    for (size_t a = 0; a < r; ++a)
        for (size_t j = 0; j < equations.size(); ++j)
            if (equations[j][a]) out[a].arrows.push_back(Arrow{r + n + j, 1ULL << j, one, Residue(-int64_t(equations[j][a]))});
    return out;
}

// The signs in the next functions follow from the rule that exchanging two odd
// symbols changes the sign. The differential and the e_j are odd.
CGeneric::Module CGeneric::Dual(const Module &a) const
{
    Module out;
    const Charges zero(a[0].charges.size(), 0);
    for (const auto &generator : a)
        out.push_back(Generator{-generator.degree, id.CombineCharges(zero, generator.charges, -1), {}});
    for (size_t source = 0; source < a.size(); ++source)
        for (Arrow arrow : a[source].arrows)
        {
            const size_t target = arrow.target;
            if (!(IsOdd(a[target].degree) && !IsOdd(CBits::CountBits(arrow.forms)))) arrow.factor = Negative(arrow.factor);
            arrow.target = source;
            out[target].arrows.push_back(arrow);
        }
    return out;
}

CGeneric::Module CGeneric::Product(const Module &a, const Module &b) const
{
    if (a.size() * b.size() > maxGenerators)
        throw TooLarge("The bundle has too many parts for the calculation for general equations.");
    Module out;
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j)
        {
            out.push_back(Generator{a[i].degree + b[j].degree, id.CombineCharges(a[i].charges, b[j].charges, 1), {}});
            for (Arrow arrow : a[i].arrows)
            {
                arrow.target = arrow.target * b.size() + j;
                out.back().arrows.push_back(arrow);
            }
            for (Arrow arrow : b[j].arrows)
            {
                if (IsOdd(a[i].degree) && !IsOdd(CBits::CountBits(arrow.forms))) arrow.factor = Negative(arrow.factor);
                arrow.target += i * b.size();
                out.back().arrows.push_back(arrow);
            }
        }
    return out;
}

// The exterior power. Generators of even degree anticommute, those of odd
// degree commute and can appear several times.
CGeneric::Module CGeneric::Power(const Module &a, size_t k) const
{
    const auto anticommutes = [&](size_t i) { return !IsOdd(a[i].degree); };
    vector<vector<size_t> > lists(1);
    for (size_t step = 0; step < k; ++step)
    {
        vector<vector<size_t> > longer;
        for (const auto &list : lists)
            for (size_t i = list.empty() ? 0 : list.back() + anticommutes(list.back()); i < a.size(); ++i)
            {
                longer.push_back(list);
                longer.back().push_back(i);
                if (longer.size() > maxGenerators)
                    throw TooLarge("The bundle has too many parts for the calculation for general equations.");
            }
        swap(lists, longer);
    }
    map<vector<size_t>, size_t> index;
    for (const auto &list : lists) index.insert(make_pair(list, index.size()));

    Module out;
    for (const auto &list : lists)
    {
        out.push_back(Generator{0, Charges(a[0].charges.size(), 0), {}});
        bool passed = false;               // an odd number of anticommuting generators
        for (size_t position = 0; position < k; ++position)
        {
            const Generator &generator = a[list[position]];
            out.back().degree += generator.degree;
            out.back().charges = id.CombineCharges(out.back().charges, generator.charges, 1);
            for (Arrow arrow : generator.arrows)
            {
                const size_t target = arrow.target;
                bool minus = passed && !IsOdd(CBits::CountBits(arrow.forms));
                vector<size_t> sorted(list);
                sorted[position] = target;
                size_t i = position;
                const auto exchange = [&](size_t other)
                {
                    minus ^= anticommutes(target) && anticommutes(sorted[other]);
                    swap(sorted[i], sorted[other]);
                    i = other;
                };
                while (i && sorted[i-1] > target) exchange(i - 1);
                while (i + 1 < k && sorted[i+1] < target) exchange(i + 1);
                const auto found = index.find(sorted);
                if (found == index.end()) continue;    // the square of an anticommuting generator
                if (minus) arrow.factor = Negative(arrow.factor);
                arrow.target = found->second;
                out.back().arrows.push_back(arrow);
            }
            passed ^= anticommutes(list[position]);
        }
    }
    return out;
}

// Gauss-Jordan elimination. Returns the columns of the pivots.
vector<size_t> CGeneric::Reduce(Matrix &a)
{
    vector<size_t> pivots;
    for (size_t column = 0; !a.empty() && column < a[0].size() && pivots.size() < a.size(); ++column)
    {
        const size_t row = pivots.size();
        CountSteps(a.size() * a[0].size());
        size_t pivot = row;
        while (pivot < a.size() && !a[pivot][column]) ++pivot;
        if (pivot == a.size()) continue;
        swap(a[row], a[pivot]);
        const uint64_t scale = Inverse(a[row][column]);
        for (auto &x : a[row]) x = x * scale % prime;
        for (size_t other = 0; other < a.size(); ++other)
        {
            if (other == row || !a[other][column]) continue;
            const uint64_t factor = Negative(a[other][column]);
            for (size_t j = column; j < a[row].size(); ++j)
                if (a[row][j]) a[other][j] = (a[other][j] + factor * a[row][j]) % prime;
        }
        pivots.push_back(column);
    }
    return pivots;
}

// The faces of the fan on the coordinates in support, by their number of vertices
const vector<vector<uint64_t> > &CGeneric::Faces(uint64_t support)
{
    const auto known = faces.find(support);
    if (known != faces.end()) return known->second;
    vector<vector<uint64_t> > list(1, vector<uint64_t>(1, 0));
    while (!list.back().empty())
    {
        vector<uint64_t> larger;
        for (uint64_t face : list.back())
            for (size_t i = 0; i < id.GetNumCoordinates(); ++i)
            {
                const uint64_t vertex = 1ULL << i, next = face | vertex;
                if (vertex <= face || !(support & vertex)) continue;
                const auto inside = [&](uint64_t generator) { return (generator & next) == generator; };
                if (any_of(id.GetSRgens().begin(), id.GetSRgens().end(), inside)) continue;
                larger.push_back(next);
                if (larger.size() > maxFaces)
                    throw TooLarge("The fan has too many cones for the calculation for general equations.");
            }
        sort(larger.begin(), larger.end());
        list.push_back(larger);
    }
    return faces[support] = list;
}

// The matrix from the cochains of this degree to those of the next one
CGeneric::Matrix CGeneric::Differential(uint64_t support, size_t degree)
{
    const auto &list = Faces(support);
    if (degree + 1 >= list.size()) return Matrix();
    Matrix out(list[degree+1].size(), Vector(list[degree].size(), 0));
    for (size_t row = 0; row < out.size(); ++row)
    {
        bool minus = false;
        for (size_t i = 0; i < id.GetNumCoordinates(); ++i)
        {
            const uint64_t vertex = 1ULL << i, face = list[degree+1][row];
            if (!(face & vertex)) continue;
            const auto position = lower_bound(list[degree].begin(), list[degree].end(), face ^ vertex);
            out[row][size_t(position - list[degree].begin())] = minus ? prime - 1 : 1;
            minus = !minus;
        }
    }
    return out;
}

const CGeneric::Splitting &CGeneric::Split(uint64_t support, size_t degree)
{
    const auto key = make_pair(support, degree);
    const auto known = splittings.find(key);
    if (known != splittings.end()) return known->second;

    Splitting out;
    const size_t size = Faces(support)[degree].size();
    Matrix basis;                              // vectors as rows
    if (degree)
    {
        const Matrix differential = Differential(support, degree - 1);
        Matrix reduced = differential;
        out.complement = Reduce(reduced);
        for (size_t column : out.complement)
        {
            basis.push_back(Vector());
            for (const auto &row : differential) basis.back().push_back(row[column]);
        }
    }
    const size_t images = basis.size();

    // The kernel, from which the images are removed again
    Matrix reduced = Differential(support, degree);
    const vector<size_t> pivots = Reduce(reduced);
    for (size_t column = 0; column < size; ++column)
    {
        if (binary_search(pivots.begin(), pivots.end(), column)) continue;
        basis.push_back(Vector(size, 0));
        basis.back()[column] = 1;
        for (size_t row = 0; row < pivots.size(); ++row) basis.back()[pivots[row]] = Negative(reduced[row][column]);
    }
    const auto transpose = [&](const Matrix &a)
    {
        Matrix b(size, Vector(a.size(), 0));
        for (size_t i = 0; i < a.size(); ++i)
            for (size_t j = 0; j < size; ++j) b[j][i] = a[i][j];
        return b;
    };
    Matrix columns = transpose(basis);
    for (size_t i : Reduce(columns))
        if (i >= images) out.classes.push_back(basis[i]);

    // Extend to a basis of all cochains and invert it.
    basis.resize(images);
    basis.insert(basis.end(), out.classes.begin(), out.classes.end());
    for (size_t column : pivots)
    {
        basis.push_back(Vector(size, 0));
        basis.back()[column] = 1;
    }
    if (basis.size() != size) throw runtime_error("wrong decomposition of the cochains");
    CountNumbers(stored, size * size);
    columns = transpose(basis);
    for (size_t i = 0; i < size; ++i)
    {
        columns[i].resize(2 * size, 0);
        columns[i][size+i] = 1;
    }
    Reduce(columns);
    for (size_t i = 0; i < images + out.classes.size(); ++i)
        (i < images ? out.homotopy : out.projection).push_back(Vector(columns[i].begin() + ptrdiff_t(size), columns[i].end()));
    return splittings[key] = out;
}

// Adds the product of a row with a matrix.
void CGeneric::AddProduct(const Vector &row, const Vector &matrix, size_t count, uint64_t *out)
{
    CountSteps(2 * matrix.size());
    for (size_t i = 0; i < row.size(); ++i)
        for (size_t j = 0; j < count && row[i]; ++j) out[j] = (out[j] + row[i] * matrix[i*count+j]) % prime;
}

// Restricts cochains to a smaller support, and finds their classes if required.
// The values of all cochains for the same face follow each other.
const CGeneric::Restriction &CGeneric::Restrict(Restrictions &cache, const Vector &cochains, size_t count, uint64_t from,
                                                uint64_t to, size_t degree, bool classes)
{
    Restriction &out = cache[to];
    if (out.cochains.empty())
    {
        const auto &all = Faces(from)[degree];
        for (uint64_t face : Faces(to)[degree])
        {
            const auto first = cochains.begin() + (lower_bound(all.begin(), all.end(), face) - all.begin()) * ptrdiff_t(count);
            out.cochains.insert(out.cochains.end(), first, first + ptrdiff_t(count));
        }
        CountSteps(out.cochains.size());
    }
    if (classes && out.classes.empty())
        for (const auto &row : Split(to, degree).projection)
        {
            out.classes.resize(out.classes.size() + count, 0);
            AddProduct(row, out.cochains, count, &out.classes[out.classes.size() - count]);
        }
    return out;
}

// Whether the differential takes a cochain of a generator to classes of the
// given degree. Each homotopy lowers the degree of the cochain by one.
vector<vector<char> > CGeneric::FindPaths(const Complex &complex, size_t last) const
{
    const size_t degrees = id.GetDimension() + 1;
    vector<vector<char> > out(complex.generators.size(), vector<char>(degrees, 0));
    for (size_t i = last; i < degrees; ++i)
        for (size_t g = 0; g < out.size(); ++g)
            for (const auto &arrow : complex.generators[g].arrows)
                if (i > last ? out[arrow.target][i-1] : complex.bundles[arrow.target]->cohomology.GetDimensions()[last] != 0)
                    out[g][i] = 1;
    return out;
}

// The part of the differential between classes of the same degree
void CGeneric::AddFirstImage(const Complex &complex, const Element &element, Vector &image)
{
    const size_t degree = element.degree;
    const Monomial &monomial = complex.bundles[element.generator]->monomials[element.monomial];
    auto &cache = restrictions[make_pair(make_pair(monomial.support, degree), element.index)];
    for (const auto &arrow : complex.generators[element.generator].arrows)
    {
        const LineBundle &target = *complex.bundles[arrow.target];
        if (!target.cohomology.GetDimensions()[degree]) continue;
        const Polynomial &polynomial = polynomials[arrow.polynomial];
        const auto &positions = target.positions[degree];
        const size_t start = complex.start[arrow.target][degree];
        const uint64_t factor = IsOdd(int64_t(degree)) ? Negative(arrow.factor) : arrow.factor;
        CountSteps(20 * polynomial.size());
        for (const auto &term : polynomial)
        {
            const uint64_t coefficient = factor * term.coefficient % prime, hash = monomial.hash + term.hash;
            if (!degree)
            {
                // Usual polynomials
                uint64_t &entry = image[start + positions.at(hash)];
                entry = (entry + coefficient) % prime;
                continue;
            }
            const uint64_t support = Support(monomial.exponents, term.exponents);
            const size_t multiplicity = target.Multiplicity(support, degree);
            if (!multiplicity) continue;
            const Vector &classes = Restrict(cache, Split(monomial.support, degree).classes[element.index], 1,
                                             monomial.support, support, degree, true).classes;
            const size_t position = start + positions.at(hash);
            for (size_t k = 0; k < multiplicity; ++k)
                image[position+k] = (image[position+k] + coefficient * classes[k]) % prime;
        }
    }
}

// Adds the part of the differential with classes of the given degree, for sums
// of basis elements of larger degrees. By the homological perturbation lemma, the
// differential is the sum of p d i, -p d h d i, p d h d h d i, ... for the maps d
// of the complex, where i chooses cocycles, p takes classes and h is the homotopy.
// Finding the monomials takes most of the time, so that this treats several sums
// together. Returns false if there are too many of them for the memory.
bool CGeneric::AddImages(const Complex &complex, const vector<Element> &elements, const Row *sums, size_t count,
                         size_t last, const vector<vector<char> > &paths, Matrix &images)
{
    struct Cochains
    {
        Exponents exponents;
        uint64_t support;
        Vector values;                         // as in Restrict
    };
    struct Hasher
    {
        size_t operator()(const pair<size_t, uint64_t> &key) const
        {
            return size_t(key.second ^ key.first * 0x9E3779B97F4A7C15ULL);
        }
    };
    typedef unordered_map<pair<size_t, uint64_t>, Cochains, Hasher> Table;    // by generator and hash
    Table current;
    for (size_t degree = id.GetDimension(); ; --degree)
    {
        for (size_t n = 0; n < count; ++n)
            for (size_t entry = 0; entry < sums[n].values.size(); ++entry)
            {
                const Element &element = elements[sums[n].columns[entry]];
                if (element.degree != degree || !paths[element.generator][degree]) continue;
                const Monomial &monomial = complex.bundles[element.generator]->monomials[element.monomial];
                const Vector &values = Split(monomial.support, degree).classes[element.index];
                Cochains &sum = current[make_pair(element.generator, monomial.hash)];
                if (sum.values.empty()) sum = Cochains{monomial.exponents, monomial.support, Vector(values.size() * count, 0)};
                for (size_t i = 0; i < values.size(); ++i)
                    sum.values[i*count+n] = (sum.values[i*count+n] + sums[n].values[entry] * values[i]) % prime;
            }

        Table next;
        size_t numbers = 0;
        for (const auto &entry : current)
        {
            const Cochains &source = entry.second;
            Restrictions cache;
            for (const auto &arrow : complex.generators[entry.first.first].arrows)
            {
                const LineBundle &target = *complex.bundles[arrow.target];
                if (degree > last ? !paths[arrow.target][degree-1] : !target.cohomology.GetDimensions()[last]) continue;
                const uint64_t factor = IsOdd(int64_t(degree)) ? Negative(arrow.factor) : arrow.factor;
                const Polynomial &polynomial = polynomials[arrow.polynomial];
                CountSteps(20 * polynomial.size());
                for (const auto &term : polynomial)
                {
                    const uint64_t support = Support(source.exponents, term.exponents);
                    const size_t multiplicity = degree > last ? 0 : target.Multiplicity(support, last);
                    if (degree > last ? Faces(support).size() <= degree + 1 : !multiplicity) continue;
                    const Restriction &restricted =
                        Restrict(cache, source.values, count, source.support, support, degree, degree == last);
                    const uint64_t coefficient = factor * term.coefficient % prime, hash = entry.first.second + term.hash;
                    CountSteps(200 + 2 * restricted.cochains.size());
                    if (degree == last)
                    {
                        const size_t start = complex.start[arrow.target][last] + target.positions[last].at(hash);
                        for (size_t k = 0; k < multiplicity; ++k)
                            for (size_t n = 0; n < count; ++n)
                            {
                                uint64_t &value = images[n][start+k];
                                value = (value + coefficient * restricted.classes[k*count+n]) % prime;
                            }
                        continue;
                    }
                    Cochains &result = next[make_pair(arrow.target, hash)];
                    if (result.values.empty())
                    {
                        result = Cochains{source.exponents, support, Vector(restricted.cochains.size(), 0)};
                        for (size_t i = 0; i < term.exponents.size(); ++i) result.exponents[i] += term.exponents[i];
                        if (count > 1 && numbers + result.exponents.size() + result.values.size() > maxNumbers) return false;
                        CountNumbers(numbers, result.exponents.size() + result.values.size());
                    }
                    for (size_t i = 0; i < term.exponents.size(); ++i)
                        if (result.exponents[i] != source.exponents[i] + term.exponents[i])
                            throw runtime_error("two monomials with the same hash");
                    for (size_t i = 0; i < result.values.size(); ++i)
                        result.values[i] = (result.values[i] + coefficient * restricted.cochains[i]) % prime;
                }
            }
        }
        if (degree == last) return true;

        current.clear();
        for (auto &entry : next)
        {
            Cochains &cochains = entry.second;
            const Splitting &splitting = Split(cochains.support, degree);
            Vector values(Faces(cochains.support)[degree-1].size() * count, 0);
            for (size_t row = 0; row < splitting.homotopy.size(); ++row)
                AddProduct(splitting.homotopy[row], cochains.values, count, &values[splitting.complement[row]*count]);
            if (all_of(values.begin(), values.end(), [](uint64_t x) { return !x; })) continue;
            for (auto &x : values) x = Negative(x);
            swap(cochains.values, values);
            swap(current[entry.first], cochains);
        }
    }
}

// Sparse elimination. Marks the columns of the pivots. The rows can continue
// behind the last column to record how they were combined. This part of the rows
// that become zero is returned in kernel.
size_t CGeneric::Rank(vector<Row> &rows, size_t columns, size_t width, vector<char> &pivots, vector<Row> &kernel)
{
    const uint64_t square = prime * prime;
    vector<const Row *> pivot(columns, nullptr);
    pivots.assign(columns, 0);
    size_t rank = 0, numbers = 0;

    // Rows with different first columns are independent. Prefer short ones.
    stable_sort(rows.begin(), rows.end(), [](const Row &a, const Row &b) { return a.values.size() < b.values.size(); });
    vector<Row *> others;
    for (auto &row : rows)
    {
        if (row.values.empty()) continue;
        if (row.first >= columns || pivot[row.first])
        {
            others.push_back(&row);
            continue;
        }
        const uint64_t scale = Inverse(row.values[0]);
        for (auto &value : row.values) value = uint32_t(value * scale % prime);
        pivot[row.first] = &row;
        ++rank;
    }

    Vector sum(width, 0);                      // below the square of the prime
    for (Row *row : others)
    {
        for (size_t i = 0; i < row->values.size(); ++i) sum[row->columns[i]] = row->values[i];
        for (size_t column = row->first; column < width; ++column)
        {
            const uint64_t value = sum[column] % prime;
            if (!value)
            {
                sum[column] = 0;
                continue;
            }
            if (const Row *other = column < columns ? pivot[column] : nullptr)
            {
                const uint64_t factor = prime - value;
                const size_t size = other->values.size();
                const uint32_t *values = other->values.data();
                CountSteps(size);
                if (other->columns.empty())
                {
                    uint64_t *target = sum.data() + column;
                    for (size_t i = 0; i < size; ++i)
                    {
                        const uint64_t x = target[i] + factor * values[i];
                        target[i] = x >= square ? x - square : x;
                    }
                }
                else
                    for (size_t i = 0; i < size; ++i)
                    {
                        uint64_t &target = sum[other->columns[i]];
                        target += factor * values[i];
                        if (target >= square) target -= square;
                    }
                continue;
            }

            // A new pivot, or a combination that is zero
            const uint64_t scale = Inverse(value);
            row->first = column;
            row->columns.clear();
            row->values.clear();
            size_t entries = 0;
            for (size_t i = column; i < width; ++i)
            {
                sum[i] %= prime;
                entries += sum[i] != 0;
            }
            const bool dense = column < columns && 2 * entries > width - column;
            for (size_t i = column; i < width; ++i)
            {
                if (!dense && !sum[i]) continue;
                if (!dense) row->columns.push_back(uint32_t(column < columns ? i : i - columns));
                row->values.push_back(uint32_t(sum[i] * scale % prime));
                sum[i] = 0;
            }
            CountNumbers(numbers, row->values.size());
            if (column < columns)
            {
                pivot[column] = row;
                ++rank;
            }
            else
                kernel.push_back(*row);
            break;
        }
    }
    for (size_t column = 0; column < columns; ++column) pivots[column] = pivot[column] != nullptr;
    return rank;
}

// Tensors with the resolution of O_S by line bundles, which has one copy of each
// generator for every product of the e_j.
CGeneric::Complex CGeneric::Resolve(const Module &module, const Charges &twist)
{
    Complex out;
    const size_t copies = equations.size();
    if (copies > maxEquations || module.size() > maxGenerators >> copies)
        throw TooLarge("The bundle has too many parts for the calculation for general equations.");
    set<Charges> charges;
    for (size_t source = 0; source < module.size(); ++source)
        for (uint64_t forms = 0; forms < 1ULL << copies; ++forms)
        {
            Generator generator{module[source].degree - int(CBits::CountBits(forms)),
                                id.CombineCharges(module[source].charges, twist, 1), {}};
            bool minus = false;
            for (size_t j = 0; j < copies; ++j)
            {
                if (!(forms >> j & 1)) continue;
                generator.charges = id.CombineCharges(generator.charges, equations[j], -1);
                generator.arrows.push_back(Arrow{source << copies | size_t(forms ^ 1ULL << j), 0, j, minus ? prime - 1 : 1});
                minus = !minus;
            }
            for (Arrow arrow : module[source].arrows)
            {
                if (arrow.forms & forms) continue;
                minus = IsOdd(CBits::CountBits(forms));
                for (size_t j = 0; j < copies; ++j)
                    if (arrow.forms >> j & 1) minus ^= IsOdd(CBits::CountBits(forms >> j));
                if (minus) arrow.factor = Negative(arrow.factor);
                arrow.target = arrow.target << copies | size_t(forms | arrow.forms);
                generator.arrows.push_back(arrow);
            }
            charges.insert(generator.charges);
            out.generators.push_back(generator);
        }
    Load(charges);

    // The basis for each degree of the complex and each degree of the classes on X
    const size_t degrees = id.GetDimension() + 1;
    int highest = out.generators[0].degree;
    out.lowest = highest;
    for (const auto &generator : out.generators)
    {
        out.lowest = min(out.lowest, generator.degree);
        highest = max(highest, generator.degree);
    }
    out.sizes.assign(size_t(highest - out.lowest) + degrees + 1, vector<size_t>(degrees, 0));
    vector<size_t> totals(out.sizes.size(), 0);
    for (const auto &generator : out.generators)
    {
        const auto &dimensions = bundles.at(generator.charges).cohomology.GetDimensions();
        out.start.push_back(vector<size_t>(degrees, 0));
        for (size_t i = 0; i < degrees; ++i)
        {
            const size_t level = size_t(generator.degree - out.lowest) + i;
            if (dimensions[i] > maxRows - totals[level])
                throw TooLarge("The calculation for general equations needs matrices with more than " +
                               to_string(maxRows) + " rows.");
            out.start.back()[i] = out.sizes[level][i];
            out.sizes[level][i] += size_t(dimensions[i]);
            totals[level] += size_t(dimensions[i]);
        }
    }
    for (const auto &generator : out.generators) out.bundles.push_back(&List(generator.charges));
    return out;
}

// Most combinations of classes are not in the kernel of the differential between
// classes of the same degree. Only for the others the rest of the differential
// matters, which takes much longer. Hence go through the degrees in decreasing
// order, as this rest leads to smaller degrees.
vector<uint64_t> CGeneric::Cohomology(const Module &module, const Charges &twist, size_t number, int64_t &euler)
{
    const Complex complex = Resolve(module, twist);
    const size_t degrees = id.GetDimension() + 1;
    vector<uint64_t> out(number, 0);
    vector<vector<vector<char> > > paths(degrees);
    euler = 0;
    for (size_t level = 0; level < complex.sizes.size(); ++level)
        for (size_t size : complex.sizes[level])
            euler += IsOdd(complex.lowest + int(level)) ? -int64_t(size) : int64_t(size);

    vector<vector<char> > pivots(degrees);     // of the previous matrix
    Matrix test(degrees);
    size_t rankBefore = 0;
    for (size_t level = 0; level + 1 < complex.sizes.size() && complex.lowest + int(level) < int(number); ++level)
    {
        vector<Element> elements;
        vector<size_t> offsets(degrees, 0);
        for (size_t i = degrees; i-- > 0; )
        {
            offsets[i] = elements.size();
            for (size_t g = 0; g < complex.generators.size(); ++g)
            {
                const LineBundle &bundle = *complex.bundles[g];
                if (complex.generators[g].degree + int(i) != complex.lowest + int(level)) continue;
                if (!bundle.cohomology.GetDimensions()[i]) continue;
                for (size_t m = 0; m < bundle.monomials.size(); ++m)
                {
                    const size_t multiplicity = bundle.Multiplicity(bundle.monomials[m].support, i);
                    for (size_t k = 0; k < multiplicity; ++k) elements.push_back(Element{g, i, m, k});
                }
            }
        }

        size_t rank = 0;
        vector<Row> kernel;
        for (size_t i = degrees; i-- > 0; )
        {
            const auto &sizes = complex.sizes[level+1];
            const size_t columns = sizes[i];
            const bool rest = any_of(sizes.begin(), sizes.begin() + ptrdiff_t(i), [](size_t x) { return x != 0; });
            const size_t width = columns + (rest ? elements.size() : 0);
            vector<Row> rows;
            size_t numbers = 0;
            Vector image(columns, 0), nextTest(columns, 0), square(columns, 0);
            const auto add = [&](const Vector &image, const Row &combination)
            {
                Row row;
                for (size_t j = 0; j < columns; ++j)
                {
                    if (!image[j]) continue;
                    row.columns.push_back(uint32_t(j));
                    row.values.push_back(uint32_t(image[j]));
                }
                for (size_t j = 0; j < combination.values.size() && rest; ++j)
                {
                    row.columns.push_back(uint32_t(columns + combination.columns[j]));
                    row.values.push_back(combination.values[j]);
                }
                if (row.values.empty()) return;
                row.first = row.columns[0];
                CountNumbers(numbers, row.values.size());
                rows.push_back(row);
            };

            if (paths[i].empty() && columns && !kernel.empty()) paths[i] = FindPaths(complex, i);
            for (size_t first = 0, count = 16; first < kernel.size(); )
            {
                count = min(count, kernel.size() - first);
                Matrix images(count, image);
                if (columns && !AddImages(complex, elements, &kernel[first], count, i, paths[i], images))
                {
                    count /= 2;
                    continue;
                }
                for (size_t n = 0; n < count; ++n) add(images[n], kernel[first+n]);
                first += count;
            }
            for (size_t j = 0; j < complex.sizes[level][i]; ++j)
            {
                if (columns) AddFirstImage(complex, elements[offsets[i]+j], image);
                CountSteps(4 * columns);
                // Two differentials in a row have to be zero. Test a random vector.
                const uint64_t before = test[i].empty() ? 0 : test[i][j], factor = Random();
                for (size_t k = 0; k < columns; ++k)
                {
                    square[k] = (square[k] + before * image[k]) % prime;
                    nextTest[k] = (nextTest[k] + factor * image[k]) % prime;
                }
                // The image of a pivot of the previous matrix depends on the others.
                if (pivots[i].empty() || !pivots[i][j]) add(image, Row{0, {uint32_t(offsets[i] + j)}, {1}});
                fill(image.begin(), image.end(), 0);
            }
            if (any_of(square.begin(), square.end(), [](uint64_t x) { return x != 0; }))
                throw runtime_error("the square of a differential is not zero");
            swap(test[i], nextTest);
            kernel.clear();
            rank += Rank(rows, columns, width, pivots[i], kernel);
        }
        const size_t classes = elements.size() - rank - rankBefore;
        const int degree = complex.lowest + int(level);
        if (degree >= 0)
            out[size_t(degree)] = classes;
        else if (classes)
            throw domain_error("General equations do not define a smooth complete intersection with this bundle.");
        rankBefore = rank;
    }
    return out;
}

vector<uint64_t> CGeneric::Dimensions(CInternalData::BundleType type, size_t power, const Charges &twist)
{
    // With the rank n of V, L^k V* = L^(n-k) V x det V*. The smaller power is easier.
    const size_t rank = monad.N.size() - monad.M.size() - size_t(monad.r);
    const bool isPower = type == CInternalData::POWER_OF_DUAL || type == CInternalData::HODGE_DIAMOND;
    const bool exchange = isPower && power <= rank && 2 * power > rank;
    Charges ownTwist = twist;
    if (exchange)
    {
        for (const auto &charges : monad.N) ownTwist = id.CombineCharges(ownTwist, charges, -1);
        for (const auto &charges : monad.M) ownTwist = id.CombineCharges(ownTwist, charges, 1);
    }

    const size_t dimension = id.GetDimension() - equations.size(), half = (dimension + 1) / 2;
    const Charges dualTwist = id.CombineCharges(canonical, ownTwist, -1);
    const bool selfDual = (type == CInternalData::LINE_BUNDLE || type == CInternalData::ENDOMORPHISMS) && ownTwist == dualTwist;

    vector<uint64_t> out;
    steps = 0;
    for (uint64_t p : primes)
    {
        CONSOLE_MSG_OUT("Computing the maps for random equations modulo " << p << "...");
        prime = random = p;
        stored = 0;
        polynomials.clear();
        splittings.clear();
        restrictions.clear();
        for (const auto &equation : equations) AddRandomPolynomial(equation);
        Module module = Bundle();
        if (p == primes[0] && type != CInternalData::LINE_BUNDLE)
        {
            steps = maxSteps - maxSteps / 10;      // do not spend most of the time on the test
            TestBundle(module);
            steps = 0;
        }
        switch (type)
        {
            case CInternalData::LINE_BUNDLE:
                module = Power(module, 0);
                break;
            case CInternalData::BUNDLE:
                break;
            case CInternalData::DUAL_BUNDLE:
                module = Dual(module);
                break;
            case CInternalData::POWER_OF_DUAL:
            case CInternalData::HODGE_DIAMOND:
                module = exchange ? Power(module, rank - power) : Power(Dual(module), power);
                break;
            case CInternalData::ENDOMORPHISMS:
                module = Product(module, Dual(module));
                break;
        }

        // The matrices become harder with the degree. Serre duality on S gives the
        // upper half, and the Euler characteristic gives or tests the middle.
        vector<uint64_t> next(dimension + 1, 0);
        int64_t euler, unused;
        const vector<uint64_t> lower = Cohomology(module, ownTwist, half, euler);
        const vector<uint64_t> upper = selfDual ? lower : Cohomology(Dual(module), dualTwist, half, unused);
        for (size_t i = 0; i < half; ++i)
        {
            next[i] = lower[i];
            next[dimension-i] = upper[i];
            euler -= IsOdd(int64_t(i)) ? -int64_t(lower[i]) : int64_t(lower[i]);
            euler -= IsOdd(int64_t(dimension - i)) ? -int64_t(upper[i]) : int64_t(upper[i]);
        }
        const int64_t middle = IsOdd(int64_t(half)) ? -euler : euler;
        if (middle < 0 || (IsOdd(int64_t(dimension)) && middle))
            throw domain_error("General equations do not define a smooth complete intersection with this bundle.");
        if (!IsOdd(int64_t(dimension))) next[half] = uint64_t(middle);
        if (!out.empty() && next != out) throw domain_error("Two random choices of the equations lead to different dimensions.");
        out = next;
    }
    return out;
}
