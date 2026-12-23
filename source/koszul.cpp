// SPDX-License-Identifier: GPL-3.0-only
// Bundles on complete intersections in toric varieties.
#include "koszul.h"

#include <algorithm>
#include <cstdlib>
#include <functional>
#include <memory>
#include <sstream>
#include <stdexcept>
#include "generic.h"
#include "main.h"
#include "rationals.h"

using namespace std;

static const char *const noSolution =
    "The exact sequences have no solution. Either the charges and the Stanley-Reisner ideal do not describe a complete fan, or the "
    "equations do not define a complete intersection, or it is singular, or the bundle does not exist.";

static const char *const tooManyLineBundles = "too many line bundles";
static const char *const noMemory = "There is not enough memory for this calculation.";

// For tests that a request does not need itself
static const size_t maxLineBundles = 100000;

// The rank of the symmetric power S^k O^r
uint64_t CKoszul::SymmetricRank(uint64_t r, uint64_t k)
{
    if (!r) return !k;
    uint64_t out = 1;
    for (uint64_t i = 1; i <= k; ++i)
    {
        if (out > UINT64_MAX / (r + i)) throw overflow_error(tooManyLineBundles);
        out = out * (r + i - 1) / i;
    }
    return out;
}

// The exterior or symmetric power of a sum of line bundles
CKoszul::Twists CKoszul::Power(const vector<Charges> &bundles, size_t k, bool symmetric, size_t limit) const
{
    vector<Twists> powers(k + 1);
    powers[0][Charges(canonical.size(), 0)] = 1;
    for (const auto &bundle : bundles)
        for (size_t i = 0; i < k; ++i)
        {
            // For the symmetric power, powers[j] already contains this bundle.
            const size_t j = symmetric ? i : k - 1 - i;
            steps += 1 + powers[j].size();
            if (steps > maxSteps) throw overflow_error(tooManyLineBundles);
            for (const auto &entry : Twists(powers[j]))
            {
                uint64_t &number = powers[j+1][Combine(entry.first, bundle, 1)];
                if (entry.second > uint64_t(INT64_MAX) - number) throw overflow_error(tooManyLineBundles);
                number += entry.second;
            }
            if (powers[j+1].size() > limit) throw overflow_error(tooManyLineBundles);
        }
    return powers[k];
}

CKoszul::CKoszul(const CInternalData &data, Ambient &a, bool tangent, bool withAction)
    : id(data), ambient(a), equivariant(withAction), equations(data.GetEquations()), dimX(data.GetDimension()),
      dimS(dimX - equations.size()), isTangent(tangent),
      canonical(data.GetNumGLSMch() + (withAction ? data.GetActions().size() : 0), 0)
{
    vector<Charges> coordinates;
    for (const auto &coordinate : id.GetInternalCoordData())
        coordinates.push_back(Charges(coordinate.GLSMch.x, coordinate.GLSMch.x + id.GetNumGLSMch()));
    if (equivariant)
        for (const auto &action : id.GetActions())
        {
            for (size_t i = 0; i < coordinates.size(); ++i) coordinates[i].push_back(action.weights[i]);
            for (size_t i = 0; i < equations.size(); ++i) equations[i].push_back(action.equations[i]);
        }
    for (const auto &coordinate : coordinates) canonical = Combine(canonical, coordinate, -1);
    for (const auto &equation : equations) canonical = Combine(canonical, equation, 1);
    if (tangent)
        monad = Monad{coordinates, equations, id.GetNumGLSMch()};
    else
        monad = Monad{id.GetMonadCharges(), id.GetMonadConstraints(), id.GetMonadTrivial()};
    rank = monad.N.size() - monad.M.size() - monad.r;
    const Charges zero(canonical.size(), 0);
    for (const auto &charges : monad.N) minusN.push_back(Combine(zero, charges, -1));
    for (const auto &charges : monad.M) minusM.push_back(Combine(zero, charges, -1));
    determinant = zero;
    for (const auto &charges : monad.N) determinant = Combine(determinant, charges, 1);
    for (const auto &charges : monad.M) determinant = Combine(determinant, charges, -1);
}

Cohomology CKoszul::Unknown(size_t dimension)
{
    Cohomology out(dimX + 1);
    for (size_t i = 0; i <= dimension && !ambient.collecting; ++i) out[i] = system.NewUnknown();
    return out;
}

Cohomology CKoszul::Times(uint64_t factor, const Cohomology &a)
{
    Cohomology out(a.size());
    AddTo(out, a, factor);
    return out;
}

void CKoszul::AddTo(Cohomology &sum, const Cohomology &a, uint64_t factor)
{
    if (factor > uint64_t(INT64_MAX)) throw overflow_error(tooManyLineBundles);
    for (size_t i = 0; i < sum.size(); ++i) sum[i].Add(a[i], int64_t(factor));
}

int64_t CKoszul::Largest(const Charges &charges) const
{
    int64_t out = 0;
    for (size_t j = 0; j < id.GetNumGLSMch(); ++j) out = max(out, abs(int64_t(charges[j])));
    return out;
}

// The characters of an action are left out.
string CKoszul::LineBundleName(const Charges &charges) const
{
    string out;
    for (size_t j = 0; j < id.GetNumGLSMch(); ++j) out += (j ? "," : "O(") + to_string(charges[j]);
    return out + ")";
}

Cohomology CKoszul::OnX(const Twists &twists)
{
    Cohomology out(dimX + 1);
    for (const auto &entry : twists)
    {
        // It takes long to count the monomials of a very high degree. This test has to be the
        // same with numbers, because other requests can need these line bundles as well.
        const int64_t size = Largest(entry.first);
        if (maxKnown == SIZE_MAX) largest = max(largest, size);
        else if (size > max<int64_t>(thorough ? 1000 : 100, 4 * largest)) throw overflow_error(tooManyLineBundles);
        if (ambient.collecting)
            ambient.needed.insert(entry.first);
        else
        {
            const auto it = ambient.known.find(entry.first);
            if (it == ambient.known.end()) throw overflow_error(tooManyLineBundles);    // not collected behind a limit
            const auto &dimensions = it->second;
            for (size_t i = 0; i <= dimX; ++i)
            {
                if (dimensions[i] == CRationals::chargesAreTooLarge)
                    throw overflow_error("the GLSM charges are too large to count the monomials for " + LineBundleName(entry.first) +
                                         " on the ambient space");
                if (dimensions[i] > uint64_t(INT64_MAX))
                    throw overflow_error("the dimensions for " + LineBundleName(entry.first) + " on the ambient space are too large");
                out[i].Add(LinearForm(int64_t(dimensions[i])), int64_t(entry.second));
            }
        }
    }
    return out;
}

Cohomology CKoszul::OnS(const Twists &twists, const Charges &twist)
{
    Cohomology out(dimX + 1);
    for (const auto &entry : twists) AddTo(out, Get(LINE, Combine(entry.first, twist, 1)), entry.second);
    return out;
}

// The kernel of a surjective map B -> C between bundles on S
Cohomology CKoszul::Kernel(const Cohomology &b, const Cohomology &c)
{
    const Cohomology a = Unknown(dimS);
    if (!ambient.collecting) system.RequireExact(a, b, c);
    return a;
}

// The cokernel of an injective map A -> B between bundles on S
Cohomology CKoszul::Cokernel(const Cohomology &a, const Cohomology &b)
{
    const Cohomology c = Unknown(dimS);
    if (!ambient.collecting) system.RequireExact(a, b, c);
    return c;
}

// h^i(a) = h^(d-i)(b)
void CKoszul::RequireDual(const Cohomology &a, const Cohomology &b)
{
    for (size_t i = 0; i <= dimS && !ambient.collecting; ++i) system.RequireZero(a[i] - b[dimS-i]);
}

void CKoszul::RequireEqual(const Cohomology &a, const Cohomology &b)
{
    for (size_t i = 0; i <= dimS && !ambient.collecting; ++i) system.RequireZero(a[i] - b[i]);
}

// An additional relation makes the results more precise. Without it they are
// still true, so that it must not cause an error or take most of the time.
void CKoszul::Optional(const function<void()> &relation)
{
    const size_t oldSteps = maxSteps, oldKnown = maxKnown;
    maxSteps = min<size_t>(maxSteps, steps + (thorough ? 50000000 : 1000000));
    maxKnown = min<size_t>(maxKnown, known.size() + (thorough ? 400000 : 50000));
    const size_t number = order.size();
    set<Charges> needed;
    swap(needed, ambient.needed);
    try
    {
        relation();
        needed.insert(ambient.needed.begin(), ambient.needed.end());
    }
    catch (const overflow_error &e)
    {
        incomplete = incomplete || e.what() == string(tooManyLineBundles);
        // Its line bundles are not needed then. Some of them can take a long time.
        for (; ambient.collecting && order.size() > number; order.pop_back()) known.erase(order.back());
    }
    swap(needed, ambient.needed);
    maxSteps = oldSteps;
    maxKnown = oldKnown;
}

const Cohomology &CKoszul::Get(Kind kind, const Charges &twist, size_t power)
{
    const Key key(kind, power, twist);
    const auto it = known.find(key);
    if (it != known.end()) return it->second;
    if (known.size() >= maxKnown) throw overflow_error(tooManyLineBundles);
    const Cohomology value = Compute(kind, twist, power);
    known[key] = value;
    order.push_back(key);

    // Serre duality on S. This often fixes unknowns, because the sequences for
    // the dual bundle are different ones.
    const map<Kind, Kind> dual = {{LINE, LINE}, {SUM_E, SUM_E_DUAL}, {SUM_E_DUAL, SUM_E},
                                  {BUNDLE, BUNDLE_DUAL}, {BUNDLE_DUAL, BUNDLE}};
    const auto partner = dual.find(kind);
    if (partner != dual.end())
        RequireDual(value, Get(partner->second, Combine(canonical, twist, -1)));

    // With the rank n of V, L^n V = det V and L^(n-1) V* = V x det V*.
    if (kind == BUNDLE || kind == BUNDLE_DUAL)
    {
        const Charges other = Combine(twist, determinant, kind == BUNDLE ? 1 : -1);
        if (!rank) RequireEqual(value, Cohomology(dimX + 1));
        if (rank == 1) RequireEqual(value, Get(LINE, other));
        if (rank == 2) RequireEqual(value, Get(kind == BUNDLE ? BUNDLE_DUAL : BUNDLE, other));
        if (rank == 3 && kind == BUNDLE) Optional([&]() { RequireEqual(value, Get(POWER_DUAL, other, 2)); });
    }
    if (kind == POWER_DUAL && power > 1 && power < rank)
        Optional([&]() { RequireDual(value, Get(POWER_DUAL, Combine(Combine(canonical, twist, -1), determinant, 1), rank - power)); });
    return known[key];
}

Cohomology CKoszul::Compute(Kind kind, const Charges &twist, size_t power)
{
    switch (kind)
    {
        case LINE:
        {
            // The Koszul resolution of O_S by the exterior powers of the sum of
            // O(-F). Split it into short sequences from the left.
            Cohomology left;
            for (size_t k = equations.size() + 1; k-- > 0; )
            {
                Twists term;
                for (const auto &entry : Power(equations, k, false)) term[Combine(twist, entry.first, -1)] = entry.second;
                const Cohomology middle = OnX(term);
                if (left.empty())
                {
                    left = middle;
                    continue;
                }
                // Except for the last one these are sheaves on X.
                const Cohomology next = Unknown(k ? dimX : dimS);
                if (!ambient.collecting) system.RequireExact(left, middle, next);
                left = next;
            }
            return left;
        }
        // The compiler chooses the order of function arguments. Local variables
        // keep the numbers of the unknowns the same everywhere.
        case SUM_E:
        {
            const Cohomology trivial = Times(monad.r, Get(LINE, twist));
            return Cokernel(trivial, OnS(Power(monad.N, 1, false), twist));
        }
        case SUM_E_DUAL:
        {
            const Cohomology trivial = Times(monad.r, Get(LINE, twist));
            return Kernel(OnS(Power(minusN, 1, false), twist), trivial);
        }
        case BUNDLE:
        {
            const Cohomology e = Get(SUM_E, twist);
            return Kernel(e, OnS(Power(monad.M, 1, false), twist));
        }
        case BUNDLE_DUAL:
        {
            const Cohomology e = Get(SUM_E_DUAL, twist);
            return Cokernel(OnS(Power(minusM, 1, false), twist), e);
        }
        case POWER_E_DUAL:
        {
            // 0 -> L^p E* -> L^p A -> L^(p-1) A x O^r -> ... -> S^p O^r -> 0
            // with A = sum O(-N). Split it from the right.
            if (!power) return Get(LINE, twist);
            if (power == 1) return Get(SUM_E_DUAL, twist);
            Cohomology right = Times(SymmetricRank(monad.r, power), Get(LINE, twist));
            for (size_t k = 1; k <= power; ++k)
                right = Kernel(Times(SymmetricRank(monad.r, power - k), OnS(Power(minusN, k, false), twist)), right);
            return right;
        }
        case POWER_DUAL:
        {
            // 0 -> S^p B -> S^(p-1) B x E* -> ... -> L^p E* -> L^p V* -> 0
            // with B = sum O(-M). Split it from the left.
            if (!power) return Get(LINE, twist);
            if (power > rank) return Cohomology(dimX + 1);
            if (power == rank) return Get(LINE, Combine(twist, determinant, -1));
            if (power == 1) return Get(BUNDLE_DUAL, twist);
            if (minusM.empty()) return Get(POWER_E_DUAL, twist, power);
            Cohomology left = OnS(Power(minusM, power, true), twist);
            for (size_t k = 1; k <= power; ++k)
            {
                Cohomology middle(dimX + 1);
                if (k == power)
                    middle = Get(POWER_E_DUAL, twist, power);
                else
                    for (const auto &entry : Power(minusM, power - k, true))
                        AddTo(middle, Get(POWER_E_DUAL, Combine(entry.first, twist, 1), k), entry.second);
                left = Cokernel(left, middle);
            }
            return left;
        }
    }
    return Cohomology();
}

// At least the given number of rows h^{p,0}, h^{p,1}, ... for p = 0, 1, ...
vector<Cohomology> CKoszul::HodgeNumbers(size_t rows, const Charges &character)
{
    // Complex conjugation and Serre duality both lead to the dual character.
    const Charges dual = Combine(Charges(canonical.size(), 0), character, -1);
    const auto table = [&](const Charges &c)
    {
        vector<Cohomology> hodge(dimS + 1);
        for (size_t p = 0; p <= dimS; ++p)
            hodge[p] = p < rows ? Get(POWER_DUAL, c, p) : Unknown(dimS);
        return hodge;
    };
    const vector<Cohomology> hodge = table(character), other = dual == character ? hodge : table(dual);
    for (size_t p = 0; p <= dimS && !ambient.collecting; ++p)
        for (size_t q = 0; q <= dimS; ++q)
        {
            system.RequireZero(hodge[p][q] - other[q][p]);
            system.RequireZero(hodge[p][q] - other[dimS-p][dimS-q]);
        }
    return hodge;
}

// In K-theory, L^p V* is the sum of (-1)^j L^i N* x S^j (M* + O^r) for i+j = p.
// For the rank n of a bundle, it is the determinant for p = n and vanishes
// for p > n. Not every list of charges passes this test. With many different
// charges, the test would take much longer than the results that it is for.
// It throws overflow_error then.
void CKoszul::CheckMonad()
{
    size_t number = 0;
    const Charges zero(canonical.size(), 0);
    vector<Charges> others(monad.r, zero);
    others.insert(others.end(), minusM.begin(), minusM.end());
    const auto euler = [&](const Charges &charges)
    {
        if (++number > 10 * maxLineBundles || known.size() > maxLineBundles) throw overflow_error(tooManyLineBundles);
        LinearForm sum;
        const Cohomology value = Get(LINE, charges);
        for (size_t i = 0; i <= dimS; ++i) sum.Add(value[i], i % 2 ? -1 : 1);
        return system.Reduce(sum);
    };
    for (size_t p = rank; p <= dimS; ++p)
    {
        LinearForm sum;
        for (size_t j = 0; j <= p; ++j)
        {
            const Twists first = Power(minusN, p - j, false, maxLineBundles), second = Power(others, j, true, maxLineBundles);
            for (const auto &a : first)
                for (const auto &b : second)
                    sum.Add(euler(Combine(a.first, b.first, 1)),
                            Rational(int64_t(a.second)) * Rational(int64_t(b.second)) * Rational(j % 2 ? -1 : 1));
        }
        if (p == rank) sum.Add(euler(Combine(zero, determinant, -1)), -1);
        if (!ambient.collecting && !sum.IsZero())
            throw domain_error("There is no bundle for the charges of the monad. The Euler characteristic of its exterior "
                               "power " + to_string(p) + " would be wrong.");
    }
}

// The sequences for V and V* together can exclude a bundle even if a request
// only needs one of them.
// Any twist without a solution shows that there is no such bundle.
void CKoszul::CheckSequences(const Charges &twist)
{
    system.SetBudget(20000000);
    Get(BUNDLE, twist);
    Get(BUNDLE_DUAL, twist);
    if (ambient.collecting) return;
    system.Simplify();
    if (!system.IsConsistent()) throw domain_error(noSolution);
}

// It is not known whether the product of two maps can be zero. The sequences
// for the twists by the charges of the monad often exclude that.
vector<CKoszul::Charges> CKoszul::OtherTwists() const
{
    set<Charges> twists;
    const Charges zero(canonical.size(), 0);
    if (Maps().size() == 2)
        for (const auto &list : {monad.N, monad.M})
            for (const auto &charges : list)
            {
                twists.insert(charges);
                twists.insert(Combine(zero, charges, -1));
            }
    twists.erase(zero);
    vector<Charges> out(twists.begin(), twists.end());
    stable_sort(out.begin(), out.end(), [this](const Charges &a, const Charges &b) { return Largest(a) < Largest(b); });
    if (out.size() > 20) out.resize(20);
    return out;
}

vector<CKoszul::Map> CKoszul::Maps() const
{
    const Charges zero(canonical.size(), 0);
    vector<Map> maps;
    if (monad.r) maps.push_back(Map{"from O^" + to_string(monad.r), vector<Charges>(size_t(monad.r), zero), monad.N});
    if (!monad.M.empty()) maps.push_back(Map{"to the line bundles of the second list", monad.N, monad.M});
    return maps;
}

// Whether the entries of the map can be sections on S that are not polynomials.
// They come from H^k on X of the products with k of the O(-F). Throws
// overflow_error if there are too many entries.
bool CKoszul::HasOtherSections(const Map &map)
{
    set<Charges> entries;
    for (const auto &a : set<Charges>(map.from.begin(), map.from.end()))
        for (const auto &b : map.to)
            if (entries.insert(Combine(b, a, -1)).second && entries.size() > maxLineBundles) throw overflow_error(tooManyLineBundles);
    vector<Twists> products;
    size_t number = 0;
    for (size_t k = 0; k <= equations.size(); ++k)
    {
        products.push_back(Power(equations, k, false));
        number += products[k].size() * entries.size();
        if (number > maxLineBundles) throw overflow_error(tooManyLineBundles);
    }
    // Those for k = 0 are only needed later, for the numbers of polynomials.
    bool out = false;
    for (size_t k = ambient.collecting ? 0 : 1; k <= equations.size(); ++k)
        for (const auto &product : products[k])
            for (const auto &charges : entries)
            {
                const Cohomology value = OnX(Twists{{Combine(charges, product.first, -1), 1}});
                out = out || !value[k].IsZero();
            }
    return out;
}

// There is no bundle unless both maps have the full rank everywhere on S. With
// only one map this is also sufficient, but two maps need the product zero.
// Returns false if it is not known whether there are such maps.
bool CKoszul::CheckMaps(CGeometry &geometry)
{
    bool complete = true;
    for (const auto &map : Maps())
    {
        string reason;
        try
        {
            if (!geometry.IsDegenerate(map.from, map.to)) continue;
            if (!HasOtherSections(map))
                throw domain_error("There is no bundle for the charges of the monad. No map " + map.name +
                                   " has the full rank everywhere on S.");
            WARN_OUT("No map " << map.name << " with polynomials as entries has the full rank everywhere on S. The results for the "
                     "monad need entries that are only defined on S. It is not known whether there are such maps.");
            complete = false;
        }
        catch (const CGeometry::NotChecked &e)
        {
            reason = e.what();
        }
        catch (const overflow_error &e)
        {
            reason = e.what() == string(tooManyLineBundles) ? "this needs too many line bundles" : e.what();
        }
        catch (const bad_alloc &)
        {
            reason = "there is not enough memory";
        }
        if (reason.empty()) continue;
        WARN_OUT("The program did not check that the map " << map.name << " can have the full rank everywhere on S, because "
                 << reason << ".");
        complete = false;
    }
    return complete;
}

// V x V* from the products of the sequences for V and V*
Cohomology CKoszul::Endomorphisms(bool simple, const Charges &character, bool withDual)
{
    const bool invariant = character == Charges(character.size(), 0);
    const auto requireSimple = [&](const Cohomology &end)
    {
        if (simple && !ambient.collecting) system.RequireZero(end[0] - LinearForm(invariant ? 1 : 0));
    };
    if (!rank) return Cohomology(dimX + 1);
    if (rank == 1)
    {
        const Cohomology &line = Get(LINE, character);
        requireSimple(line);
        return line;
    }
    Cohomology eTimesM(dimX + 1), nTimesE(dimX + 1), mTimesV(dimX + 1);
    for (const auto &m : monad.M) AddTo(eTimesM, Get(SUM_E, Combine(character, m, -1)), 1);
    for (const auto &n : monad.N) AddTo(nTimesE, Get(SUM_E_DUAL, Combine(character, n, 1)), 1);
    for (const auto &m : monad.M) AddTo(mTimesV, Get(BUNDLE_DUAL, Combine(character, m, 1)), 1);
    const Cohomology eTimesE = Cokernel(Times(monad.r, Get(SUM_E_DUAL, character)), nTimesE);
    const Cohomology eTimesV = Cokernel(eTimesM, eTimesE);
    const Cohomology end = Kernel(eTimesV, mTimesV);
    if (ambient.collecting) return end;
    const Charges dual = Combine(canonical, character, -1);
    if (dual == character)
    {
        RequireDual(eTimesE, eTimesE);
        RequireDual(end, end);
    }
    // The multiples of the identity split off.
    const Cohomology &structure = Get(LINE, character);
    for (size_t i = 0; i <= dimS; ++i) system.RequireNonNegative(end[i] - structure[i]);
    requireSimple(end);
    // Without a twist, the dual of End x K only differs in the character.
    if (withDual && dual != character && equal(dual.begin(), dual.begin() + id.GetNumGLSMch(), character.begin()))
        RequireDual(end, Endomorphisms(simple, dual, false));
    return end;
}

// Computes the rows that the exact sequences leave open. Returns a note for the
// output, which is empty if there are none.
string CKoszul::UseGeneralEquations(const CInternalData::BundleRequest &request, const vector<Cohomology> &rows,
                                    const CMonomialsList &ml)
{
    CGeneric generic(id, ml, equations, CGeneric::Monad{monad.N, monad.M, monad.r, isTangent}, canonical, equivariant);
    string note;
    for (size_t p = 0; p < rows.size(); ++p)
    {
        bool open = false;
        for (const auto &entry : rows[p]) open = open || !system.Reduce(entry).IsConstant();
        if (!open) continue;
        const vector<Map> maps = isTangent ? vector<Map>() : Maps();
        vector<uint64_t> dimensions;
        try
        {
            if (any_of(maps.begin(), maps.end(), [&](const Map &map) { return HasOtherSections(map); }))
                return "The maps of the monad can have entries on S that are not polynomials in the coordinates. The calculation for "
                       "general maps does not support this.";
            dimensions = generic.Dimensions(request.type, rows.size() > 1 ? p : request.power, request.charges);
        }
        catch (const CGeneric::TooLarge &e)
        {
            return note + (note.empty() ? "" : ". ") + e.what();
        }
        catch (const overflow_error &e)
        {
            return e.what() == string(tooManyLineBundles) ? "The bundle has too many parts for the calculation for general equations." :
                string("The numbers are too large for the calculation for general equations: ") + e.what() + ".";
        }
        catch (const bad_alloc &)
        {
            return "There is not enough memory for the calculation for general equations.";
        }
        catch (const runtime_error &e)
        {
            return string("The calculation for general equations failed: ") + e.what() + ".";
        }
        for (size_t i = 0; i <= dimS; ++i) system.RequireZero(rows[p][i] - LinearForm(int64_t(dimensions[i])));
        system.Simplify();
        if (!system.IsConsistent())
            throw domain_error("The dimensions for general equations, " +
                               CCohomology::GetGroupDimensionsStringNoPadding(dimensions) +
                               ", contradict the exact sequences, which assume that S is smooth.");
        note = equations.empty() && isTangent ? "computed modulo two primes" :
               string("for general equations") + (isTangent ? "" : " and maps") + ", computed with random coefficients modulo two primes";
    }
    return note;
}

static void AddSentence(string &text, const string &sentence)
{
    text += (text.empty() ? "" : text.back() == '.' ? " " : ". ") + sentence;
}

CKoszul::Result CKoszul::Run(const CInternalData::BundleRequest &request, const CMonomialsList &ml, const vector<string> &remarks, bool more)
{
    thorough = more;
    if (more) system.SetBudget(200000000);
    Result result;
    const size_t numCharges = id.GetNumGLSMch();
    const Charges &twist = request.charges;
    const bool twisted = count(twist.begin(), twist.begin() + numCharges, 0) != ptrdiff_t(numCharges);
    result.name = id.RequestName(request);
    // V = L^(n-1) V* x det V for the rank n. Get uses this up to rank three.
    const auto useDualPower = [&](const Charges &own)
    {
        if ((!more && !request.generic) || rank <= 3) return;
        Optional([&]() { RequireEqual(Get(BUNDLE, own), Get(POWER_DUAL, Combine(own, determinant, 1), rank - 1)); });
    };
    // The symmetries of the Hodge numbers fix more unknowns for the tangent bundle.
    switch (request.type)
    {
        case CInternalData::LINE_BUNDLE:
            result.rows.push_back(Get(LINE, twist));
            break;
        case CInternalData::BUNDLE:
        case CInternalData::DUAL_BUNDLE:
        {
            if (isTangent && !twisted) HodgeNumbers(2, twist);
            result.rows.push_back(Get(request.type == CInternalData::BUNDLE ? BUNDLE : BUNDLE_DUAL, twist));
            const Charges dual = Combine(canonical, twist, -1);
            // The dual of T x K is the cotangent bundle.
            if (isTangent && request.type == CInternalData::BUNDLE &&
                count(dual.begin(), dual.begin() + numCharges, 0) == ptrdiff_t(numCharges)) HodgeNumbers(2, dual);
            useDualPower(request.type == CInternalData::BUNDLE ? twist : dual);
            break;
        }
        case CInternalData::POWER_OF_DUAL:
            if (isTangent && !twisted) HodgeNumbers(max<size_t>(request.power, dimS / 2) + 1, twist);
            result.rows.push_back(Get(POWER_DUAL, twist, request.power));
            if (request.power == 1) useDualPower(Combine(canonical, twist, -1));
            else if (request.power + 1 == rank) useDualPower(Combine(twist, determinant, -1));
            break;
        case CInternalData::POWER:
        {
            // L^p V = L^(n-p) V* x det V for the rank n
            const size_t power = request.power;
            const Charges other = Combine(twist, determinant, 1);
            const bool isHodge = count(other.begin(), other.begin() + numCharges, 0) == ptrdiff_t(numCharges);
            if (isTangent && isHodge && power <= rank) HodgeNumbers(max(rank - power, dimS / 2) + 1, other);
            if (power > rank)
                result.rows.push_back(Cohomology(dimX + 1));
            else if (2 * power >= rank)
                result.rows.push_back(Get(POWER_DUAL, other, rank - power));
            else
            {
                // Large powers have large numbers. By Serre duality, L^p V* has the same dimensions.
                Cohomology row = Get(POWER_DUAL, Combine(canonical, twist, -1), power);
                reverse(row.begin(), row.begin() + ptrdiff_t(dimS) + 1);
                result.rows.push_back(row);
                if (more || rank <= 5)
                    Optional([&]() { RequireEqual(row, Get(POWER_DUAL, other, rank - power)); });
                else
                    incomplete = true;    // The other power can lead to a very large system.
            }
            // The sequences for V itself can fix more unknowns.
            if (power == 1) RequireEqual(result.rows[0], Get(BUNDLE, twist));
            else if (power + 1 == rank) useDualPower(Combine(canonical, other, -1));
            break;
        }
        case CInternalData::ENDOMORPHISMS:
            if (isTangent) HodgeNumbers(2, twist);
            result.rows.push_back(Endomorphisms(request.simple, twist, true));
            break;
        case CInternalData::HODGE_DIAMOND:
            result.rows = HodgeNumbers(max<size_t>(3, dimS / 2 + 1), twist);
            break;
    }
    if (ambient.collecting) return result;

    system.Simplify();
    if (!system.IsConsistent()) throw domain_error(noSolution);
    const string generalNote = request.generic ? UseGeneralEquations(request, result.rows, ml) : "";
    string note = generalNote;
    for (const auto &remark : remarks) AddSentence(note, remark);
    result = Describe(result.rows, result.name);
    result.isDiamond = request.type == CInternalData::HODGE_DIAMOND;
    result.note = note;
    result.generalNote = generalNote;
    result.incomplete = incomplete;
    return result;
}

// The first entries that do not depend on each other become the parameters.
CKoszul::Result CKoszul::Describe(vector<Cohomology> rows, const string &name)
{
    // Each step solves for one unknown of the system: pivot = value - rest,
    // where value depends on the parameters.
    struct Step
    {
        size_t pivot;
        LinearForm rest, value;
    };
    vector<Step> steps;
    vector<LinearForm> forms;    // of the parameters
    Result result;
    result.name = name;
    for (auto &row : rows)
    {
        row.resize(dimS + 1);
        for (auto &entry : row)
        {
            const LinearForm original = entry;
            LinearForm rest = system.Reduce(entry), value;
            for (const auto &step : steps)
            {
                const auto term = rest.terms.find(step.pivot);
                if (term == rest.terms.end()) continue;
                const Rational factor = term->second;
                rest.Add(step.rest, -factor);
                value.Add(step.value, factor);
            }
            if (rest.IsConstant())
            {
                entry = value + rest;
                if (entry.IsConstant() && (entry.constant.Den() != 1 || entry.constant.Sign() < 0)) throw domain_error(noSolution);
                continue;
            }
            const size_t parameter = steps.size();
            LinearForm parameterForm;
            parameterForm.terms[parameter] = 1;
            const Rational scale = Rational(1) / rest.terms.begin()->second;
            steps.push_back(Step{rest.terms.begin()->first, scale * rest, scale * (parameterForm - value)});
            entry = parameterForm;
            result.names[parameter] = "a" + to_string(parameter + 1);
            forms.push_back(original);
        }
    }
    const vector<LinearSystem::Range> ranges = system.GetRanges(forms);
    for (size_t i = 0; i < ranges.size(); ++i) result.ranges[i] = ranges[i];
    result.rows = rows;
    return result;
}

// All charges are given, and each character is a request of its own.
static vector<CInternalData::BundleRequest> ListRequests(const CInternalData &id)
{
    vector<CInternalData::BundleRequest> requests;
    for (auto request : id.GetBundleRequests())
    {
        const auto &actions = id.GetActions();
        int32_t characters = 1;
        request.charges.resize(id.GetNumGLSMch() + (request.equivariant ? actions.size() : 0), 0);
        for (size_t k = 0; k < actions.size() && request.equivariant; ++k) characters *= actions[k].order;
        for (int32_t number = 0; number < characters; ++number)
        {
            int32_t rest = number;
            for (size_t k = request.charges.size(); k-- > id.GetNumGLSMch(); )
            {
                const int32_t order = actions[k - id.GetNumGLSMch()].order;
                request.charges[k] = rest % order;
                rest /= order;
            }
            requests.push_back(request);
        }
    }
    return requests;
}

// More relations have larger numbers, for which the simplex method can fail. The
// ranges without them are true as well and can be better then.
static void KeepBetterRanges(const CKoszul::Result &before, CKoszul::Result &result)
{
    const auto parameter = [](const LinearForm &form)
    {
        return form.terms.size() == 1 && !form.constant.Sign() && form.terms.begin()->second == Rational(1);
    };
    for (size_t p = 0; p < min(before.rows.size(), result.rows.size()); ++p)
        for (size_t i = 0; i < min(before.rows[p].size(), result.rows[p].size()); ++i)
        {
            if (!parameter(before.rows[p][i]) || !parameter(result.rows[p][i])) continue;
            const LinearSystem::Range &old = before.ranges.at(before.rows[p][i].terms.begin()->first);
            LinearSystem::Range &range = result.ranges.at(result.rows[p][i].terms.begin()->first);
            range.low = max(range.low, old.low);
            if (old.bounded) range.high = range.bounded ? min(range.high, old.high) : old.high;
            range.bounded = range.bounded || old.bounded;
        }
}

bool CKoszul::ComputeAll(const CInternalData &id, const CMonomialsList &ml, vector<Result> &out)
{
    const Requests requests = ListRequests(id);
    if (requests.empty()) return true;
    if (!ComputeParts(id, ml, requests, false, out)) return false;

    // Some relations need many more line bundles. They are only for the bundles
    // whose dimensions are still open.
    Requests open;
    vector<size_t> places;
    for (size_t i = 0; i < requests.size(); ++i)
    {
        const auto &request = requests[i];
        if (out[i].ranges.empty()) continue;
        const size_t rank = request.tangent ? id.GetDimension() - id.GetEquations().size() :
            id.GetMonadCharges().size() - id.GetMonadConstraints().size() - size_t(id.GetMonadTrivial());
        // V, V*, L^1 and L^(n-1) use the relation V = L^(n-1) V* x det V only then.
        const bool isPower = request.type == CInternalData::POWER || request.type == CInternalData::POWER_OF_DUAL;
        const bool related = request.type == CInternalData::BUNDLE || request.type == CInternalData::DUAL_BUNDLE ||
            (isPower && (request.power == 1 || size_t(request.power) + 1 == rank));
        if (!out[i].incomplete && (!related || rank <= 3 || request.generic)) continue;
        open.push_back(request);
        places.push_back(i);
    }
    vector<Result> results;
    if (open.empty() || !ComputeParts(id, ml, open, true, results)) return true;
    for (size_t i = 0; i < open.size(); ++i)
    {
        if (results[i].error.empty()) KeepBetterRanges(out[places[i]], results[i]);
        if (results[i].error.empty() || results[i].error == noSolution) out[places[i]] = results[i];
    }
    return true;
}

// If the memory is not sufficient for all requests together, some of them can
// still have a result.
bool CKoszul::ComputeParts(const CInternalData &id, const CMonomialsList &ml, const Requests &requests, bool more, vector<Result> &out)
{
    vector<Result> results;
    bool enoughMemory = true;
    try
    {
        if (!Compute(id, ml, requests, more, results)) return false;
    }
    catch (const bad_alloc &)
    {
        enoughMemory = false;
    }
    if (!enoughMemory)
    {
        results.clear();
        const auto middle = requests.begin() + requests.size() / 2;
        if (requests.size() == 1)
        {
            results.resize(1);
            results[0].name = id.RequestName(requests[0]);
            results[0].error = noMemory;
        }
        else if (!ComputeParts(id, ml, Requests(requests.begin(), middle), more, results) ||
                 !ComputeParts(id, ml, Requests(middle, requests.end()), more, results))
            return false;
    }
    out.insert(out.end(), results.begin(), results.end());
    return true;
}

bool CKoszul::Compute(const CInternalData &id, const CMonomialsList &ml, const Requests &requests, bool more, vector<Result> &out)
{
    Ambient ambients[2];
    unique_ptr<CGeometry> geometries[2];       // without and with the characters, or null without such equations
    bool used[2] = {false, false}, hasMonad = false;
    const auto collect = [](const function<void()> &calculation)
    {
        try
        {
            calculation();
        }
        catch (const overflow_error &) {}      // happens again in the calculation with numbers
    };
    for (const auto &request : requests)
    {
        used[request.equivariant] = true;
        hasMonad = hasMonad || !request.tangent;
        collect([&]()
        {
            CKoszul(id, ambients[request.equivariant], request.tangent, request.equivariant).Run(request, ml, vector<string>(), more);
        });
    }
    bool canCheckMonad = false;
    vector<Charges> otherTwists;
    if (hasMonad)
    {
        for (size_t i = 0; i < 2; ++i)
            collect([&]()
            {
                CKoszul koszul(id, ambients[0], false, false);
                const vector<Map> maps = koszul.Maps();
                if (i < maps.size()) koszul.HasOtherSections(maps[i]);
            });
        const Charges zero(id.GetNumGLSMch(), 0);
        collect([&]() { CKoszul(id, ambients[0], false, false).CheckSequences(zero); });
        if (!more) collect([&]() { otherTwists = CKoszul(id, ambients[0], false, false).OtherTwists(); });
        for (const auto &twist : otherTwists)
            collect([&]()
            {
                // Only as long as this takes little time in comparison with the requests
                Ambient other;
                CKoszul koszul(id, other, false, false);
                koszul.CheckSequences(twist);
                if (other.needed.size() <= 300 && all_of(other.needed.begin(), other.needed.end(), [&](const Charges &x) { return koszul.Largest(x) <= 50; }))
                    ambients[0].needed.insert(other.needed.begin(), other.needed.end());
            });
        Ambient test;
        collect([&]()
        {
            CKoszul(id, test, false, false).CheckMonad();
            ambients[0].needed.insert(test.needed.begin(), test.needed.end());
            canCheckMonad = true;
        });
    }
    for (bool withAction : {false, true})
        for (const auto &equation : CKoszul(id, ambients[withAction], true, withAction).equations)
            if (used[withAction]) ambients[withAction].needed.insert(equation);

    for (bool equivariant : {false, true})
    {
        Ambient &ambient = ambients[equivariant];
        vector<i32vec64> divisors;
        for (const auto &charges : ambient.needed)
        {
            i32vec64 divisor;
            divisor.Clear();
            copy(charges.begin(), charges.end(), divisor.x);
            divisors.push_back(divisor);
        }
        if (divisors.empty()) continue;
        CONSOLE_MSG_OUT(divisors.size() << " line bundles on the ambient space are needed.");
        vector<CCohomology> cohomologies;
        if (!CRationals::ComputeCohomologies(id, ml, divisors, cohomologies, equivariant, true)) return false;
        size_t i = 0;
        for (const auto &charges : ambient.needed) ambient.known[charges] = cohomologies[i++].GetDimensions();
    }
    ambients[0].collecting = ambients[1].collecting = false;

    for (bool withAction : {false, true})
    {
        const Ambient &ambient = ambients[withAction];
        if (!used[withAction]) continue;
        const vector<Charges> equations = CKoszul(id, ambients[withAction], true, withAction).equations;
        if (all_of(equations.begin(), equations.end(), [&](const Charges &equation) { return ambient.known.at(equation)[0] > 0; }))
            geometries[withAction].reset(new CGeometry(id, equations, ambient.known));
    }
    // The equations with an action are a part of all equations and share their problems.
    // Without a complete intersection, there are only results for all equations.
    for (bool withAction : {true, false})
    {
        if (!geometries[withAction]) continue;
        geometries[withAction]->PrintWarnings();
        if (geometries[withAction]->excess == CGeometry::NONE) break;
    }

    string monadError;
    bool monadChecked = false;
    const auto check = [&](const char *what, const function<void()> &test)
    {
        if (!monadError.empty() || !hasMonad || !geometries[0] || geometries[0]->excess != CGeometry::NONE) return;
        try
        {
            test();
        }
        catch (const domain_error &e)
        {
            monadError = e.what();
        }
        catch (const overflow_error &e)
        {
            WARN_OUT("The program did not check " << what << " of the monad, because "
                     << (e.what() == string(tooManyLineBundles) ? "this needs too many line bundles" : e.what()) << ".");
            monadChecked = false;
        }
    };
    check("the maps", [&]()
    {
        // With two maps, it is not known whether their product can be zero.
        CKoszul koszul(id, ambients[0], false, false);
        monadChecked = koszul.CheckMaps(*geometries[0]) && koszul.Maps().size() < 2;
    });
    check("the exterior powers", [&]()
    {
        if (!canCheckMonad) throw overflow_error(tooManyLineBundles);
        CKoszul(id, ambients[0], false, false).CheckMonad();
    });
    check("the exact sequences", [&]() { CKoszul(id, ambients[0], false, false).CheckSequences(Charges(id.GetNumGLSMch(), 0)); });
    for (const auto &twist : otherTwists)
        if (monadError.empty()) try
        {
            CKoszul(id, ambients[0], false, false).CheckSequences(twist);
        }
        catch (const domain_error &e)
        {
            monadError = e.what();
        }
        catch (const overflow_error &) {}      // This is not a part of the checks that the manual promises.

    const auto run = [&](const CInternalData::BundleRequest &request)
    {
        const string given = request.equivariant ? "charges and characters" : "charges";
        if (!geometries[request.equivariant])
        {
            const CKoszul koszul(id, ambients[request.equivariant], true, request.equivariant);
            string names;
            for (const auto &equation : koszul.equations)
                if (!ambients[request.equivariant].known.at(equation)[0]) names += (names.empty() ? "" : ", ") + koszul.LineBundleName(equation);
            throw domain_error("There is no polynomial with the " + given + " of an equation of the subvariety: " + names + ".");
        }
        const CGeometry &general = *geometries[request.equivariant];
        // The Koszul complex is not exact without a complete intersection.
        if (general.excess != CGeometry::NONE) throw domain_error("The equations do not define a complete intersection.");
        if (!request.tangent && !monadError.empty()) throw domain_error(monadError);
        // Singular points of X are allowed. S is an orbifold if its equations are smooth
        // in the homogeneous coordinates, and the same theorems hold for it.
        const bool needsSmooth = request.tangent && request.type != CInternalData::LINE_BUNDLE;
        if (needsSmooth && general.singular != CGeometry::NONE)
            throw domain_error("S is singular for all equations with these " + given + ".");
        if (needsSmooth && !general.notFan.empty())
            throw domain_error("The charges and the Stanley-Reisner ideal do not describe a complete simplicial fan.");

        // The warnings are not a part of the output, but the numbers need these remarks.
        vector<string> remarks, assumptions;
        if (general.empty) remarks.push_back("S is empty");
        if (needsSmooth && general.singularX != CGeometry::NONE)
            remarks.push_back(general.reflection != CGeometry::NONE ?
                              "This is an orbifold with a group that fixes a divisor" : "This is a singular space without a resolution");
        if (!general.notFan.empty())
            assumptions.push_back("the ideal belongs to a complete fan");
        else if (!general.notChecked.empty() && !id.GetEquations().empty())
            assumptions.push_back(needsSmooth ? "S is a smooth complete intersection" : "S is a complete intersection");
        else if (!general.notChecked.empty() && needsSmooth)
            assumptions.push_back("the ambient space is smooth");
        if (!request.tangent && request.type != CInternalData::LINE_BUNDLE && !monadChecked) assumptions.push_back("the bundle exists");
        // The only endomorphisms of a line bundle are functions.
        const size_t rank = request.tangent ? id.GetDimension() - id.GetEquations().size() :
                            id.GetMonadCharges().size() - id.GetMonadConstraints().size() - size_t(id.GetMonadTrivial());
        if (request.simple && rank > 1) assumptions.push_back("the bundle is simple");
        if (!assumptions.empty())
        {
            string list = assumptions[0];
            for (size_t i = 1; i < assumptions.size(); ++i) list += (i + 1 < assumptions.size() ? ", " : " and ") + assumptions[i];
            remarks.push_back("This assumes that " + list + ", which was not completely checked");
        }
        return CKoszul(id, ambients[request.equivariant], request.tangent, request.equivariant).Run(request, ml, remarks, more);
    };
    // With general equations, the program can find out itself whether a bundle is simple.
    const auto runSimple = [&](CInternalData::BundleRequest request)
    {
        if (!request.simple || !request.generic) return run(request);
        request.simple = false;
        Result result = run(request);
        if (result.ranges.empty())
        {
            const auto &charges = request.charges;
            const bool invariant = all_of(charges.begin(), charges.end(), [](int32_t x) { return !x; });
            if (!(result.rows[0][0] - LinearForm(invariant ? 1 : 0)).IsZero()) throw domain_error("The bundle is not simple.");
            return result;
        }
        request.simple = true;
        request.generic = false;
        const string note = result.generalNote;
        try
        {
            result = run(request);
        }
        catch (const domain_error &)
        {
            throw domain_error("The bundle is not simple.");    // There was a result without this assumption.
        }
        const string remarks = result.note;
        result.note = note;
        if (!remarks.empty()) AddSentence(result.note, remarks);
        return result;
    };
    for (auto request : requests)
    {
        Result result;
        try
        {
            result = runSimple(request);
        }
        catch (const domain_error &e)
        {
            result.error = e.what();
            if (request.simple && !request.generic)
                try
                {
                    request.simple = false;
                    run(request);
                    result.error = "The bundle is not simple.";
                }
                catch (const exception &) {}
        }
        catch (const overflow_error &e)
        {
            result.error = string("Arithmetic overflow: ") + e.what() + ".";
        }
        catch (const bad_alloc &)
        {
            result.error = noMemory;
        }
        catch (const exception &e)
        {
            result.error = string("The calculation was stopped (") + e.what() + ").";
        }
        if (!result.error.empty()) result.name = id.RequestName(request);
        out.push_back(result);
    }
    return true;
}

static string FormToString(const LinearForm &form, const map<size_t, string> &names)
{
    ostringstream out;
    const auto fraction = [](const Rational &x)
    {
        return to_string(x.Num()) + (x.Den() == 1 ? "" : "/" + to_string(x.Den()));
    };
    bool first = true;
    if (form.constant.Sign() || form.terms.empty())
    {
        out << fraction(form.constant);
        first = false;
    }
    for (const auto &term : form.terms)
    {
        if (term.second.Sign() < 0) out << "-";
        else if (!first) out << "+";
        const Rational size = term.second.Sign() < 0 ? -term.second : term.second;
        if (!(size == Rational(1))) out << fraction(size) << "*";
        out << names.at(term.first);
        first = false;
    }
    return out.str();
}

static string RowToString(const Cohomology &row, const map<size_t, string> &names, const char *separator)
{
    string out;
    for (size_t i = 0; i < row.size(); ++i) out += (i ? separator : "") + FormToString(row[i], names);
    return out;
}

void CKoszul::Print(const CInternalData &id, const vector<Result> &results)
{
    MSG_OUT("Cohomology on the " << (id.GetEquations().empty() ? "ambient space:" : "complete intersection S:"));
    MSG_OUT("==========================================");
    for (const auto &result : results)
    {
        if (!result.error.empty())
            MSG_OUT("    " << result.name << ": " << result.error);
        else if (!result.isDiamond)
            MSG_OUT("    dim H^i(S; " << result.name << ") = (" << RowToString(result.rows[0], result.names, ", ") << ")");
        else
        {
            MSG_OUT("    " << result.name << ", h^{p,0}, h^{p,1}, ... for p = 0, 1, ...");
            for (const auto &row : result.rows) MSG_OUT("        " << RowToString(row, result.names, "  "));
            string number;
            try
            {
                LinearForm euler;
                for (size_t p = 0; p < result.rows.size(); ++p)
                    for (size_t q = 0; q < result.rows[p].size(); ++q) euler.Add(result.rows[p][q], (p + q) % 2 ? -1 : 1);
                number = FormToString(euler, result.names);
            }
            catch (const overflow_error &)
            {
                number = "exceeds the 64-bit range";
            }
            MSG_OUT("        Euler characteristic " << number);
        }
        for (const auto &range : result.ranges)
            if (range.second.bounded)
                MSG_OUT("        " << range.second.low << " <= " << result.names.at(range.first) << " <= " << range.second.high);
            else
                MSG_OUT("        " << range.second.low << " <= " << result.names.at(range.first));
        if (!result.note.empty()) MSG_OUT("        " << result.note);
        MSG_OUT("");
    }
}

// {"name",{dimensions},{{unknown,low,high},...}} for each request, with the note
// at the end if there is one
string CKoszul::Summarize(const vector<Result> &results)
{
    ostringstream out;
    for (const auto &result : results)
    {
        if (!result.error.empty())
        {
            out << ",{\"" << result.name << "\",{False,\"" << result.error << "\"}}";
            continue;
        }
        out << ",{\"" << result.name << "\",{";
        for (size_t p = 0; p < result.rows.size(); ++p)
            out << (p ? "," : "") << (result.isDiamond ? "{" : "") << RowToString(result.rows[p], result.names, ",")
                << (result.isDiamond ? "}" : "");
        out << "},{";
        const char *separator = "";
        for (const auto &range : result.ranges)
        {
            out << separator << "{" << result.names.at(range.first) << "," << range.second.low << ","
                << (range.second.bounded ? to_string(range.second.high) : "Infinity") << "}";
            separator = ",";
        }
        out << "}" << (result.note.empty() ? "" : ",\"" + result.note + "\"") << "}";
    }
    return out.str();
}
