////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  secondarycohom.cpp                                                                            //
//  ==================                                                                            //
//                                                                                                //
//  Code: Benjamin Jurke, http://benjaminjurke.net                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  File history:                                                                                 //
//        - 04.04.2010  File created as secondarycohom.cpp                                        //
//                      Handles the computations of the secondary cohomology which ultimately     //
//                      yields a list of the relevant denominator monomials and their respective  //
//                      multiplicities.                                                           //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////


#include <algorithm>
#include <iomanip>
#include <map>
#include <unordered_map>

#include "secondarycohom.h"
#include "main.h"

using namespace std;


void CSecondaryCohomology::BuildUnions(const CInternalData &id)
{
    parts.clear();
    monoms.Clear();
    for (uint64_t vertices : id.GetIndependentParts())
    {
        parts.push_back(Part{vertices, {}, {}});
        Part &part = parts.back();
        for (uint64_t g : id.GetSRgens())
            if (g & vertices) part.gens.push_back(g);

        // The table contains each union U of generators with the alternating number of selections
        // whose generators cover exactly U, i.e. those of even size minus those of odd size. A new
        // generator g pairs the selections of a union containing g with and without g, so that
        // they cancel. The other unions pass their negative number on to U|g. Numbers may wrap
        // around, as the final ones are compared to those of the cohomology modulo 2^64.
        vector<Union> &unions = part.unions;
        unordered_map<uint64_t, size_t> index;
        unions.push_back({0, 1});
        index[0] = 0;
        uint64_t steps = 0;
        for (uint64_t g : part.gens)
        {
            const size_t size = unions.size();
            for (auto &u : unions)
                if ((u.support & g) == g) u.alternating = 0;
            for (size_t i = 0; i < size; ++i)
            {
                const Union u = unions[i];
                if ((u.support & g) == g) continue;
                ++steps;
                const auto added = index.emplace(u.support | g, unions.size());
                if (added.second) unions.push_back({u.support | g, 0});
                unions[added.first->second].alternating -= u.alternating;
            }
        }
        sort(unions.begin(), unions.end(), [](const Union &a, const Union &b) { return a.support < b.support; });
        if (CCmdLineArguments::GetVerboseLevel() >= 1)
            MSG_OUT("    " << CBits::CountBits(vertices) << " coordinates, " << part.gens.size() << " SR generators, "
                    << unions.size() << " unions in " << steps << " steps");
    }
}


void CSecondaryCohomology::PrintSequences(const CInternalData &id, bool bReduced) const
{
    /* This function lists the numbers of selections with the same union by their degree, which is
       the size of the union minus the number of generators. The calculation does not need them.
       The reduced list leaves out the unions with selections of a single degree. */

    for (const auto &part : parts)
    {
        // hist[k][U] counts k-element selections whose generators cover exactly U.
        // In descending size order the new generator cannot be used twice. Keeping
        // the old entries accounts for all selections that skip this generator.
        // With at most 63 generators, all numbers fit in uint64_t.
        const auto &gens = part.gens;
        vector<unordered_map<uint64_t, uint64_t> > hist(gens.size() + 1);
        hist[0][0] = 1;
        for (size_t j = 0; j < gens.size(); ++j)
            for (size_t k = j + 1; k > 0; --k)
                for (const auto &bin : hist[k-1])
                    hist[k][bin.first | gens[j]] += bin.second;

        // Transpose to increasing degree within each support.
        struct ChainGroup
        {
            int degree;
            uint64_t count;
        };
        map<uint64_t, vector<ChainGroup> > sequences;
        for (size_t k = hist.size(); k-- > 0; )
            for (const auto &bin : hist[k])
                sequences[bin.first].push_back({int(CBits::CountBits(bin.first)) - int(k), bin.second});
        for (auto it = sequences.begin(); bReduced && it != sequences.end(); )
            it->second.size() > 1 ? ++it : it = sequences.erase(it);

        if (parts.size() > 1)
            MSG_OUT("Independent part of the ideal in the coordinates " << id.Int64ToCoordProduct(part.vertices, ", ") << ":");
        MSG_OUT("There are " << sequences.size() << " elements in the monomial map:");
        for (const auto &entry : sequences)
        {
            const auto &seq = entry.second;
            uint64_t total = 0;
            for (const auto &group : seq) total += group.count;
            MSG_OUT_NOENDL("    " << id.Int64ToMonomialPadded(entry.first) << " with "
                           << setw(4) << total << " total (len " << setw(2)
                           << seq.back().degree - seq.front().degree + 1 << "):   ");
            for (const auto &group : seq)
                MSG_OUT_NOENDL("C^" << group.degree << "=" << group.count << "  ");
            MSG_OUT("");
        }
    }
}


namespace
{
    typedef vector<uint64_t> Basis;
    struct Face
    {
        uint64_t vertices;
        uint64_t blocked;  // vertices that would complete a forbidden set
    };

    // Enumerate faces by extending a face only with vertices after its last
    // one. Prune an entire branch as soon as it contains a forbidden set.
    // This works even for 64 vertices, without a loop up to 2^vertices.
    bool BuildFaces(const vector<uint64_t> &gens, uint64_t available, uint64_t face,
                    vector<vector<Face> > &faces, size_t &budget)
    {
        if (!budget) return false;
        --budget;
        uint64_t blocked = 0;
        for (uint64_t g : gens)
        {
            const uint64_t missing = g & ~face;
            if ((missing & (missing - 1)) == 0) blocked |= missing;
        }
        const size_t k = CBits::CountBits(face);
        if (k == faces.size()) faces.emplace_back();
        faces[k].push_back({face, blocked});
        available &= ~blocked;
        while (available)
        {
            const uint64_t next = face | (available & -available);
            available &= available - 1;
            if (!BuildFaces(gens, available, next, faces, budget)) return false;
        }
        return true;
    }

    // On wide fans the generator complex can be much smaller than the fan.
    // Keep v0.33's Lyubeznik resolution for these cases (arXiv:1612.02737).
    // Build in decreasing generator order. For every suffix, its least index
    // must be the first generator dividing the union of that suffix. Returns
    // false once the basis exceeds the budget.
    bool BuildBasis(const vector<uint64_t> &gens, uint64_t target, size_t limit,
                    uint64_t covered, uint64_t chosen, vector<Basis> &basis, size_t &budget)
    {
        if (!budget) return false;
        --budget;
        if (covered == target)
        {
            basis[CBits::CountBits(chosen)].push_back(chosen);
            return true;
        }

        uint64_t available = covered;
        for (size_t i = 0; i < limit; ++i)
        {
            available |= gens[i];
            if (available != target) continue;  // no completion with indices <= i
            const uint64_t next = covered | gens[i];
            size_t j = 0;
            while (j < i && (gens[j] & next) != gens[j]) ++j;
            if (j == i && !BuildBasis(gens, target, i, next, chosen | (1ULL << i), basis, budget)) return false;
        }
        return true;
    }

    // Rank of a signed boundary matrix by sparse column elimination modulo a
    // prime. Products of two residues fit in uint64_t. Avoid division by
    // cross-multiplying with the pivot coefficient. The vectors keep their
    // memory for the next of possibly many small matrices.
    class BoundaryMatrix
    {
        struct Entry
        {
            size_t row;
            uint64_t value;
        };
        struct Range
        {
            size_t begin, end;
        };
        Basis rows;
        vector<Entry> pool, column, sum;
        vector<Range> pivots;    // for each row the reduced column that starts there

        void Load(uint64_t simplex, uint32_t prime)
        {
            // Without a higher vertex the face is smaller, so visit these first.
            column.clear();
            size_t position = CBits::CountBits(simplex);
            for (uint64_t bit = 1ULL << 63; bit; bit >>= 1)
            {
                if (!(simplex & bit)) continue;
                --position;  // deleted position counts even for omitted faces
                const uint64_t face = simplex ^ bit;
                const auto it = lower_bound(rows.begin(), rows.end(), face);
                if (it != rows.end() && *it == face)
                    column.push_back({size_t(it - rows.begin()), position % 2 ? prime - 1ULL : 1ULL});
            }
        }

      public:
        void SetRows(const Basis &faces)
        {
            rows = faces;
            sort(rows.begin(), rows.end());
        }

        size_t RankModulo(const Basis &columns, uint32_t prime)
        {
            size_t rank = 0;
            pool.clear();
            pivots.assign(rows.size(), Range{0, 0});
            for (uint64_t simplex : columns)
            {
                Load(simplex, prime);
                while (!column.empty())
                {
                    Range &pivot = pivots[column.front().row];
                    if (pivot.begin == pivot.end)
                    {
                        pivot.begin = pool.size();
                        pool.insert(pool.end(), column.begin(), column.end());
                        pivot.end = pool.size();
                        ++rank;
                        break;
                    }

                    // Both start in the same row, where the entries cancel.
                    const uint64_t a = pool[pivot.begin].value, b = prime - column.front().value;
                    sum.clear();
                    size_t i = 1, j = pivot.begin + 1;
                    while (i < column.size() || j < pivot.end)
                    {
                        const size_t row = min(i < column.size() ? column[i].row : SIZE_MAX,
                                               j < pivot.end ? pool[j].row : SIZE_MAX);
                        uint64_t value = 0;
                        if (i < column.size() && column[i].row == row) value = a * column[i++].value % prime;
                        if (j < pivot.end && pool[j].row == row) value = (value + b * pool[j++].value) % prime;
                        if (value) sum.push_back({row, value});
                    }
                    column.swap(sum);
                }
            }
            return rank;
        }
    };

    bool IsPrime(uint32_t odd)
    {
        for (uint32_t i = 3; i * i <= odd; i += 2)
            if (odd % i == 0) return false;
        return true;
    }

    // Rank over Q (and hence C), certified even in the presence of torsion.
    // For r the largest modular rank, every (r+1)-minor is divisible by
    // every prime tested. Each column has at most 64 entries +/-1, so
    // Hadamard bounds these minors by 8^(r+1). Once the product of primes
    // exceeds this bound all such minors vanish over the integers. Each
    // prime exceeds 2^30, so we need floor(r/10) + 1 distinct primes.
    bool BoundaryRank(BoundaryMatrix &matrix, const Basis &columns, const Basis &faces, size_t upper, size_t &rank)
    {
        rank = 0;
        if (!upper || columns.empty()) return true;
        matrix.SetRows(faces);
        size_t tested = 0;
        for (uint32_t p = 2147483647; p > (1u << 30); p -= 2)
        {
            // The first prime is known and usually sufficient.
            if (p != 2147483647 && !IsPrime(p)) continue;
            const size_t current = matrix.RankModulo(columns, p);
            if (current > rank) rank = current;
            ++tested;
            if (rank == upper || rank == columns.size() || tested > rank / 10)
                return true;
        }
        return false;
    }
}


bool CSecondaryCohomology::Compute2ndCohomology(const CInternalData &id)
{
    for (auto &part : parts)
        if (!Compute2ndCohomOfPart(id, part)) return false;
    parts.clear();
    if (monoms.GetHighestDegree() > id.GetDimension())
    {
        ERR_OUT("Invalid secondary degree, the Stanley-Reisner ideal does not fit the dimension.");
        return false;
    }
    return true;
}


bool CSecondaryCohomology::Compute2ndCohomOfPart(const CInternalData &id, const Part &part)
{
    // Two exact complexes give the cohomology. Each selection of generators
    // belongs to one support, so that a few generators are cheap in any case.
    // A large simplex has exponentially many faces but few generators.
    size_t budget = 65536;
    vector<vector<Face> > faces;
    const bool induced = part.gens.size() > 16 && BuildFaces(part.gens, part.vertices, 0, faces, budget);

    // Hochster's formula: reduced H_{k-1} on the induced complex contributes in
    // degree k. Work relative to the closed star of one vertex v. The augmented
    // chains of that star are acyclic: each face without v pairs with the same
    // face with v added. Quotienting them out leaves only faces that cannot add
    // v. For each support use the vertex which leaves the fewest in the fan.
    struct Star
    {
        uint64_t vertex;
        size_t size;
        vector<Basis> blocked;
    };
    vector<Star> stars;
    for (uint64_t rest = induced ? part.vertices : 0; rest; rest &= rest - 1)
    {
        Star star{rest & -rest, 0, vector<Basis>(faces.size())};
        for (size_t k = 0; k < faces.size(); ++k)
            for (const auto &face : faces[k])
                if (face.blocked & star.vertex)
                {
                    star.blocked[k].push_back(face.vertices);
                    ++star.size;
                }
        stars.push_back(std::move(star));
    }
    sort(stars.begin(), stars.end(), [](const Star &a, const Star &b)
         { return a.size != b.size ? a.size < b.size : a.vertex < b.vertex; });

    CMonomialsList::Supports supports;
    BoundaryMatrix matrix;
    vector<Basis> basis, blocked;
    vector<uint64_t> gens;
    vector<size_t> rank;
    uint64_t steps = part.unions.size();
    for (const auto &entry : part.unions)
    {
        const uint64_t target = entry.support;
        const Star *star = nullptr;
        for (const auto &s : stars)
            if (target & s.vertex)
            {
                star = &s;
                break;
            }

        gens.clear();
        for (uint64_t g : part.gens)
            if ((g & target) == g) gens.push_back(g);
        const auto select = [&](size_t budget)
        {
            basis.resize(gens.size() + 1);
            for (auto &list : basis) list.clear();
            const size_t before = budget;
            const bool complete = BuildBasis(gens, target, gens.size(), 0, 0, basis, budget);
            steps += before - budget;
            return complete;
        };

        // Often there are only a few selections. Otherwise collect the faces
        // and use them if there are fewer of them than selections.
        bool useFaces = false;
        if (!select(star ? 64 : SIZE_MAX))
        {
            size_t size = 0;
            blocked.resize(faces.size());
            for (size_t k = 0; k < faces.size(); ++k)
            {
                blocked[k].clear();
                for (uint64_t face : star->blocked[k])
                    if ((face & target) == face) blocked[k].push_back(face);
                size += blocked[k].size();
            }
            useFaces = size <= 64 || !select(size);
            if (useFaces) basis.swap(blocked);
        }

        rank.assign(basis.size() + 1, 0);
        for (size_t k = 1; k < basis.size(); ++k)
        {
            const size_t upper = basis[k-1].size() - rank[k-1];
            if (!BoundaryRank(matrix, basis[k], basis[k-1], upper, rank[k]) || rank[k] > upper)
            {
                ERR_OUT("Could not determine secondary boundary rank for " << id.Int64ToMonomial(target));
                return false;
            }
        }

        // Visit degrees in increasing order for the cache and integrated output.
        const int coordinates = int(CBits::CountBits(target));
        uint64_t alternating = 0;
        for (size_t i = 0; i < basis.size(); ++i)
        {
            const size_t k = useFaces ? i : basis.size() - 1 - i;
            const uint64_t factor = basis[k].size() - rank[k] - rank[k+1];
            if (!factor) continue;
            const int degree = useFaces ? int(k) : coordinates - int(k);
            if (degree < 0 || size_t(degree) > id.GetDimension())
            {
                ERR_OUT("Invalid secondary degree for " << id.Int64ToMonomial(target) << ", the Stanley-Reisner ideal does not fit the dimension.");
                return false;
            }
            alternating += (coordinates - degree) % 2 ? -factor : factor;
            supports[target].push_back(CohomContrib{uint32_t(degree), factor});
        }

        // Check the Euler characteristic independently against the union
        // table. A zero sum alone never proves exactness.
        if (alternating != entry.alternating)
        {
            ERR_OUT("Secondary Euler characteristic mismatch for " << id.Int64ToMonomial(target));
            return false;
        }
    }
    monoms.AddPart(part.vertices, supports, steps);
    return true;
}
