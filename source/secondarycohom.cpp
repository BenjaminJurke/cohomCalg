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
#include <set>
#include <unordered_map>

#include "secondarycohom.h"
#include "main.h"

using namespace std;


void CSecondaryCohomology::BuildSequences(const CInternalData &id)
{
    sequences.clear();
    monoms.Clear();

    // hist[k][U] counts k-element selections whose generators cover exactly U.
    // In descending size order the new generator cannot be used twice. Keeping
    // the old entries accounts for all selections that skip this generator.
    const auto &gens = id.GetSRgens();
    vector<unordered_map<uint64_t, uint64_t> > hist(gens.size() + 1);
    hist[0][0] = 1;
    uint64_t additions = 0;
    for (size_t j = 0; j < gens.size(); ++j)
    {
        for (size_t k = j + 1; k > 0; --k)
        {
            additions += hist[k-1].size();
            for (const auto &bin : hist[k-1])
                hist[k][bin.first | gens[j]] += bin.second;
        }
    }

    // Transpose to increasing degree within each support. With at most
    // 63 generators, each bin is bounded by the corresponding binomial
    // coefficient and even the sum of all bins fits in uint64_t.
    size_t bins = 0;
    for (size_t k = hist.size(); k-- > 0; )
    {
        bins += hist[k].size();
        for (const auto &bin : hist[k])
        {
            const int degree = int(CBits::CountBits(bin.first)) - int(k);
            sequences[bin.first].push_back({degree, bin.second});
        }
        hist[k].clear();
    }
    if (CCmdLineArguments::GetVerboseLevel() >= 1)
        MSG_OUT("    " << sequences.size() << " supports, " << bins
                << " occupied bins, " << additions << " additions");
}


void CSecondaryCohomology::PrintMonomMap(const CInternalData &id) const
{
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


bool CSecondaryCohomology::Compute2ndCohomFromTrivialSequences(const CInternalData &id)
{
    // Concentration in one degree forces both adjacent maps to vanish.
    // This also accounts for the empty denominator in H^0.
    for (auto it = sequences.begin(); it != sequences.end(); )
    {
        if (it->second.size() > 1)
        {
            ++it;
            continue;
        }
        const ChainGroup &group = it->second.front();
        if (group.degree < 0 || size_t(group.degree) > id.GetDimension())
        {
            ERR_OUT("Invalid secondary degree for " << id.Int64ToMonomial(it->first));
            return false;
        }
        monoms.AddContribution(it->first, group.degree, group.count);
        it = sequences.erase(it);
    }
    return true;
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
    // must be the first generator dividing the union of that suffix.
    void BuildBasis(const vector<uint64_t> &gens, uint64_t target, size_t limit,
                    uint64_t covered, uint64_t chosen, vector<Basis> &basis)
    {
        if (covered == target)
        {
            basis[CBits::CountBits(chosen)].push_back(chosen);
            return;
        }

        uint64_t available = covered;
        for (size_t i = 0; i < limit; ++i)
        {
            available |= gens[i];
            if (available != target) continue;  // no completion with indices <= i
            const uint64_t next = covered | gens[i];
            size_t j = 0;
            while (j < i && (gens[j] & next) != gens[j]) ++j;
            if (j == i)
                BuildBasis(gens, target, i, next, chosen | (1ULL << i), basis);
        }
    }

    // Sparse column elimination. Products of two residues fit in uint64_t.
    // Avoid division by cross-multiplying with the pivot coefficient.
    size_t RankModulo(const Basis &columns, const set<uint64_t> &rows, uint32_t prime)
    {
        typedef map<uint64_t, uint32_t> Column;
        map<uint64_t, Column> pivots;
        for (uint64_t simplex : columns)
        {
            Column col;
            uint32_t sign = 1;
            for (uint64_t bits = simplex; bits; bits &= bits - 1)
            {
                const uint64_t face = simplex ^ (bits & -bits);
                if (rows.count(face)) col[face] = sign;
                sign = prime - sign;  // deleted position counts even for omitted faces
            }

            while (!col.empty())
            {
                Column &pivot = pivots[col.begin()->first];
                if (pivot.empty())
                {
                    pivot.swap(col);
                    break;
                }
                const uint64_t a = pivot.begin()->second;
                const uint64_t b = col.begin()->second;
                for (auto &entry : col)
                    entry.second = uint32_t(a * entry.second % prime);
                for (const auto &entry : pivot)
                {
                    uint32_t &value = col[entry.first];
                    value = uint32_t((value + prime - b * entry.second % prime) % prime);
                    if (!value) col.erase(entry.first);
                }
            }
        }
        return pivots.size();
    }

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
    bool BoundaryRank(const Basis &columns, const Basis &faces, size_t upper, size_t &rank)
    {
        rank = 0;
        if (!upper || columns.empty()) return true;
        const set<uint64_t> rows(faces.begin(), faces.end());
        size_t tested = 0;
        for (uint32_t p = 2147483647; p > (1u << 30); p -= 2)
        {
            // The first prime is known and usually sufficient.
            if (p != 2147483647 && !IsPrime(p)) continue;
            const size_t current = RankModulo(columns, rows, p);
            if (current > rank) rank = current;
            ++tested;
            if (rank == upper || rank == columns.size() || tested > rank / 10)
                return true;
        }
        return false;
    }
}


bool CSecondaryCohomology::Compute2ndCohomFromSequences(const CInternalData &id)
{
    if (sequences.empty()) return true;

    // Cost threshold for choosing between two exact complexes. A single
    // large simplex can have exponentially many faces but few generators.
    size_t budget = 4096;
    vector<vector<Face> > faces;
    const bool induced = BuildFaces(id.GetSRgens(), id.GetCompleteUnion(), 0, faces, budget);

    // A vertex incident to many faces removes a larger star. Order the
    // vertices once, using fan-wide incidence as an inexpensive estimate.
    vector<pair<size_t, uint64_t> > vertices;
    if (induced)
    {
        for (const auto &coord : id.GetInternalCoordData())
        {
            size_t blocked = 0;
            for (const auto &level : faces)
                for (const auto &face : level)
                    blocked += (face.blocked & coord.liVar) != 0;
            vertices.emplace_back(blocked, coord.liVar);
        }
        sort(vertices.begin(), vertices.end());
    }

    for (const auto &entry : sequences)
    {
        const uint64_t target = entry.first;
        vector<Basis> basis;
        if (induced)
        {
            // Hochster's formula: reduced H_{k-1} on the induced complex
            // contributes in degree k. Work relative to the closed star of
            // one vertex v. The augmented chains of that star are acyclic:
            // each face without v pairs with the same face with v added.
            // Quotienting them out leaves only faces that cannot add v.
            uint64_t v = 0;
            for (const auto &vertex : vertices)
                if (target & vertex.second)
                {
                    v = vertex.second;
                    break;
                }
            basis.resize(faces.size());
            for (size_t k = 0; k < faces.size(); ++k)
                for (const auto &f : faces[k])
                    if ((f.blocked & v) && (f.vertices & target) == f.vertices)
                        basis[k].push_back(f.vertices);
        }
        else
        {
            vector<uint64_t> gens;
            for (uint64_t g : id.GetSRgens())
                if ((g & target) == g) gens.push_back(g);
            basis.resize(gens.size() + 1);
            BuildBasis(gens, target, gens.size(), 0, 0, basis);
        }

        vector<size_t> rank(basis.size() + 1, 0);
        for (size_t k = 1; k < basis.size(); ++k)
        {
            const size_t upper = basis[k-1].size() - rank[k-1];
            if (!BoundaryRank(basis[k], basis[k-1], upper, rank[k]) || rank[k] > upper)
            {
                ERR_OUT("Could not determine secondary boundary rank for " << id.Int64ToMonomial(target));
                return false;
            }
        }

        // Check the Euler characteristic independently against the union
        // counts. A zero sum alone never proves exactness.
        int64_t expected = 0, actual = 0;
        for (const auto &group : entry.second)
            expected += group.degree % 2 ? -int64_t(group.count) : int64_t(group.count);

        // Visit degrees in increasing order for the cache and integrated output.
        for (size_t i = 0; i < basis.size(); ++i)
        {
            const size_t k = induced ? i : basis.size() - 1 - i;
            const size_t factor = basis[k].size() - rank[k] - rank[k+1];
            if (!factor) continue;
            const int degree = induced ? int(k) : int(CBits::CountBits(target)) - int(k);
            if (degree < 0 || size_t(degree) > id.GetDimension())
            {
                ERR_OUT("Invalid secondary degree for " << id.Int64ToMonomial(target));
                return false;
            }
            actual += degree % 2 ? -int64_t(factor) : int64_t(factor);
            monoms.AddContribution(target, degree, factor);
        }
        if (actual != expected)
        {
            ERR_OUT("Secondary Euler characteristic mismatch for " << id.Int64ToMonomial(target));
            return false;
        }
    }
    sequences.clear();
    return true;
}
