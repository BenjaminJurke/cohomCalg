// SPDX-License-Identifier: GPL-3.0-only
#ifndef INC_KOSZUL_H
#define INC_KOSZUL_H

#include <functional>
#include <map>
#include <set>
#include <stdint.h>
#include <string>
#include <tuple>
#include <vector>
#include "exactseq.h"
#include "geometry.h"
#include "iohandler.h"

// Cohomology of bundles on the common zero locus S of sections of line
// bundles on the toric variety X. The method is the one of the cohomCalg Koszul
// extension by Thorsten Rahn: resolve everything by line bundles on X and use
// the long exact sequences.
class CKoszul
{
  public:
    typedef std::vector<int32_t> Charges;

    struct Result
    {
        std::string name;                  // of the bundle
        std::vector<Cohomology> rows;      // one, or all h^{p,q} for a Hodge diamond
        bool isDiamond = false;            // also has only one row if S consists of points
        std::map<size_t, std::string> names;                  // of the unknowns that are left
        std::map<size_t, LinearSystem::Range> ranges;
        std::string error;                 // instead of a result
        std::string note;                  // about the calculation and its assumptions
        std::string generalNote;           // the part of it about general equations
        bool incomplete = false;           // more relations could lead to more precise numbers
    };

  private:
    typedef std::map<Charges, uint64_t> Twists;      // direct sum of line bundles

    // 0 -> O^r -> sum O(N) -> E -> 0 and 0 -> V -> E -> sum O(M) -> 0
    struct Monad
    {
        std::vector<Charges> N, M;
        uint64_t r;
    };

    // Between sums of line bundles
    struct Map
    {
        std::string name;
        std::vector<Charges> from, to;
    };

    // Limits for additional relations, see Optional
    size_t maxSteps = SIZE_MAX, maxKnown = SIZE_MAX;
    mutable size_t steps = 0;              // in Power
    int64_t largest = 0;                   // of the charges, without additional relations
    bool thorough = false;                 // allows more of them
    bool incomplete = false;               // relations were left out because of the limits

    enum Kind { LINE, SUM_E, SUM_E_DUAL, BUNDLE, BUNDLE_DUAL, POWER_E_DUAL, POWER_DUAL };
    typedef std::tuple<Kind, size_t, Charges> Key;

    // Dimensions for line bundles on X. The first run only collects them.
    struct Ambient
    {
        std::set<Charges> needed;
        std::map<Charges, std::vector<uint64_t> > known;
        bool collecting = true;
    };

    const CInternalData &id;
    Ambient &ambient;
    // With an action, the charges are followed by a character, which is a number
    // modulo the order. This grading is as good as the one by the charges alone.
    const bool equivariant;
    std::vector<Charges> equations;
    size_t dimX, dimS;
    Monad monad;
    std::vector<Charges> minusN, minusM;   // the charges of the dual line bundles
    bool isTangent;
    size_t rank;                           // of V
    Charges determinant;                   // of V
    Charges canonical;                     // of S
    LinearSystem system;
    std::map<Key, Cohomology> known;
    std::vector<Key> order;                // in which these were found

    CKoszul(const CInternalData &data, Ambient &a, bool tangent, bool withAction);

    Charges Combine(const Charges &a, const Charges &b, int sign) const { return id.CombineCharges(a, b, sign); }
    Twists  Power(const std::vector<Charges> &bundles, size_t k, bool symmetric, size_t limit = SIZE_MAX) const;
    static uint64_t SymmetricRank(uint64_t r, uint64_t k);

    int64_t    Largest(const Charges &charges) const;
    std::string LineBundleName(const Charges &charges) const;
    Cohomology Unknown(size_t dimension);
    Cohomology OnX(const Twists &twists);
    Cohomology OnS(const Twists &twists, const Charges &twist);
    void       RequireDual(const Cohomology &a, const Cohomology &b);
    Cohomology Kernel(const Cohomology &b, const Cohomology &c);
    Cohomology Cokernel(const Cohomology &a, const Cohomology &b);
    static Cohomology Times(uint64_t factor, const Cohomology &a);
    static void       AddTo(Cohomology &sum, const Cohomology &a, uint64_t factor);

    const Cohomology &Get(Kind kind, const Charges &twist, size_t power = 0);
    void       Optional(const std::function<void()> &relation);
    void       RequireEqual(const Cohomology &a, const Cohomology &b);
    Cohomology Compute(Kind kind, const Charges &twist, size_t power);
    void       CheckMonad();
    void       CheckSequences(const Charges &twist);
    std::vector<Charges> OtherTwists() const;
    std::vector<Map> Maps() const;
    bool       HasOtherSections(const Map &map);
    bool       CheckMaps(CGeometry &geometry);
    Result     Describe(std::vector<Cohomology> rows, const std::string &name);
    std::vector<Cohomology> HodgeNumbers(size_t rows, const Charges &character);
    Cohomology Endomorphisms(bool simple, const Charges &character, bool withDual);

    std::string UseGeneralEquations(const CInternalData::BundleRequest &request, const std::vector<Cohomology> &rows,
                                    const CMonomialsList &ml);

    // The remarks are sentences about what the numbers depend on.
    // With more relations it takes more time.
    Result Run(const CInternalData::BundleRequest &request, const CMonomialsList &ml, const std::vector<std::string> &remarks, bool more);

    typedef std::vector<CInternalData::BundleRequest> Requests;
    static bool Compute(const CInternalData &id, const CMonomialsList &ml, const Requests &requests, bool more, std::vector<Result> &out);
    static bool ComputeParts(const CInternalData &id, const CMonomialsList &ml, const Requests &requests, bool more, std::vector<Result> &out);

  public:
    static bool ComputeAll(const CInternalData &id, const CMonomialsList &ml, std::vector<Result> &out);
    static void Print(const CInternalData &id, const std::vector<Result> &results);
    static std::string Summarize(const std::vector<Result> &results);
};

#endif
