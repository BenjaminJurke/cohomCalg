// SPDX-License-Identifier: GPL-3.0-only
#ifndef INC_GEOMETRY_H
#define INC_GEOMETRY_H

#include <map>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include "iohandler.h"

// Checks the common zero locus S of general sections of line bundles on the
// toric variety X. Is it a complete intersection, is it smooth, does it contain
// singular points of X, and does it have any points at all?
//
// A cone is a set of coordinates that can vanish together. The points of X where
// exactly these coordinates vanish are a torus, the orbit of the cone. Take the
// vectors of exponents of the monomials of a polynomial, and all linear
// combinations of their differences. General polynomials have a common zero on a
// torus if and only if there is one such combination for each of them so that
// these are linearly independent (Bernstein 1975). Random combinations modulo a
// large prime decide this. The probability of an error is about 10^-8 for each
// orbit, and the result is the same for each run.
class CGeometry
{
    typedef std::vector<int64_t> Vector;

    // The monomials of a polynomial, of which only the differences of the
    // exponents matter: one of them and a random linear combination of all.
    struct Monomials
    {
        Vector first, sum;
        int64_t weight = 0;

        void Add(const Monomials &other);
        Vector Difference() const;
    };
    // By the coordinates in a monomial and those with the exponent one
    typedef std::map<std::pair<uint64_t, uint64_t>, Monomials> Polynomial;

    // The inequality a.y <= bound for the exponents y of the coordinates in a
    // cone. The origin counts from which inequalities it was derived.
    struct Inequality
    {
        Vector a;
        int64_t bound;
        uint64_t origin;
    };
    struct Step
    {
        size_t variable = 0;
        std::vector<Inequality> bounds;
    };

    const CInternalData &id;
    const bool equivariant;                     // the equations have the characters of the actions
    const std::vector<std::vector<int32_t> > &equations;
    const size_t n, r, dimX;                    // numbers of coordinates and charges
    uint64_t work = 0;
    std::mt19937_64 random;

    std::vector<uint64_t> cones, todo;          // maximal cones, and those that need a closer look
    std::set<int64_t> primes;                   // of the multiplicities
    uint64_t bestCone = 0;                      // of the smallest multiplicity
    int64_t bestMultiplicity = 0;
    std::vector<Polynomial> polynomials;
    std::vector<bool> basePointFree;

    void Spend(uint64_t count, uint64_t each = 1);
    size_t Eliminate(std::vector<Vector> &rows, size_t columns, int64_t p, int64_t &determinant);
    bool AreIndependent(std::vector<Vector> rows);
    size_t RankOfCharges(uint64_t coordinates, int64_t p);
    std::vector<size_t> List(uint64_t coordinates) const;
    int64_t Charge(size_t coordinate, size_t j) const { return id.GetInternalCoordData()[coordinate].GLSMch.x[j]; }

    void FindCones(uint64_t outside, uint64_t excluded);
    void CheckMaximalCone(uint64_t cone);
    bool HasCharacters(size_t equation, const Vector &exponents) const;
    void AddMonomial(size_t equation, const Vector &exponents);
    void FindMonomials(size_t equation, uint64_t expected);
    void CheckOrbits();

  public:
    // Cones with an example for each problem, or NONE
    static const uint64_t NONE = ~uint64_t(0);
    uint64_t excess = NONE, singular = NONE, singularX = NONE;
    bool empty = false;
    std::string notChecked;                     // why, if there is no complete answer

    // The numbers of monomials of the equations are known already.
    CGeometry(const CInternalData &data, const std::vector<uint64_t> &numMonomials, bool withAction);
    void PrintWarnings() const;
};

#endif
