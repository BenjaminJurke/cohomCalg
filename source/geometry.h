// SPDX-License-Identifier: GPL-3.0-only
#ifndef INC_GEOMETRY_H
#define INC_GEOMETRY_H

#include <functional>
#include <map>
#include <random>
#include <set>
#include <stdexcept>
#include <stdint.h>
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
// large prime decide this. If they are independent, this is certain. Otherwise the
// probability of an error is about 10^-8 for each orbit. The result is the same for
// each run.
class CGeometry
{
  public:
    typedef std::vector<int32_t> Charges;
    // Of the cohomology groups of line bundles on X
    typedef std::map<Charges, std::vector<uint64_t> > Dimensions;

    // Why there is no complete answer
    struct NotChecked : std::runtime_error
    {
        using std::runtime_error::runtime_error;
    };

    // Cones with an example for each problem, or NONE
    static const uint64_t NONE = ~uint64_t(0);
    uint64_t excess = NONE, singular = NONE, singularX = NONE;
    uint64_t reflection = NONE;                 // where a group fixes a divisor of S, but not one of X
    bool empty = false;
    std::string notChecked;
    std::string notFan;                         // why the input does not describe a complete simplicial fan

    // The dimensions are only used for the numbers of monomials. The charges can
    // be followed by the characters of the actions.
    CGeometry(const CInternalData &data, const std::vector<Charges> &charges, const Dimensions &dimensions);
    void PrintWarnings() const;

    // A quick test of the charges and the Stanley-Reisner ideal alone. Returns
    // false after an error message if there is no such toric variety, and prints a
    // warning if it is not complete and simplicial. It does not cover everything
    // that can be wrong, and it gives up for fans with very many cones.
    static bool CheckFan(const CInternalData &data);

    // Whether a general map between these sums of line bundles does not have the full
    // rank at some point of S. If so, the same holds for all maps with polynomials as
    // entries, as those without such points are an open set. Can throw NotChecked.
    bool IsDegenerate(const std::vector<Charges> &from, const std::vector<Charges> &to);

  private:
    typedef std::vector<int64_t> Vector;

    struct NotFan : NotChecked
    {
        const bool impossible;                  // there is no such toric variety, complete or not
        explicit NotFan(const std::string &reason, bool never = false) : NotChecked(reason), impossible(never) {}
    };

    // Some monomials of a polynomial, of which only the differences of the
    // exponents matter: one of them and a random linear combination of all.
    struct Monomials
    {
        Vector first, sum;
        int64_t weight = 0;

        void Add(const Monomials &other);
        Monomials Times(size_t variable, size_t size) const;
        Vector Difference() const;
    };
    // By the coordinates in a monomial and those with the exponent one
    typedef std::vector<std::pair<std::pair<uint64_t, uint64_t>, Monomials> > Polynomial;

    struct MaximalCone
    {
        uint64_t coordinates;
        std::vector<size_t> outside;            // the other coordinates
        std::vector<uint32_t> inverse;          // of the matrix of their charges, modulo a large prime, row by row
        int64_t multiplicity;                   // the size of its determinant
    };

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
    const Dimensions &dimensions;
    const size_t n, r, dimX;                    // numbers of coordinates and charges
    const bool equivariant;                     // the equations have the characters of the actions
    const uint64_t workLimit;
    const bool onlyFan;                         // see CheckFan
    uint64_t work = 0;
    std::mt19937_64 random;

    // The charges of the coordinates can generate a sublattice, such as the
    // multiples of 2. They are replaced by those for a basis of it.
    std::vector<Vector> coordinateCharges;
    std::vector<Vector> lattice;                // the basis in triangular form, or empty if all charges are possible

    std::vector<MaximalCone> cones;
    std::set<int64_t> primes;                   // of the multiplicities
    std::vector<Polynomial> equations;
    std::set<uint64_t> basePoints;              // maximal cones where an equation vanishes at the fixed point

    void Spend(uint64_t count, uint64_t each = 1);
    size_t Eliminate(std::vector<Vector> &rows, size_t columns, int64_t p, int64_t &determinant);
    bool AreIndependent(std::vector<Vector> rows);
    size_t RankOfCharges(uint64_t coordinates, int64_t p);
    std::vector<size_t> List(uint64_t coordinates) const;
    int64_t Charge(size_t coordinate, size_t j) const { return coordinateCharges[coordinate][j]; }

    CGeometry(const CInternalData &data, bool withCharacters, const Dimensions &dimensions, uint64_t limit, bool fan);
    bool IsCone(uint64_t outside);
    std::vector<Vector> Triangular(uint64_t coordinates);
    int64_t Index(uint64_t coordinates);
    bool ToLattice(const Vector &charges, Vector &out) const;
    void FindLattice();

    void FindCones(uint64_t outside, uint64_t excluded);
    void CheckMultiplicity(const MaximalCone &cone);
    Vector Solve(const MaximalCone &cone, const Vector &right);
    bool HasCharacters(const Charges &charges, const Vector &exponents) const;
    Vector FindMonomial(const MaximalCone &cone, const Charges &charges);
    void FindMonomials(const Charges &charges, const std::function<void(const Vector &)> &add);
    std::vector<Polynomial> Choose(const std::vector<Charges> &charges, std::set<uint64_t> &vanishing);
    Monomials OnOrbit(const Polynomial &polynomial, uint64_t cone);
    void CheckOrbits();
};

#endif
