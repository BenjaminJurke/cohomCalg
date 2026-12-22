// SPDX-License-Identifier: GPL-3.0-only
#ifndef INC_GENERIC_H
#define INC_GENERIC_H

#include <map>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include "iohandler.h"
#include "rationals.h"

// Dimensions of cohomology groups on S for general equations. The exact
// sequences do not know the ranks of their maps. Here the equations and the maps
// have random coefficients modulo a prime, and the ranks are computed.
//
// A bundle on S is a complex of sums of line bundles on X. The Laurent monomials
// of the degree of a line bundle represent its cohomology, together with cochains
// of the part of the fan on the coordinates with negative exponents.
class CGeneric
{
  public:
    typedef std::vector<int32_t> Charges;

    // The bundle V in 0 -> O^r -> sum O(N) -> sum O(M) -> 0. Without tangent,
    // either r or the number of the M has to be zero.
    struct Monad
    {
        std::vector<Charges> N, M;
        uint64_t r;
        bool tangent;
    };

    struct TooLarge : std::runtime_error
    {
        using std::runtime_error::runtime_error;
    };

    CGeneric(const CInternalData &data, const CMonomialsList &list, const std::vector<Charges> &e,
             const Monad &m, const Charges &canonicalOfS, bool withAction)
        : id(data), ml(list), equations(e), monad(m), canonical(canonicalOfS), equivariant(withAction) {}

    // h^0, h^1, ... on S. Throws TooLarge instead of starting an endless
    // calculation, and domain_error if there is no such bundle.
    std::vector<uint64_t> Dimensions(CInternalData::BundleType type, size_t power, const Charges &twist);

    // Whether the last call found no sign of a singular S or of maps that do not define a bundle
    bool WasTested() const { return tested; }

  private:
    typedef std::vector<int32_t> Exponents;
    typedef std::vector<uint64_t> Vector;      // modulo the prime
    typedef std::vector<Vector> Matrix;

    struct Term
    {
        Exponents exponents;
        uint64_t hash, coefficient;
    };
    typedef std::vector<Term> Polynomial;

    // S is described by exterior variables e_j with the differentials f_j, where
    // f_j are the equations. An arrow is one term of the differential of a
    // generator: factor * polynomial * (product of the e_j in forms) * target.
    struct Arrow
    {
        size_t target;
        uint64_t forms;
        size_t polynomial;
        uint64_t factor;
    };
    struct Generator
    {
        int degree;
        Charges charges;
        std::vector<Arrow> arrows;
    };
    typedef std::vector<Generator> Module;

    struct Monomial
    {
        Exponents exponents;
        uint64_t support, hash;
    };
    struct LineBundle
    {
        CCohomology cohomology;
        bool listed = false;
        std::vector<Monomial> monomials;
        // For each degree the first basis element of a monomial, by its hash
        std::vector<std::unordered_map<uint64_t, size_t> > positions;
        size_t Multiplicity(uint64_t support, size_t degree) const;
    };

    // C^i = (image of C^(i-1)) + classes + (complement of the kernel)
    struct Splitting
    {
        Matrix classes, projection;            // cocycles, and the coordinates of a cochain in this basis
        std::vector<size_t> complement;        // of the kernel in C^(i-1)
        Matrix homotopy;                       // inverse of the differential on this complement
    };
    struct Restriction
    {
        Vector cochains, classes;
    };
    typedef std::unordered_map<uint64_t, Restriction> Restrictions;    // by support

    struct Row
    {
        size_t first;                          // column
        std::vector<uint32_t> columns, values; // without columns, the values are consecutive
    };

    // The line bundles on X for one bundle. A class of degree i of a generator
    // contributes to the level (degree of the generator) + i - lowest.
    struct Complex
    {
        Module generators;
        int lowest;
        std::vector<const LineBundle *> bundles;        // of the generators
        std::vector<std::vector<size_t> > sizes;        // of the basis for each level and degree
        std::vector<std::vector<size_t> > start;        // position in it for each generator and degree
    };
    struct Element
    {
        size_t generator, degree, monomial, index;
    };

    const CInternalData &id;
    const CMonomialsList &ml;
    const std::vector<Charges> equations;
    const Monad monad;
    const Charges canonical;
    const bool equivariant;
    std::map<Charges, LineBundle> bundles;
    bool tested = true;

    // These depend on the prime.
    uint64_t prime, random, steps;
    size_t stored;                             // numbers in splittings
    std::vector<Polynomial> polynomials;
    std::unordered_map<uint64_t, std::vector<std::vector<uint64_t> > > faces;
    std::map<std::pair<uint64_t, size_t>, Splitting> splittings;
    std::map<std::pair<std::pair<uint64_t, size_t>, size_t>, Restrictions> restrictions;

    uint64_t Negative(uint64_t x) const { return x ? prime - x : 0; }
    uint64_t Residue(int64_t x) const;
    uint64_t Inverse(uint64_t x) const;
    uint64_t Random();
    void     CountSteps(uint64_t number);
    static void CountNumbers(size_t &sum, size_t number);

    void     Load(const std::set<Charges> &charges);
    const LineBundle &List(const Charges &charges);
    static uint64_t Hash(const Exponents &exponents);
    static uint64_t Support(const Exponents &a, const Exponents &b);

    size_t AddRandomPolynomial(const Charges &charges);
    size_t AddDerivative(size_t polynomial, size_t coordinate);
    void   RequirePolynomials(const Charges &charges);
    bool   HasBasePoints(const Polynomial &polynomial);
    void   TestBundle(const Module &module);
    Module Bundle();
    Module Dual(const Module &a) const;
    Module Product(const Module &a, const Module &b) const;
    Module Power(const Module &a, size_t k) const;

    std::vector<size_t> Reduce(Matrix &a);
    const std::vector<std::vector<uint64_t> > &Faces(uint64_t support);
    Matrix Differential(uint64_t support, size_t degree);
    const Splitting &Split(uint64_t support, size_t degree);
    void    AddProduct(const Vector &row, const Vector &matrix, size_t count, uint64_t *out);
    const Restriction &Restrict(Restrictions &cache, const Vector &cochains, size_t count, uint64_t from, uint64_t to,
                                size_t degree, bool classes);
    std::vector<std::vector<char> > FindPaths(const Complex &complex, size_t last) const;
    void    AddFirstImage(const Complex &complex, const Element &element, Vector &image);
    bool    AddImages(const Complex &complex, const std::vector<Element> &elements, const Row *sums, size_t count,
                      size_t last, const std::vector<std::vector<char> > &paths, Matrix &images);
    size_t  Rank(std::vector<Row> &rows, size_t columns, size_t width, std::vector<char> &pivots, std::vector<Row> &kernel);
    Complex Resolve(const Module &module, const Charges &twist);
    std::vector<uint64_t> Cohomology(const Module &module, const Charges &twist, size_t number, int64_t &euler);
};

#endif
