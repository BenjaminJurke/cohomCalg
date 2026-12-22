////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  iohandler.h                                                                                   //
//  ===========                                                                                   //
//                                                                                                //
//  Code: Benjamin Jurke, http://benjaminjurke.net                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  File history:                                                                                 //
//        - 17.04.2010  File created as iohandler.h                                               //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////


#ifndef INC_IOHANDLER_H
#define INC_IOHANDLER_H


#include <stdint.h>
#include <string>
#include <vector>
#include <set>
#include <map>


////////////////////////////////////////////////////////////////////////////////////////////////////

// This file handles the translation from the input file or string to the internal data format using
// first the tokenizer and then some pretty elementary (read: non-sophisticated) parsing.
//
// There are several internal data format and due to the quite limited amount of input data several
// redundant copies are held by the computation classes. However, the CInternalData class provides
// the "common ground" and also contains the output functions to "human readable" format.
//
// Internally, for most of the program we are working with 64-bit integer variables, because the
// usage of bitmasks and bit-wise operators in general is very fast and rather memory efficient.
// The parser accepts up to 63 coordinates and 63 generators. Counts of
// generator subsets fit in an unsigned 64-bit integer.


// For speedup we use some fixed-width arrays of 64 integer variables
template <class T> class vec64
{
  public:
    T x[64];

  public:
    inline void Fill(T val) { for (unsigned int i=0; i<64; i++) x[i]=val; }
    inline void Clear()     { Fill(0); };
};

typedef vec64<int32_t>  i32vec64;

// For each coordinate/vertex we hold the following data
typedef struct
{
    uint64_t    liVar;
    std::string strName;
    i32vec64    GLSMch;
} InternalCoordData;


class CInternalData
{
  friend class CInputFile;

  public:
    // A bundle on the common zero locus of the equations
    enum BundleType { LINE_BUNDLE, BUNDLE, DUAL_BUNDLE, POWER, POWER_OF_DUAL, ENDOMORPHISMS, HODGE_DIAMOND };
    struct BundleRequest
    {
        BundleType type;
        std::string name;
        bool tangent;                   // or the monad
        size_t power;                   // for POWER and POWER_OF_DUAL
        bool simple;                    // the only endomorphisms are multiples of the identity
        bool generic;                   // compute what the exact sequences leave open for general equations
        std::vector<int32_t> charges;   // of the line bundle, or of a twist
        bool equivariant;               // separate dimensions for each character of the action
    };

    // The generator of a cyclic group multiplies each coordinate by a power of
    // exp(2 pi i / order). The equations are multiplied by such powers, too.
    struct Action
    {
        int32_t order;
        std::vector<int32_t> weights;   // of the coordinates
        std::vector<int32_t> equations;
    };

  private:
    std::vector<std::vector<int32_t> > vEquations, vMonadCharges, vMonadConstraints;
    uint64_t numMonadTrivial;
    std::vector<BundleRequest> vBundleRequests;
    std::vector<Action> vActions;

    // The input data
    std::vector<InternalCoordData> vCoords;         // The coordinates/vertices
    std::vector<uint64_t>          vSRgens;         // The Stanley-Reisner ideal generators
    std::vector<i32vec64>          vTargetDivisors; // The requested ambient cohomology bundle charges
    size_t                         numGLSMch;

    // For output formatting
    size_t nMaxMonomWidth;

    // Some internal data
    uint64_t liCompleteUnion;

  private:
    void Clear();

  public:
    CInternalData();

    // Output functions
    std::string Int64ToCoordProduct(uint64_t liProduct, std::string strSep = "*", std::string strZeroVal = "1") const;
    std::string Int64ToCoordProductPadded(uint64_t liProduct, std::string strSep = "*", std::string strZeroVal = "1") const;
    std::string Int64ToMonomial(uint64_t liProduct) const;
    std::string Int64ToMonomialPadded(uint64_t liProduct) const;

    void        PrintInternalData();
    std::string PrintInternalDataAsMathematicaScriptInput();

    // Vertex sets of the independent parts of the Stanley-Reisner ideal, in the order of their
    // first coordinates. Generators in different parts have no common coordinates.
    std::vector<uint64_t> GetIndependentParts() const;

    // Internal data retrieval
    inline size_t                                GetDimension() const         { return vCoords.size() - numGLSMch; };
    inline uint64_t                              GetCompleteUnion() const     { return liCompleteUnion; };
    inline size_t                                GetNumGLSMch() const         { return numGLSMch; };
    inline size_t                                GetNumCoordinates() const    { return vCoords.size(); };
    inline size_t                                GetNumSRgens() const         { return vSRgens.size(); };
    inline size_t                                GetNumTargetDivisors() const { return vTargetDivisors.size(); };
    inline const std::vector<InternalCoordData> &GetInternalCoordData() const { return vCoords; };
    inline const std::vector<uint64_t> &         GetSRgens() const            { return vSRgens; };
    inline const std::vector<i32vec64> &         GetTargetDivisors() const    { return vTargetDivisors; };

    void GetCanonicalDivisor(i32vec64 &candiv_out) const;

    // Adds or subtracts charges. With an action, the charges can be followed by a
    // character, which is a number modulo the order.
    std::vector<int32_t> CombineCharges(const std::vector<int32_t> &a, const std::vector<int32_t> &b, int sign) const;

    const std::vector<std::vector<int32_t> > &GetEquations() const        { return vEquations; }
    const std::vector<std::vector<int32_t> > &GetMonadCharges() const     { return vMonadCharges; }
    const std::vector<std::vector<int32_t> > &GetMonadConstraints() const { return vMonadConstraints; }
    uint64_t GetMonadTrivial() const                                      { return numMonadTrivial; }
    const std::vector<BundleRequest> &GetBundleRequests() const           { return vBundleRequests; }
    std::string RequestName(const BundleRequest &request) const;           // with the charges and characters
    const std::vector<Action> &GetActions() const                         { return vActions; }

    // Data input
    bool ReadAndParseInputFile(std::string strFileName, std::string strAppend);
};


////////////////////////////////////////////////////////////////////////////////////////////////////

// A single denominator can have several nonzero secondary groups. Count
// its rational functions once and apply every factor to its own degree.
struct CohomContrib
{
    uint32_t nGroup;
    uint64_t nFactor;
};

typedef std::vector<CohomContrib> CohomGroups;  // in increasing degree

struct MonomialContributions
{
    CohomGroups groups;
    uint64_t nRationals = 0;
    uint64_t nRationalsDual = 0;
};

typedef std::map<uint64_t, MonomialContributions> RationalsMap;

// The fan of a Stanley-Reisner ideal with independent parts is a join. By the Kuenneth formula
// each choice of one support from every part gives a support of the entire ideal. Their degrees
// add up and their factors multiply. Only the lists of the parts are stored, because the number
// of combinations grows exponentially.
class CMonomialsList
{
  friend class CMonomialFile;

  public:
    typedef std::map<uint64_t, CohomGroups> Supports;
    struct Part
    {
        uint64_t liVertices;
        Supports supports;
    };

  private:
    std::vector<Part> parts;
    uint64_t nSteps = 0;                 // work for the calculation of the lists

    Supports GetCombinations() const;
    static void PrintSupports(const CInternalData &id, const Supports &supports);
    std::vector<uint64_t> CountByDegree(size_t nDimension) const;

  public:
    void Clear() { parts.clear(); nSteps = 0; }
    void AddPart(uint64_t liVertices, Supports &supports, uint64_t steps);

    const std::vector<Part> &GetParts() const { return parts; }
    uint64_t GetNumSupports() const;
    size_t   GetHighestDegree() const;
    static CohomGroups Combine(const CohomGroups &a, const CohomGroups &b);

    // Output functions
    void PrintMonomialList(const CInternalData &id) const;
    void PrintContributions(const CInternalData &id, const RationalsMap &rationals) const;

    // Intermediate monomial file I/O
    bool ReadMonomialsFile(const CInternalData &id, std::string strFileName);
    bool WriteMonomialsFile(const CInternalData &id, std::string strFileName) const;
};

#endif
