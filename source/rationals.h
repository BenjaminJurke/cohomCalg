////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  rationals.h                                                                                   //
//  ===========                                                                                   //
//                                                                                                //
//  Code: Benjamin Jurke, http://benjaminjurke.net                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  File history:                                                                                 //
//        - 08.04.2010  File created as rationals.h                                               //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////


#ifndef INC_RATIONALS_H
#define INC_RATIONALS_H


#include <string>
#include <vector>
#include "iohandler.h"


////////////////////////////////////////////////////////////////////////////////////////////////////

// Count the rational functions for each negative support of a divisor by
// integer projection, with PolyLib available for more expensive chambers.
// Multiply each count by the secondary multiplicities in all its degrees.

class CCohomology
{
  friend class CRationals;

  private:
    // The output data
    std::vector<int32_t>                BundleGLSMch;     // determines divisor D of line bundle O(D)
    std::vector<uint64_t>               CohomologyDims;   // dimensions of H^i(X;O(D))
    RationalsMap                        Rationals;        // the monomials with rational functions for D or its dual

  public:
    // Output functions
    static std::string GetCohomologyGroupString(const std::vector<int32_t> &BundleGLSMcharges);
    static std::string GetGroupDimensionsString(const std::vector<uint64_t> &CohomologyDimensions);
	static std::string GetGroupDimensionsStringNoPadding(const std::vector<uint64_t> &CohomologyDimensions);
    std::string GetCohomologyString() const;
    const std::vector<uint64_t> &GetDimensions() const { return CohomologyDims; }
    const RationalsMap &GetRationals() const { return Rationals; }

    void PrintFullCohomologyMonomialMap(const CInternalData &id, const CMonomialsList &ml) const;
    static void PrintCohomologies(const std::vector<CCohomology> &cohomologies);
    static void SummarizeCohomologies(const CInternalData &id, const std::vector<CCohomology> &cohomologies, const std::string &more);
    static void GetMathematicaCohomologiesList(const std::vector<CCohomology> &cohomologies, std::string &out);
};


class CRationals
{
  private:
    // Each request has its own messages, as several can be computed at the same time.
    struct Messages
    {
        std::string output, error;
    };
    static bool ComputeCohomology(const CInternalData &id, const CMonomialsList &ml, CCohomology &result,
                                  const i32vec64 &divisor, bool dual, bool equivariant, Messages &messages);
    static bool ComputeRequest(const CInternalData &id, const CMonomialsList &ml, CCohomology &result,
                               const i32vec64 &divisor, bool equivariant, Messages &messages);

  public:
    // With markTooLarge, too large numbers are no error. All dimensions of this request are UINT64_MAX
    // then, or the following number if only the charges are too large for the calculation.
    static const uint64_t chargesAreTooLarge = UINT64_MAX - 1;
    static bool ComputeCohomologies(const CInternalData &id, const CMonomialsList &ml, const std::vector<i32vec64> &divisors,
                                    std::vector<CCohomology> &out_cohomologies, bool equivariant = false, bool markTooLarge = false);
};


#endif