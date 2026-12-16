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
	std::vector<std::string>            ContributingDenoms; // contains a vector of contributing denominator monomials

    CMonomialsList monoms;                  // contains all monomials and their contributions to the results

  public:
    // Output functions
    static std::string GetCohomologyGroupString(const std::vector<int32_t> &BundleGLSMcharges);
    static std::string GetGroupDimensionsString(const std::vector<uint64_t> &CohomologyDimensions);
	static std::string GetGroupDimensionsStringNoPadding(const std::vector<uint64_t> &CohomologyDimensions);
    std::string GetCohomologyString() const;

    void PrintFullCohomologyMonomialMap(const CInternalData &id, bool ShortList) const;
    static void PrintCohomologies(const std::vector<CCohomology> &cohomologies);
	static void SummarizeCohomologies(const std::vector<CCohomology> &cohomologies);
    static void GetMathematicaCohomologiesList(const std::vector<CCohomology> &cohomologies, std::string &out);
};


class CRationals
{
  private:
    static bool ComputeCohomology(const CInternalData &id, CCohomology &result,
                                  const i32vec64 &divisor, bool dual);

  public:
    static bool ComputeCohomologies(const CInternalData &id, const CMonomialsList &ml, std::vector<CCohomology> &out_cohomologies);
};


#endif