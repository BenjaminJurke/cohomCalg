////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  secondarycohom.h                                                                              //
//  ================                                                                              //
//                                                                                                //
//  Code: Benjamin Jurke, http://benjaminjurke.net                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  File history:                                                                                 //
//        - 04.04.2010  File created as secondarycohom.cpp                                        //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////


#ifndef INC_SECONDARYCOHOM_H
#define INC_SECONDARYCOHOM_H


#include <stdint.h>
#include <iostream>
#include <set>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include "iohandler.h"


////////////////////////////////////////////////////////////////////////////////////////////////////

// Traverse the power set of Stanley-Reisner generators, grouped by the
// union of their coordinate masks. Compute the secondary cohomology in
// each degree using the signed boundary maps of the resulting sequences.

struct MonomData
{
    uint64_t num;
    std::vector<uint64_t> c;

  public:
    inline void Clear(size_t len) { num = 0; c.clear(); if (len>0) c.resize(len, 0); };
};

typedef std::map<uint64_t, MonomData> MonomMap;

class CSecondaryCohomology
{
  private:
    // Secondary sequences data
    MonomData insertion_prototype;
    MonomMap  unique_monoms;

    int32_t min_c_deg;
    int32_t max_c_deg;
    uint32_t len_c_deg;

    CMonomialsList monoms;

  private:
    // Internal output functions
    std::string Print2ndSeq(const MonomData &mondat, int32_t min_out, int32_t max_out);
    std::string Print2ndSeq(const MonomData &mondat);
    std::string PrintMonomialWith2ndSeq(const CInternalData &id, MonomMap::const_iterator monom, int min_out, int max_out);

    void Clear();

  public:
    CSecondaryCohomology();

    // The primary SR powerset traverse functions, in execution order
    bool Init2ndSequences(const CInternalData &id);
    bool TraverseSRpowerset(const CInternalData &id);
    bool Compute2ndCohomFromTrivialSequences(const CInternalData &id);
    bool Compute2ndCohomFromSequences(const CInternalData &id);

    // Monomial list access
    inline CMonomialsList &GetMonomialsList() { return monoms; };

    // Output function
    void PrintMonomMap(const CInternalData &id, bool shorten_output);
};


#endif
