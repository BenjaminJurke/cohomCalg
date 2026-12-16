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


#include "iohandler.h"

class CSecondaryCohomology
{
    // One entry per occupied degree |support| - number of generators.
    // Degrees can be negative even though the final cohomology cannot.
    struct ChainGroup
    {
        int degree;
        uint64_t count;
    };
    std::map<uint64_t, std::vector<ChainGroup> > sequences;
    CMonomialsList monoms;

  public:
    void BuildSequences(const CInternalData &id);
    bool Compute2ndCohomFromTrivialSequences(const CInternalData &id);
    bool Compute2ndCohomFromSequences(const CInternalData &id);

    CMonomialsList &GetMonomialsList() { return monoms; }
    void PrintMonomMap(const CInternalData &id) const;
};

#endif
