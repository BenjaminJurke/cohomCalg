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
    struct Union
    {
        uint64_t support;
        uint64_t alternating;   // modulo 2^64
    };

    // Generators without common coordinates with those of any other part.
    struct Part
    {
        uint64_t vertices;
        std::vector<uint64_t> gens;
        std::vector<Union> unions;
    };
    std::vector<Part> parts;
    CMonomialsList monoms;

    bool Compute2ndCohomOfPart(const CInternalData &id, const Part &part);

  public:
    void BuildUnions(const CInternalData &id);
    bool Compute2ndCohomology(const CInternalData &id);

    CMonomialsList &GetMonomialsList() { return monoms; }
    void PrintSequences(const CInternalData &id, bool bReduced) const;
};

#endif
