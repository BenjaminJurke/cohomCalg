////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  rationals.cpp                                                                                 //
//  =============                                                                                 //
//                                                                                                //
//  Code: Benjamin Jurke, http://benjaminjurke.net                                                //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////
//                                                                                                //
//  File history:                                                                                 //
//        - 08.04.2010  File created as rationals.cpp                                             //
//                      Handles the counting of the rational functionsmology which ultimately     //
//                      yields a list of the relevant denominator monomials and their respective  //
//                      multiplicities.                                                           //
//        - 23.02.2010  Added multi-threading support for the computation of secondary sequences. //
//                                                                                                //
////////////////////////////////////////////////////////////////////////////////////////////////////


#include <iostream>
#include <sstream>
#include <iomanip>
#include <algorithm>
#include <string>
#include "lattice.h"
#include "rationals.h"
#include "main.h"
#include "platform.h"


extern "C" {
#include "polylib/polylib64.h"
}

static_assert(sizeof(Value) == sizeof(int64_t), "PolyLib requires 64-bit arithmetic");


using namespace std;


////////////////////////////////////////////////////////////////////////////////////////////////////


string CCohomology::GetCohomologyGroupString(const vector<int32_t> &BundleGLSMcharges)
{
    /* This static output function produces the string "H^i(A; O(2,3,2,4))" with the 
       line bundle's divisor charges. */

    char buf[32];
    string strLine = "H^i(A; O(";
    for (size_t j=0; j<BundleGLSMcharges.size(); j++)
    {
        if (j > 0)
            safe_sprintf(buf, sizeof(buf), ",%4d", (int) BundleGLSMcharges[j]);
        else
            safe_sprintf(buf, sizeof(buf), "%4d", (int) BundleGLSMcharges[0]);
        strLine += buf;
    }
    strLine += " ))";
    return strLine;
}

string CCohomology::GetGroupDimensionsString(const vector<uint64_t> &dimensions)
{
    ostringstream out;
    out << "(";
    for (size_t i = 0; i < dimensions.size(); ++i)
    {
        if (i) out << ",";
        out << setw(4) << dimensions[i];
    }
    out << " )";
    return out.str();
}

string CCohomology::GetGroupDimensionsStringNoPadding(const vector<uint64_t> &dimensions)
{
    ostringstream out;
    for (size_t i = 0; i < dimensions.size(); ++i)
    {
        if (i) out << ",";
        out << dimensions[i];
    }
    return out.str();
}

string CCohomology::GetCohomologyString() const
{
    return GetCohomologyGroupString(BundleGLSMch) + " = " + GetGroupDimensionsString(CohomologyDims);
}


void CCohomology::PrintFullCohomologyMonomialMap(const CInternalData &id, bool ShortList) const
{
    /* This wrapper function outputs the full list of contributing monomials, including the
       secondary/remnant cohomology factors and computed numbers rational functions. Basically,
       it completely shows the individual contributions to the cohomology group dimensions. */

    MSG_OUT("Monomials, cohomology factors and rational functions of " << GetCohomologyString());
    monoms.PrintMonomialList(id, true, true, ShortList);
}


void CCohomology::PrintCohomologies(const vector<CCohomology> &cohomologies)
{
    MSG_OUT("Cohomology dimensions:");
    MSG_OUT("======================");
    for (const auto &cohom : cohomologies)
    {
        MSG_OUT("    dim " << cohom.GetCohomologyString());
        MSG_OUT("");
    }
}


void CCohomology::SummarizeCohomologies(const vector<CCohomology> &cohomologies)
{
    // Preserve the integrated format, with one {degree, factor * denominator}
    // entry for each nonzero contribution of each denominator.
    MSG_OUT_NOENDL("{True");
    for (const auto &cohom : cohomologies)
    {
        MSG_OUT_NOENDL(",{{" << GetGroupDimensionsStringNoPadding(cohom.CohomologyDims) << "},{");
        for (size_t i = 0; i < cohom.ContributingDenoms.size(); ++i)
        {
            if (i) MSG_OUT_NOENDL(",");
            MSG_OUT_NOENDL(cohom.ContributingDenoms[i]);
        }
        MSG_OUT_NOENDL("}}");
    }
    MSG_OUT_NOENDL("}");
}


void CCohomology::GetMathematicaCohomologiesList(const vector<CCohomology> &cohomologies, string &out)
{
    /* This function translates the results of the computations, i.e. the dimensions of the
       line bundle sheaf cohomology groups into a form easily comparable to the condensed output
       of the legacy Mathematica 7 script. */

    // First put out the 'LinebundleCohomologyOf' commands, which basically correspond to our
    // 'ambientcohom' commands and specify the line bundle divisor's charges.
    out = "    (*Requested cohomology commands:*)\n";
    char buf[64];
    size_t nCohoms = cohomologies.size();
    for (size_t k=0; k<nCohoms; k++)
    {
        out += "    LinebundleCohomologyOf[{";
        size_t num_glsm = cohomologies[k].BundleGLSMch.size();
        for (size_t i=0; i<num_glsm; i++)
        {
            if (i>0)
                out += ",";
            safe_sprintf(buf, sizeof(buf), "%d", (int) cohomologies[k].BundleGLSMch[i]);
            out += buf;
        }
        out += "}];\n";
    }

    // Next a list of lists containing the computed cohomology dimensions 
    out += "    ResultingCohomologies = {";

    for (size_t k=0; k<nCohoms; k++)
    {
        if (k>0)
            out += ",";
        out += "{";

        out += GetGroupDimensionsStringNoPadding(cohomologies[k].CohomologyDims);
        out += "}";
    }
    out += "}";
}


////////////////////////////////////////////////////////////////////////////////////////////////////


// PolyLib reports arithmetic overflow with a longjmp to the last CATCH and ends the program if
// there is none. The jump only leaves C functions here. It leaks their memory, which does not
// matter as the calculation stops. Returns false after such an error.
static bool EnumeratePoints(Matrix *P, Matrix *C, Enumeration *&out)
{
    CATCH(any_exception_error)
    {
        return false;
    }
    TRY
    {
        Matrix *validity = nullptr;
        out = Ehrhart_Quick_Apx(P, C, &validity, 0);
        Matrix_Free(validity);
        UNCATCH(any_exception_error);
    }
    return true;
}


// General fallback for chambers where projection would require too many
// inequalities, large intermediate values or too many integer slices.
static bool CountWithPolyLib(const CInternalData &id, uint64_t support,
                             const i32vec64 &divisor, uint64_t &out)
{
    const auto &coords = id.GetInternalCoordData();
    const size_t n = coords.size(), r = id.GetNumGLSMch();
    Matrix *P = Matrix_Alloc(unsigned(n + r), unsigned(n + 2));
    if (!P)
    {
        ERR_OUT("Could not allocate PolyLib constraints.");
        return false;
    }

    // Replace each strictly negative exponent by -1-x_i. PolyLib's
    // equalities have the constant term in the final column.
    for (size_t j = 0; j < r; ++j)
    {
        int64_t rhs = divisor.x[j];
        value_set_si(P->p[j][0], 0);
        for (size_t i = 0; i < n; ++i)
        {
            const bool negative = (support & coords[i].liVar) != 0;
            const int32_t q = coords[i].GLSMch.x[j];
            value_set_si(P->p[j][i+1], negative ? -q : q);
            if (negative) rhs += q;
        }
        value_set_si(P->p[j][n+1], -rhs);
    }
    for (size_t i = 0; i < n; ++i)
    {
        value_set_si(P->p[r+i][0], 1);
        value_set_si(P->p[r+i][i+1], 1);
    }

    // A two-column context gives PolyLib a problem with no parameters.
    Matrix *C = Matrix_Alloc(1, 2);
    if (!C)
    {
        Matrix_Free(P);
        ERR_OUT("Could not allocate PolyLib context.");
        return false;
    }
    value_set_si(C->p[0][0], 1);
    value_set_si(C->p[0][1], 1);

    Enumeration *e = nullptr;
    const bool completed = EnumeratePoints(P, C, e);
    Matrix_Free(C);
    Matrix_Free(P);
    if (!completed)
    {
        ERR_OUT("Arithmetic overflow while counting the rationals. A basis with smaller GLSM charges may avoid it.");
        return false;
    }
    if (!e)
    {
        WARN_OUT("Counting of the rationals erroneous - is your input geometry valid?");
        return false;
    }

    // Enumerate_NoParameters returns one constant polynomial with an integer
    // coefficient. Read its full-width value directly on every platform.
    const enode *node = e->EP.d == 0 ? e->EP.x.p : nullptr;
    if (e->next || !node || node->type != polynomial || node->size != 1 ||
        node->arr[0].d != 1 || node->arr[0].x.n < 0)
    {
        Enumeration_Free(e);
        ERR_OUT("Invalid lattice-point count returned by PolyLib.");
        return false;
    }
    out = static_cast<uint64_t>(node->arr[0].x.n);
    Enumeration_Free(e);
    return true;
}


bool CRationals::ComputeCohomology(const CInternalData &id, CCohomology &result,
                                   const i32vec64 &divisor, bool dual)
{
    // A denominator's lattice-point count is common to all its secondary
    // groups. Keep the two sets of counts separate for --checkserre.
    const LatticeCounter counter(id, divisor);
    size_t fallbacks = 0;
    for (auto &entry : result.monoms.monomials)
    {
        uint64_t &count = dual ? entry.second.nRationalsDual : entry.second.nRationals;
        if (!counter.TryCount(entry.first, count))
        {
            ++fallbacks;
            if (!CountWithPolyLib(id, entry.first, divisor, count)) return false;
        }
    }
    if (CCmdLineArguments::GetVerboseLevel() >= 2)
        MSG_OUT("    " << result.monoms.monomials.size() - fallbacks
                << " supports counted by projection, " << fallbacks << " by PolyLib");

    vector<uint64_t> dimensions(id.GetDimension() + 1, 0);
    for (const auto &entry : result.monoms.monomials)
    {
        const uint64_t count = dual ? entry.second.nRationalsDual : entry.second.nRationals;
        if (!count) continue;
        for (const auto &group : entry.second.groups)
        {
            uint64_t &total = dimensions[group.nGroup];
            if (group.nFactor > (UINT64_MAX - total) / count)
            {
                ERR_OUT("Cohomology dimension exceeds the 64-bit range.");
                return false;
            }
            total += group.nFactor * count;
            if (!dual)
            {
                ostringstream term;
                term << "{" << group.nGroup << "," << group.nFactor << "*"
                     << id.Int64ToCoordProduct(entry.first) << "}";
                result.ContributingDenoms.push_back(term.str());
            }
        }
    }

    if (!dual)
        result.CohomologyDims.swap(dimensions);
    else if (!equal(dimensions.begin(), dimensions.end(), result.CohomologyDims.rbegin()))
    {
        ERR_OUT("Serre duality check failed for " << result.GetCohomologyString()
                << " with dual dimensions " << CCohomology::GetGroupDimensionsString(dimensions));
        return false;
    }
    return true;
}


bool CRationals::ComputeCohomologies(const CInternalData &id, const CMonomialsList &ml, vector<CCohomology> &out_cohomologies)
{
    /* This function makes a batch run through all the requested line bundle divisors specified
       by the input data. The computed data is then stored in an output vector of CCohomology classes. */

    // Clear the output vector
    out_cohomologies.clear();

    size_t numGLSMch = id.GetNumGLSMch();
    size_t numCohoms = id.GetNumTargetDivisors();

    // Run through all the requested line bundle divisors
    for (size_t i=0; i<numCohoms; i++)
    {
        // Show some progress status output
        char buf[128];
        safe_sprintf(buf, sizeof(buf), "Computing target cohomology %d of %d (%.1f%% done)...", (int) (i+1), (int) numCohoms, (double) i*100 / numCohoms);
        CONSOLE_OUT(buf << "       \r");

        // Prepare the input data and compute the cohomology
        const i32vec64 &curtargetdiv = id.GetTargetDivisors()[i];
        
        CCohomology curcohom;
        curcohom.CohomologyDims.clear();
        curcohom.BundleGLSMch.assign(curtargetdiv.x, curtargetdiv.x + numGLSMch);
        curcohom.monoms = ml;
        if (!ComputeCohomology(id, curcohom, curtargetdiv, false))
            return false;

        if (CCmdLineArguments::GetCheckSerre())
        {
            i32vec64 dual;
            id.GetCanonicalDivisor(dual);
            for (size_t j = 0; j < numGLSMch; ++j)
                dual.x[j] -= curtargetdiv.x[j];
            if (!ComputeCohomology(id, curcohom, dual, true))
                return false;
        }
        out_cohomologies.push_back(curcohom);
    }

    CONSOLE_MSG_OUT("Computation of the target cohomology group dimensions complete.");

    return true;
}
