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
#include <cstring>
#include <fstream>
#include <string>
#include <stdlib.h>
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


void StringRemoveSpaces(string &stringIn)
{
	size_t pos = 0;
	bool spacesLeft = true;

	while (spacesLeft)
	{
		pos = stringIn.find(" ");
		if(pos != string::npos)
			stringIn.erase(pos, 1);
		else
			spacesLeft = false;
	}
}

void CRationals::PrintPolyLibConstraintMatrix(const CInternalData &id, void *m)
{
    /* This function prints the equalities and inequalities encoded in a PolyLib matrix structure, 
       which is used in the debug output at the highest verbose level. */

    Matrix *Mat = (Matrix *) m;

    char buf[128];
    string tmp, cureqn, mathematica;
    MSG_OUT("    Condition matrix has " << Mat->NbRows << " rows x " << Mat->NbColumns << " columns");
    if ((Mat->NbRows > 0) && (Mat->NbColumns > 0))
    {
        // Run through all rows of the matrix
        for (unsigned int i=0; i<Mat->NbRows; i++)
        {
            safe_sprintf(buf, sizeof(buf), "        line %2d:   ", (int) i+1);
            tmp = buf;

			// Clear the current equation buffer
			cureqn.clear();
			if (i>0)
				mathematica += ",";

			// Check if we have an equality or inequality
			if (Mat->p[i][0] == 0)
            {
                // equality
                tmp += "eq:    ";
                for (unsigned int j=1; j<Mat->NbColumns-1; j++)
                {
                    if (Mat->p[i][j] == 0)
                        safe_sprintf(buf, sizeof(buf), "          ");
                    else
                    {
                        if (Mat->p[i][j] == 1)
                            safe_sprintf(buf, sizeof(buf), "+ %-7s ", id.GetInternalCoordData()[j-1].strName.c_str());
                        else if (Mat->p[i][j] == -1)
                            safe_sprintf(buf, sizeof(buf), "- %-7s ", id.GetInternalCoordData()[j-1].strName.c_str());
                        else if (Mat->p[i][j] < 0)
                            safe_sprintf(buf, sizeof(buf), "- %3ld*%-3s ", (long int) -Mat->p[i][j], id.GetInternalCoordData()[j-1].strName.c_str());
                        else
                            safe_sprintf(buf, sizeof(buf), "+ %3ld*%-3s ", (long int) Mat->p[i][j], id.GetInternalCoordData()[j-1].strName.c_str());
                    }
                    cureqn += buf;
                }

                safe_sprintf(buf, sizeof(buf), " == %3ld", -(long int) Mat->p[i][Mat->NbColumns-1]);
                cureqn += buf;
            }
            else
            {
                // inquality
                tmp += "ineq:  ";
                for (unsigned int j=1; j<Mat->NbColumns-1; j++)
                {
                    if (Mat->p[i][j] == 0)
                        safe_sprintf(buf, sizeof(buf), "          ");
                    else
                    {
                        if (Mat->p[i][j] == 1)
                            safe_sprintf(buf, sizeof(buf), "+ %-7s ", id.GetInternalCoordData()[j-1].strName.c_str());
                        else if (Mat->p[i][j] == -1)
                            safe_sprintf(buf, sizeof(buf), "- %-7s ", id.GetInternalCoordData()[j-1].strName.c_str());
                        else if (Mat->p[i][j] < 0)
                            safe_sprintf(buf, sizeof(buf), "- %3ld*%-3s ", (long int) -Mat->p[i][j], id.GetInternalCoordData()[j-1].strName.c_str());
                        else
                            safe_sprintf(buf, sizeof(buf), "+ %3ld*%-3s ", (long int) Mat->p[i][j], id.GetInternalCoordData()[j-1].strName.c_str());
                    }
                    cureqn += buf;
                }

                safe_sprintf(buf, sizeof(buf), " >= %3ld", -(long int) Mat->p[i][Mat->NbColumns-1]);
                cureqn += buf;
            }
			
			tmp += cureqn;

			StringRemoveSpaces(cureqn);
			mathematica += cureqn;

            MSG_OUT(tmp);
        }

		tmp = "Reduce[{";
		tmp += mathematica;
		tmp += "},Integers]";
		MSG_OUT("    Mathematica cmd:  " << tmp << "");
    }
}


struct CountRationalsData {
    const CInternalData &id;
    const i32vec64 &TargetDivisor;
    uint64_t &out;
    uint64_t monomial;
    bool bReturn;

    CountRationalsData(const CInternalData &id, uint64_t monomial,
                       const i32vec64 &divisor, uint64_t &out)
        : id(id), TargetDivisor(divisor), out(out), monomial(monomial), bReturn(false) {}
};


void CountRationalFunctionsWorker(void *p_dat)
{
    /* This is the main function for the counting of rational functions. If practically serves
       as the wrapper from our data format to the matrix input format required by the PolyLib. */

	CountRationalsData *crd = (CountRationalsData *) p_dat;
	if (!crd) { ERR_OUT("Internet pointer error in monomial counting worker."); return; }

	const vector<InternalCoordData> &coords = crd->id.GetInternalCoordData();
	size_t numCoords = crd->id.GetNumCoordinates();
	size_t numGLSMch = crd->id.GetNumGLSMch();

    // First we need to create a matrix in the PolyLib format
    Matrix *P = Matrix_Alloc((unsigned int) (numCoords + numGLSMch), (unsigned int) (numCoords + 2));
	if (!P) { crd->bReturn = false; ERR_OUT("Internal allocation error in monomial counting worker."); return; }
    const size_t lastcol = numCoords + 2 - 1;

    i32vec64 constraint_vals;
    constraint_vals.Clear();
    for (size_t j=0; j<numGLSMch; j++)
        constraint_vals.x[j] = crd->TargetDivisor.x[j];

    // Now insert the appropiate values and signs into the matrix elements
    for (size_t i=0; i<numCoords; i++)
    {
        if (crd->monomial & coords[i].liVar)
        {
            // Coordinate is in denominator
            for (size_t j=0; j<numGLSMch; j++)
            {
                value_set_si(P->p[j][i+1], - coords[i].GLSMch.x[j]);
                constraint_vals.x[j] += coords[i].GLSMch.x[j];
            }
        }
        else
        {
            // Coordinate is in nominator
            for (size_t j=0; j<numGLSMch; j++)
                value_set_si(P->p[j][i+1], coords[i].GLSMch.x[j]);
        }
    }

    // The first column of the matrix selects the type of the condition
    for (size_t j=0; j<numGLSMch; j++)
    {
        // Coordinates are equalities, so zero the first column
        value_set_si(P->p[j][0], 0);
        // Put the final target charges in last column
        value_set_si(P->p[j][lastcol], -constraint_vals.x[j]);
    }

    // And finally we require the positivity condition on all variables
    for (size_t i=0; i<numCoords; i++)
    {
        value_set_si(P->p[numGLSMch+i][0], 1);
        value_set_si(P->p[numGLSMch+i][i+1], 1);
    }

    // A two-column context gives PolyLib a problem with no parameters.
    Matrix *C = Matrix_Alloc(1, 2);
    if (!C)
    {
        Matrix_Free(P);
        ERR_OUT("Could not allocate PolyLib context.");
        return;
    }
    value_set_si(C->p[0][0], 1);
    value_set_si(C->p[0][1], 1);

    Matrix *validity = nullptr;
    Enumeration *e = Ehrhart_Quick_Apx(P, C, &validity, 0);
    Matrix_Free(validity);
    Matrix_Free(C);
    Matrix_Free(P);
    if (!e)
    {
        WARN_OUT("Counting of the rationals erroneous - is your input geometry valid?");
        return;
    }

    // Enumerate_NoParameters returns one constant polynomial with an integer
    // coefficient. Read its full-width value directly on every platform.
    const enode *node = e->EP.d == 0 ? e->EP.x.p : nullptr;
    if (e->next || !node || node->type != polynomial || node->size != 1 ||
        node->arr[0].d != 1 || node->arr[0].x.n < 0)
    {
        Enumeration_Free(e);
        ERR_OUT("Invalid lattice-point count returned by PolyLib.");
        return;
    }
    crd->out = static_cast<uint64_t>(node->arr[0].x.n);
    Enumeration_Free(e);
    crd->bReturn = true;
}

std::vector< std::pair<thread *, void *> > CRationals::WorkersList;

//#define USE_MULTITHREADED_MONOMIAL_COUNTING
// It appears that the PolyLib is NOT thread-safe (causing a weird kind of heap corruption), therefore for the moment we are stuck with a single-threaded evaluation of the rational counting... :-(

#ifdef USE_MULTITHREADED_MONOMIAL_COUNTING

bool CRationals::CountRationalFctns(const CInternalData &id, uint64_t monomial, const i32vec64 &TargetDivisor, uint64_t &out)
{
	CountRationalsData *crd = new CountRationalsData(id, monomial, TargetDivisor, out);
	if (!crd)
		return false; 

	tthread::thread *t = new tthread::thread(CountRationalFunctionsWorker, (void*) crd);
	WorkersList.push_back(make_pair(t, crd));

	return true;
}

bool CRationals::WaitForAllWorkersFinish()
{
	while (WorkersList.size() > 0)
	{
		WorkersList[0].first->join();
		if (!(((CountRationalsData *) WorkersList[0].second)->bReturn))
			return false;
		
		delete WorkersList[0].second;  // free the thread data memory
		delete WorkersList[0].first;   // delete the thread
		WorkersList.erase(WorkersList.begin());
	}
	return true;
}

#else

bool CRationals::CountRationalFctns(const CInternalData &id, uint64_t monomial, const i32vec64 &TargetDivisor, uint64_t &out)
{
	CountRationalsData crd(id, monomial, TargetDivisor, out);

	CountRationalFunctionsWorker(&crd);

	return crd.bReturn;
}

bool CRationals::WaitForAllWorkersFinish()
{
	return true;
}

#endif

bool CRationals::ComputeCohomology(const CInternalData &id, CCohomology &result,
                                   const i32vec64 &divisor, bool dual)
{
    // A denominator's lattice-point count is common to all its secondary
    // groups. Keep the two sets of counts separate for --checkserre.
    for (auto &entry : result.monoms.monomials)
    {
        uint64_t &count = dual ? entry.second.nRationalsDual : entry.second.nRationals;
        if (!CountRationalFctns(id, entry.first, divisor, count)) return false;
    }
    if (!WaitForAllWorkersFinish()) return false;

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
